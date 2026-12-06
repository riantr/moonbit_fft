# `v128probe` — the SIMD fast paths of the native backend

A probe of one question: **can MoonBit source reach the SIMD units of the
x86-64 machine the port runs on, and how wide does it get?** The answer, as
measured with `moon 0.1.20261102 (ea07287 2026-11-02)` on an
`i7-12700` (Alder Lake, AVX2 + FMA3, AVX-512 fused off), is *yes, but only
128 bit wide, and only behind an undocumented build knob* — and, on the
butterfly of this port, *slower than the scalar code* (1.2516x the time of the
scalar side, bit for bit identical results). This directory keeps the probe,
the paired measurement and the evidence in the repository so that the finding
can be reproduced instead of retold.

**The newest toolchain moves that answer, and the movement is the point.**  The
toolchain of this repository is `moon 0.1.20261126 (ccd306a)`, and with the
fast path of the vector unit fully engaged - the arithmetic in the packed
instructions **and** the permutation of the lanes in a `pshufb` - the same
butterfly is **faster** than the scalar code, `0.45` to `0.77` of its time,
where the older toolchain measured `1.68x` slower.  The ratio was never a
property of the vector unit: it was a property of **whether the permutation
was in hardware**.  The measurements are in *The same probe on this machine*,
and they are the ones the policy of the repository is written against.

## What the probe measures

`cmd/main/main.mbt` evaluates the complex product that the transform needs
(see `stage_r4_mu3` of `kernels.mbt`), in the "structure of arrays" layout
that fits the transform's `re` / `im` buffers: the real parts of two complex
numbers travel in one vector, their imaginary parts in another one. A complex
product is then

```
re' = ar * br - ai * bi
im' = ar * bi + ai * br
```

which is four multiplies and two additions on vectors, that is **two complex
products per six instructions** instead of the twelve scalar instructions of
the same work. The probe checks that the two lanes reproduce the scalar
product bit for bit, and prints `PASS`.

## The knob

The MoonBit native backend lowers the `v128` primitives to the `Moonbit_simd_*`
calls of `$MOON_HOME/include/moonbit_simd.h`, and that header picks between
the hardware macros and the scalar fallback on `MOONBIT_V128_SSE2`, which
`moonbit.h` defines only when `__SSE2__` is defined. **MSVC does not define
`__SSE2__`**, so the default build of every native target takes the scalar
fallback — that is the origin of the "v128 is 75x slower than scalar" figure
measured earlier in this project, and not a property of the intrinsics.

> **This paragraph is the history of the older toolchains.**  The toolchain of
> this repository selects the SSE2 path on `_M_X64` as well, so the SSE2 half of
> the knob is not needed any more; the **SSSE3** half still is, because the
> permutation of the lanes is a `pshufb` and MSVC does not define SSSE3 either.
> See *The newest release* below.

The gate is opened by passing the define through the package — together with
`/O2`, because `cc-flags` replaces the defaults instead of adding to them, see
the trap below:

```
options(
  is_main: true,
  link: { "native": { "cc-flags": "/O2 /utf-8 /wd4819 /D__SSE2__" } },
)
```

`moon build` itself offers no way to pass a C flag; its command line carries
`/O2 /MT` and no `/arch:` at all. The `link.native.cc-flags` field is the only
injection point. Note that `moon.pkg.json` is no longer accepted by this
toolchain — `moon fmt` migrates it to the `moon.pkg` syntax above.

## Verifying that the fast path is the one that was emitted

```
moon -C tools/v128probe build --target native --release
tools/v128probe/_build/native/release/build/cmd/main/main.exe
dumpbin /disasm tools/v128probe/_build/native/release/build/cmd/main/main.exe > d.txt
findstr /C:"addpd" /C:"mulpd" /C:"subpd" d.txt
```

With the define the disassembly holds `mulpd` (4), `addpd` (1) and `subpd`
(1) — exactly the six instructions of the two complex products. Without it
those counts are zero and the program runs the scalar fallback.

**The four cells of that statement, measured.**  The same source, `cmd/main`,
built on the two toolchains with and without the define, and counted with
`dumpbin /DISASM`:

| the build of `cmd/main` | the toolchain | `mulpd` | `addpd` | `subpd` |
| --- | --- | ---: | ---: | ---: |
| the default flags, no define | 0.1.20261105 | 0 | 0 | 0 |
| with `/D__SSE2__` | 0.1.20261105 | **4** | **1** | **1** |
| the default flags, no define | 0.1.20261126 | **4** | **1** | **1** |
| with `/D__SSE2__` | 0.1.20261126 | **4** | **1** | **1** |

The first row is the counterfactual and the last row is the toolchain of this
repository: **the default build now takes the hardware path by itself**, and
the define is only needed for the SSSE3 half of the unit, which the toolchain
still does not turn on.  (The `cmd/avx` binary is not a counterfactual for
this table: it is the *scalar* butterfly of `kernels.mbt`, the program of the
`/arch:AVX2` encoding experiment, and it has no vector code to count.)

## The boundaries, as measured

1. **The width is 128 bit.** `moonbit_simd.h` has no `_mm256` and no AVX
   branch at all (0 occurrences), only NEON and SSE2. Adding `/arch:AVX2`
   would change the encoding of the same `_mm_*` intrinsics, not the width:
   two doubles per instruction is the ceiling from MoonBit source today.
2. **A body-less primitive panics.** `fn f(a : V128, b : V128) -> V128 =
   "%v128.f64x2_add"` is emitted as `moonbit_panic()` by the C backend (four
   consecutive calls in the generated `main.c`), and the program dies with
   `PanicError` at the first use. Only the `@v128` functions of
   `moonbitlang/core/v128`, which carry a scalar body next to the
   `#intrinsic` attribute, are usable.
3. **The LLVM backend is not available.** `moon build --target llvm` answers
   `LLVM backend is experimental and only supported on nightly moonbit
   toolchain` and fails with `toolchain is incomplete: missing prelude.mi for
   target llvm`. That backend is the only one that could map `V128` onto
   vector IR instead of the C runtime.
4. **There is no free autovectorisation to fall back on.** `cl /Qvec-report:2`
   on the generated C reports `C5002: loop not vectorized (reason 506)` for a
   plain `c[i] = a[i] * b[i] + a[i]` loop, so the scalar code of the port is
   not silently widened either.
5. **The define only reaches the package C.** Of the 27 `cl` compilations of a
   release build, only the 2 of the package carry `/D__SSE2__`; the 25 files
   of `$MOON_HOME/lib/runtime` do not. That is not an ABI hazard here, because
   `moonbit_v128_t` appears in `moonbit.h` only in its three `typedef`
   alternatives and the runtime API takes `moonbit_v128_storage_t` (two
   `uint64_t`) explicitly — but it does mean the fast paths are a property of
   the package translation unit alone.

## The trap that invalidated the first three numbers: `cc-flags` replaces the defaults

Setting `link.native.cc-flags` does not *add* flags, it **replaces the flag set
of the toolchain**, and the default set carries `-O2` (`/O2`).  Compare the two
command lines of the same release build:

```
with cc-flags   : cl ... /c /std:c11 /bigobj /nologo ... avx.c /arch:AVX2 /MT
without         : cl ... /c /std:c11 /bigobj /utf-8 /wd4819 /nologo /O2 ... bl.c /MT
```

The first one has no `/O2` at all, so every package that set a flag was
compiled **unoptimised**, which this kernel pays for with a factor of nine:
33.7 us per pass without a flag against 308.9 us with `/arch:AVX2` alone, stable
across runs, with the unoptimised `stage` spilling every local to the stack
(`sub rsp,408h`).  The measurements of this directory that came before this
discovery were therefore taken in unoptimised binaries, and the ratio they
report is not the ratio of optimised code.

The flag string that keeps the default: `/O2 /utf-8 /wd4819` plus whatever is
being tested.  Everything below is measured that way.

## The measurement, corrected: the vector butterfly is 1.68x slower

`cmd/ab2/main.mbt` keeps the complex numbers next to each other, one complex
number per vector, lane 0 the real part and lane 1 the imaginary part, so a
point is read and written with one `v128_load` / `v128_store`, which the SSE2
branch of `moonbit_simd.h` turns into `_mm_loadu_si128` / `_mm_storeu_si128` —
one instruction per access, no lane interface, no bounds check.  The rotation
by 90 degrees is one `pshufb` once the package defines `__SSSE3__`, which MSVC
never defines and the CPU has.

```
PARITY : the two sides agree on all 32760 complex numbers
PASS   : scalar 37.1 us, 53 passes per segment
MEDIAN : vector/scalar = 1.6809  (before the /O2 fix, 1.1200)
```

Bit for bit identical, and the vector side needs two thirds more time.  The
same experiment without `/O2` had reported 1.12x: leaving the compiler out
flatters the vector form, because the scalar code loses more to it.

**This number is a number of the older toolchain, and the permutation is what
made it.**  The rotation of the layout is a `pshufb`, which is SSSE3, and
SSSE3 was not defined in that build, so the shuffle of the lanes ran as the
scalar body of the primitive.  The counterpart of this measurement on the
toolchain of this repository is in *The same probe on this machine*: the same
source with the permutation in hardware is **faster** than the scalar code,
and the same source without it is eighteen times slower.  Read this number
with that in mind: it is the price of the fallback, not the price of the
vector unit.

The earlier two-lane form over the `re` / `im` arrays (`cmd/ab`) reported
1.2516x in the unoptimised build and has not been re-measured; the layout above
is the one that removes the packing, so it is the one that bounds the
question.

## `/arch:AVX2` is worth 5.4 per cent, and it is free

`cmd/avx/main.mbt` is the scalar kernel of `kernels.mbt` and nothing else, in
the round format of `tools/ab_compare.py`.  The same source, built once with
the default flags and once with `/O2 /utf-8 /wd4819 /arch:AVX2`, paired over 16
rounds:

```
a median 35078 ns  min 33133  max 45588      (default flags)
b median 33460 ns  min 30907  max 40310      (/arch:AVX2)
per round ratio a/b: median 1.0541   n=256
```

5.4 per cent from the three operand encoding of VEX, with no source change at
all.  The kernel is identical, so nothing else can explain the difference.  Two
conditions come with it: the `/O2` above has to be written out explicitly, and
the flag only reaches code that the C compiler compiles — a package with no
`cc-flags` is emitted as a direct object by `moonc` and never sees the flag.

## What was tried and did not help

* **Branchless index advance**: the recurrence is `if p < limit { p += mr };
  p += delta`, four times per group, data dependent.  Written as
  `p + (mr & ((p - limit) >> 31)) + delta` the indices are identical (checked
  bit for bit) and the kernel is 1.0551x *slower*, so the branch predictor is
  not the problem.
* **Specialisation of the call**: `stage(8190, 3, ...)` with literals against
  the same numbers read out of an array at run time, in one binary: ratio
  1.0105, that is no difference.
* **More lanes**: `f32x4` would double the lanes and halve the arithmetic, but
  the arithmetic is not what the loop is spending its cycles on (see below),
  and it would abandon the double precision accumulation that `kernel.mbt`
  documents.

## `/arch:AVX2` on the port: 7.6 per cent end to end

The flag was then applied to the two programs that measure the port and
measured again, `moonbit_fft/benchab` against itself through
`tools/ab_compare.py`, 336 paired rounds of the complex to complex transform
at `n = 32760`:

```
a (default flags)  median 378033 ns  min 357131  max 521001
b (/arch:AVX2)     median 353734 ns  min 332372  max 465071
per round ratio a/b: median 1.0755   n=336
```

7.6 per cent, more than the 5.4 per cent of the isolated stage, and the
checksum of the same binary is unchanged — `-7829.640045009777` with and
without the flag — so nothing about the results moved.

**Where the flag has to go.** On the executable package, not on the library:

* the kernels are compiled into the merged translation unit of the *program*
  (`benchab.c` is 3.6 MB and holds the constants of the butterflies;
  `moonbit_fft.c` is 22 KB and holds none), and a library package's
  `link.native.cc-flags` does not reach that unit;
* setting them on the library is not merely useless, it breaks the build:
  `failed to make executable riantr/moonbit_fft (native) ... LNK1561: entry
  point must be defined`, because the link section makes the toolchain treat
  the package as a program.

So the gain is available to whoever compiles a *program* that calls the port;
a user of the library who sets nothing still gets the default encoding, and
the numbers of `BENCHMARK.md`, which were measured that way, keep describing
the default build.

## Why vectorising this kernel does not pay

At `/O2` the scalar pass takes 37.1 us for 8190 groups, 4.5 ns per group,
roughly 14 cycles, against about 34 machine operations per group — the loop is
already close to the two to three operations per cycle this core retires, so
there is no idle execution unit left for the vector form to absorb, and the
two-lane form adds the packing (or, in the layout above, the `pshufb` and the
`v128_xor` of the rotation) on top.  That is why **that** ratio is above one
and not below it.

**That argument was about the two-lane form, and it does not survive the
interleaved one.**  The `cmd/ab2` layout puts one complex number in a vector,
so there is no packing at all - the point is read and written with one
`v128_load` and one `v128_store` - and with the permutation in hardware that
form is *faster* than the scalar code, `0.45` to `0.77` of its time, against
the `18x` slower of the same source without the `pshufb`.  The loop of this
kernel is not the obstacle either: the interleaved vector form of it beats the
scalar form.

What is left is what the port cannot change for free: the **stride** of the
default path, the **memory bound** of the stage (`90 %` to `96 %` of its time
is the strided loads and the stores), and the price of the layout that fixes
the stride.  A vector form of the *interleaved* butterfly is not a vector form
of the *default* butterfly: the four points of a butterfly of the default path
are `m` apart, and there is no gather instruction behind `v128_load`.

The lever is therefore not vector width, and it is not memory locality either:
the earlier claim of a latency bound came from the unoptimised numbers and does
not survive them.

For comparison, the hand written **C** SSE2 kernel of this same port measured
1.10–1.16x *faster* than its scalar reference when it was tried earlier. Same
algorithm, same ISA, opposite verdict: the difference is the interface. In C
the loads fold into `movsd` + `unpcklpd`, in MoonBit every lane goes through
the splat/insert/extract of the `v128` API.

## Why this probe does not change the port

The stage kernels of `kernels.mbt` are not arithmetic bound: `stage_r4_mu3`
does 16 floating point operations against 16 memory operations per group of
four points, and its indices are computed by a modular recurrence that has no
gather instruction to serve. A two-lane rewrite therefore has to add the
packing of two scalar loads into one vector, and the measurement above shows
that this packing costs more than the arithmetic it saves - in the **two-lane**
form.  The interleaved form removes the packing and wins, and it is the form
that shows what the port would have to change to benefit: the layout of the
working buffer, and with it the stride of the butterfly, which is the
**about 10x** the Stockham costs in scalar code.  The probe exists so that the
next attempt starts from the mechanism instead of from the folklore.

The escape hatches that remain, and why they are not free:

* **Wider against the same interface** buys nothing: `moonbit_simd.h` has no
  256 bit path, so `/arch:AVX2` would only re-encode the same 128 bit
  operations.
* **A C stub with AVX2 intrinsics** would fold the loads properly and could
  reach the 1.1x of the earlier experiment or a little more, but `extern "C"`
  is unsupported in the wasm backend, so the wasm, wasm-gc and js targets of
  this port would break — for a stage kernel that is a quarter of the
  transform's time.
* **`f32x4`** would double the lane count, but the port deliberately
  accumulates in double precision (`kernel.mbt` documents it), so it would
  trade the accuracy that the parity tests were built around for the lanes.

## The layout of the working buffer is not the lever either

A vector unit wants the real and the imaginary part of a point next to each
other, so the obvious move is to make the working buffer of the plan
**interleaved** instead of the split `re`/`im` pair it is today.  Measured
with the radix 4 stage of `kernels.mbt` on its own, at `/O2` and
`/arch:AVX2`, `n = 32 760`.  The harness is `tools/probe_passes.mbt`: it
measures the two layouts of the same butterfly, the two of them in the same
round with the order rotated in every round, and the figures below are the
ones of an idle machine - the absolute times drift with the state of the
machine, the ratios do not:

| layout of the working buffer | the stage | the conversion pass around it |
| --- | ---: | ---: |
| split `re`/`im` (the port today) | **22.6 us** | 28.5 us |
| interleaved | 28.4 us | 30.1 us |

The interleaved layout is **slower** for the same butterfly: **26 %** on an
idle machine, and **11 % to 20 %** in the paired rounds of the harness on a
machine that is under load - the machine loses about half of its speed under a
load and it loses it on everything, so the ratio of a round is the number
that counts.  It is not slower because of the conversion passes but because of
the butterfly itself: the four points of a butterfly are `m` apart in the
array, so the split layout touches four streams and the interleaved one
touches eight - the same number of cache lines, but twice as many streams to
keep alive.

**And the one word "never" had to go.**  Over the runs of the harness on this
shared machine the ratio of the interleaved stage to the split one was `1.05`,
`1.13`, `1.15`, `1.28` and `1.69` - and `0.96` in one of them, the
interleaved layout being *faster* by four per cent.  The two layouts are
within the noise of a machine that is under load, and the split one is the one
that is never slower by a wide margin.  The rule of the repository follows the
margin and not the word: the layout of the working buffer is not to be changed
for a vector unit, because the vector unit cannot read the strided butterfly
of the default path either way.

**The harness reproduces.**  Re-run on this machine,
`moon run --target native --release tools/probe_passes.mbt` printed the
median of the nine paired rounds at `1.0817` and at `1.0767` over two runs -
inside the band above, and within half a per cent of each other.  The
absolute times of the same runs were `24 200 ns` for the split stage and
`26 355 ns` for the interleaved one, against the `22.6 us` and `28.4 us` of
the idle machine: the build of the re-run carries the **default** flags of the
toolchain and not the `/arch:AVX2` of that measurement, and the machine was
under load.  The times therefore say nothing and the ratio says what the
section above says, which is what the harness is for.

Two things follow from that measurement:

1. the layout of the working buffer is **not** a lever, so the "put the
   complex numbers next to each other for the vector unit" idea does not pay
   even before the packing of the lanes is counted;
2. the same penalty is waiting for the **byte backed** working buffer that
   the `v128` memory primitives would need (`v128_load` and `v128_store`
   take a `FixedArray[Byte]`), because a byte buffer of an interleaved
   complex signal is the interleaved layout under another name.

## The stride of the butterfly is a different lever, and the Stockham removes it

The measurement above is about the **pairing** of the real and the imaginary
part of a point.  It does not touch the **stride**: the four points of a
butterfly are `m` apart in the array, and that is the property that a vector
unit cannot serve - there is no gather instruction behind `v128_load`, so a
butterfly whose points are `m` apart has to be read one point at a time,
whatever the width of the vector is.  Widening the vector would not help; the
data has to be **neighbouring** first.

`moonbit_fft/stockham.mbt` is the layout that does that.  It is a second
implementation of the same transform - the same factors, the same twist, the
same stages - in which the butterflies of a stage read and write `r`
**neighbouring** values, and the data is permuted between two stages to put it
there.  It is implemented and verified, not a sketch:

* the two implementations agree on **every valid length** of the table (240 of
  them, relative tolerance `1e-12`), see `stockham_wbtest.mbt`;
* the whole parity suite against the Java oracle passes with the Stockham as
  the implementation, and the margin is the **same `0.142056`** the prime
  factor path has (`python tools\measure_deviation.py --stockham`), so the
  reformulation does not cost accuracy.

Two things follow from that, and they point in opposite directions.

**It removes the obstacle that the probe ran into.**  The butterfly of the
Stockham is four neighbouring doubles, so it is read with one load instead of
four strided ones.  The `1.68x` and the `1.9959` of the measurements above are
the ratios of a butterfly whose *arithmetic* was vectorised while its *loads*
stayed scalar; on the Stockham the two can be vectorised together, which is
the first time in this repository that the whole butterfly is reachable by one
vector instruction.

**It does not remove the obstacle that the arithmetic is.**  The reason the
vector form lost is still there: the scalar kernel of `kernels.mbt` is close
to the two to three operations per cycle this core retires, so a vector form
has to beat a kernel that is not waiting for it.  The Stockham is a
**necessary** condition for the vector workstream, not a sufficient one, and
the rule of the repository still holds: a change that wants the vector unit has
to show that the **whole transform** is faster, with a probe of its own.

**And the arithmetic is not the whole story either.**  With the permutation in
hardware the vector butterfly of the interleaved layout *wins* on this
machine, `0.45` to `0.77` of the scalar time - see *The same probe on this
machine*.  So the obstacle that is left for the port is neither the vector
unit nor the arithmetic: it is the **layout**, the fact that the four points
of a butterfly of the default path are `m` apart and there is no gather
behind `v128_load`, and the price of the layout that fixes that, which is the
Stockham and the **about 10x** it costs in scalar code.

**What the Stockham costs is measured too.**  `moonbit_fft/benchf32` measures
the two paths of the transform against each other in the same round, at
`n = 32760` on this machine:

| path | per transform (one run) | against the prime factor path |
| --- | ---: | ---: |
| prime factor, double precision (the default) | **287 us** | 1.00x |
| Stockham, double precision | **3.1 ms** | 10.8x |
| Stockham, single precision | **3.0 ms** | 10.4x |

Two things come out of that table.  The layout is **about 10x slower** in
scalar code - the small transforms are evaluated directly, where the prime
factor path uses the specialised butterflies of the original, and the data is
permuted between two stages - which is why the Stockham is not the default.
(The ratio of the two paths in the same round was between `9.4x` and `10.5x`
over four runs; the absolute times drift with the state of the machine, the
ratio does not.)  And the single precision path is **0.95x to 1.01x** the
double precision path on the same layout: the precision costs nothing in
time, because the arithmetic is not what that loop is bound by - it moves half
the bytes instead.  Four single precision values per vector instead of two is
therefore the whole argument for the precision, and it only pays once the
vector form exists.

**A band of one per cent was too tight a statement about a loaded machine,
and the order of a pair is not neutral.**  The first version of this
measurement reported the cost of the precision as `0.98x` to `0.99x`.  That
band did not survive a re-run of the **same** harness on this machine, which
reported `0.9568` - the harness itself was measuring the same thing, so the
band was never a property of the two paths, it was a property of the state
the machine was in.  Two things were wrong with it:

* the two sides of a round were measured one after the other, always in the
  same order, and the side that is measured second finds the caches and the
  clock in the state the first one left them in - an uncontrolled bias of
  unknown size, which is not something to publish a band on;
* the **spread** of the rounds was not printed at all, so a band that was
  drawn from four runs hid the width of the distribution.

The harness now **rotates the order of the sides in every round** and prints
the **spread** of the rounds next to their median:

| the cost of the precision alone | the median of the rounds | the rounds |
| --- | ---: | ---: |
| the first version, a fixed order, the published run | 0.9929 | not printed |
| the first version, a fixed order, a re-run on this machine | 0.9568 | not printed |
| the rotated rounds | 0.9502 | 0.8491 .. 1.0361 |
| the rotated rounds | 1.0073 | 0.8474 .. 1.2628 |
| the rotated rounds | 0.9552 | 0.8779 .. 1.1952 |

The conclusion does not change - the two paths cost the same, the precision
costs nothing in time - but the band the figure is published with is now the
one the machine allows: `0.95x` to `1.01x` over the runs, with the rounds of
a run spreading from `0.85x` to `1.26x`.  The lesson is the one the paired
rounds of `tools/probe_passes.mbt` already carry: **a ratio of a pair is only
a measurement of the pair when the order of the pair cannot bias it, and the
spread of the rounds is part of the figure, not a detail of it.**

What the Stockham costs is known as well: the permutation between two stages
is one extra pass over the data per stage boundary, and the plan carries a
second working buffer (`2 * n` doubles) while the switch is on.  The switch
is off by default, so the default path pays neither.

## The byte backed working buffer: the copy cost, and the end of the workstream

The vector primitives of `moonbitlang/core/v128` read and write their data
through `v128_load` and `v128_store`, and those two take a
`FixedArray[Byte]`; an `Array[Float]` and an `Array[Double]` cannot be loaded
as vectors at all.  A working buffer in byte storage is therefore the only way
to the vector unit, and it has to be paid for.

`tools/probe_bytes.mbt` measures that price on its own, without the vector
unit and without the transform, at `n = 32760` - the figures below are the ones
of an idle machine:

| the way the data is moved | per element | the whole pass |
| --- | ---: | ---: |
| the copy of the old layout (the elements are read and written directly) | **0.43 ns** | 14.1 us |
| the access through the byte storage (eight bytes assembled into an integer and reinterpreted) | **3.96 ns** | 129.6 us |
| the round trip (into the byte storage and back out of it) | **5.56 ns** | 182.3 us |

The numbers to compare them with:

* the whole prime factor transform of `n = 32760` takes **287 us** on this
  machine, which is **8.8 ns per element** (`moonbit_fft/benchf32`, the double
  precision side; the absolute times drift with the state of the machine, the
  ratios below do not);
* the radix 4 stage alone - the arithmetic that the vector unit would replace
  - takes **22.6 us**, which is **0.69 ns per point** (`tools/probe_passes.mbt`,
  the split layout).

The byte storage therefore taxes every element that is read scalar-ly by
**3.5 ns to 4.1 ns**, which is **five to six times the whole arithmetic of the
stage** it is supposed to accelerate, and the round trip costs **5.6 ns to
6.0 ns per element**, which is two thirds of the time the entire transform
spends per element.

**That is the guard of the workstream, and it fires.**  The rule was: if the
round trip cost exceeds the arithmetic saved, cancel the byte backed buffer
and the vectorized kernel with it.  The tax is not paid once: it is paid on
**every access of every stage**, and the length `32 760` is `8 x 9 x 5 x 7 x
13`, so the transform has five stages and touches every element of the signal
ten times.  The tax of those ten accesses is **35 ns to 41 ns per element**,
which is **four to five times the time the whole transform spends per
element** (`8.8 ns`) and **fifty to sixty times the arithmetic of the stage**
that the vector unit would replace (`0.69 ns` per point).  The buffer would
cost four to five times the time of the transform it is meant to hold, so
neither the byte backed buffer nor the vectorized kernel is implemented.

Nothing in the three measurements of this directory points the other way
either, and together they are the reason the workstream ends here:

1. the **layout** of the default path keeps the four points of a butterfly
   `m` apart, and there is no gather behind `v128_load`, so the vector unit
   cannot read a butterfly of the default path at all.  The vector form of the
   *interleaved* butterfly is **faster** than the scalar one when the
   permutation is in hardware (`0.45` to `0.77`), so the vector unit is not
   the obstacle - the stride is;
2. the layout that a vector unit can read - the Stockham autosort - is
   **about 10x slower** in scalar code than the prime factor transform, and
   its permutation between two stages is a **scatter**, which the 128 bit API
   has no instruction for either;
3. the byte storage that the vector unit needs taxes every **scalar** access
   by **3.5 ns to 4.1 ns**, against an arithmetic of **0.69 ns** per point
   that the vector form would have to save - although, measured on the
   toolchain of this repository, a **vector** kernel does not pay that tax at
   all: on the same buffers it is **42x to 60x** faster than the scalar one,
   because it reads sixteen bytes with one instruction.

A 128 bit vector unit does not recover a factor of eleven on a loop that is
not waiting for it, so the workstream is closed with the numbers that closed
it.  The Stockham autosort and the single precision path stay in the module,
verified and documented, as the two pieces that the next attempt - on a
toolchain with a wider vector unit, or on a backend whose intrinsics fold the
loads - would build on.

## The newest release: the fast path is on by default, and the verdict holds

The toolchain of this repository is `moon 0.1.20261126 (ccd306a)`, and it
changes two of the facts this directory was written against.

**The native build takes the hardware path by itself.**  `moonbit.h` selects
the SSE2 path on `__SSE2__` **or** on `_M_X64` / `_M_AMD64`, and MSVC defines
the last two on x64:

```c
#elif !defined(MOONBIT_NATIVE_NO_SYS_HEADER) && \
    (defined(__SSE2__) || defined(_M_X64) || defined(_M_AMD64))
#include <emmintrin.h>
typedef __m128i moonbit_v128_t;
#define MOONBIT_V128_SSE2 1
```

The older guard had only `__SSE2__`, which MSVC never defines, so every
native build of every package took the scalar fallback.  The toolchains that
are installed on this machine show where the fix landed:

| the toolchain | the guard of `moonbit.h` | the package of the vector unit |
| --- | --- | --- |
| 0.1.20261105 | `defined(__SSE2__)` | `core/v128` |
| 0.1.20261117 | `__SSE2__` or `_M_X64` | `core/v128` |
| 0.1.20261126 | `__SSE2__` or `_M_X64` | `core/simd`, and `core/v128` |

So the `/D__SSE2__` of `cmd/main` and `cmd/ab2` is not needed any more: a
package that uses the vector unit gets the hardware path with the default
flags.  The `/D__SSSE3__` of `cmd/ab2` still is: the permutation of the lanes
is a `pshufb`, and MSVC does not define SSSE3, so the butterfly keeps paying
for its permutation in software without it - which is the difference between
the two rows of the table in *The same probe on this machine*.

**The machine code says so.**  The exit gate of B4 asks for the compiler
output as the evidence, and the disassembly of the built binary is that
output.  The probe of `tools/simdprobe` is the same source on two toolchains -
the current one, with `core/simd`, and the old one of `0.1.20261105`, with
`core/v128` - and it is the same probe that measures the vector kernel on the
byte buffer.  `dumpbin /DISASM` of the two binaries, with the **default**
flags of each build, counts the packed instructions:

| the build | `mulps` | `addps` | `subps` | `mulpd` | `addpd` |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0.1.20261126, `core/simd` | 4 | 5 | 5 | 5 | 1 |
| 0.1.20261105, `core/v128` | 0 | 0 | 0 | 4 | 0 |

The old build has **no packed single precision instruction at all**, although
its source calls the same `f32x4_add`, `f32x4_mul` and `f32x4_sub`: those
calls fell back to the scalar body of the MoonBit package, which is what the
**68x** of the runtime measurement below is made of.  The four `mulpd` of the
old build are not the vector path - they are the compiler vectorising the
scalar fallback loop - and the packed single precision instructions that the
new build has are the vector path and nothing else.  The binary of the old
build was produced with the same source and the same default flags, so the
difference between the two tables is the toolchain and not the build.

```powershell
moon -C tools\simdprobe build --target native --release
& 'C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\VC\Tools\MSVC\14.44.35207\bin\HostX64\x64\dumpbin.exe' `
  /DISASM tools\simdprobe\_build\native\release\build\cmd\limits\limits.exe
```

**The package is `core/simd` now**, with the `V128` type in `builtin`.  Its
API is the API of `core/v128` - the same `f32x4`, the same byte
`i8x16_swizzle` and `i8x16_shuffle`, the same loads and stores that take a
`FixedArray[Byte]` and nothing else.  What did **not** change:

* the functions are still `#internal(experimental)` and `#doc(hidden)`, so
  every call site still raises `alert_experimental` and `moon check
  --deny-warn` still turns it into an error.  The new
  `options("allow-experimental-packages": ["moonbitlang/core/simd"])`
  acknowledges the **dependency** of a package, not the call sites: with it,
  the dependency warning is gone and the call sites still warn.
* the width is still 128 bit: four single precision lanes, two double
  precision ones.
* `v128_load` and `v128_store` still take a `FixedArray[Byte]`, so a kernel
  that wants the vector unit still has to keep its working buffer in byte
  storage.

## The byte backed buffer is not a tax for a vector kernel

The probe of the byte buffer (`tools/probe_bytes.mbt`) measured the cost of
the byte layout **for a scalar kernel** - eight bytes assembled into an
integer and reinterpreted - and it is the wrong number for the decision: a
vector kernel reads sixteen bytes with **one** instruction.  That probe is
what closed the workstream, so its number was taken again, for the vector
kernel, by `tools/simdprobe/cmd/limits`: the scalar kernel on
`Array[Double]` and the vector kernel on the byte buffer, both doing
`dst = a * b + c` over `n = 32 760` elements.

```
the vector kernel on the byte buffer against the scalar one: 0.358
  (below 1.0 means the vector side is the faster one)
```

**The byte layout is a tax on the scalar path only, and that is the stable
part of the measurement.**  The probe now compares the two kernels **on the
same byte buffers**, so that the layout and the memory system are the same for
both sides and only the vector unit is left:

```
the vector kernel against the scalar one, on the same byte buffers: 0.0165 .. 0.0233
  (the vector side 10.4 us .. 14.4 us, the scalar side 520 us .. 619 us)
```

The vector path is **42 to 60 times faster** than the scalar one on the same
bytes, in every run: the scalar path assembles eight bytes into an integer
and reinterprets them, the vector path reads sixteen bytes with one
instruction.  So the byte backed working buffer is not a tax for a vector
kernel - it is the only way to the vector unit, and on it the vector unit is
worth its lanes by a factor of fifty.

**The end-to-end number against the scalar kernel on the arrays is not a stable
number on this machine, and it is published as a range for that reason.**  The
two sides do not feel the machine the same way:

| the state of the machine | the vector side, on the byte buffer | the scalar side, on the arrays | the ratio |
| --- | ---: | ---: | ---: |
| the memory of the machine is free | 10 us .. 14 us | 33 us .. 37 us | **0.28 to 0.45** |
| the memory of the machine is contended | 52 us .. 80 us | 33 us .. 37 us | **1.56 to 2.38** |

The scalar side is the same in both states; the byte buffer side is the one
that moves, because it is the memory bound one and this machine is shared with
other tenants.  The probe now prints the **fastest run of each side** (the
estimator that estimates a side without the interference), and it repeats the
measurement at eight positions in the heap to show that the position of the
buffers is not what decides it - the eight positions of one run were `0.28` to
`0.39`, and the mode of the whole run was the same.

The same probe, the same default build, and the **older** toolchain makes the
size of the change plain - there, the vector side is not the hardware path at
all but the scalar fallback of the runtime:

| the default build of the same probe | the vector kernel against the scalar one |
| --- | ---: |
| the toolchain of the 0.1.20261105 release | **67.9x to 68.1x slower** |
| the toolchain of the 0.1.20261126 release | **2.1x to 2.8x faster** |

The bands are the runs of the same binary on this machine, and they are
published as bands for the same reason as everywhere else in this repository:
the absolute times move with the state of the machine, the ratio moves with
them, and a figure that was measured once is a figure of that once.

The vector rotation of the same probe goes from 118 times slower to 1.33 to
1.44 times slower over the same two toolchains.  So the fix of the guard is
not a detail: it is the difference between a vector unit that is unusable and
one that is faster than the scalar code on the same work.

## And there is almost no arithmetic in the kernel of the default path

The same probe measures the share of the arithmetic in the kernels of the
module: the difference between the kernel and the same loads and the same
stores with no arithmetic at all.

| the kernel | the share of the arithmetic |
| --- | ---: |
| the radix 4 stage of the default path | **2.5 % to 13 %** |
| the small transform of size 9 of the Stockham | **92.5 % to 94.2 %** |

The share of the radix 4 stage is a **difference of two timings**, so it
carries the noise of the machine twice: it was measured between `2.5 %` and
`13 %` over the runs, and the figure to read is that it is **a small
fraction** - the stage is memory bound, and the memory bound of the machine is
what decides how long it takes.

The kernel of the default path is **memory bound**: nine tenths of its time
is the strided loads and the stores.  The vector unit cannot even read it,
because the four points of a butterfly are `m` apart and there is no gather
behind `v128_load`, so the ceiling of the whole work is the four to ten per
cent that is left.

The one arithmetic bound kernel of the module is the small transform of the
Stockham autosort - and that path is **about ten times slower** than the
default path in scalar code, because the direct small transform costs
`O(r^2)` where the original's factorised butterflies cost a fraction of
that.  A 128 bit vector holds four single precision values, so it can
recover at most a factor of four on that arithmetic: ten times behind
becomes three times behind.

The rotation of the real transforms is the third candidate, and it fails for
two reasons at once.  The two bins of a pair are at the two ends of the
spectrum, so a vector cannot hold both of them; and the kernel accumulates
in **double** precision on purpose, so a single precision vector would change
the results - the two rotations differ by `5.96e-8` of the spectrum, which is
the rounding of the accumulation.  The vector form of it is **1.36x to
1.39x slower**
as well, because the lanes have to be packed one value at a time.

## The probe

```
moon -C tools/simdprobe build --target native --release
tools/simdprobe/_build/native/release/build/cmd/limits/limits.exe
tools/simdprobe/_build/native/release/build/cmd/butterfly/butterfly.exe
```

`cmd/butterfly` is the permutation primitives of the vector unit: the byte
`i8x16_swizzle` and the byte `i8x16_shuffle`, the two operations that a
butterfly of a contiguous block needs and that SSE2 does not have.  They
**work** with the default build - the backend falls back to the compiled
MoonBit body of the primitive when the header of the runtime has no macro
for it:

```c
#ifndef Moonbit_simd_i8x16_swizzle
#define Moonbit_simd_i8x16_swizzle _M0FPC14simd14i8x16__swizzle
#endif
```

That fallback is the **scalar** one, so a kernel that needs the permutation
at full speed has to define `__SSSE3__` itself, the way `cmd/ab2` does.

## The same probe on this machine: the fast path is reachable, and the ratio is the permutation

The measurements above were taken on an `i7-12700`.  The machine this work was
done on is an `Intel(R) Core(TM) Ultra 9 285H`, and the question had to be
asked again there: **does the SSE2 path engage at all on a MSVC build, and
what does the vector butterfly cost?**  The answer of the older machine does
not hold, and the reason is worth more than the number.

**The fast path engages, and the disassembly is the evidence.**  The only
change is the define in the executable package:

```
link: { "native": { "cc-flags": "/O2 /utf-8 /wd4819 /D__SSE2__" } }
```

`moonbit.h` turns `__SSE2__` into `MOONBIT_V128_SSE2`, and the release build
of `cmd/main` then contains the six packed instructions of the two complex
products of that probe:

| binary | `mulpd` | `addpd` | `subpd` |
| --- | ---: | ---: | ---: |
| `cmd/main/main.exe` (with `/D__SSE2__`) | **4** | **1** | **1** |
| `cmd/main/main.exe` (the default flags of the toolchain of this repository) | **4** | **1** | **1** |

The counterfactual of the older toolchains is the same table in *Verifying that
the fast path is the one that was emitted*: on `0.1.20261105` the same source
with the **default** flags has **not one** packed instruction in the whole
image — the scalar fallback of `moonbit_simd.h`, which is what an MSVC build
of this port did by default then.  On the toolchain of this repository the
default build takes the hardware path by itself.

**The ratio of the butterfly was never a property of the vector unit: it was a
property of whether the permutation was in hardware.**  `cmd/ab2` keeps one
complex number per vector, so the 90 degree rotation of the layout is a
`pshufb` - and `pshufb` is **SSSE3**, which MSVC still does not define.  The
two configurations of the same source, the same compiler and the same `/O2`,
measured on this machine:

| the build of `cmd/ab2` | `pshufb` in the image | the median of `vector/scalar` |
| --- | ---: | ---: |
| `/O2 /D__SSE2__ /D__SSSE3__` | **2** | **0.45 to 0.77** |
| `/O2 /D__SSE2__` | 0 | **18.05 to 18.20** |

Both sides are bit for bit identical in both configurations, and the ratio
between them is an order of magnitude.  The first line is the vector side
**faster** than the scalar code - one and a half to two times faster - and the
second line is the vector side eighteen times slower, because without the
`pshufb` the shuffle of the lanes falls back to the scalar body of the
primitive and the loop is bound by that, not by the arithmetic the vector form
saves.

The number this directory published earlier - `1.9959`, the vector side
**2.00x slower** - is in neither row: it was measured in a configuration whose
permutation fallback was cheaper than the one of the toolchain of this
repository, and it does not reproduce with the tracked probe today.  What
reproduces is the table above, and the lesson it carries is the one the rest
of this repository is written against:

> **A vector form is measured twice: once with the arithmetic in hardware and
> once with the permutation in hardware.**  A ratio that was taken with the
> second one in software is a measurement of the fallback.

There is no GCC and no Clang on this machine (`where gcc`, `where clang` and
`where clang-cl` all answer nothing), so the alternative of the upstream
guard — letting MSVC select the SSE2 path on `_M_X64` / `_M_IX86_FP == 2`
instead of on `__SSE2__` — was a patch to `moonbit.h` in the toolchain, not
something a package can do.  The toolchain of this repository has that patch
now, so the `cc-flags` define is only needed for the **SSSE3** half, which
the toolchain still does not turn on by itself.

## The package cannot be used by this repository as it stands

`moonbitlang/core/v128` is `#internal(experimental, ...)` and
`#doc(hidden)`, so every call site raises an `alert_experimental` warning.
The gate of this repository is `moon check --deny-warn`, and that warning is
an error there: a package that uses the `v128` primitives fails the gate of
the library with **32 errors**, one per call site.

```
moon check --deny-warn
Error Warning (alert_experimental): subject to breaking change without notice
Failed with 0 warnings, 32 errors.
```

The policy that follows from that is written down in the `README.md` of the
repository: the library does not import the package, and a change that wants
the vector unit has to show that the whole transform is faster.

