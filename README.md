# moonbit_fft

[![CI](https://github.com/riantr/moonbit_fft/actions/workflows/ci.yml/badge.svg)](https://github.com/riantr/moonbit_fft/actions/workflows/ci.yml)

A MoonBit port of the `fft2` algorithm of
[`imglib2-fft`](https://github.com/imglib/imglib2-algorithm-fft)
(`net.imglib2.algorithm.fft2`), the N-dimensional FFT of `net.imglib2`
images that is built on the legacy `edu.mines.jtk.dsp` JTransforms
kernels.  It is a foundational library of scientific computing and
numerical algorithms for MoonBit; the API was shaped with reference to
the Julia package
[`FFTW.jl`](https://github.com/JuliaMath/FFTW.jl).

The module computes forward and inverse transforms of N-dimensional real
and complex valued images of any supported size - along every dimension,
along a single dimension, or of a flat float array - at the composite
radix lengths of the original rather than only at powers of two.  That
single engine covers the four families of applications the examples in
[`moonbit_fft/examples/`](moonbit_fft/examples) are taken from:

* crystallographic and multi-dimensional diffraction reconstruction,
* frequency domain filtering and denoising of industrial and medical
  images,
* modulation analysis of communication and audio signals (OFDM,
  delay-Doppler, spectrograms),
* convolution, cross-correlation matching and optical flow in image
  processing and computer vision.

The module compiles with zero warnings (`moon check --deny-warn`) and its
suite passes on the native, js, wasm and wasm-gc backends.

The port itself lives in [`moonbit_fft/`](moonbit_fft) and is a
self-contained MoonBit module; its documentation, API description and
list of deviations from the Java original are in
[`moonbit_fft/README.md`](moonbit_fft/README.md).

## Repository layout

| Path | Content | Tracked |
| --- | --- | --- |
| `fft2/` | the **original** Java bytecode of `net.imglib2.algorithm.fft2` (`FFT`, `FFTMethods`), the oracle of this port | yes |
| `moonbit_fft/` | the MoonBit module `riantr/moonbit_fft` | yes |
| `moonbit_fft/examples/` | four worked applications of the module - crystallography, denoising, modulation analysis, matching and optical flow - each an executable package that prints what it computes, with white box tests of its own | yes |
| `moonbit_fft/window/` | the subpackage `riantr/moonbit_fft/window`: the window functions, held to `numpy` and `scipy` | yes |
| `moonbit_fft/benchmark/` | the benchmark of the port, the counterpart of `tools/java/Bench.java` | yes |
| `moonbit_fft/benchab/` | the paired A/B of two builds of the port, used to measure a change against the revision before it | yes |
| `moonbit_fft/benchmachine/` | the transform of the port measured next to the clock and the memory system of the machine | yes |
| `moonbit_fft/benchf32/` | the single precision path of the transform measured against the double precision one | yes |
| `.github/workflows/ci.yml` | the continuous integration: the formatting, the checks, the four backends, the gates of `BENCHMARK.md` and the negative controls | yes |
| `tools/java/Oracle.java` | harness that drives the original bytecode and dumps its results as golden data | yes |
| `tools/java/Bench.java` | benchmark of the original Java implementation | yes |
| `tools/gen_cases.py` | generates the deterministic test inputs and the manifest | yes |
| `tools/gen_parity.py` | turns the golden data into the generated MoonBit parity test | yes |
| `tools/measure_deviation.py` | measures the numerical margin between the port and the original | yes |
| `tools/gen_tables.py` | generates `moonbit_fft/tables.mbt` from the transform length tables of the original | yes |
| `tools/gen_java_kernels.py` | translates the small radix butterflies of the original into `moonbit_fft/kernels.mbt` | yes |
| `tools/gen_stockham_roots.py` | generates the roots of the small transforms of `moonbit_fft/stockham_roots.mbt` | yes |
| `tools/measure_f32_error.py` | measures the error of the single precision path against the double precision one, over every valid length | yes |
| `tools/measure_f32_layout.py` | measures the cost of the layout of the single precision path against the cost of its precision | yes |
| `tools/solve_constants.py` | solves the constants of the butterflies in double precision | yes |
| `tools/verify_goodthomas.py` | checks the model of the prime factor algorithm of the original against `numpy.fft` | yes |
| `tools/count_ops.py` | counts the multiplications, the additions and the accesses of both sides | yes |
| `tools/count_live_values.py` | counts the values that are alive at the same time in one butterfly | yes |
| `tools/stage_classes.py` | lays the original bytecode out under its package path, so that the oracle can be compiled | yes |
| `tools/decompile.py` | decompiles the bytecode of the original into readable Java, out of the jar of `tools/lib` | yes |
| `tools/compare_bench.py` | joins the results of the two benchmarks into one table | yes |
| `tools/merge_bench.py` | merges several runs of a benchmark, keeping the fastest result per case | yes |
| `tools/bench_baseline.py` | measures the port as it was before the kernel was rewritten, from a revision of the git history | yes |
| `tools/check_benchmark.py` | checks that the tables of `BENCHMARK.md` agree with the benchmark results | yes |
| `tools/check_jc2c.py` | checks the golden data of the `JC2C` cases against a double precision reference | yes |
| `tools/ab_compare.py` | compares two builds of the port, with their rounds paired, and writes the result into `bench/` | yes |
| `tools/bench_machine.py` | measures the transform next to the state of the machine, and writes the result into `bench/` | yes |
| `tools/target_compare.py` | compares the wasm build of the port with the native build, and writes the result into `bench/` | yes |
| `tools/bench_ecosystem.py` | measures the port against the packages of the ecosystem, and writes the result into `bench/` | yes |
| `tools/check_ecospectra.py` | holds every side of that comparison to a double precision reference, and pins the set of the sides that compute the transform | yes |
| `tools/render_ecosystem_table.py` | writes the rows of that table from the measurement, and `--check` proves that the document holds them | yes |
| `tools/ecomodule/` | the harness and the probe of that comparison, assembled into a shadow module that alone carries the dependencies | yes |
| `tools/publish_bench.py` | copies the measurements of the rounds into the tracked `bench` directory | yes |
| `tools/negative_control.py` | breaks the kernel of the transform on purpose and checks that the test suite turns red | yes |
| `tools/negative_control_benchmark.py` | breaks the numbers of the ecosystem table on purpose and checks that the gate turns red | yes |
| `tools/negative_control_cpu.py` | breaks the machine identity of the measurement on purpose and checks that the gate turns red | yes |
| `tools/cpu_flags.py` | identifies the CPU a measurement was taken on, and prints the cc-flags that CPU deserves | yes |
| `tools/v128probe/` | the probe of the SIMD fast paths of the native backend, with the measurements of the vector workstream | yes |
| `tools/simdprobe/` | the probes of the SIMD package of the newest toolchain: the byte buffer for a vector kernel, and the share of the arithmetic in the kernels of the module | yes |
| `tools/probe_passes.mbt` | the probe of the passes around the transform, the measurement of the conversion passes | yes |
| `tools/probe_bytes.mbt` | the probe of the cost of a byte backed working buffer, the measurement that closed the vector workstream | yes |
| `tools/lib/` | the jars the oracle needs: `imglib2-6.1.0.jar`, `mines-jtk-20151125.jar` and the decompiler `cfr-0.152.jar` | yes |
| `javap_*.txt` | the disassembly of the original classes and of the JTransforms kernels | yes |
| `BENCHMARK.md` | the runtime comparison of the port against the original Java implementation and against the packages of the MoonBit ecosystem | yes |
| `bench/` | the measurements of the rounds, one file per round, so that the tables of `BENCHMARK.md` can be checked | yes |
| `tools/_tmp/` | the upstream sources of `imglib2-fft`, fetched for reference | no, local only |
| `build/` | generated artefacts: the compiled oracle, the test cases, the golden data, the decompiled sources | no, local only |

The tracked `moonbit_fft/parity_wbtest.mbt` carries every expectation of the
parity tests inline, so `moon test` works on a fresh clone without the
generated data of `build/`.  The golden data itself is reproduced by the
pipeline below.

The jars of `tools/lib/` that are **not** tracked are the JTransforms
artifacts and an older `edu.mines:mines-jtk`: the JTransforms jars were only
fetched during the investigation of the kernel.  The three jars that the
verification needs are tracked: `imglib2-6.1.0.jar` holds the library that the
original bytecode of `fft2/` depends on, `mines-jtk-20151125.jar` holds the
JTransforms kernel that the original calls, and `cfr-0.152.jar` is the
decompiler that turns that kernel back into readable Java.

## How the port was built

The upstream project publishes compiled classes only, so the semantics of
`FFT`, `FFTMethods` and of the `edu.mines.jtk.dsp` kernels were recovered
from the bytecode:

* `javap -p -c -constants -s` on the original classes produced the
  disassembly in `javap_*.txt`;
* the decompiler CFR (in `tools/lib`) turned the same classes back into
  readable Java (`build/fft2src`, `build/jtsrc`), which was used to
  confirm the reading of the disassembly; `python tools\decompile.py` rebuilds
  the sources of `build/jtsrc` from the jar of the original, so that the
  translation of the butterflies can be repeated on a fresh clone;
* the upstream sources of `imglib2-fft` (`tools/_tmp/upstream_*.java`)
  were fetched for comparison - note that they are *not* identical to the
  shipped bytecode, the bytecode is the reference.

The port was then validated against the original: the oracle runs the
original classes over deterministic inputs and writes the raw `float32`
results, and the generated test `moonbit_fft/parity_wbtest.mbt` replays
them against the MoonBit implementation.  The suite currently holds 651
parity cases, 28 hand written unit tests, 6 tests of the transform kernel, 6
tests of the array transforms, 8 tests of the kept plan, 15 tests of the
windows, 1 test of the Stockham autosort, 2 tests of the single precision
path, 4 tests of the twiddle table and 19 tests of the four examples in
`moonbit_fft/examples/` (4 of the crystallography example, 3 of the
denoising example, 6 of the modulation example and 6 of the matching
example), 740 in total; all of them pass.

Two details of the original are worth pointing out, because both are easy to
get wrong and neither is visible in the upstream sources:

* the real valued transforms do **not** use the same length table as the
  complex valued ones.  A real transform of length `n` is built on a half
  length complex transform, so `FftReal.nfftFast(n)` is twice the length of
  the complex transform of `(n + 1) / 2`.  The two tables disagree for most
  lengths, so the choice of the transform length changes the shape of the
  result;
* the padded variant of `FFT.complexToReal` reads its input through a view
  that is not extended.  Whenever the extent of the result differs from the
  extent of the input, that view reaches outside the image and the original
  fails with an `IndexOutOfBoundsException`.

The parity suite therefore sweeps **every length of the first dimension from
1 to 64** and checks the four length tables of the original exactly, for
every length from 1 to 128.  The oracle records the failures of the
original as well, so that the port has to fail in the same places.

## The SIMD policy of this repository

The MoonBit standard library grew an experimental `V128` type and a
`moonbitlang/core/v128` package with the SIMD primitives of the backends.
**The port does not use them, and it is not allowed to use them yet.**  The
reasons are measured, and the measurements are in `tools/v128probe/`:

* the package is `#internal(experimental)` and `#doc(hidden)`, so every call
  site raises an `alert_experimental` warning.  The gate of this repository,
  `moon check --deny-warn`, turns that warning into an error - a library
  that fails its own gate cannot use the package;
* the intrinsics are **128 bit wide**, and although the native backend now
  reaches them **by itself** - `moonbit.h` selects the SSE2 path on `_M_X64`
  since the toolchain of the 0.1.20261117 release, so the `/D__SSE2__` of the
  older probes is not needed any more - the **kernel of the transform has
  almost no arithmetic to accelerate**: the radix 4 stage of the default path
  spends 87 % to 97 % of its time on the strided loads and the stores, and the
  four points of a butterfly are `m` apart, so the vector unit cannot read them
  at all;
* where the fast path *is* reachable, the vector form of the butterfly is
  **not** the obstacle any more.  With the permutation of the lanes in
  hardware - a `pshufb`, which is SSSE3 - the vector form of the interleaved
  butterfly is **faster** than the scalar one, `0.45` to `0.77` of its time in
  the probe, and without it the same butterfly is eighteen times slower
  because the shuffle falls back to a scalar loop.  The obstacle that is left
  is the **stride**, and the price of the layout that removes it.

The rules that follow for this repository:

1. the library `moonbit_fft/` does not import `moonbitlang/core/v128`, and
   `moon check --deny-warn` is what keeps it that way;
2. a change that wants the vector unit has to show, with a probe of its own,
   that the **whole transform** is faster - not that the isolated butterfly
   is;
3. the layout of the working buffer is **not** to be changed to a vector
   friendly one.  The split `re`/`im` buffers of the plan are the layout the
   butterfly of this port is fastest in: the interleaved layout of the same
   butterfly was measured to be **slower** - 26 % on an idle machine, 11 % to
   20 % in the paired rounds of the harness on a loaded one - because the four
   points of a butterfly are far apart and the interleaved layout turns four
   streams into eight.  On a shared machine the two are within the noise of
   each other (`1.05` to `1.69` over the runs, and `0.96` in one of them), so
   the rule follows the margin: the split layout is the one that is never
   slower by a wide margin;
4. the **stride** of the butterfly is a different question from its pairing,
   and it is the one that decides whether a vector unit can read a butterfly
   at all: the points of a butterfly are `m` apart, and there is no gather
   instruction behind `v128_load`.  The Stockham autosort of
   `moonbit_fft/stockham.mbt` is the layout that removes that stride - the
   butterflies of a stage read and write `r` **neighbouring** values, and the
   data is permuted between two stages to put it there.  It computes the same
   transform (the same factors, the same twist) and it is verified as one:
   the two implementations agree on every valid length of the table, and the
   parity suite against the Java oracle passes with it and with the same
   margin, `0.142056`.  It is **not** the default - the switch is a constant
   of the package - and a change that wants the vector unit is to build on it
   rather than to invent another layout.  What it costs is in
   `tools/v128probe/README.md`.
5. the **precision** is a second question again.  The port accumulates in
   double precision on purpose: that is what makes it land closer to the Java
   original than the original lands to itself.  A single precision path is
   therefore an **opt in** (`FftComplex::new_f32`), never a silent change of
   the existing behaviour, and it is published with a contract of its own:
   its deviation from the original is `1.6e-7`, above the rounding error of
   the original itself, so it is **not** "the port".  What it buys is the
   lane count - four single precision values per vector where two double
   precision ones fit - and the measurement says that the precision costs
   nothing in time (`0.95x` to `1.01x` the double precision path on the same
   layout over four runs, measured with `python tools/measure_f32_layout.py`),
   so the lanes are the whole argument.  The contract is in
   `moonbit_fft/README.md`.

**The workstream these rules govern was closed with a measurement.**  The byte
backed working buffer taxes every **scalar** access by `3.5 ns` to `4.1 ns`,
against the `0.69 ns` of arithmetic per point that the vector form would have
to save - and the tax is paid on every access of every stage, so it is `35 ns`
to `41 ns` per element against the `8.8 ns` the whole transform spends per
element.  A **vector** kernel does not pay that tax - on the same buffers it
is `42x` to `60x` faster than the scalar one - but the layout that a vector
unit can read is about `10x` slower in scalar code, and the butterfly of the
default path cannot be read by a vector at all, because its four points are
`m` apart and there is no gather.  The guard of the workstream
- *if the round trip cost exceeds the arithmetic saved, cancel the byte backed
buffer and the vectorized kernel with it* - fires by more than an order of
magnitude, so neither is implemented.  The measurements are in
`tools/v128probe/README.md`.

**The newest release of the toolchain changes the facts and not the verdict.**
The native build now takes the hardware path by itself (`moonbit.h` selects
the SSE2 path on `_M_X64` since the 0.1.20261117 release), and the package
`moonbitlang/core/simd` of the 0.1.20261126 release carries the whole API of
the old `core/v128`.  Two of the three reasons above are therefore **gone or
wrong**, and the measurements were taken again:

* the byte backed working buffer is **not** a tax for a vector kernel - the
  earlier probe measured the cost of the byte layout for a *scalar* kernel,
  and a vector kernel reads sixteen bytes with one instruction: on the
  **same** byte buffers the vector path is **42x to 60x** faster than the
  scalar one (`0.0165` to `0.0233`, stable in every run), with the default
  build and without a single flag - on the older toolchain the same probe
  measured **68x slower**, because the native build took the scalar fallback
  then, and the disassembly of the two builds shows why: the old one has no
  packed single precision instruction at all.  The **end to end** number
  against the scalar kernel on the arrays is *not* stable on this shared
  machine - the byte buffer side is the memory bound one and swings between
  `0.28` and `2.38` with the load of the other tenants, while the scalar side
  does not move - so the figure the policy rests on is the one that holds the
  layout constant;
* the kernel of the transform is **memory bound**: the radix 4 stage of the
  default path spends **87 % to 97 %** of its time on the strided loads and
  the stores, and the four points of a butterfly are `m` apart, so the vector
  unit cannot read them at all - the ceiling of the whole work is those
  remaining **2.5 % to 13 %**;
* the one arithmetic bound kernel of the module is the small transform of the
  Stockham autosort (**92.5 % to 94.2 %** arithmetic), and that path is
  **about ten times** slower than the default path in scalar code: a 128 bit
  vector holds four single precision values, so it recovers at most a factor of
  four on that arithmetic, and ten times behind becomes three times behind.

**And the third reason was wrong too, in the other direction.**  The vector
form of the interleaved butterfly is **faster** than the scalar one on this
machine - `0.45` to `0.77` of its time - as soon as the permutation of the
lanes is in hardware.  The number that used to stand here, the vector side
`2.00x slower`, does not reproduce with the tracked probe; what reproduces is
the two configurations of the same source, the vector side `0.45` to `0.77`
with the `pshufb` and `18x` slower without it.  The ratio was never a
property of the vector unit, it was the price of the fallback of the
permutation.

The verdict is therefore the same, but it is now a measurement of the
*current* toolchain instead of a conclusion about an older one - and the
obstacle it names is the **layout**, not the vector unit: the stride of the
default path, the about `10x` that the Stockham costs to remove it, and the
`3.5 ns` to `4.1 ns` that the byte storage taxes every scalar access with.
The probe is
`tools/simdprobe/`, and the evidence is in `tools/v128probe/README.md`.

## Reproducing the verification

```powershell
# deterministic inputs
python tools\gen_cases.py --out build\cases

# the original bytecode has to be laid out under its package path first
python tools\stage_classes.py

# golden data from the original Java classes
$lib = "tools\lib"
javac -nowarn -encoding UTF-8 `
  -cp "build\classes;$lib\imglib2-6.1.0.jar;$lib\mines-jtk-20151125.jar" `
  -d build\oracle tools\java\Oracle.java
java -cp "build\oracle;build\classes;$lib\imglib2-6.1.0.jar;$lib\mines-jtk-20151125.jar" `
  Oracle build\cases\manifest.txt build\cases\java

# generated parity test
python tools\gen_parity.py --cases build\cases --out moonbit_fft\parity_wbtest.mbt

# build and test the port
cd moonbit_fft
moon fmt
moon check --deny-warn
moon test
moon info          # refresh the published interface file

# the four examples, each prints what it computes and is covered by the
# tests above
moon run --release --target native ./examples/diffraction
moon run --release --target native ./examples/denoise
moon run --release --target native ./examples/modulation
moon run --release --target native ./examples/matching

# the probe behind the SIMD evidence of tools/v128probe/README.md
cd ..
moon run --target native --release tools\probe_passes.mbt
```

Requires a JDK 11 (the original classes are Java 8), Python with NumPy
and the MoonBit toolchain (`moon` 0.1.20261012 or newer).

The same verification runs on every push and on every pull request, in
[`.github/workflows/ci.yml`](.github/workflows/ci.yml): the formatting, the
type check and the js, wasm and wasm-gc backends on Ubuntu, and the native
backend of every package together with the gates of `BENCHMARK.md` and the
negative controls on Windows.  The split is not arbitrary - the native build
of the benchmark harnesses passes the flags of MSVC, so on Linux only the
library packages are built for the native backend, where the C compiler is
`cc`, and the gate that reads the identity of the machine uses `winreg`.
`tools/negative_control_cpu.py` is not part of it: it proves that the gate
catches a measurement of another machine, and that proof needs the machine the
measurements were taken on, so it runs here and not there.

The butterflies of the port are generated, not written by hand: they are the
factorisations of the original, translated out of the decompiled `Pfacc.java`.
The decompiled sources are rebuilt from the jar of the original with

```powershell
python tools\decompile.py
```

and the kernels with

```powershell
python tools\gen_java_kernels.py --out moonbit_fft\kernels.mbt
moon -C moonbit_fft fmt
```

Both scripts are needed by the tools that read the original, and they tell
what to run when the decompiled sources are missing.

## Runtime comparison

[`BENCHMARK.md`](BENCHMARK.md) compares the runtime of the port with the
runtime of the original, using the same measurement protocol on both sides.
The document names the machine its numbers were measured on - a `12th Gen
Intel(R) Core(TM) i7-12700` - and the tables of a round are only comparable
inside that machine.  The round of another machine is recorded in
[*The round of this machine*](moonbit_fft/README.md) of the package README;
the checksum of the comparison is the same on both machines, so the two rounds
are tied to each other by it.

The short version: the port used to be four orders of magnitude slower for
every length that matters, because the original transforms `O(n log n)` with
a mixed radix PFA kernel while the port transformed `O(n^2)` for every length
that is not a power of two - and the length table of the original caps the
power of two at `2^4`.

The port now uses the **prime factor algorithm of the original**: the length
is split into pairwise coprime factors, every factor selects a small kernel,
and the stages carry no twiddle factor at all.  The `n = 32 760` complex to
complex transform went from **<!--v:OLD_C2C_S-->4.2<!--/v--> s to <!--v:C2C_MS-->0.9<!--/v--> ms**
(<!--v:C2C_SPEEDUP-->4890<!--/v-->x), and the port is now between <!--v:RANGE-->1.0 to 4.3<!--/v--> times slower than
the JVM at the lengths where it is slower at all.

Three details of the measurement matter as much as the numbers.  The benchmark
runs the **release** build, because `moon run` produces the debug build by
default and that one is about thirty times slower - the debug build would
make the port look 169x slower than the original instead of 3.6x.  It also
runs the **native** target, because `moon run` builds for wasm unless a
target is named, and the wasm build of the port is about 2.5 times slower than
the native one (996 289 ns against 394 642 ns for the complex to complex
transform of `n = 32 760`).  And the noise of a busy machine is bimodal, so a
"keep the fastest run" statistic measures the luck of the schedule rather
than the program; `BENCHMARK.md` describes the protocol that replaces it - the
median of the rounds, the ratios taken per round, and the order of the sides
rotated in every round.  The machine also loses about half of its speed
under a sustained load, and it loses it on everything - on a loop of integer
arithmetic as much as on the transform - so two measurements that do not
happen at the same time say nothing about each other, and the rounds of the
two sides have to be paired.

The small transforms of the odd radices use the symmetry of the roots of
unity, which is a quarter of the multiplications and a quarter of the
additions, and which is worth
**<!--v:KERNEL_RANGE-->1.83x to 2.77x for the long transforms, and 0.97x to 1.22x for the short ones<!--/v-->**
- the arithmetic of the butterflies *is* a large part of the run time of the
long transforms.  The prime factor rewrite of the kernel, which removed the
twiddle factors between the stages and the permutation of the output, was
worth another **<!--v:GT_RANGE-->1.03x to 1.40x<!--/v-->**, and the rewrite of the butterflies
by the **factorisations of the original** was worth
**<!--v:ORIG_RANGE-->1.00x to 1.20x<!--/v-->**.  The port now does the same number of
multiplications, of additions and of array accesses per element as the
original, so what is left of the gap is the price of the runtime: a single
array element access costs about 0.67 ns in MoonBit, against about 0.15 ns on
the JVM.

The same document compares the port with the packages of the MoonBit ecosystem
as well, every one of them measured through **its own fastest entry point** at
the two lengths that the port can share with it, over
<!--v:ECO_ROUNDS-->16<!--/v--> rounds with the order of the sides rotated.  The
port is at **parity with the strongest of them**, `HK-SHAO/dsp`
(<!--v:ECO_NEAR-->0.96x to 0.99x<!--/v-->), and <!--v:ECO_FAR-->37 to 120<!--/v-->
times faster than every other side of the forward table, at the same
length.  That comparison also
turned up a defect of the ecosystem: the radix-4 path of `hwlxmm/dsp` does not
compute the transform at any length but 8, and its radix-2 and Bluestein paths
are both correct.  See *The best of the ecosystem* in
[`BENCHMARK.md`](BENCHMARK.md).

## License

MIT, see [`LICENSE`](LICENSE).

The original project, `imglib2-algorithm-fft`, is BSD 2-Clause, and the kernel
library it is built on, `edu.mines.jtk.dsp`, is Apache-2.0 since 2015.  The
MoonBit port reimplements the algorithm of the original from the disassembly
and the decompilation of its bytecode, and the module manifest in
[`moonbit_fft/moon.mod`](moonbit_fft/moon.mod) declares the same MIT license.
