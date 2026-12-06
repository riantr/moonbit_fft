# moonbit_fft

A MoonBit port of the N-dimensional FFT algorithm of
[`imglib2-fft`](https://github.com/imglib/imglib2-algorithm-fft)
(`net.imglib2.algorithm.fft2`), including the legacy
[`edu.mines.jtk.dsp`](https://maven.scijava.org/content/repositories/public/edu/mines/mines-jtk/)
JTransforms kernels it is built on.  It is a foundational library of
scientific computing and numerical algorithms for MoonBit; the API was
shaped with reference to the Julia package
[`FFTW.jl`](https://github.com/JuliaMath/FFTW.jl).

**What it computes.**  The module computes forward and inverse fast
Fourier transforms of N-dimensional real and complex valued data:
whole-image transforms over every dimension of an image, per-dimension
transforms along a selected axis, and one dimensional transforms of a
flat float array.  A real valued image transforms through its
conjugate-symmetric half spectrum.  The valid lengths are the ones of the
original - products of its pairwise coprime factor radices, not powers of
two - and are chosen by the `nfft_*` helpers.

**The domains it serves.**  The transform is the engine under four
families of applications, each of which has a worked, tested example in
[`examples/`](examples/README.md):

* multi-dimensional spectra and crystallography - structure factors,
  amplitudes and intensities of a density, Patterson maps, and phase
  reconstruction from the amplitudes alone;
* industrial and medical imaging - frequency domain filtering of real
  images: notches that remove periodic interference and ring artefacts,
  low-pass filters that remove broadband noise, spectral interpolation and
  cutouts;
* communications and audio - OFDM links (the inverse transform modulates,
  the forward one demodulates), delay-Doppler resource grids, and
  STFT/ISTFT spectrograms;
* image processing and computer vision - convolution by multiplication,
  cross-correlation template matching, phase correlation for registration,
  and optical flow solved by least squares over the windows of the image.

The module compiles with zero warnings (`moon check --deny-warn`) and its
tests pass on the native, js, wasm and wasm-gc backends.

The original project ships as Java bytecode only, so the port was written
against the disassembly of that bytecode and validated against it: the
Java original is used as an oracle, its output is captured as golden data
and replayed by `moon test` (see *Verification* below).

## Data model

| Type | Meaning |
| --- | --- |
| `RealImage` | real valued N-dimensional image, `Float` samples |
| `ComplexImage` | complex valued N-dimensional image, interleaved `(real, imaginary)` `Float` pairs |
| `Interval` | axis aligned range of positions, one `(min, max)` pair per dimension |

The samples of an image are stored in the linear order of `net.imglib2`:
the **first** dimension is contiguous, i.e. the linear index of the element
at position `p` is `p[0] + p[1] * dims[0] + p[2] * dims[0] * dims[1] + ...`
(see `linear_strides`).  The origin of every image is `(0, 0, ...)`.

## API

### One dimensional transforms

```moonbit
let rfft = FftReal::new(8)          // real valued, 8 samples
rfft.real_to_complex(-1, rx, cy)    // rx: 8 reals, cy: 10 floats (5 bins)
rfft.complex_to_real(1, cy, ry)     // cy: 10 floats, ry: 8 reals

let cfft = FftComplex::new(8)
cfft.complex_to_complex(-1, cx, cy) // cx/cy: 16 floats (8 complex values)
cfft.ifft(cy, cz)                   // the normalised inverse: cy in, cz out

let cfft32 = FftComplex::new_f32(8) // the same transform, in single precision
cfft32.complex_to_complex(-1, cx, cy)
```

The transform objects are called `rfft` and `cfft` rather than `fft`, because
`fft` is the name of one of the two functions of *Plain arrays* below and a
local variable of that name would shadow it.

`FftComplex::new_f32` is the **opt in** single precision path; its precision
contract is in *The single precision path* below, and every other entry of the
module keeps the double precision behaviour.

`sign` selects the direction: `-1` is the forward transform
`X[k] = sum_j x[j] * exp(-2*pi*i*j*k/n)`, `1` is the **unnormalised**
inverse `X[k] = sum_j x[j] * exp(+2*pi*i*j*k/n)`.  The inverse is not
divided by `n`, exactly like `edu.mines.jtk.dsp.FftComplex`; the scaling is
the job of the `scale` flag of the higher level functions.

`ifft` is the one function of this section that the Java original does not
have.  It computes what `complex_to_complex(1, ...)` computes and divides the
result by `n`, so that it undoes the forward transform of the same length with
no further scaling.  The naming follows
[FFTW.jl](https://github.com/JuliaMath/FFTW.jl): its `fft` is the unscaled
forward transform, its unnormalised inverse is `bfft`, and its `ifft` is that
inverse divided by the length.  So `complex_to_complex(1, ...)` is the `bfft`
and `ifft` is the `ifft`, and the two differ only by the factor `n`.

`real_to_complex` produces the `nfft / 2 + 1` bins of the spectrum; the
first and the last one are real.  `complex_to_real` expects such a half
spectrum and returns `nfft` real samples, scaled by `nfft` (again because
the inverse transform is unnormalised).

### Kept plans

```moonbit
let plan = FftPlan::create(8)         // a plan of its own, not in the cache
plan.complex_to_complex(-1, cx, cy)   // cx/cy: 16 floats, the same convention
plan.complex_to_complex_buffers(-1, re, im) // in place, double precision
```

`FftComplex` looks the plan of its length up in a cache that the module owns,
and transforms in the workspace of that plan.  `FftPlan::create` builds a plan
of its own that the cache never sees, so the caller decides what the plans
cost and how long they live - which is what a program that transforms a few
lengths many times wants, and what a program that transforms every length once
does not.

A plan is **immutable once it is built**, and that is the part that matters
for concurrency: the transform reads the tables of the plan and writes nothing
but the buffers it is given.  `complex_to_complex_buffers` carries its own
workspace, so any number of calls can share one plan at the same time as long
as no two of them share a buffer: the unit of concurrency is the **buffer**,
not the plan.  The two entries that transform in the workspace of the plan,
`complex_to_complex` and `ifft`, must not be used by two calls that overlap on
the same plan.

The runtime of MoonBit has no OS threads (`core/async` has coroutines, which
are cooperative and single threaded), so this is the shape a worker would
need, not a measurement under two threads.

### Plain arrays

```moonbit
fft(x) -> Array[Float]   // the forward transform, unscaled
ifft(x) -> Array[Float]  // the inverse transform, scaled by 1 / n
```

This pair is the whole of the API that a caller who only holds a sequence of
complex points needs.  The points are interleaved `(real, imaginary)` pairs,
so `x` is `2 * n` floats long; `x` is left untouched and both functions return
a new array of the same length.  They are the `fft` and the `ifft` of
[FFTW.jl](https://github.com/JuliaMath/FFTW.jl), so `ifft(fft(x))` gives `x`
back at every valid length.

`n` has to be a valid transform length, and that is where this package differs
from FFTW.jl, which transforms a sequence of any length: the 240 lengths of
*Transform sizes* are the only ones, the largest power of two among them is
**16**, and a length that is not one of them is refused with a message that
names `nfft_small(n)`.  Round the length up with `nfft_small` or `nfft_fast`
before the transform, not after it.

### Transform sizes

The original uses **two different** length tables, and the port reproduces
both of them.

`edu.mines.jtk.dsp.Pfacc` holds the table of the valid transform lengths
(`nfft_valid`), the smallest valid length `>= n` (`nfft_small`) and the
cheapest length that is not much larger than `n` (`nfft_fast`).  A valid
length is `2^a * 3^b * 5^c * 7^d * 11^e * 13^f` with `a <= 4`, `b <= 2` and
`c, d, e, f <= 1`, which gives the 240 lengths of the original tables.
`edu.mines.jtk.dsp.FftComplex` uses exactly this table, so `nfft_small` and
`nfft_fast` are its `nfftSmall` and `nfftFast`.

The `a <= 4` of the formula is the part that surprises callers: the largest
power of two that the table holds is **16**, so **32, 64, 128, 256, 1024 and
4096 are not valid complex lengths**.  A length of that shape only works when
an odd factor carries it - 33, 36, 40, 44, 45 are valid, 32 and 64 are not.
The helpers do not round silently into the table, so asking for one of them
gives the nearest valid length instead of the length that was asked for:
`nfft_small(32) == 33`, `nfft_fast(32) == 36`, `nfft_small(64) == 65`,
`nfft_fast(64) == 72`, `nfft_small(4096) == 4290`.  The transforms themselves
refuse the invalid lengths: `FftComplex::new(n)` aborts on one, and the per
dimension transforms of *Per dimension transforms* answer `false` for one.
A real transform of length `n` sits on the complex transform of `n / 2`, so
its largest power of two is 32 (`nfft_valid_real(32)` is true,
`nfft_valid_real(64)` is false, and `nfft_small_real(64) == 66`).

`edu.mines.jtk.dsp.FftReal` does **not**: a real transform of length `n` is
built on a half length complex transform, so it uses twice the length of
the complex transform of `(n + 1) / 2`:

```moonbit
nfft_small_real(n) == 2 * nfft_small((n + 1) / 2)
nfft_fast_real(n)  == 2 * nfft_fast((n + 1) / 2)
```

The two tables disagree for most lengths, e.g. `nfft_fast_real(32) == 32`
while `nfft_fast(32) == 36`, and the difference is visible in the shape of
the result: a 32 samples wide real image has a spectrum of 17 bins, not of
19.  `nfft_valid_real(n)` reports whether `n` is a valid real transform
length, i.e. whether it is even and whether `n / 2` is a valid complex
length.

### Per dimension transforms

```moonbit
real_to_complex(input, output, range, dim, scale) -> Bool
complex_to_real(input, output, range, dim, scale) -> Bool
complex_to_complex(data, dim, forward, scale) -> Bool
```

These are the ports of `FFTMethods.realToComplex`,
`FFTMethods.complexToReal` and `FFTMethods.complexToComplex`.  `range`
optionally crops the output; it selects the bins of the transform that are
written and the number of samples that are written.  The functions return
`false` when the sizes of the two images are not compatible (the Java
original throws in that case).

`complex_to_real` derives the number of real samples from the *input*, not
from the output: it is `2 * (input.dims[dim] - 1)`, exactly like the Java
original.  The output may be smaller, in that case `range` selects the part
of the result that is written and the written lines start at the origin of
the output image.

### Whole image transforms

```moonbit
fft_real_to_complex(input) -> ComplexImage
fft_real_to_complex_with_fill(input, fill) -> ComplexImage
fft_complex_to_complex_forward(data) -> Unit
fft_complex_to_complex_inverse(data) -> Unit
fft_complex_to_real(input) -> RealImage
fft_complex_to_real_inplace(input, output) -> Unit
fft_complex_to_real_unpad(input, output_dims) -> RealImage
```

These are the ports of `FFT.realToComplex`,
`FFT.complexToComplexForward`, `FFT.complexToComplexInverse`,
`FFT.complexToReal` and `FFT.complexToRealUnpad`.  The forward transform
zero pads the input to the nearest supported size, keeping the original
data centred (`padding_interval_centered`); the inverse transform removes
the padding again (`unpadding_interval_centered`).

`fft_complex_to_real` is the port of the *padded* variant of
`FFT.complexToReal`, and it is the one function of the port that **fails**
instead of returning a result.  The original reads the padded input through
a view of the input image, which is *not* extended, so as soon as the
extent of the result differs from the extent of the input, that view
reaches outside the image and the original throws an
`IndexOutOfBoundsException` (or, in the multi dimensional case, catches it
internally and prints a stack trace, leaving a half written result).  The
port refuses those extents instead, `fft_complex_to_real_supported(dims)`
tells whether an extent is one of the supported ones.  The other two
variants, `fft_complex_to_real_inplace` and `fft_complex_to_real_unpad`,
correspond to the original variants that do not pad and are not affected.

`fft_real_to_complex_with_fill` is the port of the original overload
`FFT.realToComplex(input, oobs, factory)` with a constant out of bounds
strategy: the padding is filled with `fill` instead of with zero.  The
default overload of the original extends the input with a constant of zero,
which is what `fft_real_to_complex` does.

### Helpers

```moonbit
padding_interval_centered(input, padding) -> Interval
unpadding_interval_centered(input, dims) -> Interval
dimensions_real_to_complex_fast(dims, complex_sizes, real_sizes) -> Unit
dimensions_complex_to_real_fast(dims, complex_sizes, real_sizes) -> Unit
dimensions_complex_to_complex_fast(dims, sizes) -> Unit
dimensions_real_to_complex_small(dims, complex_sizes, real_sizes) -> Unit
dimensions_complex_to_real_small(dims, complex_sizes, real_sizes) -> Unit
dimensions_complex_to_complex_small(dims, sizes) -> Unit
verify_real_to_complex_fft_dimensions(real_size, complex_size) -> Bool
verify_complex_to_complex_fft_dimensions(size, other) -> Bool
complex_conjugate(data) -> Unit
```

The `*_fast` helpers mirror the `dimensions*Fast` methods of the original,
the `*_small` helpers mirror its `dimensions*Small` methods, which pick the
smallest supported length instead of the cheapest one.

## Examples

`examples/` holds four worked applications of the module, one per family of
scenarios the transform is used in - multi-dimensional spectra and
crystallography, frequency domain filtering and denoising, modulation
analysis of communication and audio signals, and convolution, correlation
matching and optical flow.  Every example is an **executable package** of the
module that prints what it computes, and every one of them demonstrates both
the forward and the inverse direction.  They also carry white box tests, so
`moon test` runs them with the rest of the suite.  See
[`examples/README.md`](examples/README.md) for what each of them shows, the
invariants its tests assert and the numbers of the run.

```powershell
moon -C moonbit_fft run --release --target native ./examples/diffraction
moon -C moonbit_fft run --release --target native ./examples/denoise
moon -C moonbit_fft run --release --target native ./examples/modulation
moon -C moonbit_fft run --release --target native ./examples/matching
```

## Numerical behaviour

The Java original evaluates the transform in single precision with the prime
factor algorithm of `edu.mines.jtk.dsp.Pfacc`.  The port reproduces that
algorithm: the length is split into **pairwise coprime factors** - the same
greedy split over the list `16, 13, 11, 9, 8, 7, 5, 4, 3, 2` that the original
uses - and every factor selects a small kernel.  Because the factors are
coprime, the stages carry no twiddle factor at all, and the twist of the
original, which rotates the output of the small transform, is in the roots of
unity of the small transform instead of in its indices.  The small transform
of a stage is therefore evaluated in place, with no permutation of the array.

The small transform of a stage is the **factorisation of the original**,
`Pfacc.pfa2` ... `Pfacc.pfa16`, one kernel per radix and per twist.  Those
functions are hand written factorisations of the discrete Fourier transform of
their size: the one of the radix 13 costs 134 real multiplications per
butterfly, where the direct evaluation of the sum costs 576 of them, a factor
of 4.3.  The port translates them line by line, see
`../tools/gen_java_kernels.py`.

Their constants are **solved in double precision**, not copied from the
original, which holds them in single precision: `../tools/solve_constants.py`
treats the structure of the original as an unknown linear function of its
constants and fits them against the transform it has to reproduce, by least
squares.  The residual of the fit is between `1e-15` and `3e-13`, and the values it finds
agree with the literals of the original to six digits.  The accumulation of
the port is done in **double** precision as well and rounded back to single
precision at the end, so the difference to the original is dominated by the
rounding error of the original rather than by the error of the port.

The measured result over the whole verification suite is a largest
deviation of about one unit in the last place of a `float`, i.e. **14 % of
the tolerance** that the parity tests allow (`0.142` as the ratio between the
observed deviation and the tolerance, measured with
`python tools\measure_deviation.py`).  The tests therefore compare
with a relative tolerance of `1e-6`, measured against the magnitude of the
whole result rather than against a single sample: a sample that happens to
be close to zero still carries the rounding error of the whole transform,
so a per sample relative tolerance would be meaningless.

The single precision path of *The single precision path* is the one exception:
it accumulates in single precision, so its deviation is a little larger
(`0.160528` of the same tolerance), and it is measured on its own with
`python tools\measure_deviation.py --f32`.

The model of the algorithm, in Python, is checked against `numpy.fft` for
every valid length by `../tools/verify_goodthomas.py`; the worst relative
error over the 240 valid lengths is `1.1e-15`.  That model is the reference of
the implementation: it was fitted against the intermediate state of the
original, which was dumped by an instrumented copy of `Pfacc.java`.

The pre and post processing of the real valued transforms (the halving of
the input, the special treatment of the first and the last bin, the
rotation of the spectrum and the twiddle factors of it) is a faithful port
of `edu.mines.jtk.dsp.FftReal` and was verified against the disassembled
original.  The twiddle factors of the rotation are the values of the
recurrence of the original, computed once per length into a table of its own
(`twiddle.mbt`), so that the rotation does not carry them from one step to
the next; the values are the same, and the spectrum is bit for bit the one
of the code that carried the recurrence.

## Performance

The transform kernel is the prime factor algorithm of the original: the
length is split into pairwise coprime factors, and every factor is applied as
a stage of specialised butterflies.  The work buffers are held in a `FftPlan`
that is cached globally, so a transform of an already used length allocates
nothing and evaluates no trigonometric function - the roots of unity of the
stages are literals in the butterflies.  The plans are bounded by the total
number of elements they hold (`plan_cache_budget`), not by their number.  The
butterflies of the stages are the factorisations of the original, translated
by `../tools/gen_java_kernels.py`; see *Numerical behaviour*.

The measured result against the original Java implementation, with the
**release** build: the complex to complex transform of `n = 32 760` takes
<!--v:C2C_MS-->0.9<!--/v--> ms in the port and 0.25 ms in the original, which is
<!--v:C2C_RATIO-->3.5<!--/v-->x.  The port was **four orders of magnitude** slower
than the original before the kernel was rewritten; the rewrite of the kernel
into a mixed radix one, then into the prime factor algorithm of the original
and finally into the butterflies of the original brought it down to that.  The
gap is the price of the runtime rather than of the algorithm - a single array
element access costs about 0.67 ns in MoonBit against about 0.15 ns on the
JVM, and a *textbook* radix-2 FFT of `n = 32768` already needs 1.0 ms here.
That was measured rather than assumed: the small transforms of the odd radices
were rewritten to use a quarter of the multiplications, and the port got
**<!--v:KERNEL_RANGE-->1.83x to 2.77x for the long transforms, and 0.97x to 1.22x for the short ones<!--/v-->**
faster for it, the prime factor rewrite of the kernel got it another
**<!--v:GT_RANGE-->1.03x to 1.40x<!--/v-->** faster and the rewrite of the butterflies another
**<!--v:ORIG_RANGE-->1.00x to 1.20x<!--/v-->**.  The port now does the same number of
multiplications, of additions and of array accesses per element as the
original.  The full comparison, including the spread of the measurements, is
in [`../BENCHMARK.md`](../BENCHMARK.md).

The package is also compared with the packages of the MoonBit ecosystem, every
one of them measured through **its own fastest entry point** at the two lengths
that the port can share with it, over <!--v:ECO_ROUNDS-->16<!--/v--> rounds with
the order of the sides rotated.  The port is at **parity with the strongest of
them**, `HK-SHAO/dsp` (<!--v:ECO_NEAR-->0.96x to 0.99x<!--/v-->), and
<!--v:ECO_FAR-->37 to 120<!--/v--> times faster than every other side of the forward table, at the
same length.  That comparison also turned up a defect of the ecosystem worth
knowing before a dependency is picked: the radix-4 path of `hwlxmm/dsp` does
not compute the transform at any of the lengths 4, 16, 64, 256, 1024 and 4096 -
8 is the one length where it does - while its radix-2 and Bluestein paths are
both correct.
`tools/check_ecospectra.py` holds the set of correct sides to a double
precision reference, so the claim cannot rot.  The numbers, the sides and the
caveats are in *The best of the ecosystem* in
[`../BENCHMARK.md`](../BENCHMARK.md).

### The passes around the transform

Two passes move the data between the interleaved floats of the API and the
split doubles of the working buffer of the plan, and the real valued
transform had two more of its own.  Both of the real ones are gone now:

* the samples of the real transform are **packed into the complex points
  while they are copied into the working buffer**, so the scaled copy of the
  samples does not exist any more - one pass over the samples instead of two;
* the rotation of the spectrum of the inverse real transform **reads the
  spectrum where it is** and writes the rotated spectrum into the result, so
  the copy of the spectrum into the result does not exist any more either.

The first lever that was tried was the **layout** itself: let the last stage
write the interleaved output directly, so that the pass that interleaves the
spectrum disappears.  That lever was implemented and measured, and it is not
the one that was kept: the interleaved working buffer makes the butterfly of
the radix 4 **slower** - 26 % on an idle machine, 11 % to 20 % in the paired
rounds of the harness on a loaded one - because the four points of a butterfly
are `m` apart in the array and the interleaved layout turns four streams into
eight.  On a shared machine the two are within the noise of each other
(`1.05` to `1.69` over the runs, and `0.96` in one of them), so the lever was
dropped for the margin and not for the word: the interleaved layout is never
slower by a wide margin, and it is never reliably faster either.  The two
passes that were removed instead are the two of the real valued transform, and
removing them does not touch the layout at all.  The measurement is in
`../tools/v128probe/README.md`.

The twiddle factors of the rotation are the values of the recurrence of the
original, computed once per length into a table of its own (`twiddle.mbt`),
so that the rotation does not carry them from one step to the next.

Measured with the paired protocol of `tools/bench_compare.py` (five rounds,
the two builds measured in the same round, the order rotated), on an
`Intel(R) Core(TM) Ultra 9 285H`, the working tree against the revision
before it.  The ratio is the time of the **working tree** divided by the time
of the revision before it, so a value below one means that the working tree
is the faster one:

| workload | `n` | the ratio of the two builds |
| --- | ---: | ---: |
| `r2c` | 8 190 | 0.91x |
| `r2c` | 21 840 | 0.88x |
| `r2c` | 65 520 | 0.92x |

That is the real valued transform, which is the one the two fused passes
belong to.  The complex to complex transform, which they do not touch, sits
between 0.89x and 1.05x over the same protocol - that is the noise of the
measurement, and it is the yardstick the numbers above have to be read
against: the three numbers of the table sit at the bottom of that band, so
the passes that are gone do show, but the size of the effect is at the edge
of what this protocol resolves.  The spectrum is bit for bit the one of the revision before: the
checksum of the benchmark is the same on both sides
(`-62107.00744685416`), and the 721 tests the suite held at the time of this
round, the 651 parity cases of the original among them, passed on all four
backends.

The measurement of the whole document is in [`../BENCHMARK.md`](../BENCHMARK.md);
it was taken on another machine, and the tables of a round are only
comparable inside the machine they were measured on.

### The round of this machine

The measurement of the whole document is in [`../BENCHMARK.md`](../BENCHMARK.md),
and it was taken on another machine.  The round below is the **local** round:
the same protocol, on this machine, with the numbers of this machine only.

This machine is an `Intel(R) Core(TM) Ultra 9 285H` with 16 logical cores, an
AVX2 without AVX-512, and a fingerprint of `05c7b172aac90be4`.  The tracked
machine is a `12th Gen Intel(R) Core(TM) i7-12700` with 20 logical cores and a
fingerprint of `ebad1757173d388`.

The round compares the port with the original Java implementation, over five
paired rounds with the order of the sides rotated:

```powershell
python tools\bench_compare.py --rounds 5 --profile release --sides java,moonbit --out build\bench_compare_local.txt
```

Each side produced the checksum it produced on the tracked machine: the port
`-62107.00744685416` and the original `-62107.018879670184`, which are the two
checksums of [`../BENCHMARK.md`](../BENCHMARK.md).  The ratio of the median of
the rounds, the port divided by the original, is `0.73x` to `3.96x` for the
complex to complex transform, `1.55x` to `2.55x` for the real to complex one
and `0.05x` to `1.19x` for the whole image transform.

**The absolute times of that round are not published**, and the round itself
says why.  The slowest of the five rounds of `c2c/32760` on the side of the
port is **3.69x** the fastest one, and a second run of the same command on the
same binary measured `367 747 ns` where the first one measured `955 064 ns`.
The machine is shared, and the load of the other tenants moves the absolute
time of a binary by a factor of two and a half, in either direction.  A figure
that moves like that is a measurement of the machine, not of the program.  What
survives the load is the **paired** ratio, and that is the figure the tables of
the document publish.

The comparison against the packages of the ecosystem was measured here as well,
over 16 rounds with the order of the sides rotated:

```powershell
python tools\bench_ecosystem.py --out build\bench_ecosystem_local.txt
```

| side | this machine | the tracked machine |
| --- | ---: | ---: |
| `HK-SHAO/dsp` over the port, `n = 4096` | 0.894x | 0.985x |
| `HK-SHAO/dsp` over the port, `n = 1024` | 0.901x | 0.962x |
| every other side of the forward table, `n = 4096` | 43.8x to 118.0x | 36.5x to 103.1x |
| every other side of the forward table, `n = 1024` | 51.4x to 149.9x | 40.2x to 119.6x |

The checksum of that comparison is `-116.87905992171727` on both machines, and
the clock and the memory system were measured next to the transform: on this
machine a clock median of 55 245 us (54 122 to 58 062) and a memory median of
0.708 ns per element (0.654 to 1.436), on the tracked machine a clock median
of 61 910 us (58 804 to 64 494) and a memory median of 0.786 ns per element
(0.621 to 1.662).

### The Stockham autosort

The butterflies of the prime factor transform read the points of a butterfly
from positions that are `m` apart, `m` being the length of the transform
divided by the radix of the stage.  That is what the original does, and it is
what the port does today, but it is also what stops a vector unit from
reading a butterfly: there is no gather instruction that serves it.

`stockham.mbt` holds a **second implementation of the same transform** that
moves the butterflies of a stage into contiguous blocks and permutes the data
between two stages.  The stages are the stages of `mixed_radix.mbt` - the same
factors, the same twist - so the two compute the same transform.  The price is
the permutation between the stages, one extra pass over the data per stage
boundary, and a second working buffer of the plan.

It is **not** the default.  The switch is a constant of the package,

```moonbit
let use_stockham : Bool = false
```

in `stockham.mbt`, and a plan only carries the second working buffer when the
switch is on, so the default path costs the memory it cost before.

It is not the default because it is **not faster**: the small transforms of
the Stockham autosort are evaluated directly, where the prime factor path
uses the specialised butterflies of the original, and the data is permuted
between two stages.  Measured on this machine at `n = 32760`, the layout is
**about 10x** slower than the prime factor path: the two are measured in the
same round, the order of the sides is rotated in every round, and the ratio
was between `9.4x` and `10.5x` over four runs.  The absolute times of the
rounds move with the state of the machine and are not published for that
reason.  The tool
`python tools\measure_f32_layout.py` measures that ratio, and it separates it
from the cost of the precision - see *The single precision path* below.  What
it buys is the stride: the points of a butterfly are neighbours instead of
being `m` apart, which is what a vector unit needs and what the prime factor
path cannot give it.  The measurement is in `../tools/v128probe/README.md`.

What is measured about it:

* the two implementations agree on **every valid length**: the test of
  `stockham_wbtest.mbt` compares them on all 240 lengths of the table, with a
  relative tolerance of `1e-12`;
* the whole parity suite passes with the Stockham as the implementation, and
  its margin against the Java oracle is the **same `0.142056`** that the prime
  factor path has.  The two paths differ in the last bits of the internal
  accumulation, which is double precision, while the deviation that dominates
  the comparison is the rounding of the result into single precision - about
  one unit in the last place of a `float` - and both paths do that rounding.
  It is measured with `python tools\measure_deviation.py --stockham`;
* the roots of the small transforms are the **exact roots of unity** here
  (`tools/gen_stockham_roots.py` generates them), while the prime factor
  transform uses the solved constants of `kernels.mbt`; that is where the
  difference in the last bits comes from.

The layout is the one the vector workstream needs, and what it costs and what
it buys are in `../tools/v128probe/README.md`.

### The single precision path

The port has two paths, and the second one is **opt in**:

```moonbit
let cfft = FftComplex::new(8)       // double precision, the default
let cfft32 = FftComplex::new_f32(8) // single precision, the opt in
```

`FftComplex::new_f32` computes the same transform as `FftComplex::new` and
computes it in single precision: the accumulation of the stages is single
precision, and the spectrum comes out of it in single precision.  It is the
Stockham autosort of *The Stockham autosort* in single precision, so its
butterflies read and write **neighbouring** values - the layout that a vector
unit can read, where four single precision values fit into one vector and two
double precision ones do.

Every other entry of the module keeps the double precision behaviour: the
change is opt in, never silent.

**The contract.**

1. The path computes the same transform.  Measured against the double
   precision path over **all 240 valid lengths**, its relative error - against
   the magnitude of the whole spectrum - is at most **2.1e-7**
   (`python tools\measure_f32_error.py`); the test of `f32_wbtest.mbt` holds
   the implementation to `1e-5`.
2. Against the Java original it deviates by **1.6e-7** relative, which is
   `0.160528` of the tolerance the parity suite allows - against the
   `0.142056` of the double precision path.  The parity suite **passes** with
   the path in place of the double precision one, with a margin of six times
   the tolerance; it is measured with

   ```powershell
   python tools\measure_deviation.py --f32
   ```

3. The double precision path is the one that reproduces the original, and the
   single precision path is **not published as "the port"**: its deviation from
   the original is *above* the rounding error of the original itself, which is
   what the `0.142056` of the double precision path measures (the double
   precision accumulation of the port is essentially exact, so that deviation
   is the error of the original).  The single precision path is a second path
   with a contract of its own - the two points above - and the port is the
   double precision path.
4. The precision costs **nothing in time**, the layout costs a lot: on the
   machine of the measurement, the single precision path is **0.95x to 1.01x**
   the double precision path on the same layout - it is not slower, it moves
   half the bytes - and the layout itself is **about 10x** slower than the
   specialised butterflies of the prime factor path.  The single precision
   path is therefore **not a faster transform today**; what it buys is the
   layout, and it is one of the two pieces that the next attempt at the
   vector unit would build on - the other one is the Stockham autosort of
   *The Stockham autosort*.  The attempt itself was closed with a
   measurement, see `../tools/v128probe/README.md`.

The numbers come from `moonbit_fft/benchf32`, which measures the two paths of
the transform against each other in the same round:

```
moon -C moonbit_fft run --release --target native ./benchf32
```

The three numbers of the fourth point - the cost of the path, the cost of the
precision alone and the cost of the layout alone - come from a second
measurement, which separates them:

```powershell
python tools\measure_f32_layout.py
```

It measures the double precision path **on the same layout**: it copies the
module into a shadow directory under `build/`, turns the switch of
`stockham.mbt` on in the copy and runs the harness against the copy, so the
tracked sources are not touched.  The three numbers it reports are

* `single against the prime factor path` - the cost of the whole path, the
  layout and the precision together: the **about 10x** of the fourth point;
* `single against the same layout` - the cost of the **precision alone**, the
  two paths have the same layout and the same permutation: the **0.95x to
  1.01x** of the fourth point;
* `the layout alone` - the double precision path of the Stockham against the
  double precision path of the prime factor transform, which is the same
  **about 10x**.

The tool prints the **spread** of the rounds under each of the two ratios, and
that spread is the reason the bands above are wide.  The two sides of a round
are measured one after the other, and the side that is measured second finds
the caches and the clock in the state the first one left them in, so the
**order of the sides is rotated** in every round - the harness prints the
median and the spread of the rounds.  The first version of this measurement
reported the cost of the precision as `0.98x` to `0.99x`, a band of one per
cent; a re-run of the **same** harness on this machine reported `0.9568`, so
that band was never a property of the two paths - and the rotated rounds show
how wide the distribution really is, the rounds of a run spreading from `0.85x`
to `1.26x`.  The conclusion of the fourth point does not change - the two paths
cost the same - but the band it is published with is the one the machine
allows.

The rounds of the harness are paired - the two sides of a round are measured
one after the other and the ratio is taken per round - so the ratios hold on a
machine that is under load; the absolute times of the rounds do not.

## Deviations from the Java original

1. **Transform kernel** - the prime factor algorithm of `Pfacc` with double
   precision accumulation instead of the single precision accumulation of the
   original, and with the constants of the butterflies solved in double
   precision instead of the single precision literals of the original, see
   *Numerical behaviour*.  The algorithm, the stages and the butterflies are
   the same ones, so the two accumulate in the same order, and their results
   differ by the rounding error of the original.
2. **Threading** - the Java original spreads the lines of an image over a
   thread pool, the port is single threaded and has no counterpart of the
   `ExecutorService` and `numThreads` overloads.  `FftComplex` transforms in
   the workspace of a plan that a global cache owns, so it is **not** safe to
   call from several threads at the same time: a transform of a length that
   is already cached would share the workspace of its plan with the other
   thread.  `FftPlan` is the entry for a caller that has workers: the plan is
   immutable, and `FftPlan::complex_to_complex_buffers` takes the workspace
   from the caller, so one plan can serve many workers that bring their own
   buffers, see *Kept plans*.  The runtime has no OS threads yet, so nothing
   in the module is measured under two of them.
3. **Image factories** - the original overloads that take an `ImgFactory`
   create the result image themselves.  The port returns the result
   directly, so those overloads have no counterpart.  The same holds for
   the `OutOfBoundsFactory` overloads of `FFT.realToComplex` with a
   non constant strategy (mirror, wrap, ...): they extend the input with a
   coordinate dependent rule, which the data model of the port cannot
   express.  The constant strategy is ported, see
   `fft_real_to_complex_with_fill`.
4. **Dimension of `complex_to_real`** - the Java
   `FFTMethods.computeComplexToReal1dFFT` reads and writes along
   dimension `0` regardless of the `dim` argument it is given; the port
   uses `dim`.  For `dim = 0`, which is the only case the original
   supports, the behaviour is identical.
5. **Error handling** - unsupported sizes make the Java code throw, the
   port returns `false` from the per dimension transforms and aborts in the
   `FftComplex::new` / `FftReal::new` constructors.  The one exception is
   `fft_complex_to_real`, see *Whole image transforms*.
6. **Scaling flag** - the Java overload
   `FFTMethods.complexToComplex(data, dim, forward)` chooses the scaling
   from the direction (forward: no scaling, inverse: divide by the length).
   The port always takes the flag explicitly.
7. **Three additions** - `FftComplex::ifft`, the pair `fft` / `ifft` on plain
   arrays and the single precision path of `FftComplex::new_f32` have no
   counterpart in the original, which never scales an inverse transform and
   never computes in single precision.  The first two follow the naming and
   the scaling of [FFTW.jl](https://github.com/JuliaMath/FFTW.jl) instead, and
   the third is the opt in path of *The single precision path*; they are the
   only functions of the module that are not a port.  Everything else in the
   module keeps the behaviour of the original, including the unnormalised
   inverse, which is what `complex_to_complex(1, ...)` still computes.

## Verification

`moon test` runs thirteen groups of tests, 740 in total:

* `fft2_wbtest.mbt` - 28 hand written unit tests of the individual
  functions, including the two length tables and the refusal of the
  unsupported lengths.
* `array_fft_wbtest.mbt` - 6 tests of the inverse and of the pair of
  transforms on plain arrays: the normalised inverse has to undo the forward
  transform at several lengths, it has to be the unnormalised inverse divided
  by the length, it must not write past the points of the transform, the two
  must leave the input alone, and the spectrum of a delta has to be flat.
* `kernel_wbtest.mbt` - 6 tests of the transform kernel itself: it has to
  reproduce the direct `O(n^2)` evaluation of the transform for 90 lengths
  and for both directions, the forward and the inverse transform have to undo
  each other at **every** valid length of the original, a transform must not
  depend on the transforms that ran before it, the plan of a length has to be
  built once and then reused, the factors of a length have to be pairwise
  coprime - which is the property that keeps the stages free of twiddle
  factors - and the composite butterflies of the radices `4, 8, 9, 16` have to
  reproduce the direct evaluation of the small transform.
* `twiddle_wbtest.mbt` - 4 tests of the twiddle table of the real valued
  transforms: the table has to hold the values of the recurrence of the
  original element by element and to the last bit, in both directions and for
  every valid length, the cache has to keep the two directions of a length
  apart, a table has to be built once and then reused, and a length that the
  cache dropped has to come back with the same values.  The comparison is
  element wise and not a comparison of the spectrum, because a spectrum can
  come out right while the individual factors are not the ones of the
  recurrence.  The last test walks every valid length in both directions, so
  that the cache reaches its budget and drops what it holds, and it checks the
  table of the largest length of all, which the first test leaves out for its
  size.
* `stockham_wbtest.mbt` - 1 test of the Stockham autosort of *The Stockham
  autosort*: it has to be the prime factor transform on **every** valid
  length of the table.
* `plan_wbtest.mbt` - 8 tests of the plan handle of *Kept plans*: a plan has
  to compute the transform that `FftComplex` of the same length computes, in
  both directions and through both entries, the normalised inverse has to be
  the one of `FftComplex`, a plan of its own may not charge the cache of the
  module, two plans of the same length have to be two workspaces, and a plan
  may carry nothing from one transform into the next.
* `window/window_wbtest.mbt` - 12 generated tests of the coefficients of the
  window subpackage, which are those of `numpy` and `scipy` at five lengths,
  symmetric and periodic, and `window/window_apply_wbtest.mbt` - 3 tests of the
  helpers that apply a window and of the separable window of an image.  The
  windows are the one part of the module that the original has no counterpart
  for, so their reference is `numpy` and not the Java oracle, see
  [`window/README.md`](window/README.md).
* `parity_wbtest.mbt` - 651 generated parity tests.  Every expectation in
  this file is the output of the **original Java bytecode**, captured by
  the oracle in `../tools/java/Oracle.java`; the port has to reproduce it
  within a relative tolerance of `1e-6`.
* `f32_wbtest.mbt` - 2 tests of the single precision path of *The single
  precision path*: it has to be the double precision transform on **every**
  valid length of the table, and the forward and the inverse transform of the
  path have to undo each other at every one of them.
* `examples/diffraction/diffraction_wbtest.mbt` - 4 tests of the
  crystallography example: the round trip of the three dimensional cell, the
  Patterson map (its origin peak is the sum of the squared weights, its pair
  peaks are the products of the weights, everything else is below `1e-4`),
  the phase retrieval recovering the structure one translation away, and the
  origin fixed recovering it in place.  See
  [`examples/README.md`](examples/README.md).
* `examples/denoise/denoise_wbtest.mbt` - 3 tests of the denoising example:
  the round trip of the image, the notch finding the interference in the
  spectrum without being told where it is, and the low-pass filter removing
  the noise the notch cannot see.
* `examples/modulation/modulation_wbtest.mbt` - 6 tests of the modulation
  example: the OFDM link, the two dimensional round trip of the
  delay-Doppler grid, the definition of a frame of the spectrogram, the chirp
  climbing from an early frame to a late one, the overlap sum of the squared
  window, and the synthesis rebuilding the signal.
* `examples/matching/matching_wbtest.mbt` - 6 tests of the matching example:
  the circular convolution against the direct one, the linear convolution
  after zero padding, the template matching, the phase correlation, the
  spectral derivative against the analytic one, and the recovered optical
  flow.

The parity cases cover

* the per dimension transforms `FFTMethods.realToComplex`,
  `FFTMethods.complexToComplex` and `FFTMethods.complexToReal`, in one,
  two and three dimensions and along different axes,
* the `edu.mines.jtk.dsp.FftComplex.complexToComplex`, the class that the
  `FftComplex` of the port mirrors, for eleven lengths and both directions:
  the original copies the input into the output before it transforms it and
  the port reads the input and writes the output, so these cases are the
  oracle of the entry point that the image API cases do not reach,
* the whole image transforms `FFT.realToComplex`,
  `FFT.complexToComplexForward`, `FFT.complexToComplexInverse`,
  `FFT.complexToReal` (both the in place and the padded variant) and
  `FFT.complexToRealUnpad`,
* the helpers `paddingIntervalCentered`, `unpaddingIntervalCentered` and
  the `dimensions*Fast` and `dimensions*Small` methods,
* the four length tables of the original for every length from 1 to 128,
  checked exactly,
* the sizes that a wrong choice of the transform length gets wrong: a 32
  samples wide image, whose spectrum has 17 and not 19 bins, and the odd
  length 5, which is padded to 6,
* the forward transform with a constant out of bounds strategy,
* **every length of the first dimension from 1 to 64** for the dimension
  helpers, for the per dimension transforms and for the whole image
  transforms.  This sweep is what makes the difference between the two
  length tables visible: the hand picked sizes of an earlier revision of
  this suite happened to agree between the two tables and could not tell
  them apart,
* the lengths that the original refuses, both the ones whose half length
  is no valid complex length and the ones whose extent the original cannot
  read without running out of the image.  The oracle records the failures
  of the original and the port has to reproduce them.

To regenerate the golden data and the parity tests:

```powershell
# 1. deterministic test inputs
python tools\gen_cases.py --out build\cases

# 2. lay the original bytecode out under its package path, so that the
#    oracle can be compiled
python tools\stage_classes.py

# 3. run the original Java classes and capture their output
javac -nowarn -encoding UTF-8 `
  -cp "build\classes;tools\lib\imglib2-6.1.0.jar;tools\lib\mines-jtk-20151125.jar" `
  -d build\oracle tools\java\Oracle.java
java -cp "build\oracle;build\classes;tools\lib\imglib2-6.1.0.jar;tools\lib\mines-jtk-20151125.jar" `
  Oracle build\cases\manifest.txt build\cases\java

# 4. turn the golden data into a MoonBit test
python tools\gen_parity.py --cases build\cases --out moonbit_fft\parity_wbtest.mbt

# 5. run the tests and refresh the published interface file
cd moonbit_fft ; moon fmt ; moon check --deny-warn ; moon test ; moon info
```

A fresh clone only needs the tracked files for `moon test`, because the
expectations of the parity tests are inlined in `parity_wbtest.mbt`.  The
steps above regenerate the golden data from the original bytecode and need a
JDK 11 in addition.

The numerical margin of the comparison can be measured with

```powershell
python tools\measure_deviation.py
```

It instruments the generated parity test, runs it and reports the largest
ratio between the observed deviation and the tolerance that the test
allows; the ratio is currently about `0.14`.

```powershell
python tools\measure_deviation.py --stockham
```

measures the same ratio with the Stockham autosort as the implementation of
the transform, on a copy of the module in `build/` - the tracked sources are
not touched.  It reports the same `0.142056`, see *The Stockham autosort*.

The cost of the single precision path is measured with

```powershell
python tools\measure_f32_layout.py
```

It separates the cost of the **layout** of that path from the cost of its
**precision**: it measures the double precision path on the same layout, on a
copy of the module in `build/`, and reports the two costs and the ratio of
them.  See *The single precision path* for what the three numbers mean and
for the figures of the measurement.

The golden data of the `JC2C` cases can be checked against a double
precision reference, which is what tells the forward transform of a case
from its inverse transform:

```powershell
python tools\check_jc2c.py
```

The largest deviation it reports is `2.3e-5` for the length 4095, whose
result has a magnitude of 139, so it is the rounding error of the single
precision accumulation of the original.  A case that held the wrong
direction would deviate by more than the magnitude of its result.

A green suite is only worth something if it can turn red.  The negative
control `../tools/negative_control.py` breaks the kernel of the transform on
purpose - for the constants of the stages, for the structure of the small
transform, for the twist of a stage, for the number of its butterflies, for
the plan cache, for the positions of the butterflies and for the dispatch of
the stages - and checks that the suite fails; it restores the file afterwards
and verifies its checksum.  It also runs a *stress* control in the other
direction: with a tiny plan cache budget the cache drops and rebuilds its
plans over and over again, and the suite has to stay green, because that is
not a defect but a different memory budget.

```powershell
python tools\negative_control.py
```

The model of the algorithm, in Python, is a second, independent check of the
same thing: `../tools/verify_goodthomas.py` evaluates the prime factor
transform in Python and compares it with `numpy.fft` for every valid length of
the original.

```powershell
python tools\verify_goodthomas.py
```

### QA with the moonx tools

Three QA tools of the MoonBit ecosystem were run against the module with
`moonx 0.1.20261126` on 2026-12-06:

```powershell
moonx riantr/moonbit_static_analysis@latest
moonx riantr/LunaFlow@latest
moonx riantr/LunaShield@latest .
```

* `moonbit_static_analysis` scanned 51 files and found **no defects** in any
  of them.  The only output are `MSA-001` structural notices, which report
  that `if` expressions and anonymous function literals are outside the
  subset the frontend analyses - they are read but not analysed - and they
  are limits of the analyzer, not defects of the sources.
* `LunaFlow` traced 41 files and 1 926 functions and reported **no dead
  code, no unreachable code and no infinite loop**.  Its taint analysis
  takes the parameters of the entry function as sources and array-index
  expressions and allocation sizes as sinks - "the observed propagation,
  not a may-analysis over all inputs", as its own documentation puts it -
  so every function of a numeric library that indexes an array by its
  parameter reports `TAINT-INDEX` by construction.  In this module those
  hits are the kernels of the transform, the per-dimension methods and the
  examples, whose indices are in bounds by construction and whose entry
  points validate their extents.  `Interval::dimension`, a public reader
  that indexes by its parameter, was hardened regardless: it now aborts
  with a message on an out-of-range dimension instead of indexing out of
  bounds, and the guard covers both arrays of the interval.  The reports
  and the per-package traces are written to `_build/qa/lunaflow/`, which is
  not tracked.
* `LunaShield` scanned the same 41 files with **0 findings and 0 warnings**
  across all severities.

## License

MIT, see [`../LICENSE`](../LICENSE).

The original project, `imglib2-algorithm-fft`, is BSD 2-Clause, and the kernel
library it is built on, `edu.mines.jtk.dsp`, is Apache-2.0 since 2015.  The
MoonBit port reimplements the algorithm of the original from the disassembly
and the decompilation of its bytecode, and the module manifest in
[`moon.mod`](moon.mod) declares the same MIT license.
