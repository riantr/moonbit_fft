# Examples

Four worked applications of `riantr/moonbit_fft`, one for each family of
scenarios the transform is used in.  Every example is an **executable
package** of the module: it computes something and prints what it computed,
and it also carries white box tests (`*_wbtest.mbt`), so `moon test` runs them
and asserts the invariants they rest on.  Every example demonstrates **both**
directions of the transform - the forward one and the inverse one - and prints
the error of a round trip or the difference against a direct computation, so a
green run of an example is visible on its own output.

Run one from the directory of the module:

```powershell
moon -C moonbit_fft run --release --target native ./examples/diffraction
moon -C moonbit_fft run --release --target native ./examples/denoise
moon -C moonbit_fft run --release --target native ./examples/modulation
moon -C moonbit_fft run --release --target native ./examples/matching
```

or from inside `moonbit_fft/` with `moon run --release --target native
./examples/<name>`.

Run their tests together with the rest of the suite:

```powershell
moon -C moonbit_fft test --release --target native
```

They are ordinary packages of the module, so they run on every backend that the
library does.

## `diffraction` - multi-dimensional spectra and crystallographic diffraction

`examples/diffraction/diffraction.mbt` models a small crystal as a 24 x 24 x 24
cell of three atoms, and does what a crystallographer does with the transform:

* the **forward** three dimensional transform of the electron density gives the
  **structure factors** - the complex amplitudes of the scattered waves;
* their magnitudes are the **amplitudes** a diffraction experiment measures,
  and their squares the **intensities** it records;
* the inverse transform squares them into the **Patterson map**, whose peaks
  are the interatomic vectors, without ever knowing a phase.

The example then takes the amplitudes alone and runs a **phase retrieval** -
the inverse transform of the amplitudes with the measured phases replaced by
the phases of the current estimate, and a support that keeps the estimate
inside the cell - and shows the ambiguity that the transform alone cannot
remove: without an origin convention the solved structure sits one voxel away
from the true one, because a crystal is translation invariant.  Fixing the
origin on the heaviest atom removes the ambiguity, and the correlation with
the true density reaches `0.999999999999` (the values in `main.mbt` are those
of the run).

Key functions: `forward`/`inverse` (the whole image transforms),
`make_density`, `structure_factors`, `amplitudes`, `intensities`, `patterson`,
`patterson_peaks`, `strongest`, `phase_retrieval`, `correlation`.

| test | asserts |
| --- | --- |
| the two directions of the transform of the cell are inverse to each other | the round trip is exact to `1e-5` |
| the Patterson map peaks at the origin and at the vectors between the atoms | the origin peak is `2` (the sum of the squared weights), every pair peak is the product of the two weights (`0.8`), and everything else is below `1e-4` (the run shows `3e-8`) |
| the phase retrieval recovers the structure one translation away | every atom comes back at its weight, all of them moved by one common translation |
| the phase retrieval recovers the atoms when the origin is fixed | the correlation with the true density is above `0.9` (the run reaches `0.999999999999`) |

## `denoise` - frequency domain filtering and denoising

`examples/denoise/denoise.mbt` takes a smooth phantom of a medical or
industrial image, degrades it with a periodic interference and Gaussian noise,
and separates the two degradations **in the spectrum**:

* the periodic interference (a ring artefact, mains hum, a stripe pattern)
  concentrates in a few bins, which the example **finds** instead of being told
  where they are, and a **notch** removes them;
* the broadband noise spreads over the whole spectrum while the image is
  smooth, so a **low pass** removes most of it at the price of a little
  sharpness;
* the forward transform of the degraded image and the inverse transform after
  each filter are the two directions of the transforms in action; the root
  mean square error against the clean image is printed after every stage.

The numbers of the run (`main.mbt`): the degradation is `0.2599`, the notch
alone brings it to `0.1534`, and the notch plus the low pass to `0.0375` - both
filters together remove `86 %` of the error.

Key functions: `phantom`, `degraded`, `strongest_bin`, `notch`, `low_pass`,
`spectrum_of`, `image_of`, `rmse`.

| test | asserts |
| --- | --- |
| the two directions reproduce the image | the round trip of the clean image is exact to `1e-5` |
| the notch finds the interference and removes it | the strongest bin beyond the image itself is the interference bin, and the notch shrinks the error |
| the low pass removes what the notch cannot see | the two filters leave less than half of the degraded error |

## `modulation` - multi-dimensional modulation analysis

`examples/modulation/modulation.mbt` treats a modulation as a transform whose
**direction is the direction of the link**: the transmitter takes the
**inverse** transform of the symbols, the receiver the **forward** transform of
what arrives.

* an **OFDM link** - four phase shift keying symbols of 60 subcarriers, one
  symbol time at a time; the inverse transform of the subcarriers is the
  transmitted signal, the forward transform of the received signal recovers
  the symbols (to `0`, in the run);
* a **delay-Doppler grid** - the same symbols as a 60 x 8 complex image,
  transformed along both dimensions, which is the two dimensional modulation
  of a link that spreads in delay and Doppler; the round trip is exact;
* a **spectrogram** - a tone plus a chirp cut into 120 sample frames a quarter
  of a frame apart, every frame windowed with a periodic Hann and transformed
  (the analysis), and transformed back and overlap-added with the squared
  window normalised (the synthesis).  The synthesis rebuilds the signal to
  `1.2e-7`, which is single precision rounding, and the chirp visibly climbs
  from bin `10` to bin `26` over the frames.

Key functions: `qpsk`, `carriers_of`, `transmit`, `receive`,
`resource_grid`, `stft`, `istft`, `peak_bin`.

| test | asserts |
| --- | --- |
| the link recovers the transmitted symbols | the receiver reproduces the transmitter to `1e-5` |
| the two dimensional modulation is undone by its demodulation | the round trip of the delay-Doppler grid is exact |
| a frame is the transform of its windowed samples | the STFT is the definition it should be |
| the chirp moves up the frames | the late frame peaks at a higher bin than the early one |
| the squared window adds up to a constant | the overlap sums give the same total at every sample |
| the synthesis rebuilds the signal | the ISTFT reproduces the signal to `1e-5` |

## `matching` - convolution, correlation matching and optical flow

`examples/matching/matching.mbt` covers the three things an image transform is
asked for besides filtering:

* **convolution** - the product of two spectra is the convolution of the two
  images, at the same cost whatever the kernel.  The transform convolves
  **circularly**, so the example zero pads to a valid transform size, and
  prints both: the circular result and the linear result each agree with the
  same convolution computed one sample at a time to `1.2e-7`;
* **cross-correlation matching** - the spectrum of a frame multiplied by the
  **conjugate** of the spectrum of a template, transformed back, peaks where
  the template sits.  The frame has a gain, an offset and noise; the template
  is a 9 x 9 window with a single alternating marker, and the correlation
  peaks exactly on it;
* **optical flow** - the flow equation `Ix u + Iy v + It = 0` is solved by
  least squares over a window.  The derivatives are taken **in the frequency
  domain** (each bin multiplied by `i 2 pi f`), the five coefficients of the
  normal equations are windowed with box windows, and the flow is the pair
  `(u, v)` that minimises the equation.  The example moves a periodic texture
  by a known smooth field, recovers the field to `0.020` samples mean absolute
  error, and the field it recovers makes the flow equation thirty times
  smaller than no field at all.

Key functions: `convolve`, `convolve_linear`, `correlate`,
`phase_correlation`, `spectral_derivative`, `optical_flow`.

| test | asserts |
| --- | --- |
| the convolution of the transforms is the convolution of the samples | the two agree to `1e-5` |
| zero padding turns the circular convolution into the linear one | the result has the padded size and agrees with the direct linear convolution |
| the correlation finds where the template sits | the peak is the true position, and it is at least twice as large as anything else |
| the phase correlation recovers the shift | the shift of the frame moved by `(7, -4)` is read back exactly |
| the derivative of the frequency domain is the derivative of the texture | the spectral derivative matches the analytic one to `1e-4` |
| the optical flow recovers the field | the error is below `0.05` samples, and the equation is much smaller than without a field |

## What the examples are not

They are deliberately small: a few hundred lines each, sizes chosen so that
everything runs in well under a second, deterministic pseudo random generators
instead of a random source, and every number printed or asserted is the output
of the run.  They are not a substitute for the parity suite against the
original Java bytecode; they are the scenarios the parity suite cannot reach,
because it is a comparison of numbers and not of uses.
