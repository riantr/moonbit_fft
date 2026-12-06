///|
/// The double precision value of pi, identical to Java's `Math.PI`.
/// Two times pi.
let two_pi : Double = 6.283185307179586

///|
/// Checks that a transform direction is either `-1` (forward) or `1`
/// (inverse).
fn check_sign(sign : Int32) -> Unit {
  if sign != 1 && sign != -1 {
    abort("FFT direction must be 1 or -1")
  }
}

///|
/// In-place discrete Fourier transform of `n` complex points stored as
/// interleaved `(real, imaginary)` pairs in `c`.
///
/// `sign` selects the direction: `-1` computes the forward transform
/// `X[k] = sum_j x[j] * exp(-2*pi*i*j*k/n)`, `1` computes the *unnormalised*
/// inverse `X[k] = sum_j x[j] * exp(+2*pi*i*j*k/n)`.  This matches the
/// convention of `edu.mines.jtk.dsp.FftComplex`, where the inverse transform
/// does not divide by `n`.
///
/// The transform is the prime factor algorithm of `mixed_radix.mbt`, which is
/// the algorithm of the Java original itself and `O(n log n)` for every valid
/// length.  The plan of the length holds the work buffers, they are built
/// once and then reused; the roots of unity of the stages are literals in the
/// butterflies of `kernels.mbt`.
fn dft_inplace(sign : Int32, n : Int32, c : Array[Float]) -> Unit {
  dft_from_to(sign, n, c, c)
}

///|
/// The transform of the `n` complex points of `src` into the complex points
/// of `dst`.
///
/// `src` and `dst` may be the same array: the input is read completely
/// before the output is written, so the transform of an array in place is
/// the transform of that array into itself.
///
/// The transform is the prime factor algorithm of `mixed_radix.mbt`, which
/// is the algorithm of the Java original itself and `O(n log n)` for every
/// valid length.  The plan of the length holds the work buffers, they are
/// built once and then reused; the roots of unity of the stages are literals
/// in the butterflies of `kernels.mbt`.
///
/// The Java original evaluates the transform in single precision with the
/// prime factor kernel of `Pfacc`.  The port accumulates in double precision
/// and rounds the result back to single precision, so the difference to the
/// original is dominated by the rounding error of the original instead of by
/// the error of the port.
fn dft_from_to(
  sign : Int32,
  n : Int32,
  src : Array[Float],
  dst : Array[Float],
) -> Unit {
  if n <= 1 {
    // The transform of a single point is the point itself.  The transform of
    // nothing is nothing.
    if n == 1 {
      dst[0] = src[0]
      dst[1] = src[1]
    }
    return
  }
  dft_from_to_plan(sign, plan_for(n), src, dst)
}

///|
/// The transform of the `n` complex points of `src` into `dst` with a plan
/// that owns the workspace.
///
/// The length of the plan has to be at least `2`: the transform of one point
/// and the transform of nothing are handled by the caller.
fn dft_from_to_plan(
  sign : Int32,
  plan : FftPlan,
  src : Array[Float],
  dst : Array[Float],
) -> Unit {
  let n = plan.n
  // The working buffer belongs to the plan, a transform does not allocate.
  let re = plan.buf_re
  let im = plan.buf_im
  // The inverse transform is the conjugate of the forward transform of the
  // conjugated input, so only the forward transform is implemented.
  let inverse = sign > 0
  // The prime factor algorithm works in the natural order of the samples, so
  // there is no permutation to apply.
  let mut j = 0
  while j < n {
    let vr = src[2 * j].to_double()
    let vi = src[2 * j + 1].to_double()
    re[j] = vr
    im[j] = if inverse { -vi } else { vi }
    j = j + 1
  }
  dft_plan(plan, re, im)
  // Write the spectrum back, it is in the natural order.
  j = 0
  while j < n {
    let vr = re[j]
    let vi = im[j]
    dst[2 * j] = Float::from_double(vr)
    dst[2 * j + 1] = Float::from_double(if inverse { -vi } else { vi })
    j = j + 1
  }
}

///|
/// The transform of the `nfft` real samples of `rx` into the `nfft / 2`
/// complex points of `dst`, with the packing of the real transform.
///
/// The real samples are packed into complex points the way the original
/// packs them: the sample `2 * j` is the real part of the point `j` and the
/// sample `2 * j + 1` is its imaginary part, and the whole signal is scaled
/// by one half.
///
/// The packing happens while the samples are copied into the working buffer
/// of the plan, so the scaled copy of the samples does not have to exist:
/// the copy of the samples and the copy of the complex points into the
/// working buffer are one pass instead of two.
fn dft_from_scaled_reals(
  sign : Int32,
  plan : FftPlan,
  rx : Array[Float],
  dst : Array[Float],
) -> Unit {
  let n = plan.n
  let re = plan.buf_re
  let im = plan.buf_im
  let inverse = sign > 0
  let half = Float::from_double(0.5)
  let mut j = 0
  while j < n {
    let vr = (half * rx[2 * j]).to_double()
    let vi = (half * rx[2 * j + 1]).to_double()
    re[j] = vr
    im[j] = if inverse { -vi } else { vi }
    j = j + 1
  }
  dft_plan(plan, re, im)
  j = 0
  while j < n {
    let vr = re[j]
    let vi = im[j]
    dst[2 * j] = Float::from_double(vr)
    dst[2 * j + 1] = Float::from_double(if inverse { -vi } else { vi })
    j = j + 1
  }
}

///|
/// Complex-to-complex FFT of a fixed length.
///
/// Mirrors `edu.mines.jtk.dsp.FftComplex`.
pub struct FftComplex {
  n : Int32
  priv single : Bool
}

///|
/// Creates a complex FFT of length `n`.
///
/// `n` must be a valid FFT length, see `nfft_valid`.
pub fn FftComplex::new(n : Int32) -> FftComplex {
  if !nfft_valid(n) {
    abort("FftComplex: " + n.to_string() + " is not a valid FFT length")
  }
  { n, single: false, }
}

///|
/// Creates a complex FFT of length `n` that computes the transform in single
/// precision.
///
/// The transform is the same transform as the one of `FftComplex::new`, and it
/// is computed in single precision: the accumulation of the stages is single
/// precision, and the spectrum comes out of it in single precision.  The
/// precision contract of the path is in the README of the module; the short
/// version is that it trades the accuracy of the double precision path for
/// the layout that a vector unit can read, and that the double precision path
/// is the one that reproduces the Java original.
///
/// This is an **opt in**: every other entry of the module keeps the double
/// precision behaviour.
///
/// `n` must be a valid FFT length, see `nfft_valid`.
pub fn FftComplex::new_f32(n : Int32) -> FftComplex {
  if !nfft_valid(n) {
    abort(
      "FftComplex::new_f32: " + n.to_string() + " is not a valid FFT length",
    )
  }
  { n, single: true, }
}

///|
/// The length of the transform.
pub fn FftComplex::nfft(self : FftComplex) -> Int32 {
  self.n
}

///|
/// Transforms the `n` complex points of `cx` into `cy`.
///
/// Both arrays hold interleaved `(real, imaginary)` pairs and must have at
/// least `2 * n` entries.  `sign` is `-1` for the forward and `1` for the
/// unnormalised inverse transform.
pub fn FftComplex::complex_to_complex(
  self : FftComplex,
  sign : Int32,
  cx : Array[Float],
  cy : Array[Float],
) -> Unit {
  check_sign(sign)
  let n = self.n
  if cx.length() < 2 * n || cy.length() < 2 * n {
    abort("FftComplex: array too short")
  }
  // The transform reads the input of `cx` and writes the spectrum into `cy`,
  // so the input does not have to be copied into the output first.
  if self.single {
    dft_from_to_f32(sign, plan_for32(n), cx, cy)
  } else {
    dft_from_to(sign, n, cx, cy)
  }
}

///|
/// Transforms the `n` complex points of `cx` into the **normalised** inverse
/// transform in `cy`, so that the inverse undoes a forward transform of the
/// same length.
///
/// This is the `ifft` of FFTW.jl: the unnormalised inverse transform divided
/// by `n`.  The Java original has no such function - its inverse is never
/// scaled - so `complex_to_complex(1, ...)` is the `bfft` of FFTW.jl and this
/// one is its `ifft`.  The two agree up to the factor `n`.
pub fn FftComplex::ifft(
  self : FftComplex,
  cx : Array[Float],
  cy : Array[Float],
) -> Unit {
  self.complex_to_complex(1, cx, cy)
  // The transform has already written `2 * n` values into `cy`, and `cy` may
  // be longer than that, so only that prefix is scaled.
  let n = self.n
  let divisor = Float::from_int(n)
  let mut i = 0
  while i < 2 * n {
    cy[i] = cy[i] / divisor
    i = i + 1
  }
}

///|
/// Real-to-complex and complex-to-real FFT of a fixed length.
///
/// Mirrors `edu.mines.jtk.dsp.FftReal`.
pub struct FftReal {
  nfft : Int32
}

///|
/// Creates a real FFT of length `nfft`.
///
/// `nfft` must be even and `nfft / 2` must be a valid FFT length.
pub fn FftReal::new(nfft : Int32) -> FftReal {
  if nfft % 2 != 0 || !nfft_valid(nfft / 2) {
    abort("FftReal: " + nfft.to_string() + " is not a valid FFT length")
  }
  { nfft, }
}

///|
/// The length of the transform.
pub fn FftReal::nfft(self : FftReal) -> Int32 {
  self.nfft
}

///|
/// Transforms the `nfft` real samples of `rx` into the `nfft / 2 + 1`
/// complex spectrum of `cy`.
///
/// `cy` holds interleaved `(real, imaginary)` pairs and must have at least
/// `nfft + 2` entries.  `sign` is `-1` for the forward transform.
pub fn FftReal::real_to_complex(
  self : FftReal,
  sign : Int32,
  rx : Array[Float],
  cy : Array[Float],
) -> Unit {
  check_sign(sign)
  let nfft = self.nfft
  if rx.length() < nfft || cy.length() < nfft + 2 {
    abort("FftReal: array too short")
  }
  // The samples are packed into the complex points while they are copied
  // into the working buffer of the plan, so the scaled copy of the samples
  // does not have to exist.
  dft_from_scaled_reals(sign, plan_for(nfft / 2), rx, cy)
  // The first and the last bin of the spectrum are not covered by the
  // rotation below, they are computed from the DC bin of the half length
  // transform instead.  Both of them are real.
  let two = Float::from_double(2.0)
  cy[nfft] = two * (cy[0] - cy[1])
  cy[0] = two * (cy[0] + cy[1])
  cy[nfft + 1] = Float::from_int(0)
  cy[1] = Float::from_int(0)
  // rotation of the conjugate symmetric spectrum; the twiddle factors are
  // read from the table of the length, they are the values of the recurrence
  // of the original, so the spectrum is the same
  let twiddles = twiddles_for(nfft, sign)
  let ta = twiddles.a
  let tb = twiddles.b
  let mut k = 2
  let mut m = nfft - 2
  let mut j = 0
  while k <= m {
    let a = ta[j]
    let b = tb[j]
    let r1 = cy[k] + cy[m]
    let i1 = cy[k + 1] + cy[m + 1]
    let r2 = cy[k] - cy[m]
    let i2 = cy[k + 1] - cy[m + 1]
    let t23 = Float::from_double(b * r2.to_double() + a * i1.to_double())
    let t24 = Float::from_double(b * i1.to_double() - a * r2.to_double())
    cy[k] = r1 + t23
    cy[k + 1] = t24 + i2
    cy[m] = r1 - t23
    cy[m + 1] = t24 - i2
    j = j + 1
    k = k + 2
    m = m - 2
  }
}

///|
/// Transforms the `nfft / 2 + 1` complex spectrum of `cx` back into the
/// `nfft` real samples of `ry`.
///
/// `cx` holds interleaved `(real, imaginary)` pairs and must have at least
/// `nfft + 2` entries, `ry` must have at least `nfft` entries.  `sign` is `1`
/// for the inverse transform; the result is *not* divided by `nfft`.
pub fn FftReal::complex_to_real(
  self : FftReal,
  sign : Int32,
  cx : Array[Float],
  ry : Array[Float],
) -> Unit {
  check_sign(sign)
  let nfft = self.nfft
  if cx.length() < nfft + 2 || ry.length() < nfft {
    abort("FftReal: array too short")
  }
  // The rotation below reads the spectrum in `cx` and writes the rotated
  // spectrum into `ry`, so the spectrum does not have to be copied into `ry`
  // before the rotation.
  ry[1] = cx[0] - cx[nfft]
  ry[0] = cx[0] + cx[nfft]
  // rotation of the conjugate symmetric spectrum; the twiddle factors are
  // read from the table of the length, they are the values of the recurrence
  // of the original, so the spectrum is the same
  let twiddles = twiddles_for(nfft, -sign)
  let ta = twiddles.a
  let tb = twiddles.b
  let mut k = 2
  let mut m = nfft - 2
  let mut j = 0
  while k <= m {
    let a = ta[j]
    let b = tb[j]
    let r1 = cx[k] + cx[m]
    let i1 = cx[k + 1] + cx[m + 1]
    let r2 = cx[k] - cx[m]
    let i2 = cx[k + 1] - cx[m + 1]
    let t22 = Float::from_double(b * r2.to_double() - a * i1.to_double())
    let t23 = Float::from_double(b * i1.to_double() + a * r2.to_double())
    ry[k] = r1 + t22
    ry[k + 1] = t23 + i2
    ry[m] = r1 - t22
    ry[m + 1] = t23 - i2
    j = j + 1
    k = k + 2
    m = m - 2
  }
  dft_inplace(sign, nfft / 2, ry)
}
