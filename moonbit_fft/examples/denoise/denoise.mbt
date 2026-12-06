///|
/// Frequency-domain filtering and denoising of industrial and medical
/// images.
///
/// A radiograph or a tomogram is degraded by two different things, and the
/// transform tells them apart because they live in different places of the
/// spectrum:
///
/// * **periodic interference** - ring artefacts of a detector, mains hum, the
///   stripe pattern of a scanner - concentrates its energy in a few bins, so a
///   **notch** that zeroes those bins removes it without touching the rest of
///   the image;
/// * **broadband noise** spreads over the whole spectrum while the image
///   itself is smooth, so a **low-pass** that keeps the low frequencies
///   removes most of the noise at the price of a little sharpness.
///
/// The example degrades a smooth phantom with both, takes the forward
/// transform of the degraded image, finds the interference in the spectrum
/// instead of being told where it is, applies the two filters and takes the
/// inverse transform after each of them.  The error against the clean phantom
/// is printed for every stage.
///
/// ```
/// moon -C moonbit_fft run --release --target native ./examples/denoise
/// ```

///|
/// Two times pi.
let two_pi : Double = 6.283185307179586

///|
/// The cutoff of the low-pass filter, in cycles per sample.
let cutoff : Double = 0.08

///|
/// The number of cycles of the interference over the height of the image.
let interference_cycles : Int32 = 3

///|
/// The amplitude of the interference and the standard deviation of the noise.
let interference_amplitude : Double = 0.3

///|
let noise_sigma : Double = 0.15

///|
/// The square root of a non negative number.
fn root(x : Double) -> Double {
  @math.pow(x, 0.5)
}

///|
/// The next state of a linear congruential generator and a number of
/// `[0, 1)` derived from it, so that the example is deterministic.
fn lcg_next(state : Int64) -> (Int64, Double) {
  let next = (state * 1103515245L + 12345L) % 2147483648L
  (next, (next % 1000003L).to_double() / 1000003.0)
}

///|
/// One blob of the phantom: a Gaussian of the given weight, width and centre,
/// in the coordinates of the image.
fn blob(
  x : Double,
  y : Double,
  cx : Double,
  cy : Double,
  width : Double,
  weight : Double,
) -> Double {
  let dx = x - cx
  let dy = y - cy
  weight * @math.exp(-(dx * dx + dy * dy) / (2.0 * width * width))
}

///|
/// The clean image: three smooth blobs, the kind of structure a low-pass
/// filter can keep.
fn phantom(w : Int32, h : Int32) -> Array[Float] {
  let out = Array::Array(capacity=w * h)
  let mut y = 0
  while y < h {
    let mut x = 0
    while x < w {
      let fx = x.to_double() / w.to_double()
      let fy = y.to_double() / h.to_double()
      let mut value = 0.0
      value = value + blob(fx, fy, 0.35, 0.5, 0.08, 1.0)
      value = value + blob(fx, fy, 0.7, 0.4, 0.06, 0.6)
      value = value + blob(fx, fy, 0.55, 0.75, 0.05, 0.8)
      out.push(Float::from_double(value))
      x = x + 1
    }
    y = y + 1
  }
  out
}

///|
/// The degraded image: the clean one plus Gaussian noise of `noise_sigma` and
/// a periodic interference of `interference_cycles` cycles over the height.
///
/// Twelve uniform deviates make a normal one of variance one, which is enough
/// for a noise that only has to be white.
fn degraded(clean : Array[Float], w : Int32, h : Int32) -> Array[Float] {
  let out = Array::Array(capacity=clean.length())
  let mut state = 20261121L
  let mut y = 0
  while y < h {
    let mut x = 0
    while x < w {
      let mut sum = 0.0
      let mut k = 0
      while k < 12 {
        let (next, u) = lcg_next(state)
        state = next
        sum = sum + u
        k = k + 1
      }
      let noise = (sum - 6.0) * noise_sigma
      let stripe = interference_amplitude *
        @math.sin(
          two_pi *
          interference_cycles.to_double() *
          y.to_double() /
          h.to_double(),
        )
      out.push(
        Float::from_double(clean[y * w + x].to_double() + noise + stripe),
      )
      x = x + 1
    }
    y = y + 1
  }
  out
}

///|
/// The root mean square error of two images.
fn rmse(a : Array[Float], b : Array[Float]) -> Double {
  let mut sum = 0.0
  let mut i = 0
  while i < a.length() {
    let d = a[i].to_double() - b[i].to_double()
    sum = sum + d * d
    i = i + 1
  }
  root(sum / a.length().to_double())
}

///|
/// A copy of a complex image: the transforms of the library work in place,
/// so every step of the example starts from a copy.
fn copy_of(img : @moonbit_fft.ComplexImage) -> @moonbit_fft.ComplexImage {
  @moonbit_fft.ComplexImage::from_data(img.dims.copy(), img.data.copy())
}

///|
/// The dimensions of the real image a spectrum belongs to: the first
/// dimension of a real-to-complex spectrum holds `w / 2 + 1` bins and the
/// other dimensions are the dimensions of the image itself.
fn image_dims(spec : @moonbit_fft.ComplexImage) -> (Int32, Int32) {
  (2 * (spec.dims[0] - 1), spec.dims[1])
}

///|
/// The frequency of a bin of the spectrum, in cycles per sample along the two
/// dimensions.  The second dimension wraps, so its negative frequencies are
/// the upper half of the bins.
fn frequency_of(
  spec : @moonbit_fft.ComplexImage,
  k : Int32,
  j : Int32,
) -> (Double, Double) {
  let (w, h) = image_dims(spec)
  let fx = k.to_double() / w.to_double()
  let wrapped = if j <= h / 2 { j } else { j - h }
  (fx, wrapped.to_double() / h.to_double())
}

///|
/// The magnitude of a bin of the spectrum.
fn magnitude_at(
  spec : @moonbit_fft.ComplexImage,
  k : Int32,
  j : Int32,
) -> Double {
  let i = k + j * spec.dims[0]
  let re = spec.data[2 * i].to_double()
  let im = spec.data[2 * i + 1].to_double()
  root(re * re + im * im)
}

///|
/// The bin of the largest magnitude among the bins whose frequency is above
/// `threshold`: the way a filter finds the interference without being told
/// where it is.
fn strongest_bin(
  spec : @moonbit_fft.ComplexImage,
  threshold : Double,
) -> (Int32, Int32) {
  let cw = spec.dims[0]
  let ch = spec.dims[1]
  let mut best_k = 0
  let mut best_j = 0
  let mut best = 0.0
  let mut j = 0
  while j < ch {
    let mut k = 0
    while k < cw {
      let (fx, fy) = frequency_of(spec, k, j)
      if fx * fx + fy * fy > threshold * threshold {
        let value = magnitude_at(spec, k, j)
        if value > best {
          best = value
          best_k = k
          best_j = j
        }
      }
      k = k + 1
    }
    j = j + 1
  }
  (best_k, best_j)
}

///|
/// The notch filter: it zeroes a bin of the spectrum and the mirror image of
/// it.
///
/// A real image has a Hermitian spectrum, and the first dimension of a
/// real-to-complex spectrum holds only the bins `0 .. w / 2`.  The mirror of
/// the bin `(k, j)` is `(-k, -j)`, which is implied by the half spectrum
/// unless `k` is zero or the Nyquist bin; in those two cases the mirror is
/// the stored bin `(k, ch - j)` and has to be zeroed as well.
fn notch(spec : @moonbit_fft.ComplexImage, k : Int32, j : Int32) -> Unit {
  let cw = spec.dims[0]
  let ch = spec.dims[1]
  let i = k + j * cw
  spec.data[2 * i] = Float::from_int(0)
  spec.data[2 * i + 1] = Float::from_int(0)
  if k == 0 || k == cw - 1 {
    let mirror = k + (ch - j) % ch * cw
    spec.data[2 * mirror] = Float::from_int(0)
    spec.data[2 * mirror + 1] = Float::from_int(0)
  }
}

///|
/// The low-pass filter: a Gaussian of the given cutoff, in cycles per sample,
/// applied to every bin of the spectrum.
fn low_pass(spec : @moonbit_fft.ComplexImage, limit : Double) -> Unit {
  let cw = spec.dims[0]
  let ch = spec.dims[1]
  let mut j = 0
  while j < ch {
    let mut k = 0
    while k < cw {
      let (fx, fy) = frequency_of(spec, k, j)
      let gain = @math.exp(-(fx * fx + fy * fy) / (2.0 * limit * limit))
      let i = k + j * cw
      spec.data[2 * i] = Float::from_double(spec.data[2 * i].to_double() * gain)
      spec.data[2 * i + 1] = Float::from_double(
        spec.data[2 * i + 1].to_double() * gain,
      )
      k = k + 1
    }
    j = j + 1
  }
}

///|
/// The two transforms of the example: the forward transform of a real image
/// and the inverse transform of its spectrum, both over every dimension.
fn spectrum_of(
  image : Array[Float],
  w : Int32,
  h : Int32,
) -> @moonbit_fft.ComplexImage {
  @moonbit_fft.fft_real_to_complex(
    @moonbit_fft.RealImage::from_data([w, h], image),
  )
}

///|
fn image_of(spec : @moonbit_fft.ComplexImage) -> Array[Float] {
  @moonbit_fft.fft_complex_to_real(spec).data
}
