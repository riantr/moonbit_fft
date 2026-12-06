///|
/// Image convolution, cross-correlation matching and optical flow.
///
/// Three things an image transform is asked for besides filtering:
///
/// * **convolution** - the product of two spectra, transformed back, is the
///   convolution of the two images, which costs the same whatever the size of
///   the kernel.  The transform convolves circularly, and zero padding turns
///   that into the linear convolution;
/// * **cross-correlation matching** - the same product with the conjugate of
///   one of the spectra is the correlation, whose peak is the place where a
///   template sits in a frame.  Normalised to unit magnitude it becomes the
///   phase correlation, whose peak is the shift between two frames and which
///   does not care about a gain or an offset;
/// * **optical flow** - the flow equation `Ix u + Iy v + It = 0` is solved by
///   least squares over a window.  The five coefficients of the normal
///   equations are products of the fields of the equation and the windows are
///   convolutions, so the solve is done in the frequency domain.
///
/// ```
/// moon -C moonbit_fft run --release --target native ./examples/matching
/// ```

///|
/// Two times pi.
let two_pi : Double = 6.283185307179586

///|
/// The size of the images of the example: the width is a valid length of a
/// real transform and the height a valid length of a complex one.
let width : Int32 = 60

///|
let height : Int32 = 48

///|
/// The shift of the second frame of the matching against the reference: seven
/// samples to the right and four up.
let shift_x : Int32 = 7

///|
let shift_y : Int32 = -4

///|
/// The size of the template of the matching and the place it is cut from.
let template_width : Int32 = 9

///|
let template_height : Int32 = 9

///|
let template_x : Int32 = 18

///|
let template_y : Int32 = 8

///|
/// The radius of the box window of the optical flow, in samples.
let window_radius : Int32 = 3

///|
/// The damping of the two by two system of the optical flow, which keeps the
/// solve finite where a window holds no texture at all.
let damping : Double = 1.0e-3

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
/// One blob of the reference image: a Gaussian of the given weight, spread and
/// centre, in samples.
fn blob(
  x : Double,
  y : Double,
  cx : Double,
  cy : Double,
  spread : Double,
  weight : Double,
) -> Double {
  let dx = x - cx
  let dy = y - cy
  weight * @math.exp(-(dx * dx + dy * dy) / (2.0 * spread * spread))
}

///|
/// Whether the sample belongs to the marker: a three by three block, the one
/// structure the blobs do not have, so that the template has a single match.
fn marker(x : Int32, y : Int32) -> Bool {
  let mx = x - 21
  let my = y - 11
  mx >= 0 && mx <= 2 && my >= 0 && my <= 2
}

///|
/// The value the marker adds to a sample: bright and dark in turn.
///
/// The correlation of a template is a plain sum of products, so a smooth blob
/// under the window weighs as much as the marker itself unless the marker
/// alternates, which makes the sum of its products with a smooth background
/// vanish.
fn marker_value(x : Int32, y : Int32) -> Double {
  if (x + y) % 2 == 0 {
    2.0
  } else {
    -2.0
  }
}

///|
/// The reference image: three blobs and the marker.
fn reference() -> Array[Float] {
  let out = Array::Array(capacity=width * height)
  let mut y = 0
  while y < height {
    let mut x = 0
    while x < width {
      let fx = x.to_double()
      let fy = y.to_double()
      let mut value = 0.0
      value = value + blob(fx, fy, 14.0, 30.0, 7.0, 1.0)
      value = value + blob(fx, fy, 38.0, 14.0, 5.0, 0.7)
      value = value + blob(fx, fy, 46.0, 36.0, 9.0, 0.8)
      if marker(x, y) {
        value = value + marker_value(x, y)
      }
      out.push(Float::from_double(value))
      x = x + 1
    }
    y = y + 1
  }
  out
}

///|
/// The second frame of the matching: the reference moved by the shift, with a
/// gain, an offset and a little noise, which is what a matching has to
/// survive.  The move wraps around the edges.
fn moved() -> Array[Float] {
  let source = reference()
  let out = Array::Array(capacity=width * height)
  let mut state = 20261128L
  let mut y = 0
  while y < height {
    let mut x = 0
    while x < width {
      let sx = (x - shift_x + width) % width
      let sy = (y - shift_y + height) % height
      let mut sum = 0.0
      let mut k = 0
      while k < 12 {
        let (next, u) = lcg_next(state)
        state = next
        sum = sum + u
        k = k + 1
      }
      let noise = (sum - 6.0) * 0.02
      out.push(
        Float::from_double(
          1.2 * source[sy * width + sx].to_double() + 0.1 + noise,
        ),
      )
      x = x + 1
    }
    y = y + 1
  }
  out
}

///|
/// The template of the matching: the window of the reference it is cut from.
fn template() -> Array[Float] {
  let source = reference()
  let out = Array::Array(capacity=template_width * template_height)
  let mut j = 0
  while j < template_height {
    let mut i = 0
    while i < template_width {
      out.push(source[(template_y + j) * width + template_x + i])
      i = i + 1
    }
    j = j + 1
  }
  out
}

///|
/// An image of `w` x `h` samples at the origin of an image of `pw` x `ph`
/// samples, the rest being zeros.
fn zero_padded(
  image : Array[Float],
  w : Int32,
  h : Int32,
  pw : Int32,
  ph : Int32,
) -> Array[Float] {
  let out = Array::make(pw * ph, Float::from_int(0))
  let mut y = 0
  while y < h {
    let mut x = 0
    while x < w {
      out[y * pw + x] = image[y * w + x]
      x = x + 1
    }
    y = y + 1
  }
  out
}

///|
/// The upper left `cw` x `ch` samples of an image of `w` samples a row.
fn crop(
  image : Array[Float],
  w : Int32,
  cw : Int32,
  ch : Int32,
) -> Array[Float] {
  let out = Array::Array(capacity=cw * ch)
  let mut y = 0
  while y < ch {
    let mut x = 0
    while x < cw {
      out.push(image[y * w + x])
      x = x + 1
    }
    y = y + 1
  }
  out
}

///|
/// The weights of the kernel of the convolution: the binomial smoothing of
/// three samples a side, normalised, the smallest kernel that is not a single
/// sample.
fn smoothing_weights() -> Array[Double] {
  [0.0625, 0.125, 0.0625, 0.125, 0.25, 0.125, 0.0625, 0.125, 0.0625]
}

///|
/// The weights of the window of the optical flow: a box of `2 r + 1` samples
/// a side, normalised, so that the windowed sums are averages.
fn box_weights(r : Int32) -> Array[Double] {
  let side = 2 * r + 1
  Array::make(side * side, 1.0 / (side * side).to_double())
}

///|
/// The single precision values of the weights.
fn floats_of(values : Array[Double]) -> Array[Float] {
  let out = Array::Array(capacity=values.length())
  for value in values {
    out.push(Float::from_double(value))
  }
  out
}

///|
/// The kernel as an image of the size of the transform, centred on the
/// origin: the weights wrap around the edges, which is the placement the
/// circular convolution of the transforms assumes.
fn centred_kernel(
  weights : Array[Double],
  kw : Int32,
  kh : Int32,
  w : Int32,
  h : Int32,
) -> Array[Float] {
  let out = Array::make(w * h, Float::from_int(0))
  let mut j = 0
  while j < kh {
    let mut i = 0
    while i < kw {
      let ox = (i - kw / 2 + w) % w
      let oy = (j - kh / 2 + h) % h
      out[oy * w + ox] = Float::from_double(weights[j * kw + i])
      i = i + 1
    }
    j = j + 1
  }
  out
}

///|
/// The spectrum of a real image: the first dimension holds the bins
/// `0 .. w / 2` and the other dimensions the bins of the image itself.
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
/// The image of a spectrum, the inverse of `spectrum_of`.  The transform works
/// in place, the spectrum is used up.
fn image_of(spec : @moonbit_fft.ComplexImage) -> Array[Float] {
  @moonbit_fft.fft_complex_to_real(spec).data
}

///|
/// Multiplies a spectrum by another one, in place.
fn multiply(
  spec : @moonbit_fft.ComplexImage,
  other : @moonbit_fft.ComplexImage,
) -> Unit {
  let mut i = 0
  while i < spec.data.length() / 2 {
    let ar = spec.data[2 * i].to_double()
    let ai = spec.data[2 * i + 1].to_double()
    let br = other.data[2 * i].to_double()
    let bi = other.data[2 * i + 1].to_double()
    spec.data[2 * i] = Float::from_double(ar * br - ai * bi)
    spec.data[2 * i + 1] = Float::from_double(ar * bi + ai * br)
    i = i + 1
  }
}

///|
/// Multiplies a spectrum by the conjugate of another one, in place, which is
/// what turns a convolution into a correlation.
fn multiply_conjugate(
  spec : @moonbit_fft.ComplexImage,
  other : @moonbit_fft.ComplexImage,
) -> Unit {
  let mut i = 0
  while i < spec.data.length() / 2 {
    let ar = spec.data[2 * i].to_double()
    let ai = spec.data[2 * i + 1].to_double()
    let br = other.data[2 * i].to_double()
    let bi = other.data[2 * i + 1].to_double()
    spec.data[2 * i] = Float::from_double(ar * br + ai * bi)
    spec.data[2 * i + 1] = Float::from_double(ai * br - ar * bi)
    i = i + 1
  }
}

///|
/// The circular convolution of an image with a kernel whose spectrum is
/// already computed, which is what a convolution with the same kernel several
/// times wants.
fn convolve_with(
  kernel : @moonbit_fft.ComplexImage,
  image : Array[Float],
  w : Int32,
  h : Int32,
) -> Array[Float] {
  let spec = spectrum_of(image, w, h)
  multiply(spec, kernel)
  image_of(spec)
}

///|
/// The circular convolution of two real images of the same size through the
/// transforms: the product of their spectra, transformed back.
fn convolve(
  a : Array[Float],
  b : Array[Float],
  w : Int32,
  h : Int32,
) -> Array[Float] {
  convolve_with(spectrum_of(b, w, h), a, w, h)
}

///|
/// The circular convolution computed the long way round, one sample at a
/// time, which is what the convolution of the transforms is checked against.
fn direct_circular(
  image : Array[Float],
  weights : Array[Double],
  kw : Int32,
  kh : Int32,
  w : Int32,
  h : Int32,
) -> Array[Float] {
  let out = Array::make(w * h, Float::from_int(0))
  let mut y = 0
  while y < h {
    let mut x = 0
    while x < w {
      let mut sum = 0.0
      let mut j = 0
      while j < kh {
        let mut i = 0
        while i < kw {
          let sx = (x - (i - kw / 2) + w) % w
          let sy = (y - (j - kh / 2) + h) % h
          sum = sum + weights[j * kw + i] * image[sy * w + sx].to_double()
          i = i + 1
        }
        j = j + 1
      }
      out[y * w + x] = Float::from_double(sum)
      x = x + 1
    }
    y = y + 1
  }
  out
}

///|
/// The linear convolution of an image with a kernel, through the transforms:
/// both are padded with zeros to a valid transform size that holds the whole
/// result, which turns the circular convolution of the transforms into the
/// linear one.
fn convolve_linear(
  image : Array[Float],
  w : Int32,
  h : Int32,
  weights : Array[Double],
  kw : Int32,
  kh : Int32,
) -> Array[Float] {
  let ow = w + kw - 1
  let oh = h + kh - 1
  let pw = @moonbit_fft.nfft_fast_real(ow)
  let ph = @moonbit_fft.nfft_fast(oh)
  let a = zero_padded(image, w, h, pw, ph)
  let k = zero_padded(floats_of(weights), kw, kh, pw, ph)
  crop(convolve(a, k, pw, ph), pw, ow, oh)
}

///|
/// The linear convolution computed the long way round: every sample of the
/// result is the sum of the products of the kernel with the part of the image
/// it covers.
fn direct_linear(
  image : Array[Float],
  w : Int32,
  h : Int32,
  weights : Array[Double],
  kw : Int32,
  kh : Int32,
) -> Array[Float] {
  let ow = w + kw - 1
  let oh = h + kh - 1
  let out = Array::make(ow * oh, Float::from_int(0))
  let mut y = 0
  while y < oh {
    let mut x = 0
    while x < ow {
      let mut sum = 0.0
      let mut j = 0
      while j < kh {
        let mut i = 0
        while i < kw {
          let sx = x - i
          let sy = y - j
          if sx >= 0 && sx < w && sy >= 0 && sy < h {
            sum = sum + weights[j * kw + i] * image[sy * w + sx].to_double()
          }
          i = i + 1
        }
        j = j + 1
      }
      out[y * ow + x] = Float::from_double(sum)
      x = x + 1
    }
    y = y + 1
  }
  out
}

///|
/// The cross-correlation of a frame with a template: the template is padded
/// with zeros to the size of the frame, and the inverse transform of the
/// product of the spectrum of the frame and the conjugate of the spectrum of
/// the template gives, at every position, the sum of the products of the
/// template with the window of the frame that starts there.
fn correlate(
  frame : Array[Float],
  template : Array[Float],
  kw : Int32,
  kh : Int32,
  w : Int32,
  h : Int32,
) -> Array[Float] {
  let padded = zero_padded(template, kw, kh, w, h)
  let sf = spectrum_of(frame, w, h)
  let st = spectrum_of(padded, w, h)
  multiply_conjugate(sf, st)
  image_of(sf)
}

///|
/// The position of the largest value of a surface among the positions where a
/// window of `kw` x `kh` samples fits into the frame.
fn best_match(
  surface : Array[Float],
  w : Int32,
  h : Int32,
  kw : Int32,
  kh : Int32,
) -> (Int32, Int32) {
  let mut best_x = 0
  let mut best_y = 0
  let mut best = -1.0e30
  let mut y = 0
  while y <= h - kh {
    let mut x = 0
    while x <= w - kw {
      let value = surface[y * w + x].to_double()
      if value > best {
        best = value
        best_x = x
        best_y = y
      }
      x = x + 1
    }
    y = y + 1
  }
  (best_x, best_y)
}

///|
/// The phase correlation of two frames: the product of the spectrum of the
/// second and the conjugate of the spectrum of the first, normalised to unit
/// magnitude and transformed back.  Its peak is the shift of the second frame
/// against the first, and the normalisation makes it indifferent to a gain or
/// an offset.
fn phase_correlation(
  a : Array[Float],
  b : Array[Float],
  w : Int32,
  h : Int32,
) -> Array[Float] {
  let sa = spectrum_of(a, w, h)
  let sb = spectrum_of(b, w, h)
  let mut i = 0
  while i < sa.data.length() / 2 {
    let ar = sa.data[2 * i].to_double()
    let ai = sa.data[2 * i + 1].to_double()
    let br = sb.data[2 * i].to_double()
    let bi = sb.data[2 * i + 1].to_double()
    let re = br * ar + bi * ai
    let im = bi * ar - br * ai
    let magnitude = root(re * re + im * im)
    if magnitude > 0.0 {
      sb.data[2 * i] = Float::from_double(re / magnitude)
      sb.data[2 * i + 1] = Float::from_double(im / magnitude)
    } else {
      sb.data[2 * i] = Float::from_int(0)
      sb.data[2 * i + 1] = Float::from_int(0)
    }
    i = i + 1
  }
  image_of(sb)
}

///|
/// The shift of the second frame against the first, read from the peak of
/// their phase correlation: the bins of the upper half of a dimension are the
/// negative shifts.
fn shift_of(surface : Array[Float], w : Int32, h : Int32) -> (Int32, Int32) {
  let (x, y) = best_match(surface, w, h, 1, 1)
  (if x > w / 2 { x - w } else { x }, if y > h / 2 { y - h } else { y })
}

///|
/// The largest difference of two images of the same size.
fn largest_difference(a : Array[Float], b : Array[Float]) -> Double {
  let mut worst = 0.0
  let mut i = 0
  while i < a.length() {
    let d = (a[i] - b[i]).abs().to_double()
    if d > worst {
      worst = d
    }
    i = i + 1
  }
  worst
}

///|
/// The harmonics of the texture of the optical flow: every pair of integer
/// frequencies up to four cycles over the image, without the constant one,
/// with an amplitude that falls with the frequency and a phase from a fixed
/// generator.
fn harmonics() -> Array[(Int32, Int32, Double, Double)] {
  let out = Array::Array(capacity=80)
  let mut state = 20261128L
  let mut ky = -4
  while ky <= 4 {
    let mut kx = -4
    while kx <= 4 {
      if kx != 0 || ky != 0 {
        let (next, u) = lcg_next(state)
        state = next
        let k = root(
          kx.to_double() * kx.to_double() + ky.to_double() * ky.to_double(),
        )
        out.push((kx, ky, 1.0 / (1.0 + k), two_pi * u))
      }
      kx = kx + 1
    }
    ky = ky + 1
  }
  out
}

///|
/// The texture of the optical flow in continuous coordinates.  The frequencies
/// are whole cycles over the image, so the texture is periodic and the
/// derivative taken in the frequency domain is the exact one.
fn texture(
  harmonics : Array[(Int32, Int32, Double, Double)],
  x : Double,
  y : Double,
) -> Double {
  let mut value = 0.5
  for (kx, ky, amplitude, phase) in harmonics {
    let angle = two_pi *
      (
        kx.to_double() * x / width.to_double() +
        ky.to_double() * y / height.to_double()
      ) +
      phase
    value = value + amplitude * @math.cos(angle)
  }
  value
}

///|
/// The derivative of the texture along the width, in continuous coordinates,
/// which the derivative of the frequency domain is checked against.
fn texture_derivative(
  harmonics : Array[(Int32, Int32, Double, Double)],
  x : Double,
  y : Double,
) -> Double {
  let mut value = 0.0
  for (kx, ky, amplitude, phase) in harmonics {
    let angle = two_pi *
      (
        kx.to_double() * x / width.to_double() +
        ky.to_double() * y / height.to_double()
      ) +
      phase
    value = value -
      amplitude * two_pi * kx.to_double() / width.to_double() * @math.sin(angle)
  }
  value
}

///|
/// The displacement of the second frame of the optical flow against the
/// first, in samples: a steady drift with a smooth variation over the image,
/// periodic so that the frames stay periodic.  The drift is a fraction of a
/// sample, which is the regime the differential method of the flow equation
/// is made for.
fn true_flow(x : Double, y : Double) -> (Double, Double) {
  let u = 0.4 + 0.2 * @math.cos(two_pi * y / height.to_double())
  let v = -0.3 + 0.15 * @math.sin(two_pi * x / width.to_double())
  (u, v)
}

///|
/// The first frame of the optical flow: the texture sampled on the grid.
fn first_frame() -> Array[Float] {
  let hs = harmonics()
  let out = Array::Array(capacity=width * height)
  let mut y = 0
  while y < height {
    let mut x = 0
    while x < width {
      out.push(Float::from_double(texture(hs, x.to_double(), y.to_double())))
      x = x + 1
    }
    y = y + 1
  }
  out
}

///|
/// The second frame of the optical flow: the texture moved by the true field,
/// which is known here and is what the flow is measured against.
fn second_frame() -> Array[Float] {
  let hs = harmonics()
  let out = Array::Array(capacity=width * height)
  let mut y = 0
  while y < height {
    let mut x = 0
    while x < width {
      let (u, v) = true_flow(x.to_double(), y.to_double())
      out.push(
        Float::from_double(texture(hs, x.to_double() - u, y.to_double() - v)),
      )
      x = x + 1
    }
    y = y + 1
  }
  out
}

///|
/// The derivative of an image along one dimension, taken in the frequency
/// domain: every bin of the spectrum is multiplied by `i 2 pi f` and the
/// spectrum is transformed back.  The Nyquist bin of a dimension has no
/// derivative on the grid, so its factor is zero.
fn spectral_derivative(
  image : Array[Float],
  w : Int32,
  h : Int32,
  along_x : Bool,
) -> Array[Float] {
  let spec = spectrum_of(image, w, h)
  let cw = spec.dims[0]
  let ch = spec.dims[1]
  let mut j = 0
  while j < ch {
    let mut k = 0
    while k < cw {
      let f = if along_x {
        if k == cw - 1 {
          0.0
        } else {
          k.to_double() / w.to_double()
        }
      } else if j == ch / 2 {
        0.0
      } else if j > ch / 2 {
        (j - ch).to_double() / h.to_double()
      } else {
        j.to_double() / h.to_double()
      }
      let i = k + j * cw
      let re = spec.data[2 * i].to_double()
      let im = spec.data[2 * i + 1].to_double()
      spec.data[2 * i] = Float::from_double(-two_pi * f * im)
      spec.data[2 * i + 1] = Float::from_double(two_pi * f * re)
      k = k + 1
    }
    j = j + 1
  }
  image_of(spec)
}

///|
/// The largest difference between the derivative taken in the frequency
/// domain and the derivative of the texture itself, which is the step of the
/// optical flow that everything else stands on.
fn derivative_error() -> Double {
  let hs = harmonics()
  let derivative = spectral_derivative(first_frame(), width, height, true)
  let mut worst = 0.0
  let mut y = 0
  while y < height {
    let mut x = 0
    while x < width {
      let d = (derivative[y * width + x].to_double() -
      texture_derivative(hs, x.to_double(), y.to_double())).abs()
      if d > worst {
        worst = d
      }
      x = x + 1
    }
    y = y + 1
  }
  worst
}

///|
/// The three fields of the flow equation `Ix u + Iy v + It = 0`: the
/// derivatives of the image along both dimensions, taken at the midpoint of
/// the two frames, and the difference of the frames.
fn flow_terms(
  a : Array[Float],
  b : Array[Float],
  w : Int32,
  h : Int32,
) -> (Array[Float], Array[Float], Array[Float]) {
  let ax = spectral_derivative(a, w, h, true)
  let ay = spectral_derivative(a, w, h, false)
  let bx = spectral_derivative(b, w, h, true)
  let by = spectral_derivative(b, w, h, false)
  let n = w * h
  let ix = Array::Array(capacity=n)
  let iy = Array::Array(capacity=n)
  let it = Array::Array(capacity=n)
  let mut i = 0
  while i < n {
    ix.push(Float::from_double(0.5 * (ax[i].to_double() + bx[i].to_double())))
    iy.push(Float::from_double(0.5 * (ay[i].to_double() + by[i].to_double())))
    it.push(Float::from_double(b[i].to_double() - a[i].to_double()))
    i = i + 1
  }
  (ix, iy, it)
}

///|
/// The product of two fields, sample by sample.
fn products(a : Array[Float], b : Array[Float]) -> Array[Float] {
  let out = Array::Array(capacity=a.length())
  let mut i = 0
  while i < a.length() {
    out.push(Float::from_double(a[i].to_double() * b[i].to_double()))
    i = i + 1
  }
  out
}

///|
/// The optical flow of two frames: the least squares solution of the flow
/// equation over a window.  The five coefficients of the normal equations are
/// products of the fields of the equation, the windows are convolutions, and
/// the two by two system is solved at every sample.
fn optical_flow(
  a : Array[Float],
  b : Array[Float],
  w : Int32,
  h : Int32,
) -> (Array[Float], Array[Float]) {
  let (ix, iy, it) = flow_terms(a, b, w, h)
  let side = 2 * window_radius + 1
  let window = spectrum_of(
    centred_kernel(box_weights(window_radius), side, side, w, h),
    w,
    h,
  )
  let sxx = convolve_with(window, products(ix, ix), w, h)
  let sxy = convolve_with(window, products(ix, iy), w, h)
  let syy = convolve_with(window, products(iy, iy), w, h)
  let sxt = convolve_with(window, products(ix, it), w, h)
  let syt = convolve_with(window, products(iy, it), w, h)
  let n = w * h
  let u = Array::Array(capacity=n)
  let v = Array::Array(capacity=n)
  let mut i = 0
  while i < n {
    let xx = sxx[i].to_double() + damping
    let xy = sxy[i].to_double()
    let yy = syy[i].to_double() + damping
    let xt = sxt[i].to_double()
    let yt = syt[i].to_double()
    let det = xx * yy - xy * xy
    u.push(Float::from_double((xy * yt - yy * xt) / det))
    v.push(Float::from_double((xy * xt - xx * yt) / det))
    i = i + 1
  }
  (u, v)
}

///|
/// The mean absolute error of a recovered flow against the true one, in
/// samples.
fn flow_error(
  u : Array[Float],
  v : Array[Float],
  w : Int32,
  h : Int32,
) -> Double {
  let mut sum = 0.0
  let mut y = 0
  while y < h {
    let mut x = 0
    while x < w {
      let (tu, tv) = true_flow(x.to_double(), y.to_double())
      let du = u[y * w + x].to_double() - tu
      let dv = v[y * w + x].to_double() - tv
      sum = sum + du.abs() + dv.abs()
      x = x + 1
    }
    y = y + 1
  }
  sum / (2.0 * (w * h).to_double())
}

///|
/// The mean absolute value of the flow equation over the image, which is what
/// the least squares solution makes small.
fn flow_residual(
  a : Array[Float],
  b : Array[Float],
  u : Array[Float],
  v : Array[Float],
  w : Int32,
  h : Int32,
) -> Double {
  let (ix, iy, it) = flow_terms(a, b, w, h)
  let mut sum = 0.0
  let mut i = 0
  while i < w * h {
    let r = ix[i].to_double() * u[i].to_double() +
      iy[i].to_double() * v[i].to_double() +
      it[i].to_double()
    sum = sum + r.abs()
    i = i + 1
  }
  sum / (w * h).to_double()
}
