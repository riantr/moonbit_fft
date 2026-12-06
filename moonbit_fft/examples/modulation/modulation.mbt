///|
/// Multi-dimensional modulation analysis of communication and audio signals.
///
/// A modulation is a transform, and the direction of the transform is the
/// direction of the link: the transmitter takes the **inverse** transform of
/// the symbols it wants to send, the receiver takes the **forward** transform
/// of what arrives.  This example walks three of them:
///
/// * an **OFDM link** - the symbols of the subcarriers become one time domain
///   symbol through the inverse transform, and the forward transform of the
///   received symbol gives the subcarriers back;
/// * a **delay-Doppler grid** - the two dimensional modulation of the same
///   symbols, where both dimensions are transformed, the inverse transform
///   being the modulation and the forward transform the demodulation;
/// * a **spectrogram** - an audio signal cut into windowed frames, every frame
///   transformed, and the frames transformed back and added up again, which
///   is the analysis and the synthesis of a time-frequency representation.
///
/// ```
/// moon -C moonbit_fft run --release --target native ./examples/modulation
/// ```

///|
/// Two times pi.
let two_pi : Double = 6.283185307179586

///|
/// The link: `symbols` symbol times of `subcarriers` subcarriers each.  Both
/// are transform lengths of the library, so the grid can be transformed along
/// both of its dimensions.
let subcarriers : Int32 = 60

///|
let symbols : Int32 = 8

///|
/// The spectrogram: frames of `frame` samples, `hop` samples apart.
let frame : Int32 = 120

///|
let hop : Int32 = 30

///|
/// The length of the audio signal.
let samples : Int32 = 480

///|
/// The square root of a non negative number.
fn root(x : Double) -> Double {
  @math.pow(x, 0.5)
}

///|
/// The symbol of the subcarrier `k` of the symbol time `m`: quadrature phase
/// shift keying, the four points `(±1, ±1)`, chosen by a fixed pattern so
/// that the example is deterministic.
fn qpsk(m : Int32, k : Int32) -> (Double, Double) {
  let bits = (m * 131 + k * 17) % 4
  let re = if bits == 0 || bits == 1 { 1.0 } else { -1.0 }
  let im = if bits == 0 || bits == 3 { 1.0 } else { -1.0 }
  (re, im)
}

///|
/// The subcarriers of one symbol time, as interleaved complex samples.
fn carriers_of(m : Int32) -> Array[Float] {
  let out = Array::Array(capacity=2 * subcarriers)
  let mut k = 0
  while k < subcarriers {
    let (re, im) = qpsk(m, k)
    out.push(Float::from_double(re))
    out.push(Float::from_double(im))
    k = k + 1
  }
  out
}

///|
/// The transmitted signal of one symbol time: the **inverse** transform of
/// the subcarriers, which is the direction of the transmitter.
fn transmit(m : Int32) -> Array[Float] {
  @moonbit_fft.ifft(carriers_of(m))
}

///|
/// The received subcarriers of one symbol time: the **forward** transform of
/// the signal, which is the direction of the receiver.
fn receive(signal : Array[Float]) -> Array[Float] {
  @moonbit_fft.fft(signal)
}

///|
/// The largest difference of two interleaved complex signals.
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
/// The delay-Doppler grid of the link: the symbols of every symbol time and
/// every subcarrier, as a complex image whose first dimension is the
/// subcarrier.
fn resource_grid() -> @moonbit_fft.ComplexImage {
  let img = @moonbit_fft.ComplexImage::new([subcarriers, symbols])
  let mut m = 0
  while m < symbols {
    let mut k = 0
    while k < subcarriers {
      let (re, im) = qpsk(m, k)
      let i = k + m * subcarriers
      img.data[2 * i] = Float::from_double(re)
      img.data[2 * i + 1] = Float::from_double(im)
      k = k + 1
    }
    m = m + 1
  }
  img
}

///|
/// A copy of a complex image: the transforms of the library work in place.
fn copy_of(img : @moonbit_fft.ComplexImage) -> @moonbit_fft.ComplexImage {
  @moonbit_fft.ComplexImage::from_data(img.dims.copy(), img.data.copy())
}

///|
/// The audio signal of the spectrogram: a steady tone and a chirp whose
/// frequency rises over the signal, the two structures a time-frequency
/// analysis has to show.
fn signal() -> Array[Float] {
  let out = Array::Array(capacity=samples)
  let mut t = 0
  while t < samples {
    let tone = 0.3 * @math.sin(two_pi * 0.02 * t.to_double())
    let phase = two_pi *
      (0.05 * t.to_double() + 0.0002 * t.to_double() * t.to_double())
    let chirp = 0.7 * @math.sin(phase)
    out.push(Float::from_double(tone + chirp))
    t = t + 1
  }
  out
}

///|
/// The signal with three hops of zeros on both sides, so that every sample of
/// the signal itself is covered by the full overlap of the frames.
fn padded_signal() -> Array[Float] {
  let out = Array::Array(capacity=samples + 6 * hop)
  let mut i = 0
  while i < 3 * hop {
    out.push(Float::from_int(0))
    i = i + 1
  }
  for value in signal() {
    out.push(value)
  }
  i = 0
  while i < 3 * hop {
    out.push(Float::from_int(0))
    i = i + 1
  }
  out
}

///|
/// The number of frames of the spectrogram of the padded signal.
fn frame_count() -> Int32 {
  (samples + 6 * hop - frame) / hop + 1
}

///|
/// A real signal as interleaved complex samples, which is the layout the
/// transforms of the library take.
fn interleaved(real : Array[Float]) -> Array[Float] {
  let out = Array::Array(capacity=2 * real.length())
  for value in real {
    out.push(value)
    out.push(Float::from_int(0))
  }
  out
}

///|
/// The real samples of interleaved complex data.
fn real_part(block : Array[Float]) -> Array[Float] {
  let out = Array::Array(capacity=block.length() / 2)
  let mut i = 0
  while i < block.length() / 2 {
    out.push(block[2 * i])
    i = i + 1
  }
  out
}

///|
/// The short time Fourier transform: every frame of the signal is windowed
/// and transformed, and the spectra of the frames are the rows of the result.
///
/// The window is applied to the real samples of a frame, which is what
/// `apply_window_floats` takes: it multiplies element by element over the
/// shorter of the two arrays, so it belongs on a real signal and not on the
/// interleaved complex data of a transform.
fn stft(x : Array[Float], window : Array[Double]) -> Array[Array[Float]] {
  let count = frame_count()
  let out = Array::Array(capacity=count)
  let mut f = 0
  while f < count {
    let part = Array::Array(capacity=frame)
    let mut i = 0
    while i < frame {
      part.push(x[f * hop + i])
      i = i + 1
    }
    @window.apply_window_floats(part, window)
    out.push(@moonbit_fft.fft(interleaved(part)))
    f = f + 1
  }
  out
}

///|
/// The inverse short time Fourier transform: every spectrum is transformed
/// back, windowed again and added to the samples it belongs to, and every
/// sample is divided by the sum of the squared windows that reached it.
fn istft(spectra : Array[Array[Float]], window : Array[Double]) -> Array[Float] {
  let total = samples + 6 * hop
  let out = Array::Array(capacity=total)
  let weights = Array::Array(capacity=total)
  let mut i = 0
  while i < total {
    out.push(Float::from_int(0))
    weights.push(0.0)
    i = i + 1
  }
  let count = spectra.length()
  let mut f = 0
  while f < count {
    let part = real_part(@moonbit_fft.ifft(spectra[f]))
    @window.apply_window_floats(part, window)
    let mut j = 0
    while j < frame {
      let index = f * hop + j
      out[index] = Float::from_double(
        out[index].to_double() + part[j].to_double(),
      )
      weights[index] = weights[index] + window[j] * window[j]
      j = j + 1
    }
    f = f + 1
  }
  i = 0
  while i < total {
    if weights[i] > 0.0 {
      out[i] = Float::from_double(out[i].to_double() / weights[i])
    }
    i = i + 1
  }
  out
}

///|
/// The bin of the largest magnitude of a spectrum, which is where a tone of
/// that frame sits.
fn peak_bin(spectrum : Array[Float]) -> Int32 {
  let count = spectrum.length() / 2
  let mut best = 0
  let mut best_value = 0.0
  let mut k = 0
  while k < count {
    let re = spectrum[2 * k].to_double()
    let im = spectrum[2 * k + 1].to_double()
    let value = root(re * re + im * im)
    if value > best_value {
      best_value = value
      best = k
    }
    k = k + 1
  }
  best
}
