///|
/// The receiver takes the forward transform of what the transmitter sent with
/// the inverse transform, and gets the subcarriers back.
test "the link recovers the transmitted symbols" {
  let mut worst = 0.0
  let mut m = 0
  while m < symbols {
    let d = largest_difference(carriers_of(m), receive(transmit(m)))
    if d > worst {
      worst = d
    }
    m = m + 1
  }
  assert_true(
    worst < 1.0e-5,
    msg="the receiver differs from the transmitter by \{worst}",
  )
}

///|
/// The two dimensional modulation of the grid - the inverse transform of both
/// of its dimensions - is undone by the demodulation, the forward transform of
/// both.
test "the two dimensional modulation is undone by its demodulation" {
  let grid = resource_grid()
  let time_frequency = copy_of(grid)
  @moonbit_fft.fft_complex_to_complex_inverse(time_frequency)
  let back = copy_of(time_frequency)
  @moonbit_fft.fft_complex_to_complex_forward(back)
  let error = largest_difference(back.data, grid.data)
  assert_true(
    error < 1.0e-5,
    msg="the round trip of the grid has an error of \{error}",
  )
}

///|
/// A frame of the spectrogram is the transform of the windowed samples of
/// that frame, which is the definition the synthesis relies on.
test "a frame of the spectrogram is the transform of its windowed samples" {
  let window = @window.hanning(frame, periodic=true)
  let padded = padded_signal()
  let spectra = stft(padded, window)
  let f = 4
  let part = Array::Array(capacity=frame)
  let mut i = 0
  while i < frame {
    part.push(padded[f * hop + i])
    i = i + 1
  }
  @window.apply_window_floats(part, window)
  let expected = @moonbit_fft.fft(interleaved(part))
  let error = largest_difference(expected, spectra[f])
  assert_true(
    error < 1.0e-5,
    msg="the frame differs from the transform of its windowed samples by \{error}",
  )
}

///|
/// The frequency of the chirp rises over the signal, so the bin of the
/// largest magnitude of a late frame is above the one of an early frame.  The
/// steady tone sits at the bin 2 of every frame and is not the peak.
test "the chirp moves up the frames of the spectrogram" {
  let window = @window.hanning(frame, periodic=true)
  let spectra = stft(padded_signal(), window)
  let early = peak_bin(spectra[4])
  let late = peak_bin(spectra[frame_count() - 4])
  assert_true(early >= 6, msg="the early frame peaks at the bin \{early}")
  assert_true(
    late > early,
    msg="the chirp sits at the bin \{early} of an early frame and at the bin \{late} of a late one",
  )
}

///|
/// Four frames of a periodic Hann window a quarter of a frame apart add up to
/// the same sum of squares at every sample of the signal, which is what lets
/// the synthesis divide by that sum.
test "the squared window of the overlapping frames adds up to a constant" {
  let window = @window.hanning(frame, periodic=true)
  let total = samples + 6 * hop
  let mut worst = 0.0
  let mut n = 3 * hop
  while n < 3 * hop + samples {
    let mut sum = 0.0
    let mut f = 0
    while f < frame_count() {
      let j = n - f * hop
      if j >= 0 && j < frame {
        sum = sum + window[j] * window[j]
      }
      f = f + 1
    }
    let d = (sum - 1.5).abs()
    if d > worst {
      worst = d
    }
    n = n + 1
  }
  assert_true(
    worst < 1.0e-12,
    msg="the sum of the squared windows departs from 1.5 by \{worst} over \{total} samples",
  )
}

///|
/// The inverse short time Fourier transform adds the transformed frames back
/// up and rebuilds the signal.
test "the synthesis rebuilds the signal from its frames" {
  let window = @window.hanning(frame, periodic=true)
  let spectra = stft(padded_signal(), window)
  let rebuilt = istft(spectra, window)
  let original = signal()
  let mut error = 0.0
  let mut i = 0
  while i < samples {
    let d = (rebuilt[3 * hop + i] - original[i]).abs().to_double()
    if d > error {
      error = d
    }
    i = i + 1
  }
  assert_true(
    error < 1.0e-5,
    msg="the synthesis differs from the signal by \{error}",
  )
}
