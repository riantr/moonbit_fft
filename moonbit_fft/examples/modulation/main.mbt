///|
fn main {
  // The link: the transmitter takes the inverse transform of the subcarriers,
  // the receiver the forward transform of what arrives.
  let mut worst = 0.0
  let mut m = 0
  while m < symbols {
    let sent = carriers_of(m)
    let received = receive(transmit(m))
    let d = largest_difference(sent, received)
    if d > worst {
      worst = d
    }
    m = m + 1
  }
  println("the link: \{symbols} symbol times of \{subcarriers} subcarriers")
  println("  the receiver recovers the transmitted symbols to \{worst}")

  // The two dimensional modulation: the inverse transform of both dimensions
  // is the modulation, the forward transform of both is the demodulation.
  let grid = resource_grid()
  let time_frequency = copy_of(grid)
  @moonbit_fft.fft_complex_to_complex_inverse(time_frequency)
  let back = copy_of(time_frequency)
  @moonbit_fft.fft_complex_to_complex_forward(back)
  let grid_error = largest_difference(back.data, grid.data)
  println("the delay-Doppler grid: \{subcarriers} x \{symbols} symbols")
  println(
    "  the modulation and the demodulation differ from the grid by \{grid_error}",
  )

  // The spectrogram of an audio signal, and its synthesis.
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
  println(
    "the spectrogram: \{frame_count()} frames of \{frame} samples, \{hop} apart",
  )
  println(
    "  the chirp sits at the bin \{peak_bin(spectra[4])} of an early frame and at the bin \{peak_bin(spectra[frame_count() - 4])} of a late one",
  )
  println("  the synthesis rebuilds the signal to \{error}")
}
