///|
fn main {
  let w = @moonbit_fft.nfft_fast_real(120)
  let h = @moonbit_fft.nfft_fast(60)
  let clean = phantom(w, h)
  let noisy = degraded(clean, w, h)
  let spectrum = spectrum_of(noisy, w, h)
  println(
    "the image: \{w} x \{h} samples, its spectrum \{spectrum.dims[0]} x \{spectrum.dims[1]} bins",
  )

  // The interference is found in the spectrum, not looked up.
  let (k0, j0) = strongest_bin(spectrum, 0.04)
  println(
    "the strongest bin beyond the image itself: (\{k0}, \{j0}); the interference sits at (0, \{interference_cycles})",
  )

  let notched = copy_of(spectrum)
  notch(notched, k0, j0)
  let filtered = copy_of(notched)
  low_pass(filtered, cutoff)
  let after_notch = image_of(notched)
  let after_both = image_of(filtered)

  println("the root mean square error against the clean image:")
  println("  the degraded image: \{rmse(noisy, clean)}")
  println("  after the notch: \{rmse(after_notch, clean)}")
  println("  after the notch and the low-pass: \{rmse(after_both, clean)}")
}
