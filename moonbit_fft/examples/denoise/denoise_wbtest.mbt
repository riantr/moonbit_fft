///|
/// The forward transform of the clean image and the inverse transform of its
/// spectrum give the image back: the two directions of the example are
/// inverse to each other.
test "the two directions of the transform reproduce the image" {
  let w = @moonbit_fft.nfft_fast_real(120)
  let h = @moonbit_fft.nfft_fast(60)
  let clean = phantom(w, h)
  let back = image_of(spectrum_of(clean, w, h))
  let error = rmse(back, clean)
  assert_true(
    error < 1.0e-5,
    msg="the round trip of the clean image has an error of \{error}",
  )
}

///|
/// The strongest bin beyond the image itself is the interference, and the
/// notch that zeroes it removes it.
test "the notch finds the interference and removes it" {
  let w = @moonbit_fft.nfft_fast_real(120)
  let h = @moonbit_fft.nfft_fast(60)
  let clean = phantom(w, h)
  let noisy = degraded(clean, w, h)
  let spectrum = spectrum_of(noisy, w, h)
  let (k0, j0) = strongest_bin(spectrum, 0.04)
  assert_true(
    k0 == 0 && j0 == interference_cycles,
    msg="the strongest bin is (\{k0}, \{j0}), the interference sits at (0, \{interference_cycles})",
  )
  let notched = copy_of(spectrum)
  notch(notched, k0, j0)
  let after_notch = rmse(image_of(notched), clean)
  let before = rmse(noisy, clean)
  assert_true(
    after_notch < before,
    msg="the notch moved the error from \{before} to \{after_notch}",
  )
}

///|
/// The low-pass filter removes the broadband noise the notch cannot see, and
/// the two filters together leave an error well below the degraded one.
test "the low-pass removes the noise the notch cannot see" {
  let w = @moonbit_fft.nfft_fast_real(120)
  let h = @moonbit_fft.nfft_fast(60)
  let clean = phantom(w, h)
  let noisy = degraded(clean, w, h)
  let spectrum = spectrum_of(noisy, w, h)
  let (k0, j0) = strongest_bin(spectrum, 0.04)
  let notched = copy_of(spectrum)
  notch(notched, k0, j0)
  let filtered = copy_of(notched)
  low_pass(filtered, cutoff)
  let before = rmse(noisy, clean)
  let after_notch = rmse(image_of(notched), clean)
  let after_both = rmse(image_of(filtered), clean)
  assert_true(
    after_both < after_notch,
    msg="the low-pass moved the error from \{after_notch} to \{after_both}",
  )
  assert_true(
    after_both < 0.5 * before,
    msg="the two filters left \{after_both}, the degraded image was at \{before}",
  )
}
