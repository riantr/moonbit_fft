/// The single precision path against the double precision path.

///|
/// The single precision path computes the same transform as the double
/// precision one, in single precision.  The two have to agree up to the
/// rounding error of the single precision accumulation, which is measured
/// against the magnitude of the whole spectrum: a bin that happens to be
/// close to zero still carries the rounding error of the whole transform, so
/// a per bin relative tolerance would be meaningless.
///
/// The tolerance of `1e-5` is about twenty times the rounding error that the
/// accumulation of the longest valid length carries, and it is eight orders
/// of magnitude below the tolerance that the parity suite allows, so a wrong
/// transform cannot pass this test.
test "the single precision path is the double precision transform" {
  let mut i = 0
  while i < ntable.length() {
    let n = ntable[i]
    let cx = Array::Array(capacity=2 * n)
    let mut j = 0
    while j < n {
      let a = (j * 37 % 101 - 50).to_double() / 50.0
      let b = (j * 53 % 97 - 48).to_double() / 48.0
      cx.push(Float::from_double(a))
      cx.push(Float::from_double(b))
      j = j + 1
    }
    let cy_double = zerosf(2 * n)
    let cy_single = zerosf(2 * n)
    FftComplex::new(n).complex_to_complex(-1, cx, cy_double)
    FftComplex::new_f32(n).complex_to_complex(-1, cx, cy_single)
    // the size of the spectrum, the difference is relative to it
    let mut scale = 1.0
    j = 0
    while j < 2 * n {
      let magnitude = cy_double[j].abs().to_double()
      if magnitude > scale {
        scale = magnitude
      }
      j = j + 1
    }
    j = 0
    while j < 2 * n {
      let difference = (cy_single[j] - cy_double[j]).abs().to_double()
      assert_true(
        difference <= 1.0e-5 * scale,
        msg="n=\{n}: the value \{j} differs by \{difference}",
      )
      j = j + 1
    }
    i = i + 1
  }
}

///|
/// The forward and the inverse transform of the single precision path have to
/// undo each other at every valid length, as they do in the double precision
/// path.
test "the single precision path undoes itself at every valid length" {
  let mut i = 0
  while i < ntable.length() {
    let n = ntable[i]
    let cx = Array::Array(capacity=2 * n)
    let mut j = 0
    while j < n {
      let a = (j * 37 % 101 - 50).to_double() / 50.0
      let b = (j * 53 % 97 - 48).to_double() / 48.0
      cx.push(Float::from_double(a))
      cx.push(Float::from_double(b))
      j = j + 1
    }
    let cy = zerosf(2 * n)
    let back = zerosf(2 * n)
    let fft = FftComplex::new_f32(n)
    fft.complex_to_complex(-1, cx, cy)
    fft.complex_to_complex(1, cy, back)
    // The inverse transform is the unnormalised one, so the round trip is
    // `n` times the input; it is scaled here, like `FftComplex::ifft` does.
    let divisor = Float::from_int(n)
    let mut j = 0
    while j < 2 * n {
      back[j] = back[j] / divisor
      j = j + 1
    }
    // the round trip of the single precision path carries the rounding error
    // of the two transforms, so it is compared with a tolerance of its own
    let mut scale = 1.0
    j = 0
    while j < 2 * n {
      let magnitude = cx[j].abs().to_double()
      if magnitude > scale {
        scale = magnitude
      }
      j = j + 1
    }
    j = 0
    while j < 2 * n {
      let difference = (back[j] - cx[j]).abs().to_double()
      assert_true(
        difference <= 1.0e-5 * scale,
        msg="n=\{n}: the round trip differs by \{difference} at \{j}",
      )
      j = j + 1
    }
    i = i + 1
  }
}
