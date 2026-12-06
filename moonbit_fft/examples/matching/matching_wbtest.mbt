///|
/// The circular convolution of the transforms is the convolution of the
/// samples, computed one sample at a time.
test "the convolution of the transforms is the convolution of the samples" {
  let image = reference()
  let weights = smoothing_weights()
  let kernel = centred_kernel(weights, 3, 3, width, height)
  let error = largest_difference(
    convolve(image, kernel, width, height),
    direct_circular(image, weights, 3, 3, width, height),
  )
  assert_true(
    error < 1.0e-5,
    msg="the circular convolution differs from the direct one by \{error}",
  )
}

///|
/// Zero padding to a valid transform size that holds the whole result turns
/// the circular convolution into the linear one.
test "zero padding turns the circular convolution into the linear one" {
  let image = reference()
  let weights = smoothing_weights()
  let padded = convolve_linear(image, width, height, weights, 3, 3)
  let direct = direct_linear(image, width, height, weights, 3, 3)
  assert_true(
    padded.length() == (width + 2) * (height + 2),
    msg="the linear convolution has \{padded.length()} samples",
  )
  let error = largest_difference(padded, direct)
  assert_true(
    error < 1.0e-5,
    msg="the linear convolution differs from the direct one by \{error}",
  )
}

///|
/// The correlation of the moved frame with the template peaks where the
/// template sits in that frame, and the peak stands out from the rest of the
/// surface.
test "the correlation finds where the template sits in the moved frame" {
  let surface = correlate(
    moved(),
    template(),
    template_width,
    template_height,
    width,
    height,
  )
  let (x, y) = best_match(
    surface, width, height, template_width, template_height,
  )
  assert_true(
    x == template_x + shift_x && y == template_y + shift_y,
    msg="the correlation peaks at (\{x}, \{y}), the template sits at (\{template_x + shift_x}, \{template_y + shift_y})",
  )
  let peak = surface[y * width + x].to_double()
  let mut rest = -1.0e30
  let mut j = 0
  while j <= height - template_height {
    let mut i = 0
    while i <= width - template_width {
      if i != x || j != y {
        let value = surface[j * width + i].to_double()
        if value > rest {
          rest = value
        }
      }
      i = i + 1
    }
    j = j + 1
  }
  assert_true(
    peak > 2.0 * rest,
    msg="the peak is \{peak}, the largest value elsewhere is \{rest}",
  )
}

///|
/// The phase correlation recovers the shift of the moved frame, although the
/// frame has a gain, an offset and noise.
test "the phase correlation recovers the shift of the moved frame" {
  let surface = phase_correlation(reference(), moved(), width, height)
  let (x, y) = shift_of(surface, width, height)
  assert_true(
    x == shift_x && y == shift_y,
    msg="the shift of the frame is (\{x}, \{y}), it moved by (\{shift_x}, \{shift_y})",
  )
}

///|
/// The derivative taken in the frequency domain is the derivative of the
/// texture, which is periodic and has whole cycles over the image.
test "the derivative of the frequency domain is the derivative of the texture" {
  let worst = derivative_error()
  assert_true(
    worst < 1.0e-4,
    msg="the derivative of the transforms differs from the derivative of the texture by \{worst}",
  )
}

///|
/// The optical flow recovers the field the frames were moved by, and the
/// field it recovers leaves the flow equation much smaller than no field at
/// all.
test "the optical flow recovers the field the frames were moved by" {
  let a = first_frame()
  let b = second_frame()
  let (u, v) = optical_flow(a, b, width, height)
  let error = flow_error(u, v, width, height)
  assert_true(
    error < 0.05,
    msg="the mean absolute error against the true field is \{error} samples",
  )
  let zero = Array::make(width * height, Float::from_int(0))
  let without = flow_residual(a, b, zero, zero, width, height)
  let solved = flow_residual(a, b, u, v, width, height)
  assert_true(
    solved < 0.1 * without,
    msg="the flow equation is \{without} without the flow and \{solved} with it",
  )
}
