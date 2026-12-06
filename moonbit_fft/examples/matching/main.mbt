///|
fn main {
  // The convolution: the product of the spectra, transformed back, against
  // the same convolution computed one sample at a time.
  let image = reference()
  let weights = smoothing_weights()
  let kernel = centred_kernel(weights, 3, 3, width, height)
  let circular = convolve(image, kernel, width, height)
  let direct = direct_circular(image, weights, 3, 3, width, height)
  println("the convolution: a \{width} x \{height} image and a 3 x 3 kernel")
  println(
    "  the circular convolution of the transforms differs from the direct one by \{largest_difference(circular, direct)}",
  )
  let padded = convolve_linear(image, width, height, weights, 3, 3)
  let linear = direct_linear(image, width, height, weights, 3, 3)
  println(
    "  the zero padded linear convolution differs from the direct one by \{largest_difference(padded, linear)}",
  )

  // The template: where does the window that was cut from the reference sit in
  // the frame that moved?
  let frame = moved()
  let surface = correlate(
    frame,
    template(),
    template_width,
    template_height,
    width,
    height,
  )
  let (mx, my) = best_match(
    surface, width, height, template_width, template_height,
  )
  println(
    "the template: a \{template_width} x \{template_height} window cut at (\{template_x}, \{template_y})",
  )
  println(
    "  the correlation of the moved frame peaks at (\{mx}, \{my}), the frame moved by (\{shift_x}, \{shift_y})",
  )

  // The phase correlation: the shift of the frame, from the normalised
  // cross-power spectrum.
  let phase = phase_correlation(reference(), frame, width, height)
  let (sx, sy) = shift_of(phase, width, height)
  println(
    "the phase correlation: the shift of the moved frame is (\{sx}, \{sy})",
  )

  // The optical flow: the dense field of the texture, and the true field it
  // was moved by.
  let a = first_frame()
  let b = second_frame()
  let (u, v) = optical_flow(a, b, width, height)
  let zero = Array::make(width * height, Float::from_int(0))
  println(
    "the optical flow: a \{width} x \{height} texture moved by a smooth field",
  )
  println(
    "  the derivative of the transforms differs from the derivative of the texture by \{derivative_error()}",
  )
  println(
    "  the mean absolute error against the true field: \{flow_error(u, v, width, height)} samples",
  )
  println(
    "  the mean absolute value of the flow equation: \{flow_residual(a, b, zero, zero, width, height)} without the flow, \{flow_residual(a, b, u, v, width, height)} with it",
  )
}
