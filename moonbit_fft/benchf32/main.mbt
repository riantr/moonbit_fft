///|
/// The runtime of the single precision path against the double precision one.
///
/// The single precision path of `f32.mbt` is the Stockham autosort in single
/// precision: the butterflies of a stage read and write neighbouring values,
/// which is the layout that a vector unit can read, and four single precision
/// values fit into one vector where two double precision ones do.  What it
/// costs today is the question this probe answers: the small transforms of
/// the Stockham autosort are evaluated directly, while the double precision
/// path uses the specialised butterflies of the original, so the single
/// precision path is not the faster one.
///
/// The two sides are measured in the same round, one after the other, and the
/// ratio of the round is the number that counts: the machine loses about half
/// of its speed under a sustained load, and it loses it on everything, so a
/// round that was measured at another time says nothing.
///
/// The **order of the sides is rotated** in every round, and the spread of the
/// ratios is printed next to their median.  The order of a pair is not
/// neutral - the side that is measured second finds the caches and the clock
/// in the state the first one left them in - and a fixed order turns that
/// bias into a number that looks like a property of the two paths.  The
/// median of the rotated rounds is the figure, and the spread says how much
/// of it the machine was allowed to move.
///
/// ```
/// moon -C moonbit_fft run --release --target native ./benchf32
/// ```
fn main {
  let n = 32_760
  let double = @moonbit_fft.FftComplex::new(n)
  let single = @moonbit_fft.FftComplex::new_f32(n)
  let cx = make_floats(2 * n)
  let cy = make_floats(2 * n)

  // The warm up: the plan of the length is built in the first call.
  let mut warm = 0
  while warm < 20 {
    double.complex_to_complex(-1, cx, cy)
    single.complex_to_complex(-1, cx, cy)
    warm = warm + 1
  }

  // The rounds, the two sides of a round measured one after the other, the
  // order of the sides rotated in every round.
  let rounds = 15
  let iters = 20
  let ratios = Array::Array(capacity=rounds)
  let mut round = 0
  while round < rounds {
    let ratio = if round % 2 == 0 {
      let a = time_iters(fn() { double.complex_to_complex(-1, cx, cy) }, iters)
      let b = time_iters(fn() { single.complex_to_complex(-1, cx, cy) }, iters)
      println(
        "ROUND \{round} double \{a} ns, single \{b} ns, single/double \{b / a}",
      )
      b / a
    } else {
      let b = time_iters(fn() { single.complex_to_complex(-1, cx, cy) }, iters)
      let a = time_iters(fn() { double.complex_to_complex(-1, cx, cy) }, iters)
      println(
        "ROUND \{round} double \{a} ns, single \{b} ns, single/double \{b / a}",
      )
      b / a
    }
    ratios.push(ratio)
    round = round + 1
  }
  println("MEDIAN single/double = \{median(ratios)}")
  println("SPREAD single/double = \{min_of(ratios)} .. \{max_of(ratios)}")

  // The two paths compute the same transform, so the difference between them
  // is the rounding error of the single precision one.
  let cy_double = make_floats(2 * n)
  let cy_single = make_floats(2 * n)
  double.complex_to_complex(-1, cx, cy_double)
  single.complex_to_complex(-1, cx, cy_single)
  let mut scale = 1.0
  let mut j = 0
  while j < 2 * n {
    let magnitude = cy_double[j].abs().to_double()
    if magnitude > scale {
      scale = magnitude
    }
    j = j + 1
  }
  let mut worst = 0.0
  j = 0
  while j < 2 * n {
    let difference = (cy_single[j] - cy_double[j]).abs().to_double()
    if difference > worst {
      worst = difference
    }
    j = j + 1
  }
  println("DEVIATION single against double = \{worst / scale} of the spectrum")
}

///|
/// The time of `iters` calls of `f`, in nanoseconds per call.
fn time_iters(f : () -> Unit, iters : Int32) -> Double {
  let ts = @bench.monotonic_clock_start()
  let mut i = 0
  while i < iters {
    f()
    i = i + 1
  }
  @bench.monotonic_clock_end(ts) * 1000.0 / iters.to_double()
}

///|
/// The median of the numbers of an array.
fn median(values : Array[Double]) -> Double {
  let sorted = Array::Array(capacity=values.length())
  let mut i = 0
  while i < values.length() {
    sorted.push(values[i])
    i = i + 1
  }
  // the insertion sort, the array is short
  i = 1
  while i < sorted.length() {
    let value = sorted[i]
    let mut j = i - 1
    while j >= 0 && sorted[j] > value {
      sorted[j + 1] = sorted[j]
      j = j - 1
    }
    sorted[j + 1] = value
    i = i + 1
  }
  sorted[sorted.length() / 2]
}

///|
/// The smallest of the numbers of an array.
fn min_of(values : Array[Double]) -> Double {
  let mut smallest = values[0]
  let mut i = 1
  while i < values.length() {
    if values[i] < smallest {
      smallest = values[i]
    }
    i = i + 1
  }
  smallest
}

///|
/// The largest of the numbers of an array.
fn max_of(values : Array[Double]) -> Double {
  let mut largest = values[0]
  let mut i = 1
  while i < values.length() {
    if values[i] > largest {
      largest = values[i]
    }
    i = i + 1
  }
  largest
}

///|
fn make_floats(n : Int32) -> Array[Float] {
  let a = Array::Array(capacity=n)
  let mut i = 0
  while i < n {
    let v = i.to_int64() * 2654435761L % 1000L
    a.push(Float::from_double(v.to_double() / 1000.0 - 0.5))
    i = i + 1
  }
  a
}
