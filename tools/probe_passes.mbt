// The cost of the passes around the transform, and of the layout of the
// working buffer.
//
// The transform of the port moves its data through two conversion passes: the
// input pass reads the interleaved floats of the API and writes the split
// doubles of the plan, the output pass reads them back and writes the
// interleaved floats of the result.  The real valued transform of
// `FftReal` adds a third pass, the scaled copy of the real samples.
//
// This probe measures those passes and the butterfly of the radix 4 in the
// two layouts the working buffer could have, so that the decisions about
// them are made on numbers instead of on an opinion.  The numbers it prints
// are the ones the `README.md` of `tools/v128probe` and the comments of
// `moonbit_fft/kernel.mbt` refer to.
//
// The passes are printed as the cost of **one** pass over the data, and the
// two layouts of the butterfly are compared by the median of their **paired**
// rounds: the two of them are measured in the same round, the order of the
// sides rotated in every round.  The machine loses about half of its speed
// under a load and it loses it on everything, so a figure that was measured
// at another time says nothing about the other one; the ratio of a round
// does.
//
// The clock of `moonbitlang/core/bench` is declared here because a
// standalone file cannot import a package of `moonbitlang/core`.  The
// elapsed time is in microseconds.
//
// ```powershell
// moon run --target native --release tools/probe_passes.mbt
// ```
//
// The two traps of the measurements this harness replaces are carried here.
// The elapsed time is the difference of two timestamps that the clock itself
// took, and the helper below turns it into nanoseconds with the factor of
// 1000 that the unit change needs; and every measured loop lives in a top
// level function, so that a closure over a mutable variable cannot allocate
// on every iteration and swamp the arithmetic that is being measured.

// The monotonic clock of `moonbitlang/core/bench`, declared here because a
// standalone file cannot import a package of `moonbitlang/core`.  The
// elapsed time is in microseconds.
#external
type Timestamp

extern "C" fn monotonic_clock_start() -> Timestamp = "moonbit_monotonic_clock_start"

extern "C" fn monotonic_clock_end(ts : Timestamp) -> Double = "moonbit_monotonic_clock_stop"

///|
fn main {
  let n = 32760
  let nfft = 65520
  let iters = 100
  let count = 20
  let src = make_floats(2 * n)
  let dst = make_floats(2 * n)
  let re = make_doubles(n)
  let im = make_doubles(n)
  let buf = make_doubles(2 * n)
  let rx = make_floats(nfft)
  let cy = make_floats(nfft + 2)
  let input_ns = best_ns(fn() { input_pass(src, re, im, n, iters) }, count)
  let output_ns = best_ns(fn() { output_pass(re, im, dst, n, iters) }, count)
  let copy_ns = best_ns(fn() { scaled_copy(rx, cy, nfft, iters) }, count)
  // The three passes are measured in a batch of `iters` passes, so the time of
  // the batch is divided by the number of passes: the figures printed are the
  // cost of **one** pass over the data.
  let passes = iters.to_double()
  println(
    "n=\{n}: input pass \{input_ns / passes} ns, output pass \{output_ns / passes} ns, per pass",
  )
  println(
    "nfft=\{nfft}: the scaled copy of the real samples \{copy_ns / passes} ns",
  )
  // the conversion pass of the interleaved layout, the counterpart of the
  // input pass above
  let inter_pass_ns = best_ns(fn() { input_pass_interleaved(src, buf, n, iters) }, count)
  println(
    "n=\{n}: the conversion pass of the interleaved layout \{inter_pass_ns / passes} ns, per pass",
  )
  // the butterfly of the radix 4 in the two layouts of the working buffer
  let m = n / 4
  let split_ns = best_ns_unit(fn() { stage_r4_mu1_split(m, 1, re, im) }, count)
  let inter_ns = best_ns_unit(fn() { stage_r4_mu1_interleaved(m, 1, buf) }, count)
  println(
    "the radix 4 stage, m=\{m}: split \{split_ns} ns, interleaved \{inter_ns} ns",
  )
  // The ratio of the two layouts, measured in the same round with the order
  // of the sides rotated in every round.  The machine loses about half of its
  // speed under a load and it loses it on everything, so a figure that was
  // measured at another time says nothing about the other one; the ratio of a
  // round does, and the median of the rounds is the number that counts.
  let rounds = 9
  let ratios = Array::Array(capacity=rounds)
  let mut round = 0
  while round < rounds {
    let ratio = if round % 2 == 0 {
      let s = time_ns_unit(fn() { stage_r4_mu1_split(m, 1, re, im) }, count)
      let i = time_ns_unit(fn() { stage_r4_mu1_interleaved(m, 1, buf) }, count)
      i / s
    } else {
      let i = time_ns_unit(fn() { stage_r4_mu1_interleaved(m, 1, buf) }, count)
      let s = time_ns_unit(fn() { stage_r4_mu1_split(m, 1, re, im) }, count)
      i / s
    }
    ratios.push(ratio)
    round = round + 1
  }
  println(
    "the interleaved stage against the split one, the median of \{rounds} paired rounds: \{median(ratios)}",
  )
}

///|
/// The time of `count` calls of `f`, in nanoseconds per call.
///
/// It is one round of the measurement, without the repetition of
/// `best_ns_unit`: the paired rounds take one of these per side.
fn time_ns_unit(f : () -> Unit, count : Int32) -> Double {
  let ts = monotonic_clock_start()
  let mut i = 0
  while i < count {
    f()
    i = i + 1
  }
  let us = monotonic_clock_end(ts)
  us * 1000.0 / count.to_double()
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
/// The input pass of `dft_from_to_plan`: interleaved floats to split
/// doubles.
fn input_pass(
  src : Array[Float],
  re : Array[Double],
  im : Array[Double],
  n : Int32,
  iters : Int32,
) -> Double {
  let mut round = 0
  while round < iters {
    let mut j = 0
    while j < n {
      re[j] = src[2 * j].to_double()
      im[j] = src[2 * j + 1].to_double()
      j = j + 1
    }
    round = round + 1
  }
  re[0] + im[0]
}

///|
/// The output pass of `dft_from_to_plan`: split doubles to interleaved
/// floats.
fn output_pass(
  re : Array[Double],
  im : Array[Double],
  dst : Array[Float],
  n : Int32,
  iters : Int32,
) -> Double {
  let mut round = 0
  while round < iters {
    let mut j = 0
    while j < n {
      dst[2 * j] = Float::from_double(re[j])
      dst[2 * j + 1] = Float::from_double(im[j])
      j = j + 1
    }
    round = round + 1
  }
  dst[0].to_double() + dst[1].to_double()
}

///|
/// The scaled copy of the real transform: `nfft` real samples into the
/// complex array, backwards.
fn scaled_copy(
  rx : Array[Float],
  cy : Array[Float],
  nfft : Int32,
  iters : Int32,
) -> Double {
  let half = Float::from_double(0.5)
  let mut round = 0
  while round < iters {
    let mut i = nfft - 1
    while i >= 0 {
      cy[i] = half * rx[i]
      i = i - 1
    }
    round = round + 1
  }
  cy[0].to_double()
}

///|
/// The conversion pass of the **interleaved** working buffer: the interleaved
/// floats of the API go into the interleaved doubles of the buffer.
///
/// It is the counterpart of `input_pass` for the layout that keeps the real
/// and the imaginary part of a point next to each other, and it is measured
/// next to it because the two layouts are only comparable if the conversion
/// around them is comparable.
fn input_pass_interleaved(
  src : Array[Float],
  buf : Array[Double],
  n : Int32,
  iters : Int32,
) -> Double {
  let mut round = 0
  while round < iters {
    let mut j = 0
    while j < n {
      buf[2 * j] = src[2 * j].to_double()
      buf[2 * j + 1] = src[2 * j + 1].to_double()
      j = j + 1
    }
    round = round + 1
  }
  buf[0] + buf[1]
}

///|
/// The butterfly of the radix 4 with the twist 1, as `kernels.mbt` has it.
fn stage_r4_mu1_split(
  m : Int32,
  kfac : Int32,
  re : Array[Double],
  im : Array[Double],
) -> Unit {
  let mr = m * 4
  let delta = 1 - m * kfac
  let mut limit = m * kfac
  let mut p0 = m * (0 * kfac % 4)
  let mut p1 = m * (1 * kfac % 4)
  let mut p2 = m * (2 * kfac % 4)
  let mut p3 = m * (3 * kfac % 4)
  let c1 = 0.9999999999999998
  let mut i = 0
  while i < m {
    let t1r = re[p0] + re[p2]
    let t1i = im[p0] + im[p2]
    let t2r = re[p1] + re[p3]
    let t2i = im[p1] + im[p3]
    let y1r = re[p0] - re[p2]
    let y1i = im[p0] - im[p2]
    let y3r = c1 * (re[p1] - re[p3])
    let y3i = c1 * (im[p1] - im[p3])
    re[p0] = t1r + t2r
    im[p0] = t1i + t2i
    re[p1] = y1r - y3i
    im[p1] = y1i + y3r
    re[p2] = t1r - t2r
    im[p2] = t1i - t2i
    re[p3] = y1r + y3i
    im[p3] = y1i - y3r
    if p0 < limit {
      p0 = p0 + mr
    }
    p0 = p0 + delta
    if p1 < limit {
      p1 = p1 + mr
    }
    p1 = p1 + delta
    if p2 < limit {
      p2 = p2 + mr
    }
    p2 = p2 + delta
    if p3 < limit {
      p3 = p3 + mr
    }
    p3 = p3 + delta
    limit = limit + 1
    i = i + 1
  }
}

///|
/// The same butterfly with an interleaved working buffer: the real and the
/// imaginary part of a point are neighbours.
fn stage_r4_mu1_interleaved(
  m : Int32,
  kfac : Int32,
  buf : Array[Double],
) -> Unit {
  let mr = m * 4
  let delta = 1 - m * kfac
  let mut limit = m * kfac
  let mut p0 = 2 * (m * (0 * kfac % 4))
  let mut p1 = 2 * (m * (1 * kfac % 4))
  let mut p2 = 2 * (m * (2 * kfac % 4))
  let mut p3 = 2 * (m * (3 * kfac % 4))
  let c1 = 0.9999999999999998
  let mut i = 0
  while i < m {
    let t1r = buf[p0] + buf[p2]
    let t1i = buf[p0 + 1] + buf[p2 + 1]
    let t2r = buf[p1] + buf[p3]
    let t2i = buf[p1 + 1] + buf[p3 + 1]
    let y1r = buf[p0] - buf[p2]
    let y1i = buf[p0 + 1] - buf[p2 + 1]
    let y3r = c1 * (buf[p1] - buf[p3])
    let y3i = c1 * (buf[p1 + 1] - buf[p3 + 1])
    buf[p0] = t1r + t2r
    buf[p0 + 1] = t1i + t2i
    buf[p1] = y1r - y3i
    buf[p1 + 1] = y1i + y3r
    buf[p2] = t1r - t2r
    buf[p2 + 1] = t1i - t2i
    buf[p3] = y1r + y3i
    buf[p3 + 1] = y1i - y3r
    if p0 < limit {
      p0 = p0 + mr
    }
    p0 = p0 + delta
    if p1 < limit {
      p1 = p1 + mr
    }
    p1 = p1 + delta
    if p2 < limit {
      p2 = p2 + mr
    }
    p2 = p2 + delta
    if p3 < limit {
      p3 = p3 + mr
    }
    p3 = p3 + delta
    limit = limit + 1
    i = i + 1
  }
}

///|
/// The best of five rounds of `count` calls, in nanoseconds per call.
fn best_ns(f : () -> Double, count : Int32) -> Double {
  let mut w = 0
  while w < 3 {
    let _ = f()
    w = w + 1
  }
  let mut best = 1.0e300
  let mut round = 0
  while round < 5 {
    let ts = monotonic_clock_start()
    let mut i = 0
    while i < count {
      let _ = f()
      i = i + 1
    }
    let us = monotonic_clock_end(ts)
    let per = us * 1000.0 / count.to_double()
    if per < best {
      best = per
    }
    round = round + 1
  }
  best
}

///|
/// The same for a function that returns nothing.
fn best_ns_unit(f : () -> Unit, count : Int32) -> Double {
  let mut w = 0
  while w < 3 {
    f()
    w = w + 1
  }
  let mut best = 1.0e300
  let mut round = 0
  while round < 5 {
    let ts = monotonic_clock_start()
    let mut i = 0
    while i < count {
      f()
      i = i + 1
    }
    let us = monotonic_clock_end(ts)
    let per = us * 1000.0 / count.to_double()
    if per < best {
      best = per
    }
    round = round + 1
  }
  best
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

///|
fn make_doubles(n : Int32) -> Array[Double] {
  let a = Array::Array(capacity=n)
  let mut i = 0
  while i < n {
    a.push(0.0)
    i = i + 1
  }
  a
}
