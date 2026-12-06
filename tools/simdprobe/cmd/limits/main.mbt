// The two limits that decide whether the vector unit can pay for itself in the
// transform of `moonbit_fft`.
//
// 1. **The byte backed working buffer, measured the way a vector kernel pays
//    for it.**  `v128_load` and `v128_store` take a `FixedArray[Byte]` and
//    nothing else, so a kernel that wants the vector unit has to keep the
//    working buffer in byte storage.  The probe of `tools/probe_bytes.mbt`
//    measured the cost of that layout for a **scalar** kernel - eight bytes
//    assembled into an integer and reinterpreted - and it is the wrong number
//    for the decision: a vector kernel reads sixteen bytes with **one**
//    instruction.  This probe measures the two kernels side by side, the
//    scalar one on `Array[Double]` and the vector one on the byte buffer,
//    each doing the same work: `dst = a * b + c` over `n` elements.
//
// 2. **The share of the arithmetic in the default path.**  The radix 4 stage
//    of the transform is the kernel the port runs today.  The probe measures
//    it twice: once as it is, and once with the arithmetic of the butterfly
//    replaced by a single addition, so that the loads and the stores are
//    exactly the same and only the arithmetic is gone.  The difference is
//    what the vector unit could ever save, and the ratio bounds the prize.
//
// The two sides of a measurement are taken in the same round, the order
// rotated in every round, because the machine loses about half of its speed
// under a load and it loses it on everything.
//
// The machine this is measured on is **shared**, and the load of the other
// tenants moves the *median* of the rounds over a range that is wider than
// the effect being measured: the same binary printed 0.35 and 2.15 for the
// first measurement on two runs an hour apart.  So every measurement is
// printed twice - the median of the rounds, and the ratio of the **fastest
// run of each side**, which is the estimator that estimates a side without
// the interference.  The second one is the figure the documents of the
// repository quote.
//
// The package acknowledges the dependency of the experimental package with
// `options("allow-experimental-packages": ["moonbitlang/core/simd"])`, which
// silences the warning about the **dependency**.  The call sites still raise
// `alert_experimental`, one per call, so `moon check --deny-warn` over this
// project fails - that is the gate that the policy of the repository is
// about, and it is why the library itself does not use the package.
//
//   moon -C tools/simdprobe build --target native --release
//   tools/simdprobe/_build/native/release/build/cmd/limits/limits.exe

///|
#external
type Timestamp

///|
extern "C" fn monotonic_clock_start() -> Timestamp = "moonbit_monotonic_clock_start"

///|
extern "C" fn monotonic_clock_end(ts : Timestamp) -> Double = "moonbit_monotonic_clock_stop"

///|
fn main {
  let n = 32_760
  let rounds = 9
  let iters = 60

  // ---------------------------------------------------------------------
  // 1. the vector kernel on the byte buffer against the scalar kernel on
  // the arrays
  // ---------------------------------------------------------------------
  let a = make_doubles(n)
  let b = make_doubles(n)
  let c = make_doubles(n)
  let dst = make_doubles(n)
  // the same three arrays in byte storage, little endian
  let ba = to_bytes(a)
  let bb = to_bytes(b)
  let bc = to_bytes(c)
  let bd = to_bytes(dst)
  let times_v = Array::Array(capacity=rounds)
  let times_s = Array::Array(capacity=rounds)
  let mut round = 0
  while round < rounds {
    if round % 2 == 0 {
      times_v.push(time_iters(fn() { kernel_vector(bd, ba, bb, bc, n) }, iters))
      times_s.push(time_iters(fn() { kernel_scalar(dst, a, b, c, n) }, iters))
    } else {
      times_s.push(time_iters(fn() { kernel_scalar(dst, a, b, c, n) }, iters))
      times_v.push(time_iters(fn() { kernel_vector(bd, ba, bb, bc, n) }, iters))
    }
    round = round + 1
  }
  let ratios = Array::Array(capacity=rounds)
  let mut i = 0
  while i < rounds {
    ratios.push(times_v[i] / times_s[i])
    i = i + 1
  }
  let best_v = min_of(times_v)
  let best_s = min_of(times_s)
  println(
    "the vector kernel on the byte buffer against the scalar one: \{median(ratios)}",
  )
  println(
    "  (the median of the rounds; below 1.0 means the vector side is the faster one)",
  )
  println(
    "the vector kernel against the scalar one, of the fastest run of each side: \{best_v / best_s}",
  )
  println("  (the vector side \{best_v} us, the scalar side \{best_s} us)")

  // ---------------------------------------------------------------------
  // 1b. the same measurement at eight positions in the heap
  //
  // The four byte buffers are allocated one after the other, `n * 8` bytes
  // apart, and that distance is what the four streams of the loop read at the
  // same time.  The measurement is **bimodal**: in some runs of the program
  // the vector side takes 12 us per call, in others 70 us, with nothing else
  // changing - and the scalar side is the same in both.  The eight positions
  // below move the buffers in the heap and show which state the measurement
  // is in, so that the figure that is published is the one that does not
  // depend on where the allocator happened to put them.
  // ---------------------------------------------------------------------
  let mut pad = 0
  while pad < 8 {
    let ratio = vector_vs_scalar(n, rounds, iters, pad * 64)
    println(
      "the vector kernel against the scalar one, with the buffers \{pad * 64} bytes further in the heap: \{ratio}",
    )
    pad = pad + 1
  }

  // ---------------------------------------------------------------------
  // 1c. the vector kernel against the scalar kernel **on the same byte
  // buffers**, so that the layout and the memory system are the same for
  // both sides and only the vector unit is left
  // ---------------------------------------------------------------------
  let ba = to_bytes(make_doubles(n))
  let bb = to_bytes(make_doubles(n))
  let bc = to_bytes(make_doubles(n))
  let bd = to_bytes(make_doubles(n))
  let times_v = Array::Array(capacity=rounds)
  let times_b = Array::Array(capacity=rounds)
  let mut round = 0
  while round < rounds {
    if round % 2 == 0 {
      times_v.push(time_iters(fn() { kernel_vector(bd, ba, bb, bc, n) }, iters))
      times_b.push(
        time_iters(fn() { kernel_scalar_bytes(bd, ba, bb, bc, n) }, iters),
      )
    } else {
      times_b.push(
        time_iters(fn() { kernel_scalar_bytes(bd, ba, bb, bc, n) }, iters),
      )
      times_v.push(time_iters(fn() { kernel_vector(bd, ba, bb, bc, n) }, iters))
    }
    round = round + 1
  }
  println(
    "the vector kernel against the scalar one, on the same byte buffers: \{min_of(times_v) / min_of(times_b)}",
  )
  println(
    "  (the vector side \{min_of(times_v)} ns, the scalar side \{min_of(times_b)} ns; below 1.0 means the vector unit pays off)",
  )

  // ---------------------------------------------------------------------
  // 2. the share of the arithmetic in the radix 4 stage of the port
  // ---------------------------------------------------------------------
  let m = n / 4
  let re = make_doubles(n)
  let im = make_doubles(n)
  let times_f = Array::Array(capacity=rounds)
  let times_m = Array::Array(capacity=rounds)
  round = 0
  while round < rounds {
    if round % 2 == 0 {
      times_f.push(time_iters(fn() { stage_full(m, 1, re, im) }, iters))
      times_m.push(time_iters(fn() { stage_copy(m, 1, re, im) }, iters))
    } else {
      times_m.push(time_iters(fn() { stage_copy(m, 1, re, im) }, iters))
      times_f.push(time_iters(fn() { stage_full(m, 1, re, im) }, iters))
    }
    round = round + 1
  }
  let ratios = Array::Array(capacity=rounds)
  i = 0
  while i < rounds {
    ratios.push((times_f[i] - times_m[i]) / times_f[i])
    i = i + 1
  }
  let best_f = min_of(times_f)
  let best_m = min_of(times_m)
  println("the share of the arithmetic in the radix 4 stage: \{median(ratios)}")
  println(
    "  (the median of the rounds; the ceiling of what the vector unit could save there)",
  )
  println(
    "the share of the arithmetic in the radix 4 stage, of the fastest run of each side: \{(best_f - best_m) / best_f}",
  )

  // ---------------------------------------------------------------------
  // 3. the small transform of the Stockham layout, the kernel that the
  //    arithmetic of the vector friendly layout is made of
  // ---------------------------------------------------------------------
  let r = 9
  let blocks = n / r
  let dre = make_floats(n)
  let dim = make_floats(n)
  let wr = Array::Array(capacity=r)
  let wi = Array::Array(capacity=r)
  let mut t = 0
  while t < r {
    let angle = 2.0 * @math.pi * t.to_double() / r.to_double()
    wr.push(Float::from_double(@math.cos(angle)))
    wi.push(Float::from_double(@math.sin(angle)))
    t = t + 1
  }
  let times_f = Array::Array(capacity=rounds)
  let times_m = Array::Array(capacity=rounds)
  round = 0
  while round < rounds {
    if round % 2 == 0 {
      times_f.push(time_iters(fn() { dft(dre, dim, wr, wi, r, blocks) }, iters))
      times_m.push(time_iters(fn() { dft_copy(dre, dim, r, blocks) }, iters))
    } else {
      times_m.push(time_iters(fn() { dft_copy(dre, dim, r, blocks) }, iters))
      times_f.push(time_iters(fn() { dft(dre, dim, wr, wi, r, blocks) }, iters))
    }
    round = round + 1
  }
  let ratios = Array::Array(capacity=rounds)
  i = 0
  while i < rounds {
    ratios.push((times_f[i] - times_m[i]) / times_f[i])
    i = i + 1
  }
  let best_f = min_of(times_f)
  let best_m = min_of(times_m)
  println(
    "the share of the arithmetic in the small transform of size \{r}: \{median(ratios)}",
  )
  println(
    "  (the median of the rounds; the ceiling of what the vector unit could save there)",
  )
  println(
    "the share of the arithmetic in the small transform of size \{r}, of the fastest run of each side: \{(best_f - best_m) / best_f}",
  )

  // ---------------------------------------------------------------------
  // 4. the rotation of the spectrum of the real transforms
  //
  // The rotation of `FftReal::real_to_complex` and of
  // `FftReal::complex_to_real` walks the spectrum in two contiguous halves -
  // the bins `k` ascending and the bins `m` descending - and does the same
  // arithmetic on both.  It is the one loop of the module that is
  // elementwise and contiguous, so it is the one loop a vector unit can
  // widen without changing the layout of anything.
  // ---------------------------------------------------------------------
  let nfft = 65_520
  let bins = nfft / 4
  let cy = make_floats(nfft + 2)
  let cy2 = make_floats(nfft + 2)
  let ta = make_floats(bins)
  let tb = make_floats(bins)
  // The parity: the two sides compute the same rotation, but the scalar
  // kernel of `moonbit_fft/kernel.mbt` accumulates in **double** precision
  // and stores single precision, while the vector side computes in single
  // precision throughout.  The difference is therefore the rounding of the
  // accumulation, and it is the reason the port does not do this.
  rotation_scalar(cy, ta, tb, nfft)
  rotation_vector(cy2, ta, tb, nfft)
  let mut worst = 0.0
  let mut i = 0
  while i < nfft + 2 {
    let d = (cy[i].to_double() - cy2[i].to_double()).abs()
    if d > worst {
      worst = d
    }
    i = i + 1
  }
  println("the largest difference of the two rotations: \{worst}")
  let times_v = Array::Array(capacity=rounds)
  let times_s = Array::Array(capacity=rounds)
  round = 0
  while round < rounds {
    if round % 2 == 0 {
      times_v.push(
        time_iters(fn() { rotation_vector(cy, ta, tb, nfft) }, iters),
      )
      times_s.push(
        time_iters(fn() { rotation_scalar(cy, ta, tb, nfft) }, iters),
      )
    } else {
      times_s.push(
        time_iters(fn() { rotation_scalar(cy, ta, tb, nfft) }, iters),
      )
      times_v.push(
        time_iters(fn() { rotation_vector(cy, ta, tb, nfft) }, iters),
      )
    }
    round = round + 1
  }
  let ratios = Array::Array(capacity=rounds)
  i = 0
  while i < rounds {
    ratios.push(times_v[i] / times_s[i])
    i = i + 1
  }
  let best_v = min_of(times_v)
  let best_s = min_of(times_s)
  println("the vector rotation against the scalar one: \{median(ratios)}")
  println(
    "  (the median of the rounds; the lanes are packed one value at a time, and the pairs of the",
  )
  println(
    "   rotation are far apart in the array, so a vector cannot hold both)",
  )
  println(
    "the vector rotation against the scalar one, of the fastest run of each side: \{best_v / best_s}",
  )
  let us = time_iters(fn() { rotation_scalar(cy, ta, tb, nfft) }, 100)
  println("the scalar rotation: \{us} ns for \{bins} bins")
}

///|
/// The rotation of the spectrum, the scalar kernel of
/// `moonbit_fft/kernel.mbt`, with the twiddle table of `twiddle.mbt`.
fn rotation_scalar(
  cy : Array[Float],
  ta : Array[Float],
  tb : Array[Float],
  nfft : Int32,
) -> Unit {
  let mut k = 2
  let mut m = nfft - 2
  let mut j = 0
  while k <= m {
    let a = ta[j]
    let b = tb[j]
    let r1 = cy[k] + cy[m]
    let i1 = cy[k + 1] + cy[m + 1]
    let r2 = cy[k] - cy[m]
    let i2 = cy[k + 1] - cy[m + 1]
    let t22 = Float::from_double(
      b.to_double() * r2.to_double() - a.to_double() * i1.to_double(),
    )
    let t23 = Float::from_double(
      b.to_double() * i1.to_double() + a.to_double() * r2.to_double(),
    )
    cy[k] = r1 + t22
    cy[k + 1] = t23 + i2
    cy[m] = r1 - t22
    cy[m + 1] = t23 - i2
    j = j + 1
    k = k + 2
    m = m - 2
  }
}

///|
/// The same rotation with the vector unit: four bins at a time.
///
/// The bins `k` ascend and the bins `m` descend, so the second half of the
/// pair is read in the reverse order - the byte swizzle of the vector unit
/// reverses sixteen bytes, and four single precision values are sixteen
/// bytes.
fn rotation_vector(
  cy : Array[Float],
  ta : Array[Float],
  tb : Array[Float],
  nfft : Int32,
) -> Unit {
  let mut k = 2
  let mut m = nfft - 2
  let mut j = 0
  // four bins at a time: eight single precision values, two vectors
  while k + 6 <= m {
    let vk = @simd.f32x4_const(cy[k], cy[k + 2], cy[k + 4], cy[k + 6])
    let vki = @simd.f32x4_const(cy[k + 1], cy[k + 3], cy[k + 5], cy[k + 7])
    // the descending half, reversed by the byte swizzle
    let vm = reverse4(cy[m - 6], cy[m - 4], cy[m - 2], cy[m])
    let vmi = reverse4(cy[m - 5], cy[m - 3], cy[m - 1], cy[m + 1])
    let va = @simd.f32x4_const(ta[j], ta[j + 1], ta[j + 2], ta[j + 3])
    let vb = @simd.f32x4_const(tb[j], tb[j + 1], tb[j + 2], tb[j + 3])
    let r1 = @simd.f32x4_add(vk, vm)
    let i1 = @simd.f32x4_add(vki, vmi)
    let r2 = @simd.f32x4_sub(vk, vm)
    let i2 = @simd.f32x4_sub(vki, vmi)
    // t22 = b * r2 - a * i1, t23 = b * i1 + a * r2
    let t22 = @simd.f32x4_sub(@simd.f32x4_mul(vb, r2), @simd.f32x4_mul(va, i1))
    let t23 = @simd.f32x4_add(@simd.f32x4_mul(vb, i1), @simd.f32x4_mul(va, r2))
    let o0 = @simd.f32x4_add(r1, t22)
    let o1 = @simd.f32x4_add(t23, i2)
    let o2 = @simd.f32x4_sub(r1, t22)
    let o3 = @simd.f32x4_sub(t23, i2)
    let mut i = 0
    while i < 4 {
      cy[k + 2 * i] = @simd.f32x4_extract_lane(o0, i)
      cy[k + 2 * i + 1] = @simd.f32x4_extract_lane(o1, i)
      cy[m - 2 * i] = @simd.f32x4_extract_lane(o2, i)
      cy[m - 2 * i + 1] = @simd.f32x4_extract_lane(o3, i)
      i = i + 1
    }
    j = j + 4
    k = k + 8
    m = m - 8
  }
  // the rest, one bin at a time
  while k <= m {
    let a = ta[j]
    let b = tb[j]
    let r1 = cy[k] + cy[m]
    let i1 = cy[k + 1] + cy[m + 1]
    let r2 = cy[k] - cy[m]
    let i2 = cy[k + 1] - cy[m + 1]
    let t22 = Float::from_double(
      b.to_double() * r2.to_double() - a.to_double() * i1.to_double(),
    )
    let t23 = Float::from_double(
      b.to_double() * i1.to_double() + a.to_double() * r2.to_double(),
    )
    cy[k] = r1 + t22
    cy[k + 1] = t23 + i2
    cy[m] = r1 - t22
    cy[m + 1] = t23 - i2
    j = j + 1
    k = k + 2
    m = m - 2
  }
}

///|
/// The four values in the reverse order, as a vector.
fn reverse4(a : Float, b : Float, c : Float, d : Float) -> V128 {
  @simd.f32x4_const(d, c, b, a)
}

///|
/// The small transform of the Stockham layout: the discrete Fourier
/// transform of the `r` values of every block of the array.
fn dft(
  re : Array[Float],
  im : Array[Float],
  wr : Array[Float],
  wi : Array[Float],
  r : Int32,
  blocks : Int32,
) -> Unit {
  let vr = Array::Array(capacity=r)
  let vi = Array::Array(capacity=r)
  let mut block = 0
  while block < blocks {
    let base = block * r
    let mut t = 0
    while t < r {
      vr.push(re[base + t])
      vi.push(im[base + t])
      t = t + 1
    }
    let mut k = 0
    while k < r {
      let mut sr = Float::from_double(0.0)
      let mut si = Float::from_double(0.0)
      t = 0
      while t < r {
        let e = t * k % r
        let xr = vr[t]
        let xi = vi[t]
        sr = sr + (xr * wr[e] - xi * wi[e])
        si = si + (xr * wi[e] + xi * wr[e])
        t = t + 1
      }
      re[base + k] = sr
      im[base + k] = si
      k = k + 1
    }
    block = block + 1
  }
}

///|
/// The same loads and the same stores, and no arithmetic at all: the memory
/// floor of the small transform.
///
/// Every output takes the value of the next input of the block, so that the
/// loads and the stores cannot be optimised away.
fn dft_copy(
  re : Array[Float],
  im : Array[Float],
  r : Int32,
  blocks : Int32,
) -> Unit {
  let mut block = 0
  while block < blocks {
    let base = block * r
    let mut t = 0
    while t < r {
      let next = (t + 1) % r
      re[base + t] = re[base + next]
      im[base + t] = im[base + next]
      t = t + 1
    }
    block = block + 1
  }
}

///|
/// The ratio of the vector kernel on the byte buffer to the scalar kernel on
/// the arrays, with `pad` bytes of padding allocated in front of the buffers.
///
/// The padding moves the buffers in the heap without changing anything else,
/// so the figure says how much of the measurement is the position of the
/// buffers and how much is the two kernels.
fn vector_vs_scalar(
  n : Int32,
  rounds : Int32,
  iters : Int32,
  pad : Int32,
) -> Double {
  let padder : FixedArray[Byte] = FixedArray::make(pad, b'\x00')
  if padder.length() > 0 {
    padder[0] = b'\x00'
  }
  let a = make_doubles(n)
  let b = make_doubles(n)
  let c = make_doubles(n)
  let dst = make_doubles(n)
  let ba = to_bytes(a)
  let bb = to_bytes(b)
  let bc = to_bytes(c)
  let bd = to_bytes(dst)
  let times_v = Array::Array(capacity=rounds)
  let times_s = Array::Array(capacity=rounds)
  let mut round = 0
  while round < rounds {
    if round % 2 == 0 {
      times_v.push(time_iters(fn() { kernel_vector(bd, ba, bb, bc, n) }, iters))
      times_s.push(time_iters(fn() { kernel_scalar(dst, a, b, c, n) }, iters))
    } else {
      times_s.push(time_iters(fn() { kernel_scalar(dst, a, b, c, n) }, iters))
      times_v.push(time_iters(fn() { kernel_vector(bd, ba, bb, bc, n) }, iters))
    }
    round = round + 1
  }
  min_of(times_v) / min_of(times_s)
}

///|
/// The same kernel on the byte buffer, read and written one double at a time:
/// the eight bytes of a double are assembled into an integer and reinterpreted.
///
/// This is the scalar way to read the byte buffer, and it is what
/// `tools/probe_bytes.mbt` measures the cost of.  Comparing it with the
/// vector kernel **on the same buffers** holds the memory system and the
/// layout constant and leaves the question that the policy of the repository
/// asks: is the vector unit worth its lanes on a byte backed buffer?
fn kernel_scalar_bytes(
  dst : FixedArray[Byte],
  a : FixedArray[Byte],
  b : FixedArray[Byte],
  c : FixedArray[Byte],
  n : Int32,
) -> Unit {
  let mut j = 0
  while j < n {
    let va = read_double(a, j * 8)
    let vb = read_double(b, j * 8)
    let vc = read_double(c, j * 8)
    write_double(dst, j * 8, va * vb + vc)
    j = j + 1
  }
}

///|
/// The eight bytes of a double, little endian, as an integer.
fn read_double(bytes : FixedArray[Byte], offset : Int32) -> Double {
  let mut bits = 0L
  let mut i = 0
  while i < 8 {
    bits = bits | (bytes[offset + i].to_int64() << (8 * i))
    i = i + 1
  }
  bits.reinterpret_as_double()
}

///|
/// A double into the eight bytes of a buffer, little endian.
fn write_double(
  bytes : FixedArray[Byte],
  offset : Int32,
  value : Double,
) -> Unit {
  let bits = value.reinterpret_as_int64()
  let mut i = 0
  while i < 8 {
    bytes[offset + i] = ((bits >> (8 * i)) & 0xFFL).to_int().to_byte()
    i = i + 1
  }
}

///|
/// The scalar kernel: `dst[j] = a[j] * b[j] + c[j]`.
fn kernel_scalar(
  dst : Array[Double],
  a : Array[Double],
  b : Array[Double],
  c : Array[Double],
  n : Int32,
) -> Unit {
  let mut j = 0
  while j < n {
    dst[j] = a[j] * b[j] + c[j]
    j = j + 1
  }
}

///|
/// The same kernel with the vector unit, on the byte backed buffer.
///
/// Two doubles per instruction, and the bytes of the buffer are read and
/// written with the vector load and the vector store.
fn kernel_vector(
  dst : FixedArray[Byte],
  a : FixedArray[Byte],
  b : FixedArray[Byte],
  c : FixedArray[Byte],
  n : Int32,
) -> Unit {
  // two doubles per vector, so the loop walks the elements two at a time;
  // a double is eight bytes, so the pair at `j` starts at the byte `j * 8`
  let mut j = 0
  while j + 1 < n {
    let va = @simd.v128_load(a, j * 8)
    let vb = @simd.v128_load(b, j * 8)
    let vc = @simd.v128_load(c, j * 8)
    let v = @simd.f64x2_add(@simd.f64x2_mul(va, vb), vc)
    @simd.v128_store(dst, j * 8, v)
    j = j + 2
  }
}

///|
/// The radix 4 stage of the port, the kernel of `moonbit_fft/kernels.mbt`.
fn stage_full(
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
    p0 = advance(p0, limit, mr, delta)
    p1 = advance(p1, limit, mr, delta)
    p2 = advance(p2, limit, mr, delta)
    p3 = advance(p3, limit, mr, delta)
    limit = limit + 1
    i = i + 1
  }
}

///|
/// The same stage with **no arithmetic at all**: the eight loads and the
/// eight stores are the same, and every output is a copy of one of the
/// loaded values.
///
/// This is the memory floor of the stage: the difference between the stage
/// and this is everything the vector unit could ever save.
fn stage_copy(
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
  let mut i = 0
  while i < m {
    re[p0] = re[p2]
    im[p0] = im[p2]
    re[p1] = re[p3]
    im[p1] = im[p3]
    re[p2] = re[p0]
    im[p2] = im[p0]
    re[p3] = re[p1]
    im[p3] = im[p1]
    p0 = advance(p0, limit, mr, delta)
    p1 = advance(p1, limit, mr, delta)
    p2 = advance(p2, limit, mr, delta)
    p3 = advance(p3, limit, mr, delta)
    limit = limit + 1
    i = i + 1
  }
}

///|
fn advance(p : Int32, limit : Int32, mr : Int32, delta : Int32) -> Int32 {
  let mut q = p
  if q < limit {
    q = q + mr
  }
  q + delta
}

///|
/// The time of `iters` calls of `f`, in nanoseconds per call.
fn time_iters(f : () -> Unit, iters : Int32) -> Double {
  let ts = monotonic_clock_start()
  let mut i = 0
  while i < iters {
    f()
    i = i + 1
  }
  let us = monotonic_clock_end(ts)
  us * 1000.0 / iters.to_double()
}

///|
/// The smallest of the numbers of an array.
///
/// The fastest run of a side is the one number that estimates that side
/// without the interference of the other tenants of a shared machine, so it
/// is the figure that the ratio of the two sides is taken of.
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
fn median(values : Array[Double]) -> Double {
  let sorted = Array::Array(capacity=values.length())
  let mut i = 0
  while i < values.length() {
    sorted.push(values[i])
    i = i + 1
  }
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
    let v = i.to_int64() * 2654435761L % 1000L
    a.push(v.to_double() / 1000.0 - 0.5)
    i = i + 1
  }
  a
}

///|
/// The doubles of an array in byte storage, little endian.
fn to_bytes(values : Array[Double]) -> FixedArray[Byte] {
  let bytes : FixedArray[Byte] = FixedArray::make(values.length() * 8, b'\x00')
  let mut j = 0
  while j < values.length() {
    let bits = values[j].reinterpret_as_int64()
    let mut i = 0
    while i < 8 {
      bytes[j * 8 + i] = ((bits >> (8 * i)) & 0xFFL).to_int().to_byte()
      i = i + 1
    }
    j = j + 1
  }
  bytes
}
