///|
/// The single precision path of the transform.
///
/// The port accumulates in double precision on purpose: the Java original
/// accumulates in single precision, so the double precision accumulation is
/// what makes the port land closer to the original than the original lands to
/// itself.  The single precision path gives that up, and it is therefore
/// **opt in**: `FftComplex::new_f32` builds a transform that computes in
/// single precision, and every other entry of the module keeps the double
/// precision behaviour.
///
/// The path is the Stockham autosort of `stockham.mbt` in single precision:
/// the butterflies of a stage read and write neighbouring values, which is
/// the layout that a vector unit can read.  The roots of the small transforms
/// are the exact roots of unity, rounded to single precision.
///
/// The precision contract of the path is in the README of the module.

///|
/// The plan of a single precision transform.
///
/// The factors of the length are the ones of the double precision plan; only
/// the working buffers are single precision.  The Stockham autosort needs two
/// pairs of them, one for the layout of the stage that runs and one for the
/// layout of the stage that comes next.
priv struct FftPlan32 {
  n : Int32
  radix : Array[Int32]
  m : Array[Int32]
  kfac : Array[Int32]
  buf_re : Array[Float]
  buf_im : Array[Float]
  buf2_re : Array[Float]
  buf2_im : Array[Float]
}

///|
/// Builds the single precision plan of a length.
fn build_plan32(n : Int32) -> FftPlan32 {
  let radix = coprime_factors(n)
  let k = radix.length()
  let m = Array::Array(capacity=k)
  let kfac = Array::Array(capacity=k)
  let mut j = 0
  while j < k {
    let r = radix[j]
    let mi = n / r
    m.push(mi)
    kfac.push(mod_inverse(mi, r))
    j = j + 1
  }
  {
    n,
    radix,
    m,
    kfac,
    buf_re: zerosf(n),
    buf_im: zerosf(n),
    buf2_re: zerosf(n),
    buf2_im: zerosf(n),
  }
}

///|
/// The cached single precision plans, indexed by the position of the length in
/// the table of the valid lengths.
let plan_cache32 : Array[FftPlan32?] = {
  let a = Array::Array(capacity=ntable.length())
  let mut i = 0
  while i < ntable.length() {
    a.push(None)
    i = i + 1
  }
  a
}

///|
/// Returns the single precision plan of a length, building it if it is not
/// cached yet.
///
/// The cache of the single precision plans shares its budget with the cache
/// of the double precision ones, so that the plans of the module hold at most
/// `plan_cache_budget` elements in total.
fn plan_for32(n : Int32) -> FftPlan32 {
  let index = lower_bound(n)
  if index >= ntable.length() || ntable[index] != n {
    abort("the transform length " + n.to_string() + " is not supported")
  }
  match plan_cache32[index] {
    Some(plan) => plan
    None => {
      let plan = build_plan32(n)
      if plan_cache_cost[0] + n > plan_cache_budget {
        clear_plan_caches()
      }
      plan_cache32[index] = Some(plan)
      plan_cache_cost[0] = plan_cache_cost[0] + n
      plan
    }
  }
}

///|
/// Transforms the `n` complex points of `cx` into `cy` in single precision.
///
/// `cx` and `cy` hold interleaved `(real, imaginary)` pairs.  The transform
/// runs in the workspace of the plan, so two calls that overlap on the same
/// plan must not both use this function.
fn dft_from_to_f32(
  sign : Int32,
  plan : FftPlan32,
  cx : Array[Float],
  cy : Array[Float],
) -> Unit {
  let n = plan.n
  let re = plan.buf_re
  let im = plan.buf_im
  // The inverse transform is the conjugate of the forward transform of the
  // conjugated input, so only the forward transform is implemented.
  let inverse = sign > 0
  let mut j = 0
  while j < n {
    let vr = cx[2 * j]
    let vi = cx[2 * j + 1]
    re[j] = vr
    im[j] = if inverse { -vi } else { vi }
    j = j + 1
  }
  stockham_plan32(plan, re, im)
  j = 0
  while j < n {
    let vr = re[j]
    let vi = im[j]
    cy[2 * j] = vr
    cy[2 * j + 1] = if inverse { -vi } else { vi }
    j = j + 1
  }
}

///|
/// The Stockham autosort in single precision.
///
/// It is the transform of `stockham.mbt` with single precision arithmetic:
/// the same stages, the same twist and the same permutation, the roots of the
/// small transforms rounded to single precision.
fn stockham_plan32(
  plan : FftPlan32,
  re : Array[Float],
  im : Array[Float],
) -> Unit {
  let n = plan.n
  let radices = plan.radix
  let counts = plan.m
  let twists = plan.kfac
  let levels = radices.length()
  if levels == 0 {
    return
  }
  // The layout of the first stage: the group `g` holds the samples
  // `x == g (mod m)`, in the order of the twist of the stage.
  let mut cur_re = plan.buf2_re
  let mut cur_im = plan.buf2_im
  let mut other_re = re
  let mut other_im = im
  // `cur_is_workspace` tells which of the two holds the current layout.
  let mut cur_is_workspace = true
  let r1 = radices[0]
  let m1 = counts[0]
  let inv1 = mod_inverse(twists[0], r1)
  let mut x = 0
  while x < n {
    let g = x % m1
    let d = (x - g) / m1
    let j = (g + d * inv1) % r1
    let pos = g * r1 + j
    cur_re[pos] = re[x]
    cur_im[pos] = im[x]
    x = x + 1
  }
  let mut stage = 0
  while stage < levels {
    let r = radices[stage]
    let m = counts[stage]
    let kfac = twists[stage]
    stockham_stage32(r, kfac, cur_re, cur_im)
    if stage + 1 < levels {
      // The permutation into the layout of the next stage: the sample `x`
      // moves from the group `x % m` of this stage into the group `x % m2`
      // of the next one.
      let r2 = radices[stage + 1]
      let m2 = counts[stage + 1]
      let inv2 = mod_inverse(twists[stage + 1], r2)
      let mut g = 0
      while g < m {
        let mut j = 0
        while j < r {
          let digit = stockham_digit(j, g, r, kfac)
          let idx = g + m * digit
          let g2 = idx % m2
          let d2 = (idx - g2) / m2
          let j2 = (g2 + d2 * inv2) % r2
          let pos = g2 * r2 + j2
          other_re[pos] = cur_re[g * r + j]
          other_im[pos] = cur_im[g * r + j]
          j = j + 1
        }
        g = g + 1
      }
      // The two buffers change roles.
      let swap_re = cur_re
      let swap_im = cur_im
      cur_re = other_re
      cur_im = other_im
      other_re = swap_re
      other_im = swap_im
      cur_is_workspace = !cur_is_workspace
    }
    stage = stage + 1
  }
  // The last stage leaves the spectrum in the groups of that stage; the
  // permutation into the natural order is the last one.  It writes into the
  // buffer that does not hold the groups, so that it never reads and writes
  // the same place.
  let r = radices[levels - 1]
  let m = counts[levels - 1]
  let kfac = twists[levels - 1]
  let mut g = 0
  while g < m {
    let mut j = 0
    while j < r {
      let digit = stockham_digit(j, g, r, kfac)
      let idx = g + m * digit
      other_re[idx] = cur_re[g * r + j]
      other_im[idx] = cur_im[g * r + j]
      j = j + 1
    }
    g = g + 1
  }
  if !cur_is_workspace {
    // The permutation wrote the spectrum into the second buffer of the plan,
    // it moves to the buffers of the caller.
    let mut x = 0
    while x < n {
      re[x] = other_re[x]
      im[x] = other_im[x]
      x = x + 1
    }
  }
}

///|
/// The small transform of a stage in single precision: the discrete Fourier
/// transform of the `r` values of every block of the array, with the roots of
/// unity raised to the power of the twist of the stage.
fn stockham_stage32(
  r : Int32,
  kfac : Int32,
  re : Array[Float],
  im : Array[Float],
) -> Unit {
  // The roots of the stage and the copy of the block.
  let wr = Array::Array(capacity=r)
  let wi = Array::Array(capacity=r)
  let vr = Array::Array(capacity=r)
  let vi = Array::Array(capacity=r)
  let zero = Float::from_int(0)
  let mut t = 0
  while t < r {
    let e = kfac * t % r
    wr.push(Float::from_double(stockham_root_re(r, e)))
    wi.push(Float::from_double(stockham_root_im(r, e)))
    vr.push(zero)
    vi.push(zero)
    t = t + 1
  }
  let blocks = re.length() / r
  let mut block = 0
  while block < blocks {
    let base = block * r
    t = 0
    while t < r {
      vr[t] = re[base + t]
      vi[t] = im[base + t]
      t = t + 1
    }
    let mut k = 0
    while k < r {
      let mut sr = zero
      let mut si = zero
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
