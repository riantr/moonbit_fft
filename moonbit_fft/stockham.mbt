///|
/// The switch between the two implementations of the transform.
///
/// The prime factor transform of `mixed_radix.mbt` is the default; the
/// Stockham autosort of this file is the candidate of the vector workstream.
/// The switch is a constant of the package, so that the margin of the
/// Stockham can be measured on a copy of the module with the switch turned
/// on, without touching the sources of the port.
let use_stockham : Bool = false

///|
/// The Stockham autosort of the prime factor transform.
///
/// The transform of `mixed_radix.mbt` works in place, and the butterflies of
/// a stage read their values from positions that are `m` apart, `m` being
/// the length of the transform divided by the radix of the stage.  A vector
/// unit cannot gather values that are that far apart.
///
/// The Stockham autosort keeps the butterflies of a stage and moves them
/// into contiguous blocks: a stage reads and writes `r` neighbouring values,
/// and the data is permuted between two stages.  That permutation is the
/// price of the contiguous blocks.
///
/// The stages are the stages of `mixed_radix.mbt` - the same factors, the
/// same twist - so this is the same transform.  The roots of the small
/// transforms are the exact roots of unity here and the solved constants of
/// `kernels.mbt` there, so the two differ in the last bits.
///
/// The second working buffer of the plan holds the layout of the first
/// stage, and from there the layout alternates between the two buffers, so
/// that a stage never reads and writes the same place.  The spectrum ends
/// up in the buffers of the caller.
fn stockham_plan(
  plan : FftPlan,
  re : Array[Double],
  im : Array[Double],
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
    stockham_stage(r, kfac, cur_re, cur_im)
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
/// The digit of the sample that the position `j` of the group `g` holds.
///
/// The order of the samples inside a group rotates with the group, so the
/// digit is `((j - g) * kfac) mod r`.  The remainder of MoonBit keeps the
/// sign of the dividend, so the value is brought back into the range of the
/// radix.
fn stockham_digit(j : Int32, g : Int32, r : Int32, kfac : Int32) -> Int32 {
  let value = (j - g) * kfac % r
  if value < 0 {
    value + r
  } else {
    value
  }
}

///|
/// The small transform of a stage: the discrete Fourier transform of the `r`
/// values of every block of the array, with the roots of unity raised to the
/// power of the twist of the stage.
///
/// The blocks are the groups of the stage, they are contiguous in the layout
/// of the Stockham autosort.
fn stockham_stage(
  r : Int32,
  kfac : Int32,
  re : Array[Double],
  im : Array[Double],
) -> Unit {
  // The roots of the stage and the copy of the block.
  let wr = Array::Array(capacity=r)
  let wi = Array::Array(capacity=r)
  let vr = Array::Array(capacity=r)
  let vi = Array::Array(capacity=r)
  let mut t = 0
  while t < r {
    let e = kfac * t % r
    wr.push(stockham_root_re(r, e))
    wi.push(stockham_root_im(r, e))
    vr.push(0.0)
    vi.push(0.0)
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
      let mut sr = 0.0
      let mut si = 0.0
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
/// The real part of the root of the order `r` at the index `e`.
fn stockham_root_re(r : Int32, e : Int32) -> Double {
  stockham_roots[stockham_root_offset[r] + 2 * e]
}

///|
/// The imaginary part of the root of the order `r` at the index `e`.
fn stockham_root_im(r : Int32, e : Int32) -> Double {
  stockham_roots[stockham_root_offset[r] + 2 * e + 1]
}
