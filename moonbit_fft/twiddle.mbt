///|
/// The twiddle factors of the rotation of the real valued transforms.
///
/// `FftReal::real_to_complex` and `FftReal::complex_to_real` do not transform
/// the real signal directly: they transform a half length complex signal and
/// then rotate the spectrum.  The rotation walks along the roots of unity
/// with a recurrence,
/// ```
/// a <- a + (a * c - b * s2)
/// b <- b + (b * c + a_old * s2)
/// ```
/// which is a loop carried dependency: the twiddle of one iteration is the
/// input of the next one, so the iterations cannot overlap.  The table of
/// this file holds the same values, computed with the same recurrence, and
/// the loop reads them instead of carrying them.
///
/// The values are the ones of the recurrence and not the ones of a closed
/// form, so the spectrum is bit for bit the one of the code that carried the
/// recurrence.
///
/// The table is not part of the plan of the transform: the plan is immutable
/// once it is built, and the table depends on the direction of the transform
/// as well as on its length, so it has a cache of its own.

///|
/// The twiddles of one length and one direction.
priv struct TwiddleSet {
  /// The real parts of the twiddles, one per rotation step.
  a : Array[Double]
  /// The imaginary parts of the twiddles, one per rotation step.
  b : Array[Double]
}

///|
/// The twiddles of one length, in both directions.
///
/// The direction of the rotation of `FftReal::real_to_complex` is the sign of
/// the transform, the direction of `FftReal::complex_to_real` is its
/// opposite, so the two directions are the two entries of one cache slot.
priv struct TwiddleEntry {
  /// The twiddles of the forward rotation.
  forward : TwiddleSet?
  /// The twiddles of the inverse rotation.
  inverse : TwiddleSet?
}

///|
/// The number of transform elements that the cached twiddle tables hold at
/// the same time.
///
/// A table of a length of `nfft` holds `nfft / 4` twiddles of two doubles,
/// that is `nfft / 2` doubles, so the budget of two million doubles holds
/// the tables of the lengths whose `nfft` add up to four million.
let twiddle_cache_budget : Int32 = 2000000

///|
/// The cached twiddle tables, indexed by the position of `nfft / 2` in the
/// table of the valid lengths.
///
/// The length of a real transform is twice the length of the complex
/// transform it is built on, so `nfft / 2` is a valid complex length and it
/// has a position in `ntable`.
let twiddle_cache : Array[TwiddleEntry?] = {
  let a = Array::Array(capacity=ntable.length())
  let mut i = 0
  while i < ntable.length() {
    a.push(None)
    i = i + 1
  }
  a
}

///|
/// The number of doubles that the cached twiddle tables hold.
let twiddle_cache_cost : Array[Int32] = [0]

///|
/// Builds the twiddles of the length `nfft` and the direction `sigma`.
///
/// `sigma` is the sign of the rotation: `-1` for the forward rotation and
/// `1` for the inverse one.  The values are the ones of the recurrence of
/// the rotation, so they are bit for bit the ones of the code that carried
/// the recurrence.
fn build_twiddles(nfft : Int32, sigma : Int32) -> TwiddleSet {
  let theta = sigma.to_double() * two_pi / nfft.to_double()
  let wt = @math.sin(0.5 * theta)
  let c = -2.0 * wt * wt
  let s2 = @math.sin(theta)
  // the rotation of the real transform visits `nfft / 4` pairs of bins
  let count = nfft / 4
  let a = Array::Array(capacity=count)
  let b = Array::Array(capacity=count)
  let mut av = 1.0 + c
  let mut bv = s2
  let mut j = 0
  while j < count {
    a.push(av)
    b.push(bv)
    let old_a = av
    av = av + (av * c - bv * s2)
    bv = bv + (bv * c + old_a * s2)
    j = j + 1
  }
  { a, b, }
}

///|
/// The twiddles of the length `nfft` and the direction `sigma`, built once
/// and then reused.
///
/// `sigma` is the sign of the rotation: `-1` for the forward rotation and
/// `1` for the inverse one.
fn twiddles_for(nfft : Int32, sigma : Int32) -> TwiddleSet {
  let index = lower_bound(nfft / 2)
  if index >= ntable.length() || ntable[index] != nfft / 2 {
    abort("the transform length " + nfft.to_string() + " is not supported")
  }
  // the table that is already there is used as it is
  match twiddle_cache[index] {
    Some(entry) => {
      let held = if sigma < 0 { entry.forward } else { entry.inverse }
      match held {
        Some(set) => set
        None => build_and_store(index, nfft, sigma)
      }
    }
    None => build_and_store(index, nfft, sigma)
  }
}

///|
/// Builds the twiddles of the length `nfft` and the direction `sigma` and
/// puts them into the cache.
///
/// The budget of the cache is a limit of the memory the library holds, not a
/// limit of the work: the tables of the lengths that are dropped are built
/// again when they are needed.
fn build_and_store(index : Int32, nfft : Int32, sigma : Int32) -> TwiddleSet {
  // the cost of the table of this length, in doubles
  let cost = 2 * (nfft / 4)
  if twiddle_cache_cost[0] + cost > twiddle_cache_budget {
    let mut i = 0
    while i < twiddle_cache.length() {
      twiddle_cache[i] = None
      i = i + 1
    }
    twiddle_cache_cost[0] = 0
  }
  let set = build_twiddles(nfft, sigma)
  // the entry is read again, because the cache may have been dropped above
  let entry = match twiddle_cache[index] {
    Some(e) => e
    None => { forward: None, inverse: None, }
  }
  if sigma < 0 {
    twiddle_cache[index] = Some({ forward: Some(set), inverse: entry.inverse, })
  } else {
    twiddle_cache[index] = Some({ forward: entry.forward, inverse: Some(set), })
  }
  twiddle_cache_cost[0] = twiddle_cache_cost[0] + cost
  set
}
