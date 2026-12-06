///|
/// Tests of the twiddle table of `twiddle.mbt`.
///
/// The table holds the twiddle factors of the rotation of the real valued
/// transforms.  Before the table existed, the original carried them in the
/// recurrence inside the rotation loop, and the loop used the pair that was
/// current:
///
/// ```moonbit
/// let old_a = a
/// a = a + (a * c - b * s2)
/// b = b + (b * c + old_a * s2)
/// ```
///
/// The table was hoisted out of that loop, so the values it holds have to be
/// the values of the recurrence **to the last bit**: a change of the
/// expression, of the order of the two lines, of the number of the steps or
/// of the direction moves the values, and the spectrum with them.
///
/// The check is therefore an element wise comparison of the two arrays and
/// not a comparison of the spectrum they produce.  The parity suite already
/// checks the spectrum, against the original Java bytecode, but a spectrum
/// can come out right while the individual factors are not the ones of the
/// recurrence.

///|
/// The twiddle factors of the rotation of the length `nfft` and the
/// direction `sigma`, computed the way the original carried them: the
/// recurrence is advanced inside the loop, and the loop uses the pair that
/// is current.
///
/// The number of the steps is the number of the iterations of the rotation
/// loop of the original, which walks `k` upwards and `m` downwards and stops
/// when `k` passes `m`.
fn recurrence_twiddles(
  nfft : Int32,
  sigma : Int32,
  ra : Array[Double],
  rb : Array[Double],
) -> Unit {
  let theta = sigma.to_double() * two_pi / nfft.to_double()
  let wt = @math.sin(0.5 * theta)
  let c = -2.0 * wt * wt
  let s2 = @math.sin(theta)
  let mut a = 1.0 + c
  let mut b = s2
  let mut k = 2
  let mut m = nfft - 2
  while k <= m {
    ra.push(a)
    rb.push(b)
    let old_a = a
    a = a + (a * c - b * s2)
    b = b + (b * c + old_a * s2)
    k = k + 2
    m = m - 2
  }
}

///|
/// The table holds the values of the recurrence, element by element and to
/// the last bit, for both directions and for every valid length of the
/// rotation.
test "the twiddle table holds the values of the recurrence to the last bit" {
  // Every valid length of a real transform is twice a valid length of a
  // complex transform, so the lengths are taken from the table of the valid
  // lengths: a length the table does not hold is refused by `twiddles_for`.
  let mut checked = 0
  let mut i = 0
  while i < ntable.length() {
    let nfft = 2 * ntable[i]
    i = i + 1
    // The lengths above the bound are left out: their tables are large and
    // they would only repeat what the smaller ones already check.
    if nfft <= 4096 {
      for sigma in [-1, 1] {
        let ra = Array::Array(capacity=nfft / 4)
        let rb = Array::Array(capacity=nfft / 4)
        recurrence_twiddles(nfft, sigma, ra, rb)
        let set = twiddles_for(nfft, sigma)
        // The table has one entry per step of the rotation loop.
        assert_int_eq(set.a.length(), ra.length())
        assert_int_eq(set.b.length(), rb.length())
        let mut j = 0
        while j < ra.length() {
          // The doubles are compared by their value, and the value of a
          // double decides its bits; none of the twiddles is a zero, so the
          // sign of a zero cannot hide a difference here.
          assert_true(
            set.a[j] == ra[j],
            msg="the twiddle \{j} of the length \{nfft} in the direction \{sigma} is \{set.a[j]}, the recurrence gives \{ra[j]}",
          )
          assert_true(
            set.b[j] == rb[j],
            msg="the twiddle \{j} of the length \{nfft} in the direction \{sigma} is \{set.b[j]}, the recurrence gives \{rb[j]}",
          )
          j = j + 1
        }
        checked = checked + 1
      }
    }
  }
  assert_true(
    checked > 100,
    msg="only \{checked} tables were checked, the table of the valid lengths holds \{ntable.length()} lengths",
  )
}

///|
/// The cache keeps the two directions of a length apart: the forward slot
/// holds the forward table and the inverse slot the inverse one.
///
/// The check is on the imaginary parts of the twiddles, because the real
/// parts of the two directions are the same: the product of the imaginary
/// part and of `s2` does not change when the direction changes, so the
/// recurrence gives the same real parts and the opposite imaginary ones.
/// The real parts would therefore not tell the two slots apart.
test "the cache keeps the two directions of a length apart" {
  for nfft in [8, 24, 40, 120] {
    let forward = twiddles_for(nfft, -1)
    let inverse = twiddles_for(nfft, 1)
    // The two directions have to differ, or the check below would hold for
    // any pair of tables.
    assert_true(
      forward.b[0] != inverse.b[0],
      msg="the two directions of the length \{nfft} have the same twiddle",
    )
    let index = lower_bound(nfft / 2)
    let entry = match twiddle_cache[index] {
      Some(e) => e
      None => {
        assert_true(false, msg="the cache has no slot for the length \{nfft}")
        { forward: None, inverse: None, }
      }
    }
    let held_forward = match entry.forward {
      Some(set) => set
      None => {
        assert_true(
          false,
          msg="the cache holds no forward table for the length \{nfft}",
        )
        { a: [], b: [], }
      }
    }
    let held_inverse = match entry.inverse {
      Some(set) => set
      None => {
        assert_true(
          false,
          msg="the cache holds no inverse table for the length \{nfft}",
        )
        { a: [], b: [], }
      }
    }
    let mut j = 0
    while j < forward.b.length() {
      assert_true(
        held_forward.b[j] == forward.b[j],
        msg="the forward slot of the length \{nfft} holds the table of the other direction",
      )
      assert_true(
        held_inverse.b[j] == inverse.b[j],
        msg="the inverse slot of the length \{nfft} holds the table of the other direction",
      )
      j = j + 1
    }
  }
}

///|
/// The table of a length is built once and then reused: the second call does
/// not build it again, so the cost of the cache does not move.
test "the twiddle table is built once and then reused" {
  let nfft = 120
  // The table may already be there from another test, so the check is on the
  // effect of the second call and not on the growth of the cache.
  let first = twiddles_for(nfft, -1)
  let cost = twiddle_cache_cost[0]
  let second = twiddles_for(nfft, -1)
  assert_int_eq(twiddle_cache_cost[0], cost)
  let mut j = 0
  while j < first.a.length() {
    assert_true(
      first.a[j] == second.a[j] && first.b[j] == second.b[j],
      msg="the twiddle \{j} of the length \{nfft} is not the same in the two calls",
    )
    j = j + 1
  }
}

///|
/// The cache drops every table when its budget is full and builds them again
/// when they are needed, so a length that was dropped has to come back with
/// the values of the recurrence, exactly as before the drop.
///
/// The sweep walks every valid length in both directions, which is far more
/// than the budget holds, and it checks the table of the largest length of
/// all - the one the other tests of this file leave out for its size.
test "the cache rebuilds the tables that it drops" {
  let mut drops = 0
  let mut previous = twiddle_cache_cost[0]
  let mut i = 0
  while i < ntable.length() {
    let nfft = 2 * ntable[i]
    i = i + 1
    for sigma in [-1, 1] {
      let _ = twiddles_for(nfft, sigma)
      // The cost of the cache goes down only when the cache drops what it
      // holds, and a table costs less than half of the budget, so a drop is
      // always visible here.
      if twiddle_cache_cost[0] < previous {
        drops = drops + 1
      }
      previous = twiddle_cache_cost[0]
    }
  }
  assert_true(
    drops > 0,
    msg="the cache never dropped a table: the budget of \{twiddle_cache_budget} doubles holds every length of the table",
  )
  // The length 120 was in the cache long before the first drop, so its slot
  // is empty now and the call below has to build the table again.
  let dropped = match twiddle_cache[lower_bound(60)] {
    Some(_) => false
    None => true
  }
  assert_true(dropped, msg="the table of the length 120 was not dropped")
  let set = twiddles_for(120, -1)
  let ra = Array::Array(capacity=30)
  let rb = Array::Array(capacity=30)
  recurrence_twiddles(120, -1, ra, rb)
  assert_int_eq(set.a.length(), ra.length())
  assert_int_eq(set.b.length(), rb.length())
  let mut j = 0
  while j < ra.length() {
    assert_true(
      set.a[j] == ra[j] && set.b[j] == rb[j],
      msg="the rebuilt twiddle \{j} of the length 120 is \{set.a[j]}, \{set.b[j]}, the recurrence gives \{ra[j]}, \{rb[j]}",
    )
    j = j + 1
  }
  // The largest length of the table, the one no other test of this file
  // reaches: its table is checked against the recurrence here.
  let largest = 2 * ntable[ntable.length() - 1]
  let big = twiddles_for(largest, 1)
  let ba = Array::Array(capacity=largest / 4)
  let bb = Array::Array(capacity=largest / 4)
  recurrence_twiddles(largest, 1, ba, bb)
  assert_int_eq(big.a.length(), ba.length())
  assert_int_eq(big.b.length(), bb.length())
  let mut k = 0
  while k < ba.length() {
    assert_true(
      big.a[k] == ba[k] && big.b[k] == bb[k],
      msg="the twiddle \{k} of the length \{largest} is \{big.a[k]}, \{big.b[k]}, the recurrence gives \{ba[k]}, \{bb[k]}",
    )
    k = k + 1
  }
}
