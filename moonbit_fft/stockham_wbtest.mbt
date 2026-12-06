/// The Stockham autosort against the prime factor transform.

///|
/// The Stockham autosort moves the butterflies of a stage into contiguous
/// blocks; it does not change what the butterflies compute.  The two
/// transforms have to agree on every valid length, up to the roots of the
/// small transforms, which are the exact roots of unity in the Stockham and
/// the solved constants of the original in the prime factor transform.
test "the Stockham autosort is the prime factor transform" {
  let mut i = 0
  while i < ntable.length() {
    let n = ntable[i]
    let re = Array::Array(capacity=n)
    let im = Array::Array(capacity=n)
    let re2 = Array::Array(capacity=n)
    let im2 = Array::Array(capacity=n)
    let mut j = 0
    while j < n {
      let a = (j * 37 % 101 - 50).to_double() / 50.0
      let b = (j * 53 % 97 - 48).to_double() / 48.0
      re.push(a)
      im.push(b)
      re2.push(a)
      im2.push(b)
      j = j + 1
    }
    // The plan carries the second working buffer, the one the Stockham needs.
    let plan = build_plan_with(n, true)
    // The prime factor path is called directly, so that the test compares
    // the two implementations even when the switch of the package is on the
    // Stockham.
    prime_factor_plan(plan, re, im)
    stockham_plan(plan, re2, im2)
    // the size of the spectrum, the difference is relative to it
    let mut scale = 1.0
    j = 0
    while j < n {
      let magnitude = re[j].abs() + im[j].abs()
      if magnitude > scale {
        scale = magnitude
      }
      j = j + 1
    }
    j = 0
    while j < n {
      let difference = (re[j] - re2[j]).abs() + (im[j] - im2[j]).abs()
      assert_true(
        difference <= 1.0e-12 * scale,
        msg="n=\{n}: the bin \{j} differs by \{difference}",
      )
      j = j + 1
    }
    i = i + 1
  }
}
