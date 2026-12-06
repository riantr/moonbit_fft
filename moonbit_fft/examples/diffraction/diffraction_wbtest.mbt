///|
/// The forward and the inverse transform of the cell give the density back.
test "the two directions of the transform of the cell are inverse to each other" {
  let density = make_density()
  let round_trip = copy_of(density)
  forward(round_trip)
  inverse(round_trip)
  let mut worst = Float::from_int(0)
  let mut i = 0
  while i < density.data.length() {
    let d = (round_trip.data[i] - density.data[i]).abs()
    if d > worst {
      worst = d
    }
    i = i + 1
  }
  assert_true(
    worst < Float::from_double(1.0e-5),
    msg="the round trip moved a sample by \{worst}",
  )
}

///|
/// The Patterson map is the autocorrelation of the density: it peaks at the
/// origin with the sum of the squared weights and at the vector of every
/// ordered pair of atoms with the product of their weights, and it is zero
/// everywhere else.
test "the Patterson map peaks at the origin and at the vectors between the atoms" {
  let p = patterson(intensities(structure_factors(make_density())))
  let mut squares = 0.0
  for w in weights {
    squares = squares + w * w
  }
  let origin = p.data[2 * voxel(0, 0, 0)].to_double()
  assert_true(
    (origin - squares).abs() < 1.0e-4,
    msg="the origin of the Patterson map is \{origin}, the weights give \{squares}",
  )
  let mut a = 0
  while a < atoms.length() {
    let mut b = 0
    while b < atoms.length() {
      if a != b {
        let (ax, ay, az) = atoms[a]
        let (bx, by, bz) = atoms[b]
        let i = voxel(wrap(ax - bx), wrap(ay - by), wrap(az - bz))
        let peak = p.data[2 * i].to_double()
        let expected = weights[a] * weights[b]
        assert_true(
          (peak - expected).abs() < 1.0e-4,
          msg="the Patterson peak of the atoms \{a} and \{b} is \{peak}, the weights give \{expected}",
        )
      }
      b = b + 1
    }
    a = a + 1
  }
  let elsewhere = largest_outside(p, patterson_peaks())
  assert_true(
    elsewhere < 1.0e-4,
    msg="the Patterson map holds \{elsewhere} away from its peaks",
  )
}

///|
/// Without a convention for the origin the retrieval recovers the structure
/// one lattice translation away: every atom keeps its weight and all of them
/// move by the same vector.
test "the phase retrieval recovers the structure one translation away" {
  let density = make_density()
  let free = phase_retrieval(
    amplitudes(structure_factors(density)),
    make_support(1),
    200,
    None,
  )
  let (px, py, pz) = position_of(strongest(free))
  let (ax, ay, az) = atoms[0]
  let dx = wrap(px - ax)
  let dy = wrap(py - ay)
  let dz = wrap(pz - az)
  let mut a = 0
  while a < atoms.length() {
    let (x, y, z) = atoms[a]
    let i = voxel(wrap(x + dx), wrap(y + dy), wrap(z + dz))
    let value = free.data[2 * i].to_double()
    assert_true(
      (value - weights[a]).abs() < 1.0e-4,
      msg="the atom \{a} of the recovered density is \{value}, its weight is \{weights[a]}",
    )
    a = a + 1
  }
}

///|
/// With the origin on the heaviest atom the retrieval recovers the density
/// itself: the phases are never given to it, only the amplitudes and the
/// support of a low resolution map.
test "the phase retrieval recovers the atoms when the origin is fixed" {
  let density = make_density()
  let fixed = phase_retrieval(
    amplitudes(structure_factors(density)),
    make_support(1),
    200,
    Some(atoms[0]),
  )
  let c = correlation(fixed, density)
  assert_true(c > 0.9, msg="the correlation of the recovered density is \{c}")
}
