///|
fn main {
  let density = make_density()
  let f = structure_factors(density)
  let amps = amplitudes(f)
  let p = patterson(intensities(f))
  let support = make_support(1)
  let rounds = 200

  println("the cell: \{cell} voxels per edge, \{atoms.length()} atoms")

  // The Patterson map: the inverse transform of the measured intensities.
  let mut squares = 0.0
  for w in weights {
    squares = squares + w * w
  }
  let origin = p.data[2 * voxel(0, 0, 0)].to_double()
  println(
    "the Patterson peak at the origin: \{origin} (the weights give \{squares})",
  )
  let (ax, ay, az) = atoms[0]
  let (bx, by, bz) = atoms[1]
  let between = voxel(wrap(ax - bx), wrap(ay - by), wrap(az - bz))
  let peak = p.data[2 * between].to_double()
  let product = weights[0] * weights[1]
  println(
    "the Patterson peak at the vector of the atoms 0 and 1: \{peak} (the weights give \{product})",
  )
  println(
    "the largest value away from the peaks: \{largest_outside(p, patterson_peaks())}",
  )

  // The phase retrieval without a convention for the origin: it converges to
  // the structure, one lattice translation away.
  let free = phase_retrieval(amps, support, rounds, None)
  let (px, py, pz) = position_of(strongest(free))
  println(
    "the retrieval without an origin convention: the strongest peak is at (\{px}, \{py}, \{pz}), the heaviest atom is at (\{ax}, \{ay}, \{az})",
  )
  println(
    "  a translation multiplies the structure factors by a phase and leaves their amplitudes alone, so the experiment cannot see it",
  )

  // The phase retrieval with the origin on the heaviest atom.
  let fixed = phase_retrieval(amps, support, rounds, Some(atoms[0]))
  println(
    "the retrieval with the origin on the heaviest atom: the correlation with the true density is \{correlation(fixed, density)}",
  )
}
