///|
/// Multi-dimensional spectra and crystallographic diffraction
/// reconstruction.
///
/// A crystal is a periodic density, and a diffraction experiment measures the
/// **intensities** of its structure factors - the squared moduli of the
/// Fourier transform of the density - but not their phases.  This example
/// builds a small cell with three atoms and walks the two reconstructions the
/// transform makes possible:
///
/// * the **Patterson map**: the inverse transform of the intensities, which is
///   the autocorrelation of the density and therefore peaks at the origin and
///   at every vector between two atoms;
/// * a **phase retrieval**: the amplitudes are known, the phases are not, and
///   the density is recovered by alternating between the two spaces - the
///   measured amplitudes are imposed in the reciprocal space, the support and
///   the positivity in the real space.
///
/// Every step is a forward or an inverse transform of the library over all
/// three dimensions of the cell.
///
/// ```
/// moon -C moonbit_fft run --release --target native ./examples/diffraction
/// ```

///|
/// Two times pi, the constant of the rotation of the spectrum.
let two_pi : Double = 6.283185307179586

///|
/// The edge of the cubic cell, in voxels.  24 is one of the transform lengths
/// of the library.
let cell : Int32 = 24

///|
/// The atoms of the cell, in voxels.
let atoms : Array[(Int32, Int32, Int32)] = [(4, 6, 8), (15, 10, 3), (9, 18, 20)]

///|
/// The scattering weight of every atom.
let weights : Array[Double] = [1.0, 0.8, 0.6]

///|
/// The square root of a non negative number.  The math package of the core
/// has no `sqrt` in this toolchain, the examples take the half power instead.
fn root(x : Double) -> Double {
  @math.pow(x, 0.5)
}

///|
/// The linear index of the voxel `(x, y, z)`: the first dimension is
/// contiguous, exactly as the images of the library are laid out.
fn voxel(x : Int32, y : Int32, z : Int32) -> Int32 {
  x + y * cell + z * cell * cell
}

///|
/// A coordinate wrapped into the cell.
fn wrap(v : Int32) -> Int32 {
  let m = v % cell
  if m < 0 {
    m + cell
  } else {
    m
  }
}

///|
/// A zero filled complex image of the cell.
fn empty_cell() -> @moonbit_fft.ComplexImage {
  @moonbit_fft.ComplexImage::new([cell, cell, cell])
}

///|
/// A copy of a complex image.  The transforms of the library work in place,
/// so every step of the example starts from a copy.
fn copy_of(img : @moonbit_fft.ComplexImage) -> @moonbit_fft.ComplexImage {
  @moonbit_fft.ComplexImage::from_data(img.dims.copy(), img.data.copy())
}

///|
/// The forward transform of every dimension of the cell, unscaled: the
/// direction of the experiment, from the density to the spectrum.
fn forward(img : @moonbit_fft.ComplexImage) -> Unit {
  @moonbit_fft.fft_complex_to_complex_forward(img)
}

///|
/// The inverse transform of every dimension of the cell, scaled, so that a
/// forward transform followed by an inverse one gives the original image
/// back: the direction of the reconstruction.
fn inverse(img : @moonbit_fft.ComplexImage) -> Unit {
  @moonbit_fft.fft_complex_to_complex_inverse(img)
}

///|
/// The electron density of the cell: one delta peak per atom, in the real
/// part of the image.
fn make_density() -> @moonbit_fft.ComplexImage {
  let img = empty_cell()
  let mut a = 0
  while a < atoms.length() {
    let (x, y, z) = atoms[a]
    let i = voxel(x, y, z)
    img.data[2 * i] = Float::from_double(weights[a])
    a = a + 1
  }
  img
}

///|
/// The structure factors of a density: its forward transform, one complex
/// value per reflection of the reciprocal lattice.
fn structure_factors(
  density : @moonbit_fft.ComplexImage,
) -> @moonbit_fft.ComplexImage {
  let f = copy_of(density)
  forward(f)
  f
}

///|
/// The amplitudes of a spectrum, `|F|` of every reflection: what a
/// diffraction experiment measures.
fn amplitudes(f : @moonbit_fft.ComplexImage) -> Array[Double] {
  let count = f.data.length() / 2
  let out = Array::Array(capacity=count)
  let mut i = 0
  while i < count {
    let re = f.data[2 * i].to_double()
    let im = f.data[2 * i + 1].to_double()
    out.push(root(re * re + im * im))
    i = i + 1
  }
  out
}

///|
/// The intensities of a spectrum, `|F|^2` of every reflection, as an image:
/// the input of the Patterson map.
fn intensities(f : @moonbit_fft.ComplexImage) -> @moonbit_fft.ComplexImage {
  let img = copy_of(f)
  let count = img.data.length() / 2
  let mut i = 0
  while i < count {
    let re = img.data[2 * i].to_double()
    let im = img.data[2 * i + 1].to_double()
    img.data[2 * i] = Float::from_double(re * re + im * im)
    img.data[2 * i + 1] = Float::from_int(0)
    i = i + 1
  }
  img
}

///|
/// The Patterson map of a set of intensities: the inverse transform of
/// `|F|^2`, which is the autocorrelation of the density.  It peaks at the
/// origin, with the sum of the squared weights, and at the vector of every
/// ordered pair of atoms, with the product of their weights.
fn patterson(
  intensity : @moonbit_fft.ComplexImage,
) -> @moonbit_fft.ComplexImage {
  let p = copy_of(intensity)
  inverse(p)
  p
}

///|
/// The voxels where the Patterson map of this cell peaks: the origin and the
/// vector of every ordered pair of atoms, wrapped into the cell.
fn patterson_peaks() -> Array[Bool] {
  let count = cell * cell * cell
  let marked = Array::Array(capacity=count)
  let mut i = 0
  while i < count {
    marked.push(false)
    i = i + 1
  }
  marked[voxel(0, 0, 0)] = true
  let mut a = 0
  while a < atoms.length() {
    let (ax, ay, az) = atoms[a]
    let mut b = 0
    while b < atoms.length() {
      if a != b {
        let (bx, by, bz) = atoms[b]
        marked[voxel(wrap(ax - bx), wrap(ay - by), wrap(az - bz))] = true
      }
      b = b + 1
    }
    a = a + 1
  }
  marked
}

///|
/// The largest absolute real part of an image outside the marked voxels.
fn largest_outside(
  img : @moonbit_fft.ComplexImage,
  marked : Array[Bool],
) -> Double {
  let count = img.data.length() / 2
  let mut worst = 0.0
  let mut i = 0
  while i < count {
    if !marked[i] {
      let value = img.data[2 * i].to_double().abs()
      if value > worst {
        worst = value
      }
    }
    i = i + 1
  }
  worst
}

///|
/// The voxel of the largest real part of a density.
fn strongest(img : @moonbit_fft.ComplexImage) -> Int32 {
  let count = img.data.length() / 2
  let mut best = 0
  let mut best_value = img.data[0]
  let mut i = 1
  while i < count {
    if img.data[2 * i] > best_value {
      best_value = img.data[2 * i]
      best = i
    }
    i = i + 1
  }
  best
}

///|
/// The coordinates of a voxel of the cell.
fn position_of(index : Int32) -> (Int32, Int32, Int32) {
  (index % cell, index / cell % cell, index / (cell * cell))
}

///|
/// The density translated by `(dx, dy, dz)` voxels, wrapped into the cell.
///
/// A translation of a crystal structure multiplies its structure factors by a
/// phase and leaves their amplitudes alone, so the amplitudes of a
/// diffraction experiment cannot tell a structure from a translated copy of
/// it.  The origin of a structure is a convention, and this is the operation
/// that applies it.
fn translated(
  img : @moonbit_fft.ComplexImage,
  dx : Int32,
  dy : Int32,
  dz : Int32,
) -> @moonbit_fft.ComplexImage {
  let out = empty_cell()
  let mut z = 0
  while z < cell {
    let mut y = 0
    while y < cell {
      let mut x = 0
      while x < cell {
        let from = voxel(wrap(x - dx), wrap(y - dy), wrap(z - dz))
        let to = voxel(x, y, z)
        out.data[2 * to] = img.data[2 * from]
        out.data[2 * to + 1] = img.data[2 * from + 1]
        x = x + 1
      }
      y = y + 1
    }
    z = z + 1
  }
  out
}

///|
/// The support of the density: the voxels within `radius` voxels of an atom.
/// A real experiment knows it from a low resolution map or from the size of
/// the molecule, not from the positions of the atoms themselves.
fn make_support(radius : Int32) -> Array[Bool] {
  let count = cell * cell * cell
  let support = Array::Array(capacity=count)
  let mut i = 0
  while i < count {
    support.push(false)
    i = i + 1
  }
  let mut a = 0
  while a < atoms.length() {
    let (ax, ay, az) = atoms[a]
    let mut dz = -radius
    while dz <= radius {
      let mut dy = -radius
      while dy <= radius {
        let mut dx = -radius
        while dx <= radius {
          if dx * dx + dy * dy + dz * dz <= radius * radius {
            let x = wrap(ax + dx)
            let y = wrap(ay + dy)
            let z = wrap(az + dz)
            support[voxel(x, y, z)] = true
          }
          dx = dx + 1
        }
        dy = dy + 1
      }
      dz = dz + 1
    }
    a = a + 1
  }
  support
}

///|
/// The next state of a linear congruential generator and a number of
/// `[0, 1)` derived from it, so that the example is deterministic.
fn lcg_next(state : Int64) -> (Int64, Double) {
  let next = (state * 1103515245L + 12345L) % 2147483648L
  (next, (next % 1000003L).to_double() / 1000003.0)
}

///|
/// The phase retrieval of Gerchberg and Saxton: the amplitudes of the
/// spectrum are measured, the phases are not, and the density is recovered by
/// alternating between the two spaces.
///
/// Every round puts the measured amplitudes on the current phases and takes
/// the **inverse** transform, applies the constraints of the real space - the
/// density has to be positive and inside the support - and takes the
/// **forward** transform of the result, whose phases are the ones of the next
/// round.  The first round starts from arbitrary phases.
///
/// `origin` is the convention of the origin of the cell: the amplitudes
/// cannot tell a structure from a translated copy of it, so when a position
/// is given the strongest peak of every round is put on it - the position of
/// the heaviest atom, which a separate experiment knows.  Without it the
/// retrieval converges to the structure one lattice translation away, and the
/// two are the same structure for the diffraction experiment.
fn phase_retrieval(
  amps : Array[Double],
  support : Array[Bool],
  rounds : Int32,
  origin : (Int32, Int32, Int32)?,
) -> @moonbit_fft.ComplexImage {
  let count = amps.length()
  let spectrum = empty_cell()
  let mut state = 20261121L
  let mut i = 0
  while i < count {
    let (next, u) = lcg_next(state)
    state = next
    let phase = two_pi * u
    spectrum.data[2 * i] = Float::from_double(amps[i] * @math.cos(phase))
    spectrum.data[2 * i + 1] = Float::from_double(amps[i] * @math.sin(phase))
    i = i + 1
  }
  let density = empty_cell()
  let mut result = empty_cell()
  let mut round = 0
  while round < rounds {
    let estimate = copy_of(spectrum)
    inverse(estimate)
    let mut k = 0
    while k < count {
      let re = estimate.data[2 * k]
      density.data[2 * k] = if support[k] && re > Float::from_int(0) {
        re
      } else {
        Float::from_int(0)
      }
      density.data[2 * k + 1] = Float::from_int(0)
      k = k + 1
    }
    result = match origin {
      Some((ox, oy, oz)) => {
        let (px, py, pz) = position_of(strongest(density))
        translated(density, wrap(ox - px), wrap(oy - py), wrap(oz - pz))
      }
      None => copy_of(density)
    }
    let next_spectrum = copy_of(result)
    forward(next_spectrum)
    let mut j = 0
    while j < count {
      let re = next_spectrum.data[2 * j].to_double()
      let im = next_spectrum.data[2 * j + 1].to_double()
      let magnitude = root(re * re + im * im)
      if magnitude > 1.0e-12 {
        spectrum.data[2 * j] = Float::from_double(amps[j] * re / magnitude)
        spectrum.data[2 * j + 1] = Float::from_double(amps[j] * im / magnitude)
      } else {
        spectrum.data[2 * j] = Float::from_int(0)
        spectrum.data[2 * j + 1] = Float::from_int(0)
      }
      j = j + 1
    }
    round = round + 1
  }
  result
}

///|
/// The correlation coefficient of the real parts of two images of the cell.
fn correlation(
  a : @moonbit_fft.ComplexImage,
  b : @moonbit_fft.ComplexImage,
) -> Double {
  let count = a.data.length() / 2
  let mut sum_a = 0.0
  let mut sum_b = 0.0
  let mut i = 0
  while i < count {
    sum_a = sum_a + a.data[2 * i].to_double()
    sum_b = sum_b + b.data[2 * i].to_double()
    i = i + 1
  }
  let mean_a = sum_a / count.to_double()
  let mean_b = sum_b / count.to_double()
  let mut covariance = 0.0
  let mut variance_a = 0.0
  let mut variance_b = 0.0
  i = 0
  while i < count {
    let da = a.data[2 * i].to_double() - mean_a
    let db = b.data[2 * i].to_double() - mean_b
    covariance = covariance + da * db
    variance_a = variance_a + da * da
    variance_b = variance_b + db * db
    i = i + 1
  }
  if variance_a <= 0.0 || variance_b <= 0.0 {
    return 0.0
  }
  covariance / root(variance_a * variance_b)
}
