// The cost of a byte backed working buffer.
//
// The vector primitives of `moonbitlang/core/v128` read and write their data
// through `v128_load` and `v128_store`, and those two take a
// `FixedArray[Byte]`; an `Array[Float]` and an `Array[Double]` cannot be
// loaded as vectors at all.  A working buffer in byte storage is therefore
// the only way to the vector unit, and it has to be paid for: the elements
// are no longer read with one load, and the data has to be moved into the
// byte storage and out of it again.
//
// This probe measures that price on its own, without the vector unit and
// without the transform: the copy of the old layout (the elements are read
// and written directly) against the access through the byte storage, and the
// round trip that moves the data into the byte storage and back.
//
// The clock of `moonbitlang/core/bench` is declared here because a
// standalone file cannot import a package of `moonbitlang/core`.  The
// elapsed time is in microseconds.
//
// ```powershell
// moon run --target native --release tools/probe_bytes.mbt
// ```

#external
type Timestamp

extern "C" fn monotonic_clock_start() -> Timestamp = "moonbit_monotonic_clock_start"

extern "C" fn monotonic_clock_end(ts : Timestamp) -> Double = "moonbit_monotonic_clock_stop"

///|
fn main {
  let n = 32760
  let count = 20
  let src = make_doubles(n)
  let dst = make_doubles(n)
  let zero = 0
  let bytes = FixedArray::make(8 * n, zero.to_byte())
  let array_ns = best_ns(fn() { copy_array(src, dst, n) }, count)
  let access_ns = best_ns(fn() { copy_bytes(dst, n, bytes) }, count)
  let round_ns = best_ns(fn() { round_trip(src, dst, n, bytes) }, count)
  println(
    "n=\{n}: the array copy \{array_ns} ns, the access through the bytes \{access_ns} ns, the round trip \{round_ns} ns",
  )
  println(
    "per element: the array copy \{array_ns / n.to_double()} ns, the access \{access_ns / n.to_double()} ns, the round trip \{round_ns / n.to_double()} ns",
  )
}

///|
/// The copy of the old layout: the elements are read and written directly.
fn copy_array(src : Array[Double], dst : Array[Double], n : Int32) -> Unit {
  let mut j = 0
  while j < n {
    dst[j] = src[j]
    j = j + 1
  }
}

///|
/// The same copy with the source in byte storage: the eight bytes of an
/// element are assembled into an integer and reinterpreted as a double.
///
/// This is what a kernel of a byte backed buffer pays for every element it
/// reads.
fn copy_bytes(
  dst : Array[Double],
  n : Int32,
  bytes : FixedArray[Byte],
) -> Unit {
  let mut j = 0
  while j < n {
    dst[j] = read_i64(bytes, 8 * j).reinterpret_as_double()
    j = j + 1
  }
}

///|
/// The round trip: the elements are written into the byte storage and read
/// back out of it.
///
/// This is what a vector pass pays when the working buffer of the transform
/// stays an array and the vector unit reads a copy of it.
fn round_trip(
  src : Array[Double],
  dst : Array[Double],
  n : Int32,
  bytes : FixedArray[Byte],
) -> Unit {
  let mut j = 0
  while j < n {
    write_i64(bytes, 8 * j, src[j].reinterpret_as_int64())
    j = j + 1
  }
  j = 0
  while j < n {
    dst[j] = read_i64(bytes, 8 * j).reinterpret_as_double()
    j = j + 1
  }
}

///|
/// The eight bytes of an element, little endian.
fn read_i64(bytes : FixedArray[Byte], offset : Int32) -> Int64 {
  let mut bits = 0L
  let mut i = 0
  while i < 8 {
    let byte = bytes[offset + i].to_int()
    bits = bits | (byte.to_int64() << (8 * i))
    i = i + 1
  }
  bits
}

///|
/// The eight bytes of an element, little endian.
fn write_i64(bytes : FixedArray[Byte], offset : Int32, value : Int64) -> Unit {
  let mut i = 0
  while i < 8 {
    bytes[offset + i] = ((value >> (8 * i)) & 0xFFL).to_int().to_byte()
    i = i + 1
  }
}

///|
/// The best of five rounds of `count` calls, in nanoseconds per call.
fn best_ns(f : () -> Unit, count : Int32) -> Double {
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
