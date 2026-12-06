// The permutation primitives of the vector unit, on the native backend.
//
// `i8x16_swizzle` and `i8x16_shuffle` are the two operations that a vector
// kernel of the transform needs and that SSE2 does not have: they select
// bytes of a vector by index, which is what a butterfly of a contiguous
// block needs to pair the points that are two lanes apart.
//
// The header of the runtime, `moonbit_simd.h`, gives them a hardware path
// only under `__SSSE3__`, which MSVC does not define, so this probe is built
// twice: once with the define and once without it.
//
//   moon -C tools/simdprobe build --target native --release cmd/butterfly
//   tools/simdprobe/_build/native/release/build/cmd/butterfly/butterfly.exe

///|
fn main {
  // the bytes 0, 1, 2, ... 15 in the lanes
  let v = @simd.i8x16_const(
    b'\x00', b'\x01', b'\x02', b'\x03', b'\x04', b'\x05', b'\x06', b'\x07', b'\x08',
    b'\x09', b'\x0a', b'\x0b', b'\x0c', b'\x0d', b'\x0e', b'\x0f',
  )
  // the swizzle selects the bytes of `v` by the indices of the second vector:
  // the reversed order.
  let indices = @simd.i8x16_const(
    b'\x0f', b'\x0e', b'\x0d', b'\x0c', b'\x0b', b'\x0a', b'\x09', b'\x08', b'\x07',
    b'\x06', b'\x05', b'\x04', b'\x03', b'\x02', b'\x01', b'\x00',
  )
  let w = @simd.i8x16_swizzle(v, indices)
  println("swizzle lane 0 = \{@simd.i8x16_extract_lane_u(w, 0)}")
  println("swizzle lane 15 = \{@simd.i8x16_extract_lane_u(w, 15)}")
  // the shuffle takes constant indices, and picks from the two vectors
  let s = @simd.i8x16_shuffle(
    v, v, 8, 9, 10, 11, 12, 13, 14, 15, 0, 1, 2, 3, 4, 5, 6, 7,
  )
  println("shuffle lane 0 = \{@simd.i8x16_extract_lane_u(s, 0)}")
}
