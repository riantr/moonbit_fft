#!/usr/bin/env python3
"""The error of the single precision path against the double precision one.

The single precision path of `moonbit_fft/f32.mbt` is the Stockham autosort
of `moonbit_fft/stockham.mbt` in single precision.  It trades the accuracy of
the double precision path for the layout that a vector unit can read, and
this script measures what that trade costs: the error of the path, against
the magnitude of the whole spectrum, over **every valid length** of the
original.

The reference is the double precision Stockham, which is the transform of
`tools/verify_goodthomas.py` in the layout of `moonbit_fft/stockham.mbt`;
its own error is below `1e-13` relative, so the difference that is reported
here is the error of the single precision path.

The scale of the comparison is the magnitude of the whole spectrum, which is
the scale that the parity suite of the port uses.

Usage::

    python tools/measure_f32_error.py
"""

from __future__ import annotations

import math
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))

from verify_goodthomas import (  # noqa: E402
    factors_of,
    valid_lengths,
)


def mod_inverse(m: int, r: int) -> int:
    """The inverse of `m` modulo `r`."""
    for k in range(1, r):
        if (k * m) % r == 1:
            return k
    raise ValueError((m, r))


def levels_of(n: int) -> list[tuple[int, int, int]]:
    """The stages of the transform of a length: the radix, the count, the twist."""
    out = []
    for r in factors_of(n):
        m = n // r
        out.append((r, m, mod_inverse(m, r)))
    return out


def roots_f64(r: int, kfac: int) -> np.ndarray:
    """The roots of the small transform, in double precision."""
    t = np.arange(r, dtype=np.float64)
    return np.exp(-2j * math.pi * kfac * t / r)


def roots_f32(r: int, kfac: int) -> np.ndarray:
    """The roots of the small transform, in single precision."""
    return roots_f64(r, kfac).astype(np.complex64)


def stockham(x: np.ndarray, single: bool) -> np.ndarray:
    """The Stockham autosort, in double or in single precision."""
    n = len(x)
    levels = levels_of(n)
    dtype = np.complex64 if single else np.complex128
    r1, m1, kfac1 = levels[0]
    inv1 = mod_inverse(kfac1, r1)

    cur = np.zeros(n, dtype=dtype)
    for idx in range(n):
        g = idx % m1
        d = (idx - g) // m1
        j = (g + d * inv1) % r1
        cur[g * r1 + j] = x[idx]

    for s, (r, m, kfac) in enumerate(levels):
        w = roots_f32(r, kfac) if single else roots_f64(r, kfac)
        for b in range(n // r):
            base = b * r
            vals = cur[base : base + r].copy()
            for k in range(r):
                acc = dtype(0)
                for t in range(r):
                    acc = dtype(acc + vals[t] * w[(t * k) % r])
                cur[base + k] = acc
        if s + 1 < len(levels):
            r2, m2, kfac2 = levels[s + 1]
            inv2 = mod_inverse(kfac2, r2)
            nxt = np.zeros(n, dtype=dtype)
            for g in range(m):
                for j in range(r):
                    idx = g + m * (((j - g) * kfac) % r)
                    g2 = idx % m2
                    d2 = (idx - g2) // m2
                    j2 = (g2 + d2 * inv2) % r2
                    nxt[g2 * r2 + j2] = cur[g * r + j]
            cur = nxt

    rL, mL, kfacL = levels[-1]
    out = np.zeros(n, dtype=dtype)
    for g in range(mL):
        for j in range(rL):
            idx = g + mL * (((j - g) * kfacL) % rL)
            out[idx] = cur[g * rL + j]
    return out


def valid_lengths_of_the_original() -> list[int]:
    """The valid lengths of the original, from the table of the module."""
    return valid_lengths()


def main() -> None:
    rng = np.random.default_rng(7)
    rows = []
    for n in valid_lengths_of_the_original():
        if n < 2:
            # the transform of a single point is the point itself
            continue
        x = (rng.standard_normal(n) + 1j * rng.standard_normal(n)).astype(np.complex64)
        reference = stockham(x.astype(np.complex128), single=False)
        got = stockham(x, single=True)
        scale = float(np.max(np.abs(reference)))
        error = float(np.max(np.abs(got.astype(np.complex128) - reference)))
        rows.append((n, error / scale if scale > 0 else 0.0))
    rows.sort(key=lambda row: row[1])
    print("the error of the single precision path against the double precision")
    print("one, over the valid lengths, the worst ten:")
    for n, relative in rows[-10:]:
        print("  n=%6d  %.3e" % (n, relative))
    print("worst: n=%d  %.3e" % (rows[-1][0], rows[-1][1]))
    print("the tolerance that the parity suite of the port allows is 1e-6")


if __name__ == "__main__":
    main()
