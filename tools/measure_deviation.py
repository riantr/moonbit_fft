#!/usr/bin/env python3
"""Measure the numerical margin between the port and the Java original.

The generated parity test is instrumented so that every case reports the
largest ratio between the observed deviation and the tolerance that the
test allows.  The test suite is run, the maximum over all cases is printed.

The instrumented test is **not** written into the module of the port: the
module is copied into a shadow directory under `build/` first, and the copy is
the one that is patched and run.  The tracked sources are therefore left
exactly as they were, and the measurement can be taken on a read only
checkout.

With `--stockham` the copy runs the Stockham autosort of `stockham.mbt`
instead of the prime factor transform of `mixed_radix.mbt`.  The two are the
same transform, so the margin of the Stockham against the original is the
number that says whether the reformulation keeps the accuracy of the port.

With `--f32` the copy runs the single precision path of `f32.mbt`: the
complex transforms of the parity cases are computed in single precision
instead of double precision, and every other case keeps the double precision
path.  The ratio is then the margin of the single precision path against the
original, which is the number that the precision contract of that path needs.

A ratio well below 1 means that the port reproduces the original with a
comfortable margin.

Usage::

    python tools/measure_deviation.py
    python tools/measure_deviation.py --stockham
    python tools/measure_deviation.py --f32
"""

from __future__ import annotations

import argparse
import pathlib
import re
import shutil
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
PKG = ROOT / "moonbit_fft"
SHADOW = ROOT / "build" / "deviationmodule"

OLD = """    let allowed = tolerance * (scale + want.abs())
    assert_true(
      diff <= allowed,
      msg="value \\{i}: expected \\{want}, got \\{got}, allowed \\{allowed}",
    )
    i = i + 1
  }
}"""

NEW = """    let allowed = tolerance * (scale + want.abs())
    let ratio = if allowed > 0.0 { diff / allowed } else { 0.0 }
    if ratio > worst { worst = ratio }
    assert_true(
      diff <= allowed,
      msg="value \\{i}: expected \\{want}, got \\{got}, allowed \\{allowed}",
    )
    i = i + 1
  }
  println("DEVIATION " + worst.to_string())
}"""

SCALE = """  let mut i = 0
  while i < expected.length() {
    let magnitude"""

SCALE_NEW = """  let mut worst = Float::from_double(0.0)
  let mut i = 0
  while i < expected.length() {
    let magnitude"""

# The switch of the implementation, in `stockham.mbt`.
STOCKHAM_OLD = "let use_stockham : Bool = false"

STOCKHAM_NEW = "let use_stockham : Bool = true"

# The constructor of the complex transform, in the generated parity test.
# Every complex transform of the parity cases is a `FftComplex`, so the
# replacement turns the complex cases into single precision ones.
F32_OLD = "FftComplex::new("

F32_NEW = "FftComplex::new_f32("


def patch(stockham: bool, f32: bool) -> pathlib.Path:
    """Copies the module into a shadow directory and instruments the copy.

    The tracked sources of the port are not touched, so that the measurement
    can be taken on a read only checkout and cannot leave the working tree in
    a state that has to be cleaned up.
    """
    if SHADOW.exists():
        shutil.rmtree(SHADOW)
    shutil.copytree(
        PKG,
        SHADOW,
        ignore=shutil.ignore_patterns("_build", ".mooncakes"),
    )
    parity = SHADOW / "parity_wbtest.mbt"
    text = parity.read_text(encoding="utf-8")
    if OLD not in text:
        raise SystemExit(
            "the parity test does not have the expected helper, regenerate it "
            "with tools/gen_parity.py first"
        )
    text = text.replace(OLD, NEW, 1)
    text = text.replace(SCALE, SCALE_NEW, 1)
    if f32:
        if F32_OLD not in text:
            raise SystemExit(
                "the parity test does not have the expected complex transform, "
                "regenerate it with tools/gen_parity.py first"
            )
        text = text.replace(F32_OLD, F32_NEW)
    parity.write_text(text, encoding="utf-8", newline="")
    if stockham:
        source = SHADOW / "stockham.mbt"
        text = source.read_text(encoding="utf-8")
        if STOCKHAM_OLD not in text:
            raise SystemExit(
                "the Stockham autosort does not have the expected switch, the "
                "measurement of its margin is not possible"
            )
        text = text.replace(STOCKHAM_OLD, STOCKHAM_NEW, 1)
        source.write_text(text, encoding="utf-8", newline="")
    return SHADOW


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--stockham",
        action="store_true",
        help="measure the margin of the Stockham autosort instead",
    )
    parser.add_argument(
        "--f32",
        action="store_true",
        help="measure the margin of the single precision path instead",
    )
    args = parser.parse_args()
    if args.stockham and args.f32:
        parser.error("--stockham and --f32 are two different implementations")
    module = patch(args.stockham, args.f32)
    proc = subprocess.run(
        ["moon", "test"],
        cwd=str(module),
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    ratios = []
    output = (proc.stdout or "") + "\n" + (proc.stderr or "")
    for line in output.splitlines():
        if "DEVIATION" not in line:
            continue
        m = re.search(r"DEVIATION\s+([0-9.eE+-]+)", line)
        if m:
            ratios.append(float(m.group(1)))
    ratios = [r for r in ratios if r == r]
    if args.f32:
        implementation = "single precision"
    elif args.stockham:
        implementation = "stockham"
    else:
        implementation = "prime factor"
    print("implementation:", implementation)
    print("moon test exit:", proc.returncode)
    print("cases with a deviation report:", len(ratios))
    if ratios:
        ratios.sort()
        print("largest ratio to the tolerance: %.6f" % ratios[-1])
        print("top five:", ["%.6f" % r for r in ratios[-5:]])
    if proc.returncode != 0:
        print("---- output tail ----")
        print("\n".join(output.splitlines()[-25:]))


if __name__ == "__main__":
    main()
