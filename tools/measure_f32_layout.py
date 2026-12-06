#!/usr/bin/env python3
"""Measure what the single precision path costs, and what it buys.

The single precision path of `f32.mbt` is the Stockham autosort of
`stockham.mbt` in single precision.  The double precision path of the port is
the prime factor transform of `mixed_radix.mbt`.  The harness `benchf32`
measures the two of them in the same round and prints the ratio of the round,
so one run of it answers a single question: how much slower is the single
precision path than the double precision path.

That one number holds two different costs together, and this tool separates
them:

* the **layout**: the Stockham autosort reads and writes neighbouring values
  and permutes the data between two stages, while the prime factor transform
  uses the specialised butterflies of the original.  The layout is the price
  of the stride that a vector unit needs, and it is paid in double precision
  as well as in single precision.
* the **precision**: the accumulation of the stages in single precision instead
  of double precision.

To separate them the tool measures the double precision path **on the same
layout**: it copies the module into a shadow directory under `build/`, turns
the switch of `stockham.mbt` on in the copy, and runs the harness against the
copy.  The tracked sources are therefore not touched, and the measurement can
be taken on a read only checkout.

The three numbers it prints are:

* `single / double` against the prime factor path - the total cost of the
  path, the layout and the precision together;
* `single / double` against the Stockham path - the cost of the **precision
  alone**, the two paths have the same layout and the same permutation;
* the ratio of the two, which is the cost of the **layout alone**, the double
  precision path of the Stockham against the double precision path of the
  prime factor transform.

The rounds of the harness are paired - the two sides of a round are measured
one after the other, the **order of the sides is rotated** in every round, and
the ratio is taken per round - so the numbers hold on a machine that is under
load: the load slows both sides down and the ratio of the round does not move.
The absolute times of the rounds do move, and they are not printed here for
that reason.  The **spread** of the rounds is printed next to the median,
because the order of a pair is not neutral and a fixed order would turn that
bias into a figure that looks like a property of the two paths.

Usage::

    python tools/measure_f32_layout.py
"""

from __future__ import annotations

import pathlib
import re
import shutil
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
PKG = ROOT / "moonbit_fft"
SHADOW = ROOT / "build" / "f32layoutmodule"

# The switch of the implementation, in `stockham.mbt`.
STOCKHAM_OLD = "let use_stockham : Bool = false"

STOCKHAM_NEW = "let use_stockham : Bool = true"

# The median of the rounds, as the harness prints it.
MEDIAN = re.compile(r"MEDIAN single/double\s*=\s*([0-9.eE+-]+)")

# The spread of the rounds, as the harness prints it.
SPREAD = re.compile(r"SPREAD single/double\s*=\s*([0-9.eE+-]+)\s*\.\.\s*([0-9.eE+-]+)")

# The deviation of the two paths, as the harness prints it.
DEVIATION = re.compile(r"DEVIATION single against double\s*=\s*([0-9.eE+-]+)")


def build_shadow() -> pathlib.Path:
    """Copies the module into a shadow directory with the Stockham turned on.

    The tracked sources of the port are not touched, so that the measurement
    cannot leave the working tree in a state that has to be cleaned up.
    """
    if SHADOW.exists():
        shutil.rmtree(SHADOW)
    shutil.copytree(
        PKG,
        SHADOW,
        ignore=shutil.ignore_patterns("_build", ".mooncakes"),
    )
    source = SHADOW / "stockham.mbt"
    text = source.read_text(encoding="utf-8")
    if STOCKHAM_OLD not in text:
        raise SystemExit(
            "the Stockham autosort does not have the expected switch, the "
            "measurement of the layout is not possible"
        )
    source.write_text(
        text.replace(STOCKHAM_OLD, STOCKHAM_NEW, 1), encoding="utf-8", newline=""
    )
    return SHADOW


def measure(module: pathlib.Path) -> tuple[float, tuple[float, float] | None, float | None]:
    """Runs the harness against a module and returns its median and deviation."""
    proc = subprocess.run(
        ["moon", "run", "--release", "--target", "native", "./benchf32"],
        cwd=str(module),
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    output = (proc.stdout or "") + "\n" + (proc.stderr or "")
    median = None
    spread = None
    deviation = None
    for line in output.splitlines():
        m = MEDIAN.search(line)
        if m:
            median = float(m.group(1))
        m = SPREAD.search(line)
        if m:
            spread = (float(m.group(1)), float(m.group(2)))
        m = DEVIATION.search(line)
        if m:
            deviation = float(m.group(1))
    if median is None:
        print(output[-3000:], file=sys.stderr)
        raise SystemExit("the harness did not report a median")
    return median, spread, deviation


def main() -> None:
    shadow = build_shadow()
    # The prime factor path: the double precision path of the port as it is
    # published, against the single precision path.
    total, total_spread, deviation = measure(PKG)
    # The Stockham path: the double precision path on the layout of the single
    # precision path, against the single precision path.
    same_layout, same_spread, _ = measure(shadow)
    print("single against the prime factor path: %.4f" % total)
    if total_spread is not None:
        print("  the rounds of that ratio:            %.4f .. %.4f" % total_spread)
    print("single against the same layout:       %.4f" % same_layout)
    if same_spread is not None:
        print("  the rounds of that ratio:            %.4f .. %.4f" % same_spread)
    print("the layout alone:                     %.4f" % (total / same_layout))
    if deviation is not None:
        print("the deviation of the two paths:        %.3e of the spectrum" % deviation)


if __name__ == "__main__":
    main()
