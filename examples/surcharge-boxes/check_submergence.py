"""Checks the submergence relief of the work box example against 7.81 kPa per metre.

Run from the repository root, after `cargo build --release`:

    python3 examples/surcharge-boxes/check_submergence.py

Runs the case with and without submergence and compares the total stress
(effective stress plus excess pore pressure; the initial pore pressure is
the same in both) in the top cell. Prints the numbers quoted in the README.
"""
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from make_case import G_SAT, G_UNSAT, GW, HERE, PLATFORM, TIMES, WATER, XS

BIN = HERE.parents[1] / "target" / "release" / "isotache"
RATE = G_UNSAT - G_SAT + GW


def run(text, out):
    case = Path(out) / "case.toml"
    case.write_text(text)
    subprocess.run([BIN, "run", case, "-o", out], check=True, capture_output=True)
    surf = np.genfromtxt(Path(out) / "settlement.csv", delimiter=",", skip_header=1)[:, 1:]
    return surf, lambda x, t: np.genfromtxt(Path(out) / f"profile_x{x:g}_t{t:g}.csv", delimiter=",", names=True)


with tempfile.TemporaryDirectory() as on, tempfile.TemporaryDirectory() as off:
    text = (HERE / "case.toml").read_text()
    surf, with_sub = run(text, on)
    _, without = run(text.replace("submergence = true", "submergence = false"), off)
    # (x, t, height of fill above the water level as placed)
    for x, t, above, what in ((25.0, 255.0, 5.0, "under the surcharge on A"), (25.0, 900.0, 1.0, "after removal"),
                              (-40.0, 900.0, 1.0, "cap only")):
        s = surf[list(XS).index(x), TIMES.index(t)]
        a, b = with_sub(x, t), without(x, t)
        relief = (b["sig_eff_kPa"][0] + b["u_kPa"][0]) - (a["sig_eff_kPa"][0] + a["u_kPa"][0])
        expected = RATE * min(s, above)
        print(f"x = {x:g} m, t = {t:g} d, {what}: settlement {s:.2f} m, relief {relief:.2f} kPa, "
              f"expected {RATE:.2f} * {min(s, above):.2f} = {expected:.2f} kPa")
        assert abs(relief - expected) < 0.02, "relief differs from the hand calculation"
assert PLATFORM - WATER == 1.0
