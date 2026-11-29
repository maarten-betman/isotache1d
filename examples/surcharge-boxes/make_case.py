"""Writes case.toml: three work boxes on a reclamation, surcharged one after the other.

Run from the repository root:

    python3 examples/surcharge-boxes/make_case.py

Needs numpy. The surcharge of a box has slopes of 1:3 that lie in the
neighbouring boxes. The next surcharge is placed against the slope of the
one before, so its load is the new fill profile minus the old one.
Soil parameters are illustrative, not site data.
"""
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

PLATFORM, WATER = 1.0, 0.0         # m CD
CAP, CLAY = 2.5, 12.0              # thickness of the sand cap and of the clay [m]
BOX = 50.0                         # width of a work box [m]
HEIGHT, SLOPE = 4.0, 3.0           # surcharge height [m], slopes 1:3
G_UNSAT, G_SAT = 18.0, 20.0        # sand, in the cap and in the surcharge
# (name, x of the left edge, start of placing [day], end of placing [day])
BOXES = [("A", 0.0, 30.0, 45.0), ("B", 50.0, 120.0, 135.0), ("C", 100.0, 210.0, 225.0)]
X_MIN, X_MAX = -40.0, 190.0
# verticals every 2.5 m, and two more under the slope of A that lies in box B
XS = np.unique(np.r_[np.arange(X_MIN, X_MAX + 0.1, 2.5), 56.0, 62.0])
TIMES = [45.0, 120.0, 135.0, 210.0, 225.0, 365.0, 730.0]


def box_height(x0, x):
    """Height of the surcharge of the box that starts at x0: full over the box, 1:3 outside."""
    d = np.maximum(np.maximum(x0 - x, x - (x0 + BOX)), 0.0)
    return np.clip(HEIGHT - d / SLOPE, 0.0, None)


def height(n, x):
    """Height of surcharge above the platform when the first n boxes are surcharged."""
    h = np.zeros_like(np.asarray(x, dtype=float))
    for _, x0, _, _ in BOXES[:n]:
        h = np.maximum(h, box_height(x0, x))
    return h


def breaks():
    w = HEIGHT * SLOPE
    return np.unique([v for _, x0, _, _ in BOXES for v in (x0 - w, x0, x0 + BOX, x0 + BOX + w)])


if __name__ == "__main__":
    x = breaks()
    loads = ""
    for n, (name, _, t0, t1) in enumerate(BOXES, start=1):
        q = G_UNSAT * (height(n, x) - height(n - 1, x))
        keep = np.flatnonzero(q > 0)
        i0, i1 = max(keep[0] - 1, 0), min(keep[-1] + 1, x.size - 1)
        pts = ", ".join(f"[{a:.1f}, {b:.1f}]" for a, b in zip(x[i0 : i1 + 1], q[i0 : i1 + 1]))
        loads += (
            f"\n# surcharge on box {name}, {HEIGHT:g} m of sand\n[[load]]\ntime = {t0:.1f}\nt_end = {t1:.1f}\n"
            f"points = [{pts}]\nfill = {{ gamma_unsat = {G_UNSAT}, gamma_sat = {G_SAT} }}\n"
        )
    base_cap, base_clay = PLATFORM - CAP, PLATFORM - CAP - CLAY
    (HERE / "case.toml").write_text(f"""# Three work boxes of {BOX:g} m on a reclamation, surcharged one after the other.
# Written by make_case.py; change that script, not this file. Soil
# parameters are illustrative, not site data.
#
# Platform at {PLATFORM:+g} m CD, water at {WATER:g} m CD, {CAP:g} m of sand cap on {CLAY:g} m of
# soft clay. The clay starts in equilibrium under the cap. Drains everywhere
# from t = 0. The surcharges have slopes of 1:{SLOPE:g} in the neighbouring boxes.
#
# Run with:  cargo run --release -- run examples/surcharge-boxes/case.toml -o out/surcharge-boxes
surface = [[-200.0, {PLATFORM}], [350.0, {PLATFORM}]]
phreatic_level = {WATER}

[settings]
strain = "natural"
bottom = "drained"
dz = 0.25
submergence = true

[[soil]]
name = "sand cap"       # stiff, no creep, permeable
gamma_unsat = {G_UNSAT}
gamma_sat = {G_SAT}
a = 0.001
b = 0.002
c = 0.0
kv = 1.0
kh = 1.0
ocr = 20.0

[[soil]]
name = "soft clay"
gamma_unsat = 15.0
gamma_sat = 15.0
a = 0.015
b = 0.150
c = 0.006
kv = 4.32e-5    # 5e-10 m/s
kh = 8.64e-5
ck = 0.5
pop = 10.0

[[layer]]
soil = "sand cap"
base = [[-200.0, {base_cap}], [350.0, {base_cap}]]

[[layer]]
soil = "soft clay"
base = [[-200.0, {base_clay}], [350.0, {base_clay}]]

# PVD from the platform to the base of the clay, in all boxes, before the first surcharge
[drains]
x_min = -200.0
x_max = 350.0
spacing = 1.2
pattern = "triangular"
dw = 0.066
ds = 0.132
kh_ks = 2.0
length = {CAP + CLAY}
{loads}
[output]
xs = {[float(v) for v in XS]}
times = {TIMES}
""")
