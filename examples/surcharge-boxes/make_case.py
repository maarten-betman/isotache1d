"""Writes case.toml: sand cap on soft clay, then a surcharge that moves from work box to work box.

Run from the repository root:

    python3 examples/surcharge-boxes/make_case.py

Needs numpy. The model has no free water above the surface, so the water
table of the model is the seabed. The part of the cap that is placed under
water is a load with its buoyant weight; the part above water and the
surcharge are fill that can submerge. The surcharge of a box has slopes of
1:3 that lie in the neighbouring boxes. Soil parameters are illustrative,
not site data.
"""
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

PLATFORM, WATER = 1.0, 0.0         # m CD
CAP, CLAY = 2.5, 12.0              # thickness of the sand cap and of the clay [m]
SEABED = PLATFORM - CAP
BOX = 50.0                         # width of a work box [m]
HEIGHT, SLOPE = 4.0, 3.0           # surcharge height [m], slopes 1:3
G_UNSAT, G_SAT, GW = 18.0, 20.0, 9.81   # sand, in the cap and in the surcharge
T_CAP = (0.0, 30.0)                # placing of the cap [day]
T_DRAINS = 60.0
# (name, x of the left edge, placing from, to, removal from, to [day])
BOXES = [("A", 0.0, 90.0, 105.0, 255.0, 270.0),
         ("B", 50.0, 270.0, 285.0, 435.0, 450.0),
         ("C", 100.0, 450.0, 465.0, 615.0, 630.0)]
X_MIN, X_MAX = -40.0, 190.0
WIDE = (-400.0, 550.0)             # extent of the cap and the drains, far outside the section
# verticals every 2.5 m, and more under the slopes at the boundary of A and B
XS = np.unique(np.r_[np.arange(X_MIN, X_MAX + 0.1, 2.5), 38.0, 44.0, 56.0, 62.0])
TIMES = [90.0, 255.0, 285.0, 465.0, 900.0]


def box_height(x0, x):
    """Height of the surcharge of the box that starts at x0: full over the box, 1:3 outside."""
    d = np.maximum(np.maximum(x0 - x, x - (x0 + BOX)), 0.0)
    return np.clip(HEIGHT - d / SLOPE, 0.0, None)


def ramp(t, t0, t1):
    return np.clip((np.asarray(t, dtype=float) - t0) / (t1 - t0), 0.0, 1.0)


def surcharge_height(t, x):
    """Height of surcharge above the platform at time t."""
    return sum(box_height(x0, x) * (ramp(t, p0, p1) - ramp(t, r0, r1)) for _, x0, p0, p1, r0, r1 in BOXES)


if __name__ == "__main__":
    fill = f"fill = {{ gamma_unsat = {G_UNSAT}, gamma_sat = {G_SAT} }}"
    q_wet = (G_SAT - GW) * (WATER - SEABED)
    q_dry = G_UNSAT * (PLATFORM - WATER)
    loads = f"""
# sand cap, the part placed under water ({SEABED:g} to {WATER:g} m CD): buoyant weight, no `fill`
[[load]]
time = {T_CAP[0]}
t_end = {T_CAP[1]}
points = [[{WIDE[0]}, {q_wet:.3f}], [{WIDE[1]}, {q_wet:.3f}]]

# sand cap, the part above water ({WATER:g} to {PLATFORM:+g} m CD)
[[load]]
time = {T_CAP[0]}
t_end = {T_CAP[1]}
points = [[{WIDE[0]}, {q_dry:.3f}], [{WIDE[1]}, {q_dry:.3f}]]
{fill}
"""
    w = HEIGHT * SLOPE
    for name, x0, p0, p1, r0, r1 in BOXES:
        for sign, t0, t1, what in ((1, p0, p1, "placed"), (-1, r0, r1, "removed")):
            q = sign * G_UNSAT * HEIGHT
            pts = f"[{x0 - w:.1f}, 0.0], [{x0:.1f}, {q:.1f}], [{x0 + BOX:.1f}, {q:.1f}], [{x0 + BOX + w:.1f}, 0.0]"
            loads += (f"\n# surcharge on box {name} {what}\n[[load]]\ntime = {t0}\nt_end = {t1}\n"
                      f"points = [{pts}]\n{fill}\n")
    (HERE / "case.toml").write_text(f"""# Sand cap on soft clay, then a surcharge that moves from work box to work box.
# Written by make_case.py; change that script, not this file. Soil
# parameters are illustrative, not site data.
#
# Seabed at {SEABED:g} m CD, water at {WATER:g} m CD. {CAP:g} m of sand cap to {PLATFORM:+g} m CD, placed
# from day {T_CAP[0]:g} to {T_CAP[1]:g}. Drains everywhere from day {T_DRAINS:g}. Three boxes of {BOX:g} m; the
# surcharge of {HEIGHT:g} m has slopes of 1:{SLOPE:g} in the neighbouring boxes and is
# removed from a box before the next box is surcharged.
#
# The model has no free water: the water table is at the seabed. The cap
# below {WATER:g} m CD is a load with its buoyant weight. The cap above it and the
# surcharge are fill, which submerges with the settlement.
#
# Run with:  cargo run --release -- run examples/surcharge-boxes/case.toml -o out/surcharge-boxes
surface = [[{WIDE[0]}, {SEABED}], [{WIDE[1]}, {SEABED}]]
phreatic_level = {WATER}

[settings]
strain = "natural"
bottom = "drained"
dz = 0.25
submergence = true

[[soil]]
name = "soft clay"
gamma_unsat = 15.5
gamma_sat = 15.5
a = 0.010
b = 0.100
c = 0.004
kv = 8.64e-5    # 1e-9 m/s
kh = 2.592e-4   # 3e-9 m/s
ck = 0.5
pop = 15.0

[[layer]]
soil = "soft clay"
base = [[{WIDE[0]}, {SEABED - CLAY}], [{WIDE[1]}, {SEABED - CLAY}]]

# PVD in all boxes at once, from the platform to the base of the clay.
# The drained cap is not modelled: the top of the clay is a drained boundary.
[drains]
x_min = {WIDE[0]}
x_max = {WIDE[1]}
spacing = 1.0
pattern = "triangular"
dw = 0.066
ds = 0.132
kh_ks = 2.0
length = {CLAY}
t_install = {T_DRAINS}
{loads}
[output]
xs = {[float(v) for v in XS]}
times = {TIMES}
""")
