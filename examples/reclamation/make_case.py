"""Writes case.toml: staged sand bund on soft marine clay, seabed at -5 m CD.

Run from the repository root:

    python3 examples/reclamation/make_case.py

Needs numpy. The model has no free water above the surface, so the loads
are the effective weight of the fill: buoyant below the water level, moist
above it. A lift is split at the water level, so that the part above water
can submerge. Soil parameters are illustrative, not site data.
"""
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

SEABED, WATER = -5.0, 1.0          # m CD
TOE, SLOPE = 63.0, 4.0             # half width at seabed, slope 1:4
G_UNSAT, G_SAT, GW = 18.0, 20.0, 9.81
# (level m CD, start day, end day)
STAGES = [(-1.0, 0, 30), (2.5, 60, 90), (5.0, 180, 210), (7.0, 330, 360)]
XS = np.arange(-80.0, 80.1, 2.5)
TIMES = [30.0, 210.0, 360.0, 10950.0]

def top(level, x):
    """Top of fill for a stage level: 1:4 slopes from the toe."""
    return np.clip(np.minimum(level, SEABED + (TOE - np.abs(x)) / SLOPE), SEABED, None)

def wet(y):
    """Buoyant weight of the part of a fill column, from the seabed to y, that is placed under water."""
    return (G_SAT - GW) * (np.minimum(y, WATER) - SEABED)


def dry(y):
    """Weight of the part of a fill column, from the seabed to y, that is placed above water."""
    return G_UNSAT * np.maximum(y - WATER, 0.0)


def breaks():
    xs = {0.0, TOE}
    for lvl in [s[0] for s in STAGES] + [WATER]:
        xs.add(TOE - (lvl - SEABED) * SLOPE)
    xs = sorted(xs)
    return np.array([-x for x in reversed(xs) if x > 0] + xs)

if __name__ == "__main__":
    x = breaks()
    loads, prev = "", SEABED
    FILL = f"fill = {{ gamma_unsat = {G_UNSAT}, gamma_sat = {G_SAT} }}\n"
    for lvl, t0, t1 in STAGES:
        # the part under water is a load with its buoyant weight; the part above
        # water is fill, which loses weight when it settles below the water level
        for part, what, fill in ((wet, "placed under water", ""), (dry, "placed above water", FILL)):
            q = part(top(lvl, x)) - part(top(prev, x))
            keep = np.flatnonzero(q > 1e-9)
            if keep.size == 0:
                continue
            i0, i1 = max(keep[0] - 1, 0), min(keep[-1] + 1, x.size - 1)
            pts = ", ".join(f"[{a:.2f}, {b:.3f}]" for a, b in zip(x[i0 : i1 + 1], q[i0 : i1 + 1]))
            loads += f"\n# fill to {lvl:+.1f} m CD, {what}\n[[load]]\ntime = {t0:.1f}\nt_end = {t1:.1f}\npoints = [{pts}]\n{fill}"
        prev = lvl
    (HERE / "case.toml").write_text(f"""# Sand bund on soft marine clay, seabed at -5 m CD, water at +1 m CD.
# Written by make_case.py; change that script, not this file. Soil parameters are illustrative, not site data.
# The model has no free water: the water table is at the seabed and the
# loads are the effective weight of the fill. A lift is split at +1 m CD:
# the part under water is a load with its buoyant weight, the part above
# water is fill that submerges with the settlement.
#
# Run with:  cargo run --release -- run examples/reclamation/case.toml -o out/reclamation
surface = [[-100.0, {SEABED}], [100.0, {SEABED}]]
phreatic_level = {WATER}

[settings]
strain = "natural"
bottom = "drained"
dz = 0.2
submergence = true

[[soil]]
name = "upper marine clay"
gamma_unsat = 14.5
gamma_sat = 14.5
a = 0.020
b = 0.180
c = 0.008
kv = 8.64e-5    # 1e-9 m/s
kh = 1.728e-4
ck = 0.5
pop = 5.0

[[soil]]
name = "lower marine clay"
gamma_unsat = 16.0
gamma_sat = 16.0
a = 0.012
b = 0.120
c = 0.005
kv = 4.32e-5    # 5e-10 m/s
kh = 8.64e-5
ck = 0.5
pop = 15.0

[[layer]]
soil = "upper marine clay"
base = [[-100.0, -9.0], [100.0, -9.0]]

[[layer]]
soil = "lower marine clay"
base = [[-100.0, -17.0], [100.0, -17.0]]

# PVD from the working platform at +2.5 m CD, to the base of the clay
[drains]
x_min = -35.0
x_max = 35.0
spacing = 1.2
pattern = "triangular"
dw = 0.066
ds = 0.132
kh_ks = 2.0
length = 12.0
t_install = 120.0
{loads}
[output]
xs = {[float(v) for v in XS]}
times = {TIMES}
""")
