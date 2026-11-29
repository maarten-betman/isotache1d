"""Write the case file of D-Settlement tutorial 4 (ground improvement).

Run from the repository root:  python3 validation/dsettlement-tutorial-4/make_cases.py
Needs numpy and isotache_settlement. Writes case_4b.toml next to this file.

The input is that of the tutorial (D-Settlement user manual 23.2, chapter
11, Table 11.1) and of the input file Tutorial-4b.sli that is installed
with D-Settlement 23.2.1, for the co-ordinates of the loads.

The case follows method 2 of the tutorial: the sand that replaces the
peat is a layer with the unit weight of the peat, and its extra weight is
a load at t = 0. Method 1 (Tutorial-4a) needs an initial load on an
imaginary surface, which this model does not have.

D-Settlement's Darcy model takes the consolidation coefficient and turns
it into a permeability per depth (user manual, equation 17.8). Here
`darcy_from_cv` does that. The initial stress changes by a factor of three over
the peat below the sand, so the peat is split into soils of `STEP` m, each with its own `kv`.
"""

import copy
import pathlib
import sys

import numpy as np

import isotache_settlement as iso

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "dsettlement-tutorial-1"))
from make_cases import toml  # noqa: E402  (the TOML writer of tutorial 1)

DAY = 86400.0
X_MIN, X_MAX = -100.0, 100.0
SURFACE = [[X_MIN, 0.0], [X_MAX, 0.0]]
TRENCH = [[X_MIN, 0.0], [-60.0, 0.0], [-50.0, -5.0], [50.0, -5.0], [60.0, 0.0], [X_MAX, 0.0]]   # base of the sand
BASE = -20.0
STEP = 1.0                       # thickness of the peat soils [m]
XS = [0.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0]   # the verticals of the tutorial
TIMES = [100.0, 500.0, 1000.0, 2000.0, 5000.0, 10000.0]
GAMMA_PEAT = 15.0
GAMMA_SAND = (17.5, 20.0)        # above and below the water table
PHREATIC = -1.0
PEAT = dict(a=0.01, b=0.1, c=0.005, ocr=1.1)
CV_PEAT = 5e-8 * DAY             # m2/day


def trench(x):
    return float(np.interp(x, [p[0] for p in TRENCH], [p[1] for p in TRENCH]))


def below(level):
    """A layer base at `level`, or at the base of the sand where that is lower."""
    xs = sorted({p[0] for p in TRENCH} | {x for x in (-60.0 - 2 * level, 60.0 + 2 * level) if -5.0 < level < 0.0})
    return [[x, min(level, trench(x))] for x in xs]


def loads():
    fill = dict(gamma_unsat=GAMMA_SAND[0], gamma_sat=GAMMA_SAND[1])
    # the sand is heavier than the peat it replaces: 2.5 kN/m3 above and 5 kN/m3 below the water table
    extra = lambda y: (GAMMA_SAND[0] - GAMMA_PEAT) * (0.0 - max(y, PHREATIC)) + (GAMMA_SAND[1] - GAMMA_PEAT) * max(PHREATIC - y, 0.0)  # noqa: E731
    out = [dict(time=0.0, points=[[x, round(extra(trench(x)), 4)] for x in (-60.0, -58.0, -50.0, 50.0, 58.0, 60.0)])]
    # the embankment: three lifts with slopes of 1:2
    for t, (x0, x1, lift) in ((100.0, (60.0, 54.0, 3.0)), (500.0, (54.0, 48.0, 3.0)), (1000.0, (48.0, 40.0, 4.0))):
        q = GAMMA_SAND[0] * lift
        out.append(dict(time=t, points=[[-x0, 0.0], [-x1, q], [x1, q], [x0, 0.0]], fill=fill))
    return out


def case(step=STEP, first=None):
    """`step` and `first` (the first level below the surface) are for the sensitivity runs of plot.py."""
    sand = dict(name="sand", gamma_unsat=GAMMA_PEAT, gamma_sat=GAMMA_PEAT, a=1e-6, b=2e-6, c=1e-6, ocr=1.1, cv=1e4)
    levels = [round(v, 6) for v in np.arange(-step, BASE - 1e-9, -step)]
    if first is not None:   # the peat above `first` as one soil, the rest in steps
        levels = [first] + [round(v, 6) for v in np.arange(first - step, BASE - 1e-9, -step)]
    soils = [sand] + [dict(name=f"peat {i + 1}", gamma_unsat=GAMMA_PEAT, gamma_sat=GAMMA_PEAT, **PEAT, cv=CV_PEAT)
                      for i in range(len(levels))]
    layers = [dict(soil="sand", base=TRENCH)] + [dict(soil=f"peat {i + 1}", base=below(y)) for i, y in enumerate(levels)]
    terzaghi = dict(
        surface=SURFACE, phreatic_level=PHREATIC,
        settings=dict(strain="natural", bottom="drained", dz=0.1, consolidation="terzaghi"),
        soil=soils, layer=layers, load=loads(), output=dict(xs=XS, times=TIMES),
    )
    # outside the trench the peat reaches the surface, so every peat soil is met there;
    # the initial stress at a depth is the same for every x, because the sand has the weight of the peat
    rows = {r["soil"]: r for r in iso.darcy_from_cv(terzaghi, x=80.0)}
    darcy = copy.deepcopy(terzaghi)
    del darcy["settings"]["consolidation"]
    darcy["settings"]["submergence"] = True
    for s in darcy["soil"]:
        del s["cv"]
        if s["name"] == "sand":   # a drained layer in the tutorial
            s.update(kv=10.0, kh=10.0)
            continue
        r = rows[s["name"]]
        kv = float(f"{r['kv']:.4g}")
        s.update(kv=kv, kh=kv)
        if not r["ck_rejected"]:   # the soil at the surface, outside the trench: constant permeability
            s["ck"] = float(f"{r['ck']:.4g}")
    return darcy


if __name__ == "__main__":
    path = HERE / "case_4b.toml"
    text = toml(case(), "4b: sand replacement as a layer with the weight of the peat, embankment in three lifts")
    path.write_text(text.replace("D-Settlement tutorial 1", "D-Settlement tutorial 4"))
    print("wrote", path.relative_to(HERE.parent.parent))
