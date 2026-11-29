"""Write the case files of D-Settlement tutorial 2 (embankment with vertical drains).

Run from the repository root:  python3 validation/dsettlement-tutorial-2/make_cases.py
Needs numpy and isotache_settlement. Writes case_2c.toml, case_2d.toml and
case_2e.toml next to this file.

The input is that of the tutorial (D-Settlement user manual 23.2, chapter 9,
Tables 9.1 to 9.3) and of the input files Tutorial-2c.sli to 2e.sli that are
installed with D-Settlement 23.2.1, for what the manual shows only in
screenshots: the shape of the eight construction stages, the drains and the
preloads. The files have a drain distance of 1 m in all three variants; the
manual text speaks of 2 m for variant 2c. One value differs from the tutorial:
C_alpha of the sand is 1e-5 in place of 0, see case().

D-Settlement's Darcy model takes the consolidation coefficient and turns it
into a permeability that falls with strain (user manual, equation 17.8).
Here `darcy_from_cv` does that, with the stresses of the vertical at
x = 50 m.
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
SURFACE = [[-25.0, -1.9], [35.0, -1.9], [50.0, -1.86], [67.0, -1.83], [128.0, -1.83]]
XS = [-25.0, 0.0, 35.0, 50.0, 67.0, 103.0, 128.0]   # the verticals of the tutorial
TIMES = [14.0, 140.0, 200.0, 438.0, 900.0, 1000.0, 10000.0]
GAMMA_FILL = (18.0, 20.0)
# construction stages: time, then the x of the four corners and the level of the top
STAGES = [
    (0, 0.0, 3.004, 100.109, 103.0, -0.9),
    (14, 3.004, 7.511, 95.446, 100.109, 0.6),
    (35, 7.511, 12.017, 90.782, 95.446, 2.1),
    (56, 12.017, 16.524, 86.119, 90.782, 3.6),
    (77, 16.524, 21.931, 80.523, 86.119, 5.4),
    (98, 21.931, 27.039, 75.238, 80.523, 7.1),
    (119, 27.039, 31.245, 70.886, 75.238, 8.5),
    (140, 31.245, 35.0, 67.0, 70.886, 9.75),
]


def surface(x):
    return float(np.interp(x, [p[0] for p in SURFACE], [p[1] for p in SURFACE]))


def flat(y):
    return [[-25.0, y], [128.0, y]]


def loads(preload=None):
    """Each stage as a load of 18 kPa per metre of fill. `preload` is
    (t_on, t_off, height, width of its slopes) for a temporary load on the crest."""
    fill = dict(gamma_unsat=GAMMA_FILL[0], gamma_sat=GAMMA_FILL[1])
    out, below = [], None
    for i, (t, a, b, c, d, top) in enumerate(STAGES):
        if i == 0:   # from the ground to the first level: the thickness follows the surface
            xs = sorted({a, b, 35.0, 50.0, 67.0, c, d})
            points = [[x, 0.0 if x in (a, d) else round(GAMMA_FILL[0] * (top - surface(x)), 4)] for x in xs]
        else:
            q = round(GAMMA_FILL[0] * (top - below), 4)
            points = [[a, 0.0], [b, q], [c, q], [d, 0.0]]
        out.append(dict(time=float(t), points=points, fill=fill))
        below = top
    if preload:
        t_on, t_off, height, slope = preload
        q = GAMMA_FILL[0] * height
        points = [[35.0, 0.0], [35.0 + slope, q], [67.0 - slope, q], [67.0, 0.0]]
        out.append(dict(time=float(t_on), points=points, fill=fill))
        out.append(dict(time=float(t_off), points=[[x, -v] for x, v in points], fill=fill))
    return out


def case(preload=None, pattern="triangular", vacuum=None, load=None, t_install=None, fit=None, times=None):
    """`load`, `t_install`, `fit` and `times` are for tutorial 3: other load stages, a
    start of drainage, D-Settlement's fit factors on the soil parameters, other output times."""
    clay = dict(name="clay", gamma_unsat=13.94, gamma_sat=13.94, rr=0.132, cr=0.237, c_alpha=0.0262, pop=5.12,
                cv=2.47e-8 * DAY)
    peat = dict(name="peat", gamma_unsat=10.15, gamma_sat=10.15, rr=0.186, cr=0.409, c_alpha=0.0312, pop=7.88,
                cv=3.05e-7 * DAY)
    # The tutorial gives the sand C_alpha = 0, which in this model leaves only RR. D-Settlement compresses
    # it with CR; a very small C_alpha gives that here, as in tutorial 1 (see its make_cases.py).
    sand = dict(name="sand", gamma_unsat=17.0, gamma_sat=20.0, rr=1e-4, cr=0.0023, c_alpha=1e-5, pop=0.0, cv=1e4)
    if fit:   # the factors act before the permeability is derived from cv
        for s in (clay, peat):
            cr = s["cr"]
            s["cv"] *= fit["cv"]
            s["pop"] = round(s["pop"] * fit["pop"], 4)
            s["cr"] = round(cr * fit["cr"], 5)
            s["rr"] = round(s["rr"] / cr * fit["rr_over_cr"] * s["cr"], 5)
            s["c_alpha"] = round(s["c_alpha"] / cr * fit["ca_over_cr"] * s["cr"], 6)
    dw = round(2 * (0.1 + 0.003) / np.pi, 5)   # strip of 100 x 3 mm
    # the drains go to -7.5 m; `length` is below the surface, here that of x = 50 m
    drains = dict(x_min=0.0, x_max=103.0, spacing=1.0, pattern=pattern, dw=dw, ds=dw, kh_ks=1.0, length=5.64)
    if t_install:
        drains["t_install"] = t_install
    if vacuum:
        drains.update(vacuum=vacuum[0], t_vacuum_start=vacuum[1], t_vacuum_end=vacuum[2])
    terzaghi = dict(
        surface=SURFACE, phreatic_level=-2.2,
        settings=dict(strain="linear", bottom="drained", dz=0.05, consolidation="terzaghi"),
        soil=[clay, peat, sand],
        layer=[dict(soil="clay", base=flat(-2.15)), dict(soil="peat", base=flat(-7.6)), dict(soil="sand", base=flat(-15.0))],
        drains=drains, load=load if load is not None else loads(preload), output=dict(xs=XS, times=times or TIMES),
    )
    rows = iso.darcy_from_cv(terzaghi, x=50.0)
    darcy = copy.deepcopy(terzaghi)
    del darcy["settings"]["consolidation"]
    darcy["settings"]["submergence"] = True
    for s, r in zip(darcy["soil"], rows):
        del s["cv"]
        if s["name"] == "sand":   # a drained layer in the tutorial
            s.update(kv=10.0, kh=10.0)
        else:
            kv = float(f"{r['kv']:.4g}")
            s.update(kv=kv, kh=kv, ck=float(f"{r['ck']:.4g}"))
    return darcy


CASES = {
    "2c": ("staged construction, strip drains in a triangular grid of 1 m", case),
    "2d": ("as 2c, with a preload of 1 m on the crest from day 161 to day 840",
           lambda: case(preload=(161, 840, 1.0, 3.0))),
    "2e": ("as 2c, with a preload of 0.5 m, a rectangular grid and 35 kPa underpressure from day 54 to day 438",
           lambda: case(preload=(161, 840, 0.5, 1.5), pattern="square", vacuum=(35.0, 54.0, 438.0))),
}


def write(case_dict, title):
    text = toml(case_dict, title).replace("D-Settlement tutorial 1", "D-Settlement tutorial 2")
    # the writer of tutorial 1 has no [drains] table
    drains = "[drains]\n" + "\n".join(f"{k} = {v!r}" if not isinstance(v, str) else f'{k} = "{v}"'
                                      for k, v in case_dict["drains"].items()) + "\n\n"
    return text.replace("[[load]]", drains + "[[load]]", 1)


if __name__ == "__main__":
    for name, (what, build) in CASES.items():
        path = HERE / f"case_{name}.toml"
        path.write_text(write(build(), f"{name}: {what}"))
        print("wrote", path.relative_to(HERE.parent.parent))
