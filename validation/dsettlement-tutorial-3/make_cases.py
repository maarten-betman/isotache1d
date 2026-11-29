"""Write the case files of D-Settlement tutorial 3 (settlement plate fit).

Run from the repository root:  python3 validation/dsettlement-tutorial-3/make_cases.py
Needs numpy and isotache_settlement. Writes case_3a.toml and case_3b.toml
next to this file.

The site, the soils and the drains are those of tutorial 2. The fourteen
load stages are Table 10.1 of the D-Settlement user manual 23.2; the drain
times are those of the input file Tutorial-3a.sli that is installed with
D-Settlement 23.2.1 (the manual shows them in a screenshot).

3a is the initial prediction. 3b has the five fit factors that
D-Settlement found on the plate readings (input file Tutorial-3b.sli)
applied to the soil parameters; it is not a fit of this model.
"""

import importlib.util
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("tutorial2", HERE.parent / "dsettlement-tutorial-2" / "make_cases.py")
t2 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(t2)

X = [0.0, 35.0, 50.0, 67.0, 103.0]
# Table 10.1: time [day], then the level of the top of the fill at x = 35, 50 and 67 m
STAGES = [
    (15, -0.7, -0.66, -0.63),
    (115, -0.4, -0.36, -0.63),
    (144, 0.6, 0.64, 0.67),
    (162, 0.6, 0.64, 1.37),
    (169, 0.6, 2.14, 2.27),
    (176, 2.1, 2.14, 2.27),
    (190, 3.7, 3.64, 2.27),
    (225, 5.6, 5.44, 5.47),
    (240, 5.6, 5.44, 7.17),
    (246, 7.1, 7.14, 7.17),
    (288, 8.5, 8.44, 8.47),
    (379, 10.5, 10.44, 10.37),
    (512, 10.1, 10.14, 10.37),     # fill is taken off
    (940, 9.379, 9.413, 9.469),    # fill is taken off
]
T_INSTALL = 20.0                   # start of drainage
VACUUM = (35.0, 154.0, 538.0)      # underpressure [kPa], begin and end [day]
XS = t2.XS
TIMES = [115.0, 176.0, 288.0, 379.0, 512.0, 940.0, 1000.0, 2000.0, 10000.0]
# D-Settlement's fit factors for NEN-Bjerrum in Tutorial-3b.sli, for all soils.
# The file has "Factor 0" to "Factor 4" (1.073, 0.906, 1.029, 0.887, 1.355) without
# names. The order used here follows from their default weights 10, 4, 10, 3, 1:
# the manual (section 10.3) says the two ratios have the largest weights.
FIT = dict(rr_over_cr=1.073, cr=0.906, ca_over_cr=1.029, pop=0.887, cv=1.355)


def loads():
    """Each stage as the layer between its top and the top before it, 18 kPa per metre.
    The top is 0 at x = 0 and x = 103 m and linear in between, as in D-Settlement."""
    fill = dict(gamma_unsat=t2.GAMMA_FILL[0], gamma_sat=t2.GAMMA_FILL[1])
    below = [t2.surface(x) for x in X[1:4]]
    out = []
    for t, *top in STAGES:
        q = [round(t2.GAMMA_FILL[0] * (a - b), 4) for a, b in zip(top, below)]
        out.append(dict(time=float(t), points=[[x, v] for x, v in zip(X, [0.0, *q, 0.0])], fill=fill))
        below = top
    return out


def case(fit=None):
    return t2.case(load=loads(), pattern="square", vacuum=VACUUM, t_install=T_INSTALL, fit=fit, times=TIMES)


CASES = {
    "3a": ("initial prediction with the fourteen load stages of Table 10.1", case),
    "3b": ("as 3a, with the fit factors of D-Settlement on RR/CR, CR, C_alpha/CR, POP and cv",
           lambda: case(fit=FIT)),
}


if __name__ == "__main__":
    for name, (what, build) in CASES.items():
        path = HERE / f"case_{name}.toml"
        path.write_text(t2.write(build(), f"{name}: {what}").replace("D-Settlement tutorial 2", "D-Settlement tutorial 3"))
        print("wrote", path.relative_to(HERE.parent.parent))
