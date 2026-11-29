"""Write the case files of D-Settlement tutorial 1 (building site preparation).

Run from the repository root:  python3 validation/dsettlement-tutorial-1/make_cases.py
Needs isotache_settlement. Writes case_1a.toml to case_1e.toml next to this file.

The input is that of the tutorial (D-Settlement user manual 23.2, chapter 8,
Table 8.1) and of the input files Tutorial-1a.sli to 1e.sli that are
installed with D-Settlement 23.2.1, for what the manual shows only in
screenshots: the unit weights of the load (17 and 19 kN/m3) and the
piezometric lines per layer. One value differs from the tutorial: C_alpha of
the sand is 1e-5 in place of 0, see soils().

D-Settlement's Darcy model takes the consolidation coefficient of the
tutorial and turns it into a permeability that falls with strain, at every
depth (user manual, equation 17.8). Here that is done with
`darcy_from_cv`, which gives one value per soil: the clay layers are split
into soils of 0.5 m for it. `ck` is not accepted for the soil at the surface
with an OCR, so the top 0.5 m has a constant permeability.
"""

import copy
import pathlib

import isotache_settlement as iso

HERE = pathlib.Path(__file__).resolve().parent
DAY = 86400.0
WIDE = 1e6   # the loads of the tutorial are 100 m wide, the vertical in the middle: no spreading
SUB = 0.5    # thickness of the soils the clay is split into for the Darcy variants [m]
SAND_C_ALPHA = 1e-5   # in place of the 0 of the tutorial, see soils()
TIMES = [1.0, 10.0, 100.0, 200.0, 300.0, 600.0, 1500.0, 10000.0]


def flat(y):
    return [[0.0, y], [100.0, y]]


def soils(kind, t_age=None):
    organic = dict(name="clay organic", gamma_unsat=14.0, gamma_sat=14.0, rr=0.03, cr=0.23, c_alpha=0.02)
    sandy = dict(name="clay sandy", gamma_unsat=16.0, gamma_sat=16.0, rr=0.0125, cr=0.15, c_alpha=0.007)
    # The tutorial gives the sand C_alpha = 0. In this model all strain on the virgin line comes from
    # the creep term, so with 0 only RR would act (0.1 mm). D-Settlement compresses the sand with CR
    # (2.5 mm). A very small C_alpha gives that here: the virgin strain then comes at once.
    sand = dict(name="sand", gamma_unsat=18.0, gamma_sat=20.0, rr=1e-4, cr=0.0023, c_alpha=SAND_C_ALPHA, ocr=1.0)
    if t_age is None:
        organic["ocr"], sandy["ocr"] = 2.69, 1.66
    else:
        organic["t_age"] = sandy["t_age"] = t_age
    if kind == "drained":
        for s in (organic, sandy, sand):
            s.update(kv=10.0, kh=10.0)
    else:   # Terzaghi: 4e-8 and 1e-6 m2/s; the sand is drained
        organic["cv"], sandy["cv"], sand["cv"] = 4e-8 * DAY, 1e-6 * DAY, 1e4
    return [organic, sandy, sand]


def base_case(kind, t_age=None):
    def load(t, q):
        return dict(time=t, points=[[-WIDE, q], [WIDE, q]], fill=dict(gamma_unsat=17.0, gamma_sat=19.0))

    settings = dict(strain="linear", bottom="drained", dz=0.05)
    if kind == "terzaghi":
        settings["consolidation"] = "terzaghi"
    return dict(
        surface=flat(0.0), phreatic_level=-0.5, settings=settings, soil=soils(kind, t_age),
        # piezometric level -0.5 m down to the organic clay, 0.0 m below it, linear in between
        layer=[dict(soil="clay sandy", base=flat(-1.5)),
               dict(soil="clay organic", base=flat(-5.5), head_base=0.0),
               dict(soil="clay sandy", base=flat(-6.0)),
               dict(soil="sand", base=flat(-11.0))],
        # 1 m of sand, and 1 m more that is taken away after 200 days
        load=[load(0.0, 17.0), load(0.0, 17.0), load(200.0, -17.0)],
        output=dict(xs=[50.0], times=TIMES),
    )


def darcy_case(sub=SUB, submergence=False, t_age=None):
    """The Terzaghi case with the clay split into soils of `sub` m, converted with darcy_from_cv."""
    case = base_case("terzaghi", t_age)
    by_name = {s["name"]: s for s in case["soil"]}
    spans = [("clay sandy", 0.0, 1.5, False), ("clay organic", 1.5, 5.5, True), ("clay sandy", 5.5, 6.0, False)]
    soil, layer = [], []
    for name, top, bottom, rising in spans:
        n = max(1, round((bottom - top) / sub))
        for i in range(n):
            z = top + (bottom - top) * (i + 1) / n
            s = dict(by_name[name], name=f"{name} {top + (bottom - top) * i / n:g}-{z:g}")
            soil.append(s)
            lay = dict(soil=s["name"], base=flat(-z))
            if rising:
                lay["head_base"] = round(-0.5 + 0.5 * (z - top) / (bottom - top), 6)
            layer.append(lay)
    soil.append(by_name["sand"])
    layer.append(dict(soil="sand", base=flat(-11.0)))
    case["soil"], case["layer"] = soil, layer

    rows = iso.darcy_from_cv(case, x=50.0)
    darcy = copy.deepcopy(case)
    del darcy["settings"]["consolidation"]
    if submergence:
        darcy["settings"]["submergence"] = True
    for s, r in zip(darcy["soil"], rows):
        del s["cv"]
        if s["name"] == "sand":
            s.update(kv=10.0, kh=10.0)
            continue
        kv = float(f"{r['kv']:.4g}")
        s.update(kv=kv, kh=kv)
        if not r["ck_rejected"]:
            s["ck"] = float(f"{r['ck']:.4g}")
    return darcy


CASES = {
    "1a": ("NEN-Bjerrum, Darcy with the permeability from cv, submergence on", lambda: darcy_case(submergence=True)),
    "1b": ("NEN-Bjerrum, Darcy with the permeability from cv", darcy_case),
    "1c": ("NEN-Bjerrum, Terzaghi consolidation", lambda: base_case("terzaghi")),
    "1d": ("NEN-Bjerrum, all layers drained (a large permeability)", lambda: base_case("drained")),
    "1e": ("as 1b, with an equivalent age of 200 days for both clays", lambda: darcy_case(t_age=200.0)),
}


def value(v):
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, str):
        return f'"{v}"'
    if isinstance(v, list):
        return "[" + ", ".join(value(x) for x in v) + "]"
    if isinstance(v, dict):
        return "{ " + ", ".join(f"{k} = {value(x)}" for k, x in v.items()) + " }"
    return repr(float(v)) if not isinstance(v, int) else str(v)


def toml(case, title):
    out = [f"# D-Settlement tutorial 1, variant {title}", "# Written by make_cases.py; change that script, not this file.", ""]
    out += [f"surface = {value(case['surface'])}", f"phreatic_level = {value(case['phreatic_level'])}", ""]
    out += ["[settings]"] + [f"{k} = {value(v)}" for k, v in case["settings"].items()] + [""]
    for table in ("soil", "layer", "load"):
        for item in case[table]:
            out += [f"[[{table}]]"] + [f"{k} = {value(v)}" for k, v in item.items()] + [""]
    out += ["[output]"] + [f"{k} = {value(v)}" for k, v in case["output"].items()]
    return "\n".join(out) + "\n"


if __name__ == "__main__":
    for name, (what, build) in CASES.items():
        path = HERE / f"case_{name}.toml"
        path.write_text(toml(build(), f"{name}: {what}"))
        print("wrote", path.relative_to(HERE.parent.parent))
