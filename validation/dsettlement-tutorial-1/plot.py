"""D-Settlement tutorial 1 (building site preparation): this model against D-Settlement 23.2.

Run from the repository root:  python3 validation/dsettlement-tutorial-1/plot.py
Needs numpy, matplotlib and isotache_settlement. Writes
docs/assets/figures/dsettlement_tutorial1_settlement.png,
dsettlement_tutorial1_terzaghi.png and dsettlement_tutorial1_head.png and prints the numbers used in
docs/validation/dsettlement-tutorial-1.md.

The curves of D-Settlement are in dsettlement_1*.csv; their headers say
where they come from. The case files are written by make_cases.py.
"""

import copy
import pathlib
import sys
import tomllib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import isotache_settlement as iso

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent.parent
FIG = ROOT / "docs" / "assets" / "figures"
sys.path.insert(0, str(HERE))
import make_cases  # noqa: E402

GAMMA_W = 9.81
COLORS = {"1a": "#0b7285", "1b": "#e8590c", "1c": "#5f3dc4", "1d": "#343a40", "1e": "#2b8a3e"}
LABELS = {"1a": "1a Darcy, submergence", "1b": "1b Darcy", "1c": "1c Terzaghi", "1d": "1d drained",
          "1e": "1e Darcy, equivalent age 200 days"}
TIMES = [1.0, 10.0, 100.0, 200.0, 300.0, 600.0, 1500.0, 10000.0]
HEAD_DEPTH = 3.5
DASH = (0, (4, 2))   # curves of D-Settlement; this model is drawn solid, see docs/validation/index.md
SAND_TOP = 6.0


def load_case(name):
    return tomllib.loads((HERE / f"case_{name}.toml").read_text())


def reference(name, suffix=""):
    """A curve of D-Settlement: a dict of arrays with the column names of the file."""
    lines = [l for l in (HERE / f"dsettlement_{name}{suffix}.csv").read_text().splitlines() if not l.startswith("#")]
    data = np.array([[float(v) for v in l.split(",")] for l in lines[1:]])
    return {key: data[:, i] for i, key in enumerate(lines[0].split(","))}


def run(case, times=None):
    case = copy.deepcopy(case)
    if times is not None:
        case["output"]["times"] = list(times)
    return iso.run(case)


def series(case):
    ts = run(case).timeseries(0)
    return np.asarray(ts["t"]), np.asarray(ts["settlement"])


def table(title, header, rows):
    print(f"\n### {title}\n")
    print("| " + " | ".join(header) + " |")
    print("|" + "---|" * len(header))
    for r in rows:
        print("| " + " | ".join(str(v) for v in r) + " |")


def degree_of_consolidation(t, cv, d, terms=400):
    """Terzaghi's average degree of consolidation of a layer with drainage length d."""
    tv = cv * np.maximum(np.asarray(t, float), 0.0) / d**2
    m = (2 * np.arange(terms) + 1) * np.pi / 2
    return np.where(tv > 0, 1 - np.sum(2 / m**2 * np.exp(-np.outer(tv, m**2)), axis=1), 0.0)


def dsettlement_rule(t, drained):
    """D-Settlement's Terzaghi model, from a drained calculation.

    `drained(unloading)` gives the settlement of the drained calculation at
    the times t, of the clay and of the sand, with or without the unloading
    at day 200. The clay between the surface and the sand is one layer,
    drained on both sides, with the equivalent coefficient of
    sum(h/sqrt(cv)); each load has its own degree of consolidation, counted
    from the time it is placed; the sand follows the drained calculation.
    Returns the settlement and the degree of consolidation of the first load.
    """
    case = load_case("1c")
    cv = {s["name"]: s["cv"] for s in case["soil"]}
    tops = [0.0] + [-lay["base"][0][1] for lay in case["layer"]]
    clay = [(tops[i + 1] - tops[i], cv[lay["soil"]]) for i, lay in enumerate(case["layer"]) if lay["soil"] != "sand"]
    h = sum(th for th, _ in clay)
    cv_eq = (h / sum(th / np.sqrt(c) for th, c in clay)) ** 2
    t_unload = case["load"][-1]["time"]
    u_load = degree_of_consolidation(t, cv_eq, h / 2)
    u_unload = degree_of_consolidation(np.asarray(t) - t_unload, cv_eq, h / 2)
    (clay_stay, sand_stay), (clay_all, sand_all) = drained(False), drained(True)
    s = sand_all + u_load * clay_stay + u_unload * (clay_all - clay_stay)
    return s, u_load, cv_eq, h / 2


def drained_this_model(t):
    """The drained calculation of this model (variant 1d), split into clay and sand."""
    def drained(unloading):
        case = load_case("1d")
        if not unloading:
            case["load"] = case["load"][:-1]
        res = run(case, t)
        dz = case["settings"]["dz"]
        sand = []
        for i in range(len(t)):
            p = res.profile(0, i)
            sand.append(dz * float(np.asarray(p["eps"])[np.asarray(p["z0"]) > SAND_TOP].sum()))
        total = np.asarray(res.settlement[0])
        return total - np.array(sand), np.array(sand)
    return drained


def drained_dsettlement(t):
    """The drained calculation of D-Settlement (its variant 1d); the sand is the part of its
    Terzaghi curve that is there from the first step."""
    c, d = reference("1c"), reference("1d")
    case = load_case("1c")
    early = (c["t_day"] > 0) & (c["t_day"] < 50)
    u = dsettlement_rule(c["t_day"][early], lambda unloading: (np.zeros(early.sum()), np.zeros(early.sum())))[1]
    sand = float(np.median((c["no_unloading_m"][early] - u * d["no_unloading_m"][early]) / (1 - u)))
    print(f"sand in D-Settlement, from its curves 1c and 1d: {1000 * sand:.2f} mm")

    def drained(unloading):
        total = np.interp(t, d["t_day"], d["settlement_m" if unloading else "no_unloading_m"])
        return total - sand, np.full(len(t), sand)
    return drained


def terzaghi_rule():
    """Variant 1c of D-Settlement rebuilt from a drained calculation."""
    ref = reference("1c")
    t = ref["t_day"][1:]
    own, u, cv_eq, d = dsettlement_rule(t, drained_dsettlement(t))
    here = dsettlement_rule(t, drained_this_model(t))[0]
    t_model, s_model = series(load_case("1c"))
    print(f"equivalent cv {cv_eq:.5f} m2/day, drainage length {d:g} m")
    for label, s in (("rule on D-Settlement's drained curve", own), ("rule on this model's drained run", here)):
        e = s - ref["settlement_m"][1:]
        print(f"{label} against D-Settlement 1c: largest difference {1000 * np.abs(e).max():.1f} mm "
              f"at day {t[np.abs(e).argmax()]:.0f}")
    rows = []
    for x in TIMES:
        at = lambda v: float(np.interp(x, t, v))
        rows.append((f"{x:g}", f"{at(u):.3f}", f"{at(ref['settlement_m'][1:]):.3f}", f"{at(own):.3f}", f"{at(here):.3f}",
                     f"{float(np.interp(x, t_model, s_model)):.3f}"))
    table("Variant 1c: D-Settlement's rule [m]",
          ["t [day]", "U", "D-Settlement 1c", "rule on D-Settlement 1d", "rule on this model 1d", "this model 1c"], rows)

    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(t_model[1:], s_model[1:], color=COLORS["1c"], label="this model, 1c Terzaghi (pore pressure per depth)")
    # wide and light, so that the curve of D-Settlement that lies on it stays visible
    ax.plot(t, here, color=COLORS["1d"], linewidth=3.5, alpha=0.35, label="this model, 1d drained, with D-Settlement's rule")
    ax.plot(t, ref["settlement_m"][1:], color=COLORS["1c"], linestyle=DASH, linewidth=1.2, label="D-Settlement, 1c Terzaghi")
    ax.set_xscale("log")
    ax.set_xlim(0.1, 1e4)
    ax.invert_yaxis()
    ax.set_xlabel("time [day]")
    ax.set_ylabel("settlement [m]")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "dsettlement_tutorial1_terzaghi.png", dpi=150)
    print("[figure] dsettlement_tutorial1_terzaghi.png")


def settlement():
    fig, ax = plt.subplots(figsize=(8, 5))
    rows, residual = [], []
    for name in ("1d", "1c", "1b", "1a", "1e"):
        ref = reference(name)
        t, s = series(load_case(name))
        ax.plot(t[1:], s[1:], color=COLORS[name], label=f"this model, {LABELS[name]}")
        ax.plot(ref["t_day"][1:], ref["settlement_m"][1:], color=COLORS[name], linestyle=DASH, linewidth=1.2,
                label="D-Settlement" if name == "1d" else None)
        at = lambda curve_t, curve_s, x: float(np.interp(x, curve_t, curve_s))
        for x in TIMES:
            d, g = at(ref["t_day"], ref["settlement_m"], x), at(t, s, x)
            rows.append((name, f"{x:g}", f"{d:.3f}", f"{g:.3f}", f"{g - d:+.3f}", f"{100 * (g / d - 1):+.0f} %"))
        d = at(ref["t_day"], ref["settlement_m"], 10000) - at(ref["t_day"], ref["settlement_m"], 600)
        g = at(t, s, 10000) - at(t, s, 600)
        residual.append((name, f"{d:.3f}", f"{g:.3f}", f"{g - d:+.3f}"))
    table("Settlement of the surface [m]", ["variant", "t [day]", "D-Settlement", "this model", "difference", ""], rows)
    table("Residual settlement between 600 and 10 000 days [m]", ["variant", "D-Settlement", "this model", "difference"],
          residual)
    ax.set_xscale("log")
    ax.set_xlim(0.1, 1e4)
    ax.invert_yaxis()
    ax.set_xlabel("time [day]")
    ax.set_ylabel("settlement [m]")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "dsettlement_tutorial1_settlement.png", dpi=150)
    print("[figure] dsettlement_tutorial1_settlement.png")


def head():
    """Excess head in the middle of the organic clay, Darcy variants."""
    fig, ax = plt.subplots(figsize=(8, 4.5))
    rows = []
    for name in ("1b", "1e"):
        ref = reference(name, "_head")
        excess_ref = ref["head_m"] - ref["head_m"][0]
        case = load_case(name)
        t = np.asarray(run(case).timeseries(0)["t"])
        res = run(case, t[1:])
        got = []
        for i in range(len(t) - 1):
            p = res.profile(0, i)
            got.append(float(np.interp(HEAD_DEPTH, np.asarray(p["z0"]), np.asarray(p["u"]))) / GAMMA_W)
        got = np.array(got)
        ax.plot(t[1:], got, color=COLORS[name], label=f"this model, {LABELS[name]}")
        ax.plot(ref["t_day"][1:], excess_ref[1:], color=COLORS[name], linestyle=DASH, linewidth=1.2,
                label="D-Settlement" if name == "1b" else None)
        for x in (1.0, 10.0, 100.0, 200.0, 300.0, 1000.0):
            d, g = float(np.interp(x, ref["t_day"], excess_ref)), float(np.interp(x, t[1:], got))
            rows.append((name, f"{x:g}", f"{d:.2f}", f"{g:.2f}", f"{g - d:+.2f}"))
        print(f"{name}: largest excess head, D-Settlement {excess_ref.max():.2f} m, this model {got.max():.2f} m "
              f"(load: {34.0 / GAMMA_W:.2f} m)")
    table(f"Excess head at {HEAD_DEPTH} m depth [m]", ["variant", "t [day]", "D-Settlement", "this model", "difference"],
          rows)
    ax.set_xscale("log")
    ax.set_xlim(0.1, 1e4)
    ax.set_xlabel("time [day]")
    ax.set_ylabel(f"excess head at {HEAD_DEPTH} m depth [m]")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "dsettlement_tutorial1_head.png", dpi=150)
    print("[figure] dsettlement_tutorial1_head.png")


def sensitivity():
    """What the choices made here do to the result."""
    ref = reference("1b")
    rows = []
    at = [10.0, 200.0, 10000.0]
    d = [float(np.interp(x, ref["t_day"], ref["settlement_m"])) for x in at]
    rows.append(("D-Settlement 1b", *[f"{v:.3f}" for v in d]))
    for sub in (4.0, 1.0, 0.5, 0.25):
        s = run(make_cases.darcy_case(sub=sub), at).settlement[0]
        rows.append((f"clay split into soils of {sub:g} m", *[f"{v:.3f}" for v in s]))
    case = make_cases.darcy_case()
    for s in case["soil"]:
        s.pop("ck", None)
    rows.append(("soils of 0.5 m, constant permeability (no ck)", *[f"{v:.3f}" for v in run(case, at).settlement[0]]))
    flat = make_cases.darcy_case()
    for lay in flat["layer"]:
        lay.pop("head_base", None)
    rows.append(("soils of 0.5 m, hydrostatic (no head_base)", *[f"{v:.3f}" for v in run(flat, at).settlement[0]]))
    table("Variant 1b: settlement [m] at 10, 200 and 10 000 days", ["case", "10 d", "200 d", "10 000 d"], rows)

    ref = reference("1d")
    rows = [("D-Settlement 1d", *[f"{float(np.interp(x, ref['t_day'], ref['settlement_m'])):.4f}" for x in (1.0, 10000.0)])]
    for dz in (0.1, 0.05, 0.02, 0.005):
        case = load_case("1d")
        case["settings"]["dz"] = dz
        rows.append((f"dz = {dz:g} m", *[f"{v:.4f}" for v in run(case, [1.0, 10000.0]).settlement[0]]))
    case = load_case("1d")
    for s in case["soil"]:
        if s["name"] == "sand":
            s["c_alpha"] = 0.0
    rows.append(("dz = 0.05 m, sand with C_alpha = 0", *[f"{v:.4f}" for v in run(case, [1.0, 10000.0]).settlement[0]]))
    table("Variant 1d: settlement [m] against the cell size", ["case", "1 d", "10 000 d"], rows)


if __name__ == "__main__":
    settlement()
    terzaghi_rule()
    head()
    sensitivity()
