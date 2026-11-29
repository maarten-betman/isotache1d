"""D-Settlement tutorial 1 (building site preparation): this model against D-Settlement 23.2.

Run from the repository root:  python3 validation/dsettlement-tutorial-1/plot.py
Needs numpy, matplotlib and isotache_settlement. Writes
docs/assets/figures/dsettlement_tutorial1_settlement.png and
dsettlement_tutorial1_head.png and prints the numbers used in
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


def settlement():
    fig, ax = plt.subplots(figsize=(8, 5))
    rows, residual = [], []
    for name in ("1d", "1c", "1b", "1a", "1e"):
        ref = reference(name)
        t, s = series(load_case(name))
        ax.plot(t[1:], s[1:], color=COLORS[name], label=f"this model, {LABELS[name]}")
        ax.plot(ref["t_day"][1:], ref["settlement_m"][1:], color=COLORS[name], linestyle=(0, (4, 2)), linewidth=1.2,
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
        ax.plot(ref["t_day"][1:], excess_ref[1:], color=COLORS[name], linestyle=(0, (4, 2)), linewidth=1.2,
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
    table("Variant 1d: settlement [m] against the cell size", ["case", "1 d", "10 000 d"], rows)


if __name__ == "__main__":
    settlement()
    head()
    sensitivity()
