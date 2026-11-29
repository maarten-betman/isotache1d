"""D-Settlement tutorial 2 (embankment with vertical drains): this model against D-Settlement 23.2.

Run from the repository root:  python3 validation/dsettlement-tutorial-2/plot.py
Needs numpy, matplotlib and isotache_settlement. Writes
docs/assets/figures/dsettlement_tutorial2_*.png and prints the numbers used
in docs/validation/dsettlement-tutorial-2.md.

The curves of D-Settlement are in dsettlement_2*.csv; their headers say
where they come from. The case files are written by make_cases.py.
"""

import copy
import pathlib
import tomllib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import isotache_settlement as iso

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent.parent
FIG = ROOT / "docs" / "assets" / "figures"
GAMMA_W = 9.81
COLORS = {"2c": "#0b7285", "2d": "#e8590c", "2e": "#5f3dc4"}
LABELS = {"2c": "2c drains", "2d": "2d drains and preload of 1 m", "2e": "2e drains, preload of 0.5 m and underpressure"}
XS = [-25.0, 0.0, 35.0, 50.0, 67.0, 103.0, 128.0]
CENTRE = 3                      # index of x = 50 m
TIMES = [14.0, 56.0, 98.0, 140.0, 200.0, 438.0, 900.0, 1000.0, 10000.0]
HEAD_Y = -4.875                 # the point of the tutorial, in the middle of the peat
DASH = (0, (4, 2))


def load_case(name):
    return tomllib.loads((HERE / f"case_{name}.toml").read_text())


def reference(name, suffix=""):
    """A curve file of D-Settlement: a dict of arrays with the column names of the file."""
    lines = [l for l in (HERE / f"dsettlement_{name}{suffix}.csv").read_text().splitlines() if not l.startswith("#")]
    data = np.array([[float(v) for v in l.split(",")] for l in lines[1:]])
    return {key: data[:, i] for i, key in enumerate(lines[0].split(","))}


def run(case, xs=None, times=None):
    case = copy.deepcopy(case)
    if xs is not None:
        case["output"]["xs"] = list(xs)
    if times is not None:
        case["output"]["times"] = list(times)
    return iso.run(case)


def table(title, header, rows):
    print(f"\n### {title}\n")
    print("| " + " | ".join(header) + " |")
    print("|" + "---|" * len(header))
    for r in rows:
        print("| " + " | ".join(str(v) for v in r) + " |")


def finish(ax, xlabel, ylabel, name, log=True, invert=False):
    if log:
        ax.set_xscale("log")
        ax.set_xlim(1, 1e4)
    if invert:
        ax.invert_yaxis()
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    ax.figure.tight_layout()
    ax.figure.savefig(FIG / f"dsettlement_tutorial2_{name}.png", dpi=150)
    print(f"[figure] dsettlement_tutorial2_{name}.png")


def centre_settlement():
    fig, ax = plt.subplots(figsize=(8, 5))
    rows, residual = [], []
    for name in ("2c", "2d", "2e"):
        ref = reference(name)
        res = run(load_case(name))
        ts = res.timeseries(CENTRE)
        t, s = np.asarray(ts["t"]), np.asarray(ts["settlement"])
        ax.plot(t[1:], s[1:], color=COLORS[name], label=f"this model, {LABELS[name]}")
        ax.plot(ref["t_day"][1:], ref["s_x50_m"][1:], color=COLORS[name], linestyle=DASH, linewidth=1.2,
                label="D-Settlement" if name == "2c" else None)
        for x in TIMES:
            d, g = float(np.interp(x, ref["t_day"], ref["s_x50_m"])), float(np.interp(x, t, s))
            rows.append((name, f"{x:g}", f"{d:.3f}", f"{g:.3f}", f"{g - d:+.3f}", f"{100 * (g / d - 1):+.0f} %"))
        for ix in (2, 3, 4):
            key = f"s_x{XS[ix]:g}_m"
            tsx = res.timeseries(ix)
            tx, sx = np.asarray(tsx["t"]), np.asarray(tsx["settlement"])
            d = float(np.interp(10000, ref["t_day"], ref[key]) - np.interp(900, ref["t_day"], ref[key]))
            g = float(np.interp(10000, tx, sx) - np.interp(900, tx, sx))
            residual.append((name, f"{XS[ix]:g}", f"{d:.3f}", f"{g:.3f}", f"{g - d:+.3f}"))
    table("Settlement at x = 50 m [m]", ["variant", "t [day]", "D-Settlement", "this model", "difference", ""], rows)
    table("Residual settlement between 900 and 10 000 days [m]",
          ["variant", "x [m]", "D-Settlement", "this model", "difference"], residual)
    finish(ax, "time [day]", "settlement at x = 50 m [m]", "settlement", invert=True)


def verticals():
    fig, ax = plt.subplots(figsize=(8, 4.5))
    rows = []
    fine = np.linspace(-25.0, 128.0, 77)
    for name, when in (("2c", (140.0, 10000.0)), ("2e", (140.0, 900.0, 10000.0))):
        ref = reference(name)
        res = run(load_case(name), times=when)
        for it, t in enumerate(when):
            for ix, x in enumerate(XS):
                d = float(np.interp(t, ref["t_day"], ref[f"s_x{x:g}_m"]))
                g = res.settlement[ix][it]
                rows.append((name, f"{t:g}", f"{x:g}", f"{d:.3f}", f"{g:.3f}", f"{g - d:+.3f}"))
    table("Settlement at the seven verticals [m]", ["variant", "t [day]", "x [m]", "D-Settlement", "this model", "difference"],
          rows)
    ref = reference("2c")
    trough = run(load_case("2c"), xs=fine, times=[140.0, 10000.0])
    for it, (t, color) in enumerate(((140.0, "#868e96"), (10000.0, COLORS["2c"]))):
        ax.plot(fine, trough.settlement[:, it], color=color, label=f"this model, {t:g} days")
        ax.plot(XS, [np.interp(t, ref["t_day"], ref[f"s_x{x:g}_m"]) for x in XS], color=color, marker="o",
                linestyle="none", markerfacecolor="none", markeredgewidth=1.5, label=f"D-Settlement, {t:g} days")
    finish(ax, "x [m]", "settlement, variant 2c [m]", "trough", log=False, invert=True)


def head_at(res, it, x_index=0):
    """Excess head [m] at the original elevation HEAD_Y, vertical x = 50 m (surface -1.86 m)."""
    p = res.profile(x_index, it)
    return float(np.interp(-1.86 - HEAD_Y, np.asarray(p["z0"]), np.asarray(p["u"]))) / GAMMA_W


def head():
    fig, ax = plt.subplots(figsize=(8, 4.5))
    rows = []
    for name in ("2c", "2e"):
        ref = reference(name, "_head")
        excess = ref["head_m"] - ref["head_m"][0]
        case = load_case(name)
        t = np.asarray(run(case, xs=[50.0]).timeseries(0)["t"])[1:]
        res = run(case, xs=[50.0], times=t)
        got = np.array([head_at(res, i) for i in range(len(t))])
        ax.plot(t, got, color=COLORS[name], label=f"this model, {LABELS[name]}")
        ax.plot(ref["t_day"][1:], excess[1:], color=COLORS[name], linestyle=DASH, linewidth=1.2,
                label="D-Settlement" if name == "2c" else None)
        for x in (13.9, 34.9, 76.0, 139.0, 150.0, 200.0, 400.0, 900.0):
            d, g = float(np.interp(x, ref["t_day"], excess)), float(np.interp(x, t, got))
            rows.append((name, f"{x:g}", f"{d:.2f}", f"{g:.2f}", f"{g - d:+.2f}"))
        print(f"{name}: largest excess head, D-Settlement {excess.max():.2f} m at day {ref['t_day'][excess.argmax()]:.0f}, "
              f"this model {got.max():.2f} m at day {t[got.argmax()]:.0f}")
    table(f"Excess head at x = 50 m, elevation {HEAD_Y} m [m]", ["variant", "t [day]", "D-Settlement", "this model", "difference"],
          rows)
    finish(ax, "time [day]", f"excess head at {HEAD_Y} m [m]", "head")


def sensitivity():
    ref, ref_head = reference("2c"), reference("2c", "_head")
    excess = ref_head["head_m"] - ref_head["head_m"][0]
    when = [140.0, 200.0, 900.0, 10000.0]
    rows = [("D-Settlement 2c", *[f"{float(np.interp(t, ref['t_day'], ref['s_x50_m'])):.3f}" for t in when],
             f"{float(np.interp(139.0, ref_head['t_day'], excess)):.2f}")]

    def row(label, case):
        res = run(case, xs=[50.0], times=[139.0] + when)
        rows.append((label, *[f"{v:.3f}" for v in res.settlement[0][1:]], f"{head_at(res, 0):.2f}"))

    base = load_case("2c")
    row("the case file", base)
    for factor in (0.75, 0.6):
        case = copy.deepcopy(base)
        for s in case["soil"]:
            if "ck" in s:
                s["ck"] *= factor
        row(f"ck times {factor:g}", case)
    case = copy.deepcopy(base)
    case["settings"]["ck_natural_strain"] = True
    row("ck_natural_strain = true", case)
    case = copy.deepcopy(base)
    for s in case["soil"]:
        s.pop("ck", None)
    row("constant permeability (no ck)", case)
    case = copy.deepcopy(base)
    case["settings"]["submergence"] = False
    row("submergence off", case)
    case = copy.deepcopy(base)
    case["settings"]["dz"] = 0.02
    row("cell size 0.02 m", case)
    case = copy.deepcopy(base)
    for s in case["soil"]:
        if s["name"] == "sand":
            s["c_alpha"] = 0.0
    row("sand with C_alpha = 0, as in the tutorial", case)
    table("Variant 2c at x = 50 m: settlement [m] and excess head at day 139 [m]",
          ["case", "140 d", "200 d", "900 d", "10 000 d", "head at 139 d"], rows)


if __name__ == "__main__":
    centre_settlement()
    verticals()
    head()
    sensitivity()
