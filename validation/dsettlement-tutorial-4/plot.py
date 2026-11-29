"""D-Settlement tutorial 4 (ground improvement): this model against D-Settlement 23.2.

Run from the repository root:  python3 validation/dsettlement-tutorial-4/plot.py
Needs numpy, matplotlib and isotache_settlement. Writes
docs/assets/figures/dsettlement_tutorial4_*.png and prints the numbers used
in docs/validation/dsettlement-tutorial-4.md.

The curves of D-Settlement are in dsettlement_4*.csv; their headers say
where they come from. The case file is written by make_cases.py.
"""

import copy
import importlib.util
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
MODEL, DS_A, DS_B = "#0b7285", "#868e96", "#e8590c"
XS = [0.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0]
TIMES = [50.0, 100.0, 300.0, 500.0, 1000.0, 2000.0, 5000.0, 10000.0]
HEAD_Y = -12.5                  # the middle of the peat
DASH = (0, (4, 2))
DASH_A = (3, (4, 2))   # the same dashes shifted by half a period: 4a stays visible where it lies on 4b


def load_case():
    return tomllib.loads((HERE / "case_4b.toml").read_text())


def reference(name):
    """A CSV file of this folder: a dict of arrays with the column names of the file."""
    lines = [l for l in (HERE / name).read_text().splitlines() if not l.startswith("#")]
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


def save(fig, name):
    fig.tight_layout()
    fig.savefig(FIG / f"dsettlement_tutorial4_{name}.png", dpi=150)
    print(f"[figure] dsettlement_tutorial4_{name}.png")


def head_at(res, it, y, x_index=0):
    """Excess head [m] at the original elevation y (the surface is at 0)."""
    p = res.profile(x_index, it)
    return float(np.interp(-y, np.asarray(p["z0"]), np.asarray(p["u"]))) / GAMMA_W


def settlement():
    ref_a, ref_b = reference("dsettlement_4a.csv"), reference("dsettlement_4b.csv")
    res = run(load_case())
    fig, ax = plt.subplots(figsize=(8, 5))
    rows = []
    # solid: this model, dashed: D-Settlement; the two verticals differ in colour
    for ix, (x, model, ds_b) in enumerate(((0.0, MODEL, DS_B), (50.0, "#66d9e8", "#ffa94d"))):
        k = XS.index(x)
        ts = res.timeseries(k)
        t, s = np.asarray(ts["t"]), np.asarray(ts["settlement"])
        ax.plot(t, s, color=model, label=f"this model, x = {x:g} m")
        ax.plot(ref_b["t_day"], ref_b[f"s_x{x:g}_m"], color=ds_b, linestyle=DASH, linewidth=1.2,
                label=f"D-Settlement 4b, x = {x:g} m")
        if ix == 0:
            ax.plot(ref_a["t_day"], ref_a["s_x0_m"], color=DS_A, linestyle=DASH_A, linewidth=1.2, label="D-Settlement 4a, x = 0 m")
    k = 0
    ts = res.timeseries(k)
    t, s = np.asarray(ts["t"]), np.asarray(ts["settlement"])
    for x in TIMES:
        a, b, g = (float(np.interp(x, r["t_day"], r["s_x0_m"])) for r in (ref_a, ref_b)), None, float(np.interp(x, t, s))
        a, b = a
        rows.append((f"{x:g}", f"{a:.3f}", f"{b:.3f}", f"{g:.3f}", f"{g - b:+.3f}", f"{100 * (g / b - 1):+.1f} %"))
    table("Settlement at x = 0 m [m]", ["t [day]", "D-Settlement 4a", "D-Settlement 4b", "this model", "difference with 4b", ""], rows)
    ax.invert_yaxis()
    ax.set_xlabel("time [day]")
    ax.set_ylabel("settlement [m]")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)
    save(fig, "settlement")

    rows = []
    when = (1000.0, 10000.0)
    at = run(load_case(), times=when)
    for it, tt in enumerate(when):
        for ix, x in enumerate(XS):
            a, b = (float(np.interp(tt, r["t_day"], r[f"s_x{x:g}_m"])) for r in (ref_a, ref_b))
            g = at.settlement[ix][it]
            rows.append((f"{tt:g}", f"{x:g}", f"{a:.3f}", f"{b:.3f}", f"{g:.3f}", f"{g - b:+.3f}"))
    table("Settlement at the seven verticals [m]",
          ["t [day]", "x [m]", "D-Settlement 4a", "D-Settlement 4b", "this model", "difference with 4b"], rows)


def head():
    ref_a, ref_b = reference("dsettlement_4a_head.csv"), reference("dsettlement_4b_head.csv")
    case = load_case()
    t = np.asarray(run(case, xs=[0.0]).timeseries(0)["t"])[1:]
    res = run(case, xs=[0.0], times=t)
    got = np.array([head_at(res, i, HEAD_Y) for i in range(len(t))])
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(t, got, color=MODEL, label="this model")
    ax.plot(ref_b["t_day"], ref_b["head_m"] - ref_b["head_m"][0], color=DS_B, linestyle=DASH, linewidth=1.2, label="D-Settlement 4b")
    ax.plot(ref_a["t_day"], ref_a["head_m"] - ref_a["head_m"][0], color=DS_A, linestyle=DASH_A, linewidth=1.2, label="D-Settlement 4a")
    rows = []
    for x in (50.0, 99.9, 300.0, 499.9, 600.0, 999.9, 1100.0, 2000.0, 5000.0, 10000.0):
        a, b = (float(np.interp(x, r["t_day"], r["head_m"] - r["head_m"][0])) for r in (ref_a, ref_b))
        g = float(np.interp(x, t, got))
        rows.append((f"{x:g}", f"{a:.2f}", f"{b:.2f}", f"{g:.2f}", f"{g - b:+.2f}", f"{100 * (g / b - 1):+.0f} %"))
    table(f"Excess head at x = 0 m, elevation {HEAD_Y} m [m]",
          ["t [day]", "D-Settlement 4a", "D-Settlement 4b", "this model", "difference with 4b", ""], rows)
    ax.set_xlabel("time [day]")
    ax.set_ylabel(f"excess head at {HEAD_Y} m [m]")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)
    save(fig, "head")


def profiles():
    """Excess head and effective stress along the vertical x = 0 m at the time steps of the reference file."""
    ref = reference("dsettlement_4b_profile.csv")
    times = sorted(set(ref["t_day"]))
    res = run(load_case(), xs=[0.0], times=times)
    fig, axes = plt.subplots(1, 2, figsize=(9, 5.5), sharey=True)
    colors = plt.cm.viridis(np.linspace(0.0, 0.85, len(times)))
    rows = []
    worst_head, worst_stress = 0.0, 0.0
    for it, (tt, color) in enumerate(zip(times, colors)):
        m = (ref["t_day"] == tt) & (ref["y_m"] <= -5.0)
        y = ref["y_m"][m]
        p = res.profile(0, it)
        z, u, se = (np.asarray(p[k]) for k in ("z0", "u", "sig_eff"))
        peat = z > 5.0
        axes[0].plot(u[peat] / GAMMA_W, -z[peat], color=color, label=f"{tt:.0f} days")
        axes[0].plot(ref["head_m"][m] + 1.0, y, color=color, marker="o", linestyle="none", markerfacecolor="none", markersize=4)
        axes[1].plot(se[peat], -z[peat], color=color)
        axes[1].plot(ref["sig_eff_kPa"][m], y, color=color, marker="o", linestyle="none", markerfacecolor="none", markersize=4)
        inner = m & (ref["y_m"] < -5.5) & (ref["y_m"] > -19.5)
        dh = np.interp(-ref["y_m"][inner], z, u) / GAMMA_W - (ref["head_m"][inner] + 1.0)
        ds = np.interp(-ref["y_m"][inner], z, se) - ref["sig_eff_kPa"][inner]
        worst_head, worst_stress = max(worst_head, np.abs(dh).max()), max(worst_stress, np.abs(ds).max())
        for yy in (-6.2, -8.2, -12.5, -16.7, -18.7):
            k = m & (ref["y_m"] == yy)
            rows.append((f"{tt:.0f}", f"{yy:g}", f"{ref['head_m'][k][0] + 1.0:.2f}", f"{float(np.interp(-yy, z, u)) / GAMMA_W:.2f}",
                         f"{ref['sig_eff_kPa'][k][0]:.1f}", f"{float(np.interp(-yy, z, se)):.1f}"))
    table("Along the vertical x = 0 m: excess head [m] and vertical effective stress [kPa]",
          ["t [day]", "elevation [m]", "head, D-Settlement 4b", "head, this model", "stress, D-Settlement 4b", "stress, this model"], rows)
    print(f"largest difference between -5.5 and -19.5 m over the five times: head {worst_head:.2f} m, effective stress {worst_stress:.1f} kPa")
    axes[0].set_xlabel("excess head [m]")
    axes[1].set_xlabel("vertical effective stress [kPa]")
    axes[0].set_ylabel("original elevation [m]")
    for ax in axes:
        ax.grid(True, alpha=0.3)
    axes[0].legend(fontsize=8, title="lines: this model\npoints: D-Settlement 4b", title_fontsize=8)
    save(fig, "profiles")


def sensitivity():
    spec = importlib.util.spec_from_file_location("make4", HERE / "make_cases.py")
    make = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(make)
    ref, ref_head = reference("dsettlement_4b.csv"), reference("dsettlement_4b_head.csv")
    when = [1000.0, 2000.0, 5000.0, 10000.0]
    rows = [("D-Settlement 4b", *[f"{float(np.interp(t, ref['t_day'], ref['s_x0_m'])):.3f}" for t in when],
             f"{float(np.interp(10000.0, ref_head['t_day'], ref_head['head_m'])) + 1.0:.2f}")]

    def row(label, case):
        res = run(case, xs=[0.0], times=when)
        rows.append((label, *[f"{v:.3f}" for v in res.settlement[0]], f"{head_at(res, len(when) - 1, HEAD_Y):.2f}"))

    base = load_case()
    row("the case file", base)
    row("peat in soils of 0.5 m", make.case(step=0.5))
    row("peat as one soil of 15 m below -5 m", make.case(step=15.0, first=-5.0))
    case = copy.deepcopy(base)
    case["settings"]["dz"] = 0.05
    row("cell size 0.05 m", case)
    case = copy.deepcopy(base)
    case["settings"]["submergence"] = False
    row("submergence off", case)
    case = copy.deepcopy(base)
    case["load"].append(dict(time=1000.0, points=[[-60.0, 0.0], [-58.0, 2.5], [58.0, 2.5], [60.0, 0.0]]))
    row("2.5 kPa more from day 1000", case)
    case = copy.deepcopy(base)
    for s in case["soil"]:
        s.pop("ck", None)
    row("constant permeability (no ck)", case)
    table("At x = 0 m: settlement [m] and excess head at -12.5 m at day 10 000 [m]",
          ["case", "1000 d", "2000 d", "5000 d", "10 000 d", "head at 10 000 d"], rows)

    p = run(base, xs=[0.0], times=[10000.0]).profile(0, 0)
    z, eps = np.asarray(p["z0"]), np.asarray(p["eps"])
    peat = z > 5.0
    print(f"natural strain in the peat at x = 0 m, day 10 000: {eps[peat].min():.3f} to {eps[peat].max():.3f}")


if __name__ == "__main__":
    settlement()
    head()
    profiles()
    sensitivity()
