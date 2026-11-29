"""D-Settlement tutorial 3 (settlement plate fit): this model against D-Settlement 23.2.

Run from the repository root:  python3 validation/dsettlement-tutorial-3/plot.py
Needs numpy, matplotlib and isotache_settlement. Writes
docs/assets/figures/dsettlement_tutorial3_*.png and prints the numbers used
in docs/validation/dsettlement-tutorial-3.md.

The curves of D-Settlement are in dsettlement_3*.csv and the plate readings
in plates.csv; their headers say where they come from. The case files are
written by make_cases.py.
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
COLORS = {"3a": "#0b7285", "3b": "#e8590c", "fit": "#5f3dc4"}
LABELS = {"3a": "3a initial prediction", "3b": "3b with the fit factors of D-Settlement"}
XS = [-25.0, 0.0, 35.0, 50.0, 67.0, 103.0, 128.0]
CENTRE = 3                      # index of x = 50 m
TIMES = [115.0, 154.0, 176.0, 225.0, 288.0, 379.0, 538.0, 940.0, 1000.0, 10000.0]
HEAD_Y = -4.875                 # in the middle of the peat, as in tutorial 2
DASH = (0, (4, 2))
FITS = (["k", "b"], ["k", "b", "c", "pop"])   # of the peat; the first is the one in the figure


def load_case(name):
    return tomllib.loads((HERE / f"case_{name}.toml").read_text())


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


def finish(ax, xlabel, ylabel, name, invert=False, xlim=None):
    if xlim:
        ax.set_xlim(*xlim)
    if invert:
        ax.invert_yaxis()
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    ax.figure.tight_layout()
    ax.figure.savefig(FIG / f"dsettlement_tutorial3_{name}.png", dpi=150)
    print(f"[figure] dsettlement_tutorial3_{name}.png")


def imperfection(t, s, plates):
    """D-Settlement's measure of a fit: sqrt(sum of squares / (n - 1))."""
    r = np.interp(plates["t_day"], t, s) - plates["settlement_m"]
    return float(np.sqrt(np.sum(r**2) / (len(r) - 1)))


def centre(res, ix=0):
    ts = res.timeseries(ix)
    return np.asarray(ts["t"]), np.asarray(ts["settlement"])


def settlement():
    plates = reference("plates.csv")
    fig, ax = plt.subplots(figsize=(8, 5))
    rows, residual, fitrows = [], [], []
    for name in ("3a", "3b"):
        ref = reference(f"dsettlement_{name}.csv")
        res = run(load_case(name))
        t, s = centre(res, CENTRE)
        ax.plot(t, s, color=COLORS[name], label=f"this model, {LABELS[name]}")
        ax.plot(ref["t_day"], ref["s_x50_m"], color=COLORS[name], linestyle=DASH, linewidth=1.2,
                label=f"D-Settlement, {name}")
        for x in TIMES:
            d, g = float(np.interp(x, ref["t_day"], ref["s_x50_m"])), float(np.interp(x, t, s))
            rows.append((name, f"{x:g}", f"{d:.3f}", f"{g:.3f}", f"{g - d:+.3f}", f"{100 * (g / d - 1):+.0f} %"))
        for ix in (2, 3, 4):
            key = f"s_x{XS[ix]:g}_m"
            tx, sx = centre(res, ix)
            d = float(np.interp(10000, ref["t_day"], ref[key]) - np.interp(1000, ref["t_day"], ref[key]))
            g = float(np.interp(10000, tx, sx) - np.interp(1000, tx, sx))
            residual.append((name, f"{XS[ix]:g}", f"{d:.3f}", f"{g:.3f}", f"{g - d:+.3f}"))
        fitrows.append((name, f"{imperfection(ref['t_day'], ref['s_x50_m'], plates):.3f}", f"{imperfection(t, s, plates):.3f}"))
    ax.plot(plates["t_day"], plates["settlement_m"], "k.", markersize=5, label="plate readings of the tutorial")
    table("Settlement at x = 50 m [m]", ["variant", "t [day]", "D-Settlement", "this model", "difference", ""], rows)
    table("Residual settlement between 1000 and 10 000 days [m]",
          ["variant", "x [m]", "D-Settlement", "this model", "difference"], residual)
    table("Root-mean-square difference with the 43 plate readings, divisor n - 1 [m]",
          ["variant", "D-Settlement", "this model"], fitrows)
    finish(ax, "time [day]", "settlement at x = 50 m [m]", "settlement", invert=True, xlim=(0, 1200))


def verticals():
    rows = []
    when = (176.0, 538.0, 1000.0, 10000.0)
    ref = reference("dsettlement_3a.csv")
    res = run(load_case("3a"), times=when)
    for it, t in enumerate(when):
        for ix, x in enumerate(XS):
            d = float(np.interp(t, ref["t_day"], ref[f"s_x{x:g}_m"]))
            g = res.settlement[ix][it]
            rows.append((f"{t:g}", f"{x:g}", f"{d:.3f}", f"{g:.3f}", f"{g - d:+.3f}"))
    table("Variant 3a, settlement at the seven verticals [m]", ["t [day]", "x [m]", "D-Settlement", "this model", "difference"],
          rows)


def head_at(res, it, x_index=0):
    """Excess head [m] at the original elevation HEAD_Y, vertical x = 50 m (surface -1.86 m)."""
    p = res.profile(x_index, it)
    return float(np.interp(-1.86 - HEAD_Y, np.asarray(p["z0"]), np.asarray(p["u"]))) / GAMMA_W


def head():
    fig, ax = plt.subplots(figsize=(8, 4.5))
    rows = []
    ref = reference("dsettlement_3a_head.csv")
    excess = ref["head_m"] - ref["head_m"][0]
    case = load_case("3a")
    t = centre(run(case, xs=[50.0]))[0][1:]
    res = run(case, xs=[50.0], times=t)
    got = np.array([head_at(res, i) for i in range(len(t))])
    ax.plot(t, got, color=COLORS["3a"], label="this model, 3a")
    ax.plot(ref["t_day"], excess, color=COLORS["3a"], linestyle=DASH, linewidth=1.2, label="D-Settlement, 3a")
    for x in (19.9, 100.0, 153.9, 168.9, 189.9, 224.9, 245.9, 287.9, 378.9, 500.0, 600.0, 900.0):
        d, g = float(np.interp(x, ref["t_day"], excess)), float(np.interp(x, t, got))
        rows.append((f"{x:g}", f"{d:.2f}", f"{g:.2f}", f"{g - d:+.2f}"))
    print(f"3a: largest excess head, D-Settlement {excess.max():.2f} m at day {ref['t_day'][excess.argmax()]:.0f}, "
          f"this model {got.max():.2f} m at day {t[got.argmax()]:.0f}")
    table(f"Variant 3a, excess head at x = 50 m, elevation {HEAD_Y} m [m]", ["t [day]", "D-Settlement", "this model", "difference"],
          rows)
    finish(ax, "time [day]", f"excess head at {HEAD_Y} m [m]", "head", xlim=(0, 1200))


def apply_fit(case, fit):
    """The case with the fitted values: multipliers on kv, kh (k), cr (b) and c_alpha (c), a shift on POP."""
    case = copy.deepcopy(case)
    for p in fit.parameters:
        soil = next(s for s in case["soil"] if s["name"] == p["soil"])
        if p["parameter"] == "k":
            soil["kv"] *= p["value"]
            soil["kh"] *= p["value"]
        elif p["parameter"] == "b":
            soil["cr"] *= p["value"]
        elif p["parameter"] == "c":
            soil["c_alpha"] *= p["value"]
        else:
            soil["pop"] += p["value"]
    return case


def own_fit():
    """Fit of this model on the same readings, from the initial prediction."""
    plates = reference("plates.csv")
    ref_a, ref_b = reference("dsettlement_3a.csv"), reference("dsettlement_3b.csv")
    case = load_case("3a")
    case["output"]["xs"] = [50.0]
    t0, s0 = centre(run(case))
    curves = [("D-Settlement, initial (3a)", ref_a["t_day"], ref_a["s_x50_m"]),
              ("D-Settlement, after its fit (3b)", ref_b["t_day"], ref_b["s_x50_m"]),
              ("this model, initial (3a)", t0, s0)]
    fitted, fitted_cases = {}, {}
    natural = copy.deepcopy(case)
    natural["settings"]["ck_natural_strain"] = True
    tn, sn = centre(run(natural))
    curves.append(("this model, initial, ck_natural_strain = true", tn, sn))
    for start, option, params in [(case, "", p) for p in FITS] + [(natural, ", ck_natural_strain = true", p) for p in FITS]:
        fit = iso.fit(start, str(HERE / "plates.csv"), soils=["peat"], params=params)
        label = "this model, fit of " + ", ".join(params) + " of the peat" + option
        table(label, ["parameter", "fitted"],
              [(p["parameter"], f"{p['value']:.3f}" + (" kPa" if p["parameter"] == "pop" else "")) for p in fit.parameters])
        print(f"converged {fit.converged}, {fit.iterations} iterations, {fit.evaluations} runs, "
              f"rms {fit.rms_start:.4f} -> {fit.rms:.4f} m (divisor n)")
        if fit.correlation is not None and len(params) == 2:
            print(f"correlation between {params[0]} and {params[1]}: {fit.correlation[0][1]:+.2f}")
        t, s = centre(run(apply_fit(start, fit)))
        fitted[(option != "", *params)] = (t, s)
        if params == FITS[0]:
            fitted_cases[option != ""] = apply_fit(start, fit)
        curves.append((label, t, s))
    rows = []
    for label, tt, ss in curves:
        at = [float(np.interp(x, tt, ss)) for x in (877.0, 1000.0, 10000.0)]
        rows.append((label, f"{imperfection(tt, ss, plates):.3f}", *[f"{v:.3f}" for v in at], f"{at[2] - at[1]:.3f}"))
    table("Before and after the fit, x = 50 m [m]",
          ["curve", "difference with the readings", "877 d", "1000 d", "10 000 d", "residual after 1000 d"], rows)
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(t0, s0, color=COLORS["3a"], linewidth=1, label="this model, initial prediction")
    t, s = fitted[(False, *FITS[0])]
    ax.plot(t, s, color=COLORS["fit"], label="this model, after its fit (k and b of the peat)")
    t, s = fitted[(True, *FITS[0])]
    ax.plot(t, s, color=COLORS["fit"], linestyle="-.", label="the same with ck_natural_strain = true")
    ax.plot(ref_b["t_day"], ref_b["s_x50_m"], color=COLORS["3b"], linestyle=DASH, linewidth=1.2,
            label="D-Settlement, after its fit (3b)")
    ax.plot(plates["t_day"], plates["settlement_m"], "k.", markersize=5, label="plate readings of the tutorial")
    ax.set_xscale("log")
    finish(ax, "time [day]", "settlement at x = 50 m [m]", "fit", invert=True, xlim=(15, 1e4))
    head_with_option({False: case, True: natural}, fitted_cases)


def head_curve(case):
    """Time and excess head [m] at HEAD_Y, x = 50 m, at every time step."""
    t = centre(run(case, xs=[50.0]))[0][1:]
    res = run(case, xs=[50.0], times=t)
    return t, np.array([head_at(res, i) for i in range(len(t))])


def head_with_option(initial, fitted_cases):
    """Excess head with the permeability law of the case file and on natural strain,
    for the initial prediction and after the fit of k and b of the peat."""
    fig, axes = plt.subplots(2, 1, figsize=(8, 8), sharex=True)
    when = (100.0, 153.9, 189.9, 245.9, 287.9, 378.9, 500.0, 537.9, 600.0, 700.0, 900.0)
    rows = []
    for ax, cases, name, title in ((axes[0], initial, "3a", "initial prediction"),
                                   (axes[1], fitted_cases, "3b", "after the fit (each program its own)")):
        ref = reference(f"dsettlement_{name}_head.csv")
        excess = ref["head_m"] - ref["head_m"][0]
        ax.plot(ref["t_day"], excess, color=COLORS["3b"], linestyle=DASH, linewidth=1.2, label=f"D-Settlement, {name}")
        col = [[float(np.interp(x, ref["t_day"], excess)) for x in when]]
        peak = [f"D-Settlement {excess.max():.2f} m at day {ref['t_day'][excess.argmax()]:.0f}"]
        for on, color, label in ((False, COLORS["3a"], "this model, the case file"),
                                 (True, COLORS["fit"], "this model, ck_natural_strain = true")):
            t, h = head_curve(cases[on])
            ax.plot(t, h, color=color, label=label)
            col.append([float(np.interp(x, t, h)) for x in when])
            late = t > 100.0
            peak.append(f"{label} {h[late].max():.2f} m at day {t[late][h[late].argmax()]:.0f}")
        for i, x in enumerate(when):
            rows.append((title, f"{x:g}", *[f"{c[i]:.2f}" for c in col]))
        print(f"{title}: largest excess head after day 100: " + "; ".join(peak))
        ax.set_title(title, fontsize=10)
        ax.set_ylabel(f"excess head at {HEAD_Y} m [m]")
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8)
    table(f"Excess head at x = 50 m, elevation {HEAD_Y} m [m]",
          ["", "t [day]", "D-Settlement", "this model, the case file", "this model, ck_natural_strain = true"], rows)
    axes[1].set_xlabel("time [day]")
    axes[1].set_xlim(0, 1200)
    fig.tight_layout()
    fig.savefig(FIG / "dsettlement_tutorial3_head_option.png", dpi=150)
    print("[figure] dsettlement_tutorial3_head_option.png")


def creep_head():
    """Where the positive head after the underpressure comes from: the head that the
    drains need to carry off the creep strain rate. Per cell, without vertical flow:
    u = strain rate * gamma_w * mu * De^2 / (8 kh)."""
    case = load_case("3a")
    drains, peat = case["drains"], next(s for s in case["soil"] if s["name"] == "peat")
    de = 1.128 * drains["spacing"]                     # square grid
    n = de / drains["dw"]
    mu = n * n / (n * n - 1) * (np.log(n) - 0.75) + (1 - 1 / (4 * n * n)) / (n * n - 1)   # no smear
    z_mid = -1.86 - HEAD_Y
    rows = []
    for label, on in (("the case file", False), ("ck_natural_strain = true", True)):
        case["settings"]["ck_natural_strain"] = on
        res = run(case, xs=[50.0], times=[800.0, 810.0])
        p1, p2 = res.profile(0, 0), res.profile(0, 1)
        at = lambda p, key: float(np.interp(z_mid, np.asarray(p["z0"]), np.asarray(p[key])))  # noqa: E731
        eps, rate = at(p1, "eps"), (at(p2, "eps") - at(p1, "eps")) / 10.0
        factor = (1 - eps) ** (np.log(10) / peat["ck"]) if on else 10 ** (-eps / peat["ck"])
        balance = rate * GAMMA_W * mu * de**2 / (8 * peat["kh"] * factor)
        rows.append((label, f"{eps:.3f}", f"{factor:.4f}", f"{rate:.2e}", f"{balance / GAMMA_W:.2f}", f"{at(p1, 'u') / GAMMA_W:.2f}"))
    table(f"Day 800, x = 50 m, elevation {HEAD_Y} m: creep rate and the head it needs",
          ["case", "strain", "permeability factor", "strain rate [1/day]", "head from the balance [m]", "head of the model [m]"], rows)
    ref = reference("dsettlement_3a_head.csv")
    excess = ref["head_m"] - ref["head_m"][0]
    when = (1500.0, 2000.0, 5000.0, 10000.0)
    rows = [("D-Settlement", *[f"{float(np.interp(x, ref['t_day'], excess)):.3f}" for x in when])]
    for label, on in (("this model, the case file", False), ("this model, ck_natural_strain = true", True)):
        case["settings"]["ck_natural_strain"] = on
        res = run(case, xs=[50.0], times=when)
        rows.append((label, *[f"{head_at(res, i):.3f}" for i in range(len(when))]))
    table("Excess head long after construction, variant 3a [m]", ["curve", *[f"{x:g} d" for x in when]], rows)


def natural_strain_option():
    """The cases with `ck_natural_strain = true`: the permeability law on natural strain."""
    plates = reference("plates.csv")
    rows, fitrows = [], []
    when = (176.0, 288.0, 538.0, 1000.0, 10000.0)
    for name in ("3a", "3b"):
        ref, ref_head = reference(f"dsettlement_{name}.csv"), reference(f"dsettlement_{name}_head.csv")
        excess = ref_head["head_m"] - ref_head["head_m"][0]
        d = [float(np.interp(x, ref["t_day"], ref["s_x50_m"])) for x in when]
        rows.append((name, "D-Settlement", *[f"{v:.3f}" for v in d], f"{float(np.interp(287.9, ref_head['t_day'], excess)):.2f}"))
        imp = [f"{imperfection(ref['t_day'], ref['s_x50_m'], plates):.3f}"]
        for label, on in (("this model, the case file", False), ("this model, ck_natural_strain = true", True)):
            case = load_case(name)
            case["settings"]["ck_natural_strain"] = on
            t, s = centre(run(case, xs=[50.0]))
            head = head_at(run(case, xs=[50.0], times=[287.9]), 0)
            rows.append((name, label, *[f"{float(np.interp(x, t, s)):.3f}" for x in when], f"{head:.2f}"))
            imp.append(f"{imperfection(t, s, plates):.3f}")
        fitrows.append((name, *imp))
    table("With the permeability law on natural strain, x = 50 m: settlement [m] and excess head at day 287.9 [m]",
          ["variant", "curve", "176 d", "288 d", "538 d", "1000 d", "10 000 d", "head"], rows)
    table("Difference with the plate readings [m]",
          ["variant", "D-Settlement", "this model, the case file", "this model, ck_natural_strain = true"], fitrows)


if __name__ == "__main__":
    settlement()
    verticals()
    head()
    natural_strain_option()
    creep_head()
    if "--no-fit" not in __import__("sys").argv:
        own_fit()
