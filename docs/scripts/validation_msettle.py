"""MSettle 8.2 manual benchmarks, for docs/validation/msettle.md.

Rebuilds the benchmarks of `crates/core/tests/msettle_benchmarks.rs` through
the Python package and compares them with the tables of the manual
(Visschedijk & Trompille, 2009, chapters 20 to 23). The reference numbers
below are the ones in the Rust test file; they were checked against the PDF
of the manual when this script was written.

Run from the repository root:

    python3 docs/scripts/validation_msettle.py

Writes docs/assets/figures/msettle_*.png and prints the tables of
docs/validation/msettle.md.

One thing the Rust tests set directly cannot be set in a case file. This
script reaches the same state in another way:

* Uniform initial effective stress. The soil under test has
  gamma_sat = 9.81 kN/m3 below the water table (no submerged weight) and a
  thin, stiff, permeable cap on top carries the wanted stress.

The reference time of 4 days of benchmarks 3-2, 3-3, 3-8 and 3-14 is
`settings.tau0`, and the equivalent age of cases 3-2 d and 3-3 d is
`t_age`.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import isotache_settlement as iso

GAMMA_W = 9.81
WIDE = 1e7
MODEL, REFERENCE, DARK = "#0b7285", "#e8590c", "#343a40"
# This model is always a solid line; several cases in one figure differ in colour.
SHADES = [MODEL, "#3bc9db", "#1864ab", "#74c0fc"]
FIGURES = Path(__file__).resolve().parents[1] / "assets" / "figures"


def style(ax, xlabel, ylabel, logx=False):
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    if logx:
        ax.set_xscale("log")
    ax.grid(True, which="both", color="#dee2e6", linewidth=0.6)
    ax.set_axisbelow(True)


def save(fig, name):
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(FIGURES / f"msettle_{name}.png", dpi=160, facecolor="white")
    plt.close(fig)
    print(f"[figure] msettle_{name}.png")


def table(title, header, rows):
    print(f"\n### {title}\n")
    print("| " + " | ".join(header) + " |")
    print("|" + "---|" * len(header))
    for r in rows:
        print("| " + " | ".join(str(v) for v in r) + " |")


def flat(depth):
    return [[-1.0, -depth], [1.0, -depth]]


def cap_soil(se, thickness):
    g = se / thickness + GAMMA_W
    return dict(name="cap", gamma_unsat=g, gamma_sat=g, a=1e-9, b=1e-8, c=0.0, kv=1e3, kh=1e3, pop=1e9)


# ------------------------------------------------- 1-2, 1-7 to 1-9: stresses

def stress_at(points, xs, depth):
    """Stress increase at `depth` below each x: one cell centred on that
    depth, drained and elastic; final minus initial effective stress."""
    sand = dict(name="sand", gamma_unsat=20.0, gamma_sat=20.0, a=1e-4, b=1e-3, c=0.0, kv=1e3, kh=1e3, pop=1e9)
    case = dict(
        surface=flat(0.0), phreatic_level=0.0,
        settings=dict(strain="linear", bottom="drained", dz=2 * depth, dt0=0.01, growth=1.5, dt_max=1e9),
        soil=[sand], layer=[dict(soil="sand", base=flat(2 * depth))],
        load=[dict(time=0.0, points=[list(p) for p in points])],
        output=dict(xs=list(xs), times=[0.0, 100.0]),
    )
    res = iso.run(case)
    return np.array([res.profile(i, 1)["sig_eff"][0] - res.profile(i, 0)["sig_eff"][0] for i in range(len(xs))])


LOAD_TABLES = [
    ("1-7", "triangular", [(0.0, 0.0), (40.0, 80.0), (40.0, 0.0)], [5.56, 11.44, 20.52, 29.60, 32.78, 25.78, 14.35]),
    ("1-8", "asymmetrical triangle", [(0.0, 0.0), (30.0, 80.0), (40.0, 0.0)],
     [6.73, 13.87, 24.34, 32.90, 32.00, 21.45, 10.86]),
    ("1-9", "embankment", [(0.0, 0.0), (10.0, 80.0), (40.0, 80.0), (40.0, 0.0)],
     [13.70, 27.53, 44.52, 54.28, 51.03, 36.18, 19.39]),
]


def stresses():
    got = stress_at([(-1.0, 1.0), (1.0, 1.0)], [0.0, 1.0], 1.0)
    table("Benchmark 1-2: stress at 1 m depth [kPa]", ["x [m]", "manual", "this model", "difference"],
          [(x, f"{w:.3f}", f"{g:.4f}", f"{g - w:+.4f}") for x, w, g in zip([0, 1], [0.818, 0.480], got)])

    xs = -10.0 + 10.0 * np.arange(7)
    fine = np.linspace(-20.0, 60.0, 161)
    fig, ax = plt.subplots(figsize=(7, 4.2))
    rows, worst = [], 0.0
    marks = ["o", "s", "^"]
    for (name, shape, points, ref), shade, mk in zip(LOAD_TABLES, SHADES, marks):
        got = stress_at(points, xs, 25.0)
        worst = max(worst, np.abs(got - ref).max())
        for x, w, g in zip(xs, ref, got):
            rows.append((name, f"{x:g}", f"{w:.2f}", f"{g:.3f}", f"{g - w:+.3f}"))
        ax.plot(fine, stress_at(points, fine, 25.0), color=shade, label=f"this model, {name} ({shape})")
        ax.plot(xs, ref, color=REFERENCE, marker=mk, linestyle="none", markerfacecolor="none", markeredgewidth=1.5,
                label=f"manual, {name}")
    table("Benchmarks 1-7 to 1-9: stress increase at 25 m depth [kPa]",
          ["benchmark", "x [m]", "manual", "this model", "difference"], rows)
    print(f"largest difference 1-7 to 1-9: {worst:.4f} kPa")
    style(ax, "x [m]", "vertical stress increase at 25 m depth [kPa]")
    ax.legend(fontsize=7, loc="upper left")
    save(fig, "stress")


# -------------------------------------------- 3-2 and 3-3: drained oedometer

STEPS = [5.0, -5.0, 5.0, 5.0, -5.0, 5.0, 10.0, 20.0]  # kPa, one per day
SIGMA_0, TAU_0, SAMPLE, OED_CAP = 0.28, 4.0, 0.02, 1e-4


def oedometer(model, strain, sig_p, every_step=False):
    """Settlement [mm] after 3 and 8 days. `model` holds a, b, c or rr, cr,
    c_alpha. sig_p is the preconsolidation stress of the benchmark, or
    None for an equivalent age of 10 days."""
    precon = dict(t_age=10.0) if sig_p is None else dict(pop=sig_p - SIGMA_0)
    sample = dict(name="sample", gamma_unsat=GAMMA_W, gamma_sat=GAMMA_W, kv=1.0, kh=1.0, **precon, **model)
    case = dict(
        surface=flat(0.0), phreatic_level=0.0,
        settings=dict(strain=strain, bottom="drained", dz=0.005, dt0=1e-6, growth=1.05, dt_max=0.001, tau0=TAU_0),
        soil=[cap_soil(SIGMA_0, OED_CAP), sample],
        layer=[dict(soil="cap", base=flat(OED_CAP)), dict(soil="sample", base=flat(OED_CAP + SAMPLE))],
        load=[dict(time=float(day), points=[[-WIDE, q], [WIDE, q]]) for day, q in enumerate(STEPS)],
        output=dict(xs=[0.0], times=[3.0, 8.0]),
    )
    res = iso.run(case)
    if every_step:
        s = res.timeseries(0)
        return np.asarray(s["t"]), 1000 * np.asarray(s["settlement"])
    return 1000 * res.settlement[0]


def oedometers():
    abc = dict(a=0.01, b=0.1, c=0.04)
    r_abc = 0.04 / (0.1 - 0.01)
    ratio = dict(rr=0.022, cr=0.22, c_alpha=0.01)
    r_ratio = 0.01 / (0.22 - 0.022)
    index = dict(rr=0.008 / 1.15, cr=0.12 / 1.15, c_alpha=0.01)
    r_index = 0.01 / (0.12 / 1.15 - 0.008 / 1.15)
    # (name, model, strain, c/(b-a), sigma_p, (3 days, 8 days) manual, (3 days, 8 days) MSettle)
    cases = [
        ("3-2 Pc", abc, "natural", r_abc, 8.0, (0.72, 2.86), (0.72, 2.86)),
        ("3-2 POP", abc, "natural", r_abc, SIGMA_0 + 5.0, (0.89, 3.46), (0.89, 3.46)),
        ("3-2 OCR", abc, "natural", r_abc, 1.2 * SIGMA_0, (4.42, 7.08), (4.43, 7.08)),
        ("3-2 equivalent age", abc, "natural", r_abc, None, (4.10, 6.81), (4.12, 6.82)),
        ("3-3a Pc", index, "linear", r_index, 8.0, (0.18, 1.55), (0.18, 1.55)),
        ("3-3b POP", ratio, "linear", r_ratio, SIGMA_0 + 5.0, (0.60, 4.32), (0.60, 4.32)),
        ("3-3c OCR", index, "linear", r_index, 1.2 * SIGMA_0, (2.45, 4.23), (2.46, 4.24)),
        ("3-3d equivalent age", ratio, "linear", r_ratio, None, (5.47, 9.29), (5.48, 9.31)),
    ]
    rows, ref_all, got_all, ms_all = [], [], [], []
    for name, model, strain, r, sig_p, ref, msettle in cases:
        got = oedometer(model, strain, sig_p)
        for day, w, ms, g in zip([3, 8], ref, msettle, got):
            rows.append((name, day, f"{w:.2f}", f"{ms:.2f}", f"{g:.3f}", f"{g - w:+.3f}"))
            ref_all.append(w), got_all.append(g), ms_all.append(ms)
    table("Benchmarks 3-2 and 3-3: settlement [mm]",
          ["case", "t [day]", "manual, spreadsheet", "manual, MSettle", "this model", "difference"], rows)
    ref_all, got_all, ms_all = map(np.array, (ref_all, got_all, ms_all))
    print(f"largest |this model - spreadsheet| = {np.abs(got_all - ref_all).max():.4f} mm; "
          f"largest |MSettle - spreadsheet| = {np.abs(ms_all - ref_all).max():.2f} mm; "
          f"model range 3-2: {got_all[:8].min():.3f} to {got_all[:8].max():.3f}, 3-3: {got_all[8:].min():.3f} to {got_all[8:].max():.3f}")

    fig, axes = plt.subplots(1, 2, figsize=(7, 4.2), sharey=True)
    for ax, group, title in [(axes[0], cases[:4], "3-2: abc-isotache, natural strain"),
                             (axes[1], cases[4:], "3-3: NEN-Bjerrum, linear strain")]:
        for (name, model, strain, r, sig_p, ref, _), shade in zip(group, SHADES):
            t, s = oedometer(model, strain, sig_p, every_step=True)
            ax.plot(t, s, color=shade, linewidth=1.3, label=name.split(" ", 1)[1])
            ax.plot([3, 8], ref, color=REFERENCE, marker="o", linestyle="none", markerfacecolor="none",
                    markeredgewidth=1.5, label="manual" if shade == SHADES[3] else None)
        ax.set_title(title, fontsize=9)
        style(ax, "time [day]", "settlement [mm]" if ax is axes[0] else "")
        ax.legend(fontsize=7, loc="lower left")
    axes[0].invert_yaxis()
    save(fig, "oedometer")


# ------------------------------------------------- 3-4: submerged load stack

LIFTS = [(0.2, 100.0, 30.0), (0.2, 100.0, 80.0), (0.3, 70.0, 50.0)]  # height, gamma_unsat, gamma_sat


def manual_load(s, n_lifts, gamma_w):
    """Load on the surface for a surface settlement s: the manual's
    formulas of parts A to G of benchmark 3-4."""
    base, load = 0.1, 0.0
    for h, g_unsat, g_sat in LIFTS[:n_lifts]:
        wet = min(max(s - base, 0.0), h)
        load += (h - wet) * g_unsat + wet * (g_sat - gamma_w)
        base += h
    return load


def submerged_stack():
    clay = dict(name="clay", gamma_unsat=15.0, gamma_sat=15.0, a=0.02, b=0.3, c=0.02, kv=1e-3, kh=1e-3, ocr=1.0)

    def fill(time, q, lift):
        return dict(time=time, points=[[-WIDE, q], [WIDE, q]], fill=dict(gamma_unsat=lift[1], gamma_sat=lift[2]))

    def case(times, t_end):
        return dict(
            surface=flat(0.0), phreatic_level=-0.1,
            settings=dict(strain="natural", bottom="drained", dz=0.1, t_end=t_end, submergence=True),
            soil=[clay], layer=[dict(soil="clay", base=flat(10.0))],
            load=[fill(0.0, 20.0, LIFTS[0]), fill(0.0, 20.0, LIFTS[1]), fill(100.0, 21.0, LIFTS[2]),
                  fill(2000.0, -21.0, LIFTS[2])],
            output=dict(xs=[0.0], times=times),
        )

    def surface_load(profile_now, profile_start):
        # change of total stress in the top cell
        return profile_now["sig_eff"][0] + profile_now["u"][0] - profile_start["sig_eff"][0]

    rows = []
    for t_end in [0.5, 3.0, 20.0, 100.0, 150.0, 2000.0, 10_000.0]:
        res = iso.run(case([0.0, t_end], t_end))
        s = res.settlement[0, 1]
        got = surface_load(res.profile(0, 1), res.profile(0, 0))
        n = 3 if 100.0 < t_end <= 2000.0 else 2
        want = manual_load(s, n, GAMMA_W)
        phase = "all dry" if s < 0.1 else "lift 1 partly" if s < 0.3 else "lift 2 partly" if s < 0.5 else "all submerged"
        table_d = {100.0: "18", 2000.0: "30", 10_000.0: "18"}.get(t_end, "")
        rows.append((f"{t_end:g}", n, f"{s:.4f}", phase, f"{want:.4f}", f"{got:.4f}", f"{got - want:+.1e}",
                     f"{manual_load(s, n, 10.0):.3f}", table_d))
    table("Benchmark 3-4: load on the surface [kPa]",
          ["t [day]", "lifts", "settlement [m]", "phase", "manual's formulas, gamma_w = 9.81", "this model",
           "difference", "manual's formulas, gamma_w = 10", "Table 22-7, case D"], rows)

    # one run with every step, for the figure
    t = np.asarray(iso.run(case([10_000.0], 10_000.0)).timeseries(0)["t"])
    res = iso.run(case(t.tolist(), 10_000.0))
    settle = np.asarray(res.timeseries(0)["settlement"])
    start = res.profile(0, 0)
    got = np.array([surface_load(res.profile(0, i), start) for i in range(len(t))])
    # the lift count that belongs to a step ending at t
    want = np.array([manual_load(s, 3 if 100.0 < ti <= 2000.0 else 2, GAMMA_W) for ti, s in zip(t, settle)])
    print(f"3-4, all {len(t) - 1} steps: max |difference| = {np.abs(got - want)[1:].max():.1e} kPa")
    fig, ax = plt.subplots(figsize=(7, 4.2))
    ax.plot(t[1:], got[1:], color=MODEL, label="this model (gamma_w = 9.81)")
    ax.plot(t[1:], want[1:], color=REFERENCE, linestyle="--", label="manual's formulas at the model's settlement")
    ax.plot([100, 2000, 10_000], [18, 30, 18], color=DARK, marker="s", linestyle="none",
            label="manual, Table 22-7, case D (gamma_w = 10)")
    ax.set_xlim(1e-2, 1e4)
    style(ax, "time [day]", "load on the original surface [kPa]", logx=True)
    ax.legend(fontsize=8)
    save(fig, "submerged_load")


# ----------------------------------------------------- 3-9, 4-1: Darcy heads

DARCY_CAP, DARCY_H = 1e-3, 20.0
HEAD_TIMES = [0.944, 2.82, 4.65]


def darcy(ck):
    clay = dict(name="clay", gamma_unsat=GAMMA_W, gamma_sat=GAMMA_W, a=0.01, b=0.1, c=0.0, kv=0.001, kh=0.001, pop=1e9)
    if ck is not None:
        clay["ck"] = ck
    case = dict(
        surface=flat(0.0), phreatic_level=0.0,
        settings=dict(strain="linear", bottom="drained", dz=0.1, dt0=1e-4, growth=1.05, dt_max=0.5),
        soil=[cap_soil(1000.0, DARCY_CAP), clay],
        layer=[dict(soil="cap", base=flat(DARCY_CAP)), dict(soil="clay", base=flat(DARCY_CAP + DARCY_H))],
        load=[dict(time=0.0, points=[[-WIDE, 100.0], [WIDE, 100.0]])],
        output=dict(xs=[0.0], times=HEAD_TIMES + [100.0]),
    )
    res = iso.run(case)
    t = np.asarray(res.timeseries(0)["t"])
    full = iso.run(dict(case, output=dict(xs=[0.0], times=t.tolist())))

    def mid_head(profile):
        z, u = np.asarray(profile["z0"]), np.asarray(profile["u"])
        return 10.0 + float(np.interp(DARCY_CAP + DARCY_H / 2, z, u)) / GAMMA_W

    heads = [mid_head(res.profile(0, i)) for i in range(len(HEAD_TIMES))]
    curve = np.array([mid_head(full.profile(0, i)) for i in range(len(t))])
    return heads, res.settlement[0, -1], t, curve


def darcy_heads():
    fig, ax = plt.subplots(figsize=(7, 4.2))
    rows = []
    cases = [("3-9 C", "constant kv", None, [19.54, 16.22, 13.92], [19.35, 16.12, 13.94], SHADES[0], "o"),
             ("3-9 E", "strain dependent kv", 0.01, [19.63, 16.79, 14.67], [19.38, 16.31, 14.18], SHADES[1], "s")]
    for name, what, ck, ref, msettle, shade, mk in cases:
        heads, settlement, t, curve = darcy(ck)
        for ti, w, ms, g in zip(HEAD_TIMES, ref, msettle, heads):
            rows.append((name, ti, f"{w:.2f}", f"{ms:.2f}", f"{g:.3f}", f"{100 * (g / w - 1):+.2f} %",
                         f"{100 * (ms / w - 1):+.1f} %"))
        if ck is None:
            print(f"\n4-1: final settlement (t = 100 days) = {settlement:.5f} m, manual 0.0191 m")
        ax.plot(t[1:], curve[1:], color=shade, label=f"this model, {name} ({what})")
        ax.plot(HEAD_TIMES, ref, color=REFERENCE, marker=mk, linestyle="none", markerfacecolor="none",
                markeredgewidth=1.5, label=f"manual, analytical, {name}")
        ax.plot(HEAD_TIMES, msettle, color=DARK, marker="x", linestyle="none",
                label="manual, MSettle" if ck is None else None)
    table("Benchmark 3-9: hydraulic head in the middle of the layer [m]",
          ["case", "t [day]", "manual, analytical", "manual, MSettle", "this model", "this model - analytical",
           "MSettle - analytical"], rows)
    ax.set_xlim(1e-2, 100)
    style(ax, "time [day]", "hydraulic head at mid-layer [m]", logx=True)
    ax.legend(fontsize=8)
    save(fig, "darcy_head")


# =========================================================================
# D-Settlement Verification Report 23.2 (Deltares, 2023): the benchmarks
# added in `msettle_benchmarks.rs` below the line "D-Settlement 23.2".
# Input that the report does not print was read from the benchmark input
# files installed with D-Settlement 23.2.1 (bm*.sli, not in the repository).
# =========================================================================

def degree_of_consolidation(tv):
    """Report, section 3.8.2, in percent; tv = cv t / h^2."""
    k = (2 * np.arange(1, 400) - 1.0) ** 2
    return 100 * (1 - 8 / np.pi**2 * np.sum(np.exp(-np.pi**2 * k * tv / 4) / k))


CV_SAMPLE = 1e-10 * 86400 / TAU_0   # D-Settlement divides cv by the reference time


def terzaghi_sample(bottom, loads, times, dz=0.00004, dt_max=0.02):
    """The 20 mm sample of 3-2 with Terzaghi consolidation (3-8 b, 3-14 a)."""
    pop = 1.2 * SIGMA_0 - SIGMA_0
    cap = dict(cap_soil(SIGMA_0, OED_CAP), cv=1e3)
    del cap["kv"], cap["kh"]
    sample = dict(name="sample", gamma_unsat=GAMMA_W, gamma_sat=GAMMA_W, a=0.01, b=0.1, c=0.04, cv=CV_SAMPLE, pop=pop)
    case = dict(
        surface=flat(0.0), phreatic_level=0.0,
        settings=dict(strain="natural", consolidation="terzaghi", bottom=bottom, dz=dz, dt0=1e-5, growth=1.005,
                      dt_max=dt_max, tau0=TAU_0),
        soil=[cap, sample],
        layer=[dict(soil="cap", base=flat(OED_CAP)), dict(soil="sample", base=flat(OED_CAP + SAMPLE))],
        load=[dict(time=float(t), points=[[-WIDE, q], [WIDE, q]]) for t, q in loads],
        output=dict(xs=[0.0], times=list(times)),
    )
    return iso.run(case)


def sample_dissipation(res, n_times, q):
    out = []
    for i in range(n_times):
        prof = res.profile(0, i)
        z, u = np.asarray(prof["z0"]), np.asarray(prof["u"])
        out.append(100 * (1 - u[z > OED_CAP].mean() / q))
    return out


def terzaghi_dissipation():
    times = [0.1, 0.95, 9.66, 80.0]
    curve_t = np.logspace(-2, np.log10(80.0), 60)
    fig, ax = plt.subplots(figsize=(7, 4.2))
    rows = []
    cases = [("3-8 b", "drained at both sides", "drained", SAMPLE / 2, [5.37, 16.16, 51.47, 98.86],
              [5.25, 16.14, 51.50, 98.86], SHADES[0], "o"),
             ("3-14 a", "drained at one side", "impervious", SAMPLE, [2.62, 8.08, 25.77, 72.08],
              [2.62, 8.07, 25.79, 72.11], SHADES[1], "s")]
    for name, what, bottom, h, sheet, dsettlement, shade, mk in cases:
        got = sample_dissipation(terzaghi_sample(bottom, [(0, 5.0)], times), len(times), 5.0)
        for t, w, d, g in zip(times, sheet, dsettlement, got):
            formula = degree_of_consolidation(CV_SAMPLE * t / h**2)
            rows.append((name, t, f"{w:.2f}", f"{formula:.2f}", f"{d:.2f}", f"{g:.2f}", f"{g - formula:+.2f}"))
        curve = sample_dissipation(terzaghi_sample(bottom, [(0, 5.0)], curve_t, dz=0.0002), len(curve_t), 5.0)
        ax.plot(curve_t, curve, color=shade, label=f"this model, {name} ({what})")
        ax.plot(times, sheet, color=REFERENCE, marker=mk, linestyle="none", markerfacecolor="none",
                markeredgewidth=1.5, label=f"report, spreadsheet, {name}")
    table("Benchmarks 3-8 b and 3-14 a: degree of consolidation [%]",
          ["case", "t [day]", "report, spreadsheet", "report, formula", "report, D-Settlement", "this model",
           "this model - formula"], rows)
    ax.set_xlim(1e-2, 100)
    style(ax, "time [day]", "degree of consolidation [%]", logx=True)
    ax.legend(fontsize=8)
    save(fig, "terzaghi_dissipation")

    # settlements: D-Settlement multiplies the drained settlement by U
    steps = [(10 * i, q) for i, q in enumerate(STEPS)]
    rows = []
    s = 1000 * terzaghi_sample("drained", steps, [80.0], dz=0.0002).settlement[0]
    rows.append(("3-8 b", 80, "7.66", "7.66", f"{s[0]:.2f}"))
    s = 1000 * terzaghi_sample("impervious", steps, [10.0, 40.0, 80.0], dz=0.0002).settlement[0]
    for t, w, d, g in zip([10, 40, 80], ["1.41", "3.21", "5.31"], ["1.42", "3.21", "5.32"], s):
        rows.append(("3-14 a", t, w, d, f"{g:.2f}"))
    table("Benchmarks 3-8 b and 3-14 a: settlement [mm], not a test",
          ["case", "t [day]", "report, spreadsheet", "report, D-Settlement", "this model"], rows)


def terzaghi_layer():
    """3-9 A and 4-1: the layer of 3-9 with cv = 0.0002 m2/s and Terzaghi."""
    cap = dict(cap_soil(1000.0, DARCY_CAP), cv=1e6)
    del cap["kv"], cap["kh"]
    clay = dict(name="clay", gamma_unsat=GAMMA_W, gamma_sat=GAMMA_W, a=0.01, b=0.1, c=0.0, cv=0.0002 * 86400, pop=1e9)
    s_times = [0.94, 4.65, 31.21, 100.0]
    case = dict(
        surface=flat(0.0), phreatic_level=0.0,
        settings=dict(strain="natural", consolidation="terzaghi", bottom="drained", dz=0.1, dt0=1e-4, growth=1.005,
                      dt_max=0.004),
        soil=[cap, clay],
        layer=[dict(soil="cap", base=flat(DARCY_CAP)), dict(soil="clay", base=flat(DARCY_CAP + DARCY_H))],
        load=[dict(time=0.0, points=[[-WIDE, 100.0], [WIDE, 100.0]])],
        output=dict(xs=[0.0], times=HEAD_TIMES + s_times),
    )
    res = iso.run(case)
    rows = []
    for i, (t, w, d) in enumerate(zip(HEAD_TIMES, [18.40, 13.83, 11.75], [18.21, 14.00, 12.06])):
        prof = res.profile(0, i)
        u = float(np.interp(DARCY_CAP + DARCY_H / 2, np.asarray(prof["z0"]), np.asarray(prof["u"])))
        head = 10.0 + u / 10.0   # the benchmark computes with gamma_w = 10 kN/m3
        rows.append((t, f"{w:.2f}", f"{d:.2f}", f"{head:.3f}", f"{head - w:+.3f}"))
    table("Benchmark 3-9 A: hydraulic head in the middle of the layer [m], Terzaghi",
          ["t [day]", "report, analytical", "report, D-Settlement (Darcy)", "this model", "difference"], rows)
    rows = []
    for t, w, g in zip(s_times, [0.0087, 0.0169, 0.0191, 0.0191], res.settlement[0, len(HEAD_TIMES):]):
        rows.append((t, f"{w:.4f}", f"{g:.5f}", f"{100 * (g / w - 1):+.1f} %"))
    table("Benchmark 4-1: settlement [m], Terzaghi", ["t [day]", "report, D-Settlement", "this model", "difference"],
          rows)


def submerged_settlement():
    """3-4 F: settlement with the accurate submerging model."""
    initial = dict(name="initial load", gamma_unsat=100.0, gamma_sat=30.0, a=1e-7, b=1e-6, c=0.0, kv=1.0, kh=1.0,
                   ocr=1.0)
    clay = dict(name="clay", gamma_unsat=14.0, gamma_sat=11.0, a=0.1, b=0.3, c=0.12, kv=1.0, kh=1.0, ocr=1.2)
    times = [100.0, 2000.0, 10000.0]

    def load(t, q, gu, gs):
        return dict(time=t, points=[[-WIDE, q], [WIDE, q]], fill=dict(gamma_unsat=gu, gamma_sat=gs))

    case = dict(
        surface=flat(0.0), phreatic_level=-0.3,
        settings=dict(strain="natural", bottom="drained", dz=0.02, dt0=0.001, growth=1.1, dt_max=100.0,
                      submergence=True),
        soil=[initial, clay],
        layer=[dict(soil="initial load", base=flat(0.2)), dict(soil="clay", base=flat(1.2))],
        load=[load(0.0, 20.0, 100.0, 80.0), load(100.0, 21.0, 70.0, 50.0), load(2000.0, -21.0, 70.0, 50.0)],
        output=dict(xs=[0.0], times=times),
    )
    res = iso.run(case)
    ts = res.timeseries(0)
    table("Benchmark 3-4 F: settlement with submergence [m]",
          ["t [day]", "report, spreadsheet", "report, D-Settlement", "this model", "this model - spreadsheet"],
          [(int(t), f"{w:.3f}", f"{d:.3f}", f"{g:.4f}", f"{g - w:+.4f}")
           for t, w, d, g in zip(times, [0.412, 0.641, 0.654], [0.413, 0.642, 0.654], res.settlement[0])])
    fig, ax = plt.subplots(figsize=(7, 4.2))
    ax.plot(np.asarray(ts["t"])[1:], np.asarray(ts["settlement"])[1:], color=MODEL, label="this model")
    ax.plot(times, [0.412, 0.641, 0.654], color=REFERENCE, marker="o", linestyle="none", markerfacecolor="none",
            markeredgewidth=1.5, label="report, spreadsheet")
    ax.set_xlim(1e-2, 1e4)
    ax.invert_yaxis()
    style(ax, "time [day]", "settlement [m]", logx=True)
    ax.legend(fontsize=8)
    save(fig, "submerged_settlement")


def leakage_length():
    """3-10, Table 3.27: mu from the decay of a run with drains only."""
    strip = 2 * (0.3 + 0.05) / np.pi
    ch, t, kh_kv = 0.02, 20.0, 1.3
    rows = []
    for name, spacing, pattern, dw, want in [("E", 2.5, "square", 0.25, 1.141), ("F", 2.5, "triangular", 0.25, 1.038),
                                             ("G", 3.0, "square", strip, 1.481), ("H", 3.0, "triangular", strip, 1.351)]:
        clay = dict(name="clay", gamma_unsat=15.0, gamma_sat=15.0, a=0.01, b=0.1, c=0.0, cv=1e-9, ch=ch, pop=1e9)
        case = dict(
            surface=flat(0.0), phreatic_level=0.0,
            settings=dict(strain="linear", consolidation="terzaghi", bottom="impervious", dz=1.0, dt0=1e-3,
                          growth=1.05, dt_max=0.01),
            soil=[clay], layer=[dict(soil="clay", base=flat(5.0))],
            drains=dict(x_min=-5.0, x_max=5.0, spacing=spacing, pattern=pattern, dw=dw, ds=dw, kh_ks=1.0, length=5.0),
            load=[dict(time=0.0, points=[[-WIDE, 1.0], [WIDE, 1.0]])],
            output=dict(xs=[0.0], times=[t]),
        )
        de = (1.13 if pattern == "square" else 1.05) * spacing
        mu = 8 * ch * t / (de**2 * -np.log(iso.run(case).u_avg[0, 0]))
        lam = np.sqrt(de**2 * mu / (8 * kh_kv))
        short = np.sqrt(de**2 * (np.log(de / dw) - 0.75) / (8 * kh_kv))
        rows.append((name, f"{de / dw:.1f}", f"{want:.3f}", f"{lam:.3f}", f"{lam - want:+.4f}", f"{short:.3f}"))
    table("Benchmark 3-10: leakage length of strip and column drains [m]",
          ["case", "n", "report", "this model", "difference", "with the short form of mu"], rows)


def drain_dewatering():
    """3-10 E and H, Tables 3.29 and 3.30: stationary head along a drain
    with a lowered water level and an underpressure between day 300 and 600."""
    strip = 2 * (0.3 + 0.05) / np.pi
    ys = [-4.0, -8.0, -12.0, -16.0]
    fig, ax = plt.subplots(figsize=(5.5, 5.5))
    rows = []
    cases = [("E", 2.5, "square", 0.25, -18.0, -5.5, 15.0, [-5.30, -6.96, -7.01, -6.52], [-5.29, -6.96, -7.01, -6.52],
              SHADES[0], "o"),
             ("H", 3.0, "triangular", strip, -19.0, -4.0, 5.0, [-3.76, -4.47, -4.49, -4.17],
              [-3.76, -4.47, -4.49, -4.17], SHADES[1], "s")]
    for name, spacing, pattern, dw, tip, water, p_air, sheet, dsettlement, shade, mk in cases:
        # 1 m of water above the surface: a layer that is very permeable
        # vertically and has no flow to the drains, water table at its top
        water_layer = dict(name="water", gamma_unsat=GAMMA_W, gamma_sat=GAMMA_W, a=1e-7, b=1e-6, c=0.0, kv=1e3,
                           kh=1e-9, ocr=1.0)
        clay = dict(name="clay", gamma_unsat=13.0, gamma_sat=15.0, a=0.01, b=0.1, c=0.0, kv=0.005, kh=0.0065, ocr=1.0)
        case = dict(
            surface=[[-1.0, 1.0], [1.0, 1.0]], phreatic_level=1.0,
            settings=dict(strain="linear", bottom="drained", dz=0.1, dt0=0.01, growth=1.2, dt_max=20.0),
            soil=[water_layer, clay],
            layer=[dict(soil="water", base=[[-1.0, 0.0], [1.0, 0.0]]), dict(soil="clay", base=[[-1.0, -20.0], [1.0, -20.0]])],
            drains=dict(x_min=-1.0, x_max=1.0, spacing=spacing, pattern=pattern, dw=dw, ds=dw, kh_ks=1.0,
                        length=1.0 - tip, vacuum=p_air, water_level=water, t_vacuum_start=300.0, t_vacuum_end=600.0),
            output=dict(xs=[0.0], times=[300.0, 600.0, 1000.0]),
        )
        res = iso.run(case)
        y = 1.0 - np.asarray(res.profile(0, 1)["z0"])
        heads = [1.0 + np.asarray(res.profile(0, i)["u"]) / GAMMA_W for i in range(3)]
        for yi, w, d in zip(ys, sheet, dsettlement):
            g = float(np.interp(-yi, -y, heads[1]))
            rest = max(abs(float(np.interp(-yi, -y, h)) - 1.0) for h in (heads[0], heads[2]))
            rows.append((name, yi, f"{w:.2f}", f"{d:.2f}", f"{g:.3f}", f"{g - w:+.3f}", f"{rest:.4f}"))
        ax.plot(heads[1], y, color=shade, label=f"this model, case {name}")
        ax.plot(sheet, ys, color=REFERENCE, marker=mk, linestyle="none", markerfacecolor="none", markeredgewidth=1.5,
                label=f"report, spreadsheet, case {name}")
    table("Benchmark 3-10: head along the drain at 600 days [m]",
          ["case", "y [m]", "report, spreadsheet", "report, D-Settlement", "this model", "difference",
           "largest |head - 1| at 300 and 1000 days"], rows)
    ax.set_ylim(-20, 1)
    style(ax, "hydraulic head [m]", "elevation [m]")
    ax.legend(fontsize=8)
    save(fig, "drain_dewatering")


if __name__ == "__main__":
    stresses()
    oedometers()
    submerged_stack()
    darcy_heads()
    submerged_settlement()
    terzaghi_dissipation()
    terzaghi_layer()
    leakage_length()
    drain_dewatering()
