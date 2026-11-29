"""Model against closed-form solutions, for docs/validation/analytical.md.

Every verification test of the Rust core that can be reached through the
Python package is rebuilt here with `isotache_settlement.run`, compared with
its closed-form solution, and plotted. Three further checks that are not
tests of the code are added (Carrillo's product rule, double against single
drainage, water balance).

Run from the repository root:

    python3 docs/scripts/validation_analytical.py

Writes docs/assets/figures/analytical_*.png and prints the tables of
docs/validation/analytical.md.

How the uniform stress state of the tests is obtained. The Rust tests
overwrite the initial stress of the cells (helper `uniform`). A case file
cannot do that. Here the same state comes from the unit weights: the soil
under test has gamma_sat = 9.81 kN/m3 and lies below the water table, so it
has no submerged weight, and a 1 mm cap on top of it carries the wanted
effective stress. The cap is stiff (a = 1e-9) and permeable (k = 1000
m/day). POP = 1e9 kPa keeps the soil on the reloading branch, as
`sigp0 = 1e9` does in the tests.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import isotache_settlement as iso

GAMMA_W = 9.81
CAP = 1e-3  # thickness of the cap [m]
WIDE = 1e7  # half-width of a "uniform" load [m]
MODEL, REFERENCE, DARK = "#0b7285", "#e8590c", "#343a40"
# The model is a solid line and a closed form a dashed one; a second closed form has its own colour.
REFERENCE_2 = "#f08c00"
FIGURES = Path(__file__).resolve().parents[1] / "assets" / "figures"


# ----------------------------------------------------------------- helpers

def soil(name, a, b, c, kv, kh, gamma=GAMMA_W, **precon):
    """abc soil. Default: no submerged weight and POP = 1e9 (elastic)."""
    s = dict(name=name, gamma_unsat=gamma, gamma_sat=gamma, a=a, b=b, c=c, kv=kv, kh=kh)
    s.update(precon or dict(pop=1e9))
    return s


def cap_soil(se, thickness=CAP):
    """Stiff, permeable cap that weighs `se` kPa under water."""
    g = se / thickness + GAMMA_W
    return soil("cap", 1e-9, 1e-8, 0.0, 1e3, 1e3, gamma=g)


def build(layers, *, strain, bottom, dz, grid, t_end, times=None, loads=(), drains=None,
          submergence=False, phreatic=0.0, xs=(0.0,)):
    """Case dict for horizontal layers. `layers` is a list of (soil dict,
    thickness), top to bottom. `grid` is (dt0, growth, dt_max)."""
    soils, layer, base = [], [], 0.0
    for s, h in layers:
        base -= h
        if s["name"] not in [q["name"] for q in soils]:
            soils.append(s)
        layer.append(dict(soil=s["name"], base=[[-1.0, base], [1.0, base]]))
    case = dict(
        surface=[[-1.0, 0.0], [1.0, 0.0]],
        phreatic_level=phreatic,
        settings=dict(strain=strain, bottom=bottom, dz=dz, t_end=t_end, dt0=grid[0],
                      growth=grid[1], dt_max=grid[2], submergence=submergence),
        soil=soils,
        layer=layer,
        load=list(loads),
        output=dict(xs=list(xs), times=list(times) if times is not None else [t_end]),
    )
    if drains:
        case["drains"] = drains
    return case


def uniform_load(q, time=0.0, t_end=None, fill=None):
    load = dict(time=time, points=[[-WIDE, q], [WIDE, q]])
    if t_end is not None:
        load["t_end"] = t_end
    if fill is not None:
        load["fill"] = dict(gamma_unsat=fill[0], gamma_sat=fill[1])
    return load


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
    fig.savefig(FIGURES / f"analytical_{name}.png", dpi=160, facecolor="white")
    plt.close(fig)
    print(f"[figure] analytical_{name}.png")


def table(title, header, rows):
    print(f"\n### {title}\n")
    print("| " + " | ".join(header) + " |")
    print("|" + "---|" * len(header))
    for r in rows:
        print("| " + " | ".join(str(v) for v in r) + " |")


def clay_mean(profile, thickness=CAP):
    """Mean of u over the cells below the cap (equal cell sizes)."""
    return float(np.asarray(profile["u"])[np.asarray(profile["z0"]) > thickness].mean())


# ------------------------------------------------- series, closed forms

M = (2 * np.arange(400) + 1) * np.pi / 2


def terzaghi_avg(tv):
    """Average u/q, one-way drainage, instant load."""
    tv = np.atleast_1d(np.asarray(tv, float))
    return np.sum(2 / M**2 * np.exp(-np.outer(tv, M**2)), axis=1)


def terzaghi_u(z_over_h, tv):
    """u/q at depth z below the drained top of a layer with impervious base."""
    z = np.atleast_1d(np.asarray(z_over_h, float))
    return np.sum(2 / M * np.sin(np.outer(z, M)) * np.exp(-(M**2) * tv), axis=1)


def olson_avg(tv, tc):
    """Average u over the final load for a load that grows linearly up to Tc."""
    tv = np.atleast_1d(np.asarray(tv, float))
    out = []
    for t in tv:
        if t <= tc:
            decay = 1 - np.exp(-(M**2) * t)
        else:
            decay = np.exp(-(M**2) * (t - tc)) - np.exp(-(M**2) * t)
        out.append(np.sum(2 / M**4 * decay) / tc)
    return np.array(out)


def fixed_point(f, hi):
    """Root of s = f(s) for a decreasing f, by bisection on [0, hi]."""
    lo = 0.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid < f(mid):
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# ---------------------------------------- Terzaghi, Olson (column.rs tests)

A, KV, SE, HD = 0.01, 1e-4, 100.0, 5.0
CV = KV * SE / (GAMMA_W * A)
TEST_GRID = (1e-4, 1.03, 1e9)


def days(tv):
    return tv * HD * HD / CV


def consolidation_case(t_end, *, load, bottom="impervious", dz=0.05, kh=None, drains=None,
                       grid=TEST_GRID, times=None, kv=KV):
    clay = soil("clay", A, 0.1, 0.0, kv, kh if kh is not None else kv)
    return build([(cap_soil(SE), CAP), (clay, HD)], strain="linear", bottom=bottom, dz=dz,
                 grid=grid, t_end=t_end, loads=[load], drains=drains, times=times)


def series_u(case, scale=1.0):
    """Time and average u in the clay of every step. `u_avg` of the model is
    averaged over cap and clay; the cap holds no excess pore pressure."""
    s = iso.run(case).timeseries(0)
    return np.asarray(s["t"]), np.asarray(s["u_avg"]) * (HD + CAP) / HD * scale


def terzaghi():
    rows = []
    for tv in [0.05, 0.2, 0.8]:
        res = iso.run(consolidation_case(days(tv), load=uniform_load(1.0)))
        got, exact = clay_mean(res.profile(0, 0)), terzaghi_avg(tv)[0]
        rows.append((tv, f"{days(tv):.1f}", f"{exact:.4f}", f"{got:.4f}", f"{got - exact:+.4f}"))
    table("terzaghi: average u/q", ["Tv", "t [day]", "closed form", "model", "difference"], rows)

    t, u = series_u(consolidation_case(days(2.0), load=uniform_load(1.0)))
    tv = t[1:] / days(1.0)
    exact = terzaghi_avg(tv)
    err = np.abs(u[1:] - exact)
    print(f"terzaghi curve: {len(t) - 1} steps, max |difference| = {err.max():.4f} at Tv = {tv[err.argmax()]:.2e}; "
          f"for Tv >= 0.01: {err[tv >= 0.01].max():.4f}")
    fig, ax = plt.subplots(figsize=(7, 4.2))
    ax.plot(tv, 1 - u[1:], color=MODEL, label="model")
    ax.plot(tv, 1 - exact, color=REFERENCE, linestyle="--", label="Terzaghi series")
    ax.set_xlim(1e-4, 2)
    ax.invert_yaxis()
    style(ax, "time factor Tv = cv t / H² [-]", "average degree of consolidation U [-]", logx=True)
    ax.legend()
    save(fig, "terzaghi")


def terzaghi_profile():
    tvs = [0.05, 0.2, 0.8]
    fig, ax = plt.subplots(figsize=(7, 4.2))
    rows = []
    for i, tv in enumerate(tvs):
        res = iso.run(consolidation_case(days(tv), load=uniform_load(1.0)))
        p = res.profile(0, 0)
        z, u = np.asarray(p["z0"]), np.asarray(p["u"])
        keep = z > CAP
        z, u = z[keep] - CAP, u[keep]
        exact = terzaghi_u(z / HD, tv)
        rows.append((tv, len(z), f"{np.abs(u - exact).max():.4f}", f"{z[np.abs(u - exact).argmax()]:.3f}"))
        ax.plot(u, z, color=MODEL, label="model" if i == 0 else None)
        ax.plot(exact, z, color=REFERENCE, linestyle="--", label="Terzaghi series" if i == 0 else None)
        ax.annotate(f"Tv = {tv}", (exact[len(z) // 2], z[len(z) // 2]), textcoords="offset points",
                    xytext=(6, 0), fontsize=9, color=DARK)
    table("terzaghi_profile: u(z)/q", ["Tv", "cells", "max abs difference", "at depth [m]"], rows)
    ax.invert_yaxis()
    ax.set_xlim(0, 1.05)
    style(ax, "excess pore pressure u / q [-]", "depth below the drained surface [m]")
    ax.legend(loc="lower left")
    save(fig, "terzaghi_profile")


def olson_ramp():
    tc = 0.2
    ramp = uniform_load(1.0, t_end=days(tc))
    rows = []
    for tv in [0.5 * tc, tc, 2 * tc]:
        res = iso.run(consolidation_case(days(tv), load=ramp))
        got, exact = clay_mean(res.profile(0, 0)), olson_avg(tv, tc)[0]
        rows.append((f"{tv:.1f}", f"{days(tv):.1f}", f"{exact:.4f}", f"{got:.4f}", f"{got - exact:+.4f}"))
    table("olson_ramp: average u over the final load, Tc = 0.2",
          ["Tv", "t [day]", "closed form", "model", "difference"], rows)

    t, u = series_u(consolidation_case(days(2.0), load=ramp))
    tv = t[1:] / days(1.0)
    exact = olson_avg(tv, tc)
    print(f"olson curve: max |difference| = {np.abs(u[1:] - exact).max():.4f}")
    t0, u0 = series_u(consolidation_case(days(2.0), load=uniform_load(1.0)))
    fig, ax = plt.subplots(figsize=(7, 4.2))
    ax.plot(tv, u[1:], color=MODEL, label="model, load placed over Tc = 0.2")
    ax.plot(tv, exact, color=REFERENCE, linestyle="--", label="Olson (1977)")
    ax.plot(t0[1:] / days(1.0), u0[1:], color=DARK, linewidth=0.8, linestyle=":",
            label="model, instant load (for comparison)")
    ax.axvline(tc, color="#adb5bd", linewidth=0.8)
    ax.set_xlim(0, 1.2)
    style(ax, "time factor Tv = cv t / H² [-]", "average excess pore pressure / final load [-]")
    ax.legend()
    save(fig, "olson_ramp")


# --------------------------------------------------------- Hansbo, Carrillo

KH = 2e-4
DRAINS = dict(x_min=-1.0, x_max=1.0, spacing=1.2, pattern="triangular", dw=0.066, ds=0.15,
              kh_ks=3.0, length=5.0)


def hansbo_rate(kh=KH):
    de = 1.05 * DRAINS["spacing"]
    n, s = de / DRAINS["dw"], DRAINS["ds"] / DRAINS["dw"]
    # Hansbo (1981), full expression with smear
    n2, s2, r = n * n, s * s, DRAINS["kh_ks"]
    mu = (n2 / (n2 - 1) * (np.log(n / s) + r * np.log(s) - 0.75)
          + s2 / (n2 - 1) * (1 - s2 / (4 * n2))
          + r / (n2 - 1) * ((s2 * s2 - 1) / (4 * n2) - s2 + 1))
    ch = kh * SE / (GAMMA_W * A)
    return 8 * ch / (mu * de**2), mu, de, ch


def hansbo():
    rate, mu, de, ch = hansbo_rate()
    print(f"\nhansbo: De = {de:.3f} m, mu = {mu:.4f}, ch = {ch:.4f} m2/day, 8 ch/(mu De^2) = {rate:.5f} 1/day")
    rows = []
    for uh in [0.3, 0.9]:
        t = -np.log(1 - uh) / rate
        res = iso.run(consolidation_case(t, load=uniform_load(1.0), dz=0.25, kv=1e-12, kh=KH, drains=DRAINS))
        got = clay_mean(res.profile(0, 0))
        rows.append((uh, f"{t:.2f}", f"{1 - uh:.4f}", f"{got:.4f}", f"{got - (1 - uh):+.4f}"))
    table("hansbo: average u/q", ["Uh", "t [day]", "closed form", "model", "difference"], rows)

    t_end = -np.log(1 - 0.999) / rate
    t, u = series_u(consolidation_case(t_end, load=uniform_load(1.0), dz=0.25, kv=1e-12, kh=KH, drains=DRAINS))
    exact = np.exp(-rate * t[1:])
    print(f"hansbo curve: max |difference| = {np.abs(u[1:] - exact).max():.4f}")
    fig, ax = plt.subplots(figsize=(7, 4.2))
    ax.plot(t[1:], 1 - u[1:], color=MODEL, label="model")
    ax.plot(t[1:], 1 - exact, color=REFERENCE, linestyle="--", label="Hansbo (1981), equal strain")
    ax.set_xlim(1e-2, t_end)
    ax.invert_yaxis()
    style(ax, "time [day]", "average degree of consolidation Uh [-]", logx=True)
    ax.legend()
    save(fig, "hansbo")


def carrillo():
    """Documentation check: vertical and radial flow together."""
    rate, *_ = hansbo_rate()
    t_end = days(1.0)
    both = series_u(consolidation_case(t_end, load=uniform_load(1.0), kv=KV, kh=KH, drains=DRAINS))
    vert = series_u(consolidation_case(t_end, load=uniform_load(1.0), kv=KV, kh=KH))
    t = both[0][1:]
    uv, ur = terzaghi_avg(t / days(1.0)), np.exp(-rate * t)
    product = uv * ur
    err = np.abs(both[1][1:] - product)
    # the same rule applied to the model's own two separate runs
    radial = series_u(consolidation_case(t_end, load=uniform_load(1.0), kv=1e-12, kh=KH, drains=DRAINS))
    own = np.interp(t, vert[0], vert[1]) * np.interp(t, radial[0], radial[1])
    rows = []
    for t_row in [1.0, 2.0, 5.0, 10.0, 20.0]:
        # a run that ends at t_row, so the value is a computed step
        res = iso.run(consolidation_case(t_row, load=uniform_load(1.0), kv=KV, kh=KH, drains=DRAINS))
        got = 1 - clay_mean(res.profile(0, 0))
        u_v, u_r = 1 - terzaghi_avg(t_row / days(1.0))[0], 1 - np.exp(-rate * t_row)
        rule = 1 - (1 - u_v) * (1 - u_r)
        rows.append((f"{t_row:g}", f"{u_v:.4f}", f"{u_r:.4f}", f"{rule:.4f}", f"{got:.4f}", f"{got - rule:+.4f}"))
    table("Carrillo: degree of consolidation with vertical and radial flow",
          ["t [day]", "Uv (Terzaghi)", "Ur (Hansbo)", "product rule", "model", "difference"], rows)
    print(f"carrillo: max |model - closed-form product| = {err.max():.4f} at t = {t[err.argmax()]:.3f} day; "
          f"max |model - product of the model's own runs| = {np.abs(both[1][1:] - own).max():.4f}")
    fig, ax = plt.subplots(figsize=(7, 4.2))
    ax.plot(t, 1 - both[1][1:], color=MODEL, label="model, vertical and radial flow")
    ax.plot(t, 1 - product, color=REFERENCE, linestyle="--", label="Carrillo: 1 - (1 - Uv)(1 - Ur)")
    ax.plot(t, 1 - uv, color=DARK, linewidth=0.8, linestyle=":", label="Terzaghi, vertical only")
    ax.plot(t, 1 - ur, color="#868e96", linewidth=0.8, linestyle=":", label="Hansbo, radial only")
    ax.set_xlim(1e-2, t_end)
    ax.invert_yaxis()
    style(ax, "time [day]", "average degree of consolidation U [-]", logx=True)
    ax.legend()
    save(fig, "carrillo")


def double_drainage():
    """Documentation check: drained base against impervious base."""
    t_end = days(2.0)
    single = series_u(consolidation_case(t_end, load=uniform_load(1.0)))
    double = series_u(consolidation_case(t_end, load=uniform_load(1.0), bottom="drained"))
    exact_single = terzaghi_avg(single[0][1:] / days(1.0))
    exact_double = terzaghi_avg(4 * double[0][1:] / days(1.0))  # drainage length H/2
    print(f"\ndouble drainage: max |difference| single = {np.abs(single[1][1:] - exact_single).max():.4f}, "
          f"double = {np.abs(double[1][1:] - exact_double).max():.4f}")

    def time_to(series, target):
        t, u = series
        deg = 1 - u
        return float(np.interp(target, deg[1:], t[1:]))

    rows = []
    for target, tv_exact in [(0.5, 0.19635), (0.9, 0.84801)]:
        ts, td = time_to(single, target), time_to(double, target)
        rows.append((target, f"{tv_exact * HD**2 / CV:.1f}", f"{ts:.1f}", f"{tv_exact * (HD / 2)**2 / CV:.2f}",
                     f"{td:.2f}", f"{ts / td:.3f}"))
    table("Time to reach U, base impervious and base drained",
          ["U", "single, closed form [day]", "single, model [day]", "double, closed form [day]",
           "double, model [day]", "ratio of the model times"], rows)
    fig, ax = plt.subplots(figsize=(7, 4.2))
    ax.plot(single[0][1:], 1 - single[1][1:], color=MODEL, label="model, base impervious")
    ax.plot(single[0][1:], 1 - exact_single, color=REFERENCE, linestyle="--", label="Terzaghi, drainage length H")
    ax.plot(double[0][1:], 1 - double[1][1:], color=MODEL, linewidth=2.2, alpha=0.55, label="model, base drained")
    ax.plot(double[0][1:], 1 - exact_double, color=REFERENCE_2, linestyle="--",
            label="Terzaghi, drainage length H/2")
    ax.set_xlim(1e-1, t_end)
    ax.invert_yaxis()
    style(ax, "time [day]", "average degree of consolidation U [-]", logx=True)
    ax.legend()
    save(fig, "double_drainage")


# -------------------------------------------------------------------- creep

def creep():
    c, c_alpha, h = 0.01, 0.02, 1.0
    grid = (1e-3, 1.05, 1e9)
    cases = [
        ("creep, linear strain", "linear", soil("clay", 0.01, 0.1, c, 1e3, 1e3, gamma=15.0, ocr=1.0), c),
        ("creep, natural strain", "natural", soil("clay", 0.01, 0.1, c, 1e3, 1e3, gamma=15.0, ocr=1.0), c),
        ("nen_bjerrum_creep, linear strain", "linear",
         dict(name="clay", gamma_unsat=15.0, gamma_sat=15.0, rr=0.02, cr=0.25, c_alpha=c_alpha,
              kv=1e3, kh=1e3, ocr=1.0), c_alpha / np.log(10)),
    ]
    fig, ax = plt.subplots(figsize=(7, 4.2))
    rows = []
    styles = [dict(color=MODEL), dict(color=MODEL, linewidth=2.4, alpha=0.5), dict(color=DARK)]
    for (name, strain, s, c_nat), st in zip(cases, styles):
        res = iso.run(build([(s, h)], strain=strain, bottom="drained", dz=0.25, grid=grid, t_end=1000.0))
        eps = np.asarray(res.profile(0, 0)["eps"])
        exact = c_nat * np.log(1001.0)
        worst = eps[np.abs(eps - exact).argmax()]
        rows.append((name, len(eps), f"{exact:.5f}", f"{eps.min():.5f} to {eps.max():.5f}",
                     f"{100 * (worst / exact - 1):+.2f} %"))
        ts = res.timeseries(0)
        t, settle = np.asarray(ts["t"])[1:], np.asarray(ts["settlement"])[1:]
        # the strain is the same in every cell, so it follows from the settlement
        strain_t = settle / h if strain == "linear" else -np.log(1 - settle / h)
        ax.plot(t, strain_t, label=f"model: {name}", **st)
        curve = c_nat * np.log(1 + t)
        rel = np.abs(strain_t / curve - 1)
        print(f"{name}: max relative difference of the curve {100 * rel.max():.1f} % at t = {t[rel.argmax()]:.3g} day, "
              f"{100 * rel[t >= 1].max():.2f} % for t >= 1 day")
    t = np.logspace(-3, 3, 200)
    ax.plot(t, c * np.log(1 + t), color=REFERENCE, linestyle="--", label="c ln(1 + t/τ0), c = 0.01")
    ax.plot(t, c_alpha * np.log10(1 + t), color=REFERENCE_2, linestyle="--",
            label="Cα log10(1 + t/τ0), Cα = 0.02")
    table("creep and nen_bjerrum_creep: strain per cell at t = 1000 days",
          ["case", "cells", "closed form", "model, all cells", "largest difference"], rows)
    ax.invert_yaxis()
    style(ax, "time [day]", "strain [-]", logx=True)
    ax.legend(fontsize=8)
    save(fig, "creep")


# -------------------------------------------------------------- submergence

FILL = (18.0, 20.0)
DGAM = FILL[0] - FILL[1] + GAMMA_W
SUB_GRID = (0.01, 1.2, 100.0)


def submerged_fill_case(strain, q_fill, q_extra, submergence=True):
    a, se, hl = 0.1, 50.0, 10.0
    clay = soil("clay", a, 0.2, 0.0, 10.0, 10.0)
    loads = [uniform_load(q_fill, fill=FILL)]
    if q_extra:
        loads.append(uniform_load(q_extra))
    return build([(cap_soil(se), CAP), (clay, hl)], strain=strain, bottom="drained", dz=0.1, grid=SUB_GRID,
                 t_end=1000.0, loads=loads, submergence=submergence)


def compression(strain, q, a=0.1, se=50.0, hl=10.0):
    eps = a * np.log((se + q) / se)
    return hl * eps if strain == "linear" else hl * (1 - np.exp(-eps))


def submerged_fill_exact(strain, q_fill, q_extra):
    h_fill = q_fill / FILL[0]
    return fixed_point(lambda s: compression(strain, q_fill + q_extra - DGAM * min(s, h_fill)), 10.0)


def submerged_fill():
    rows = []
    for strain in ["linear", "natural"]:
        for q_fill, q_extra in [(90.0, 0.0), (9.0, 80.0)]:
            got = iso.run(submerged_fill_case(strain, q_fill, q_extra)).settlement[0, -1]
            exact = submerged_fill_exact(strain, q_fill, q_extra)
            dry = compression(strain, q_fill + q_extra)
            rows.append((strain, f"{q_fill:g}", f"{q_extra:g}", f"{dry:.4f}", f"{exact:.4f}", f"{got:.4f}",
                         f"{(got / exact - 1):+.1e}"))
    table("submerged_fill: final settlement [m]",
          ["strain", "fill [kPa]", "surcharge [kPa]", "without submergence", "closed form", "model",
           "relative difference"], rows)

    qs = np.arange(10.0, 181.0, 10.0)
    fig, ax = plt.subplots(figsize=(7, 4.2))
    worst = 0.0
    for strain, st in [("linear", dict(color=MODEL)), ("natural", dict(color=DARK))]:
        got = np.array([iso.run(submerged_fill_case(strain, q, 0.0)).settlement[0, -1] for q in qs])
        exact = np.array([submerged_fill_exact(strain, q, 0.0) for q in qs])
        dry = np.array([compression(strain, q) for q in qs])
        worst = max(worst, np.abs(got / exact - 1).max())
        ax.plot(qs, got, marker="o", markersize=3.5, label=f"model, {strain} strain", **st)
        ax.plot(qs, exact, color=REFERENCE, linestyle="--",
                label="closed form (fixed point)" if strain == "linear" else None)
        ax.plot(qs, dry, color="#adb5bd", linestyle=":",
                label="closed form without submergence" if strain == "linear" else None)
    print(f"submerged_fill sweep: max relative difference = {worst:.1e}")
    ax.invert_yaxis()
    style(ax, "fill load q [kPa] (fill of 18 kN/m³)", "final settlement [m]")
    ax.legend(fontsize=8)
    save(fig, "submerged_fill")


def submerged_crust():
    a, se, hl = 0.1, 50.0, 10.0
    # 1 m of crust above the water table; it weighs 50 kPa and is stiff
    crust = soil("crust", 1e-9, 0.2, 0.0, 10.0, 10.0, gamma=se)
    clay = soil("clay", a, 0.2, 0.0, 10.0, 10.0)

    def run(q, submergence=True):
        case = build([(crust, 1.0), (clay, hl)], strain="linear", bottom="drained", dz=0.1, grid=SUB_GRID,
                     t_end=1000.0, loads=[uniform_load(q)], submergence=submergence, phreatic=-1.0)
        return iso.run(case).settlement[0, -1]

    def exact(q):
        return fixed_point(lambda s: hl * a * np.log((se + q - GAMMA_W * min(s, 1.0)) / se), hl)

    got, ref = run(90.0), exact(90.0)
    table("submerged_crust: final settlement [m], q = 90 kPa",
          ["without submergence (model)", "closed form", "model", "relative difference"],
          [(f"{run(90.0, False):.4f}", f"{ref:.4f}", f"{got:.4f}", f"{got / ref - 1:+.1e}")])
    qs = np.arange(10.0, 181.0, 10.0)
    model = np.array([run(q) for q in qs])
    ref = np.array([exact(q) for q in qs])
    print(f"submerged_crust sweep: max relative difference = {np.abs(model / ref - 1).max():.1e}")
    fig, ax = plt.subplots(figsize=(7, 4.2))
    ax.plot(qs, model, color=MODEL, marker="o", markersize=3.5, label="model, linear strain")
    ax.plot(qs, ref, color=REFERENCE, linestyle="--", label="closed form (fixed point)")
    ax.plot(qs, hl * a * np.log((se + qs) / se), color="#adb5bd", linestyle=":", label="closed form without submergence")
    ax.invert_yaxis()
    style(ax, "load q [kPa]", "final settlement [m]")
    ax.legend(fontsize=8)
    save(fig, "submerged_crust")


# -------------------------------------------------------------------- loads

def stress_increase(points, xs, thickness, dz):
    """Vertical stress increase from a strip load, read back from the model:
    effective stress at the end of a drained, elastic run minus the initial
    effective stress. Returns (z0, dsig[ix, iz], largest remaining u)."""
    s = soil("sand", 1e-4, 1e-3, 0.0, 1e3, 1e3, gamma=20.0)
    case = build([(s, thickness)], strain="linear", bottom="drained", dz=dz, grid=(0.01, 1.5, 1e9), t_end=100.0,
                 times=[0.0, 100.0], loads=[dict(time=0.0, points=[list(p) for p in points])], xs=xs)
    res = iso.run(case)
    out, u_left = [], 0.0
    for ix in range(len(xs)):
        p0, p1 = res.profile(ix, 0), res.profile(ix, 1)
        out.append(np.asarray(p1["sig_eff"]) - np.asarray(p0["sig_eff"]))
        u_left = max(u_left, float(np.abs(np.asarray(p1["u"])).max()))
    return np.asarray(res.profile(0, 0)["z0"]), np.array(out), u_left


def strip_exact(x, z, half_width, q):
    """Uniform strip (Poulos & Davis 1974): q/pi * (alpha + sin(alpha) cos(alpha + 2 delta))."""
    t1, t2 = np.arctan((x + half_width) / z), np.arctan((x - half_width) / z)
    alpha = t1 - t2
    return q / np.pi * (alpha + np.sin(alpha) * np.cos(t1 + t2))


def flamant_numeric(points, x, z, n=200_000):
    """Midpoint integration of Flamant's line load over a polyline load."""
    px, pq = np.array([p[0] for p in points]), np.array([p[1] for p in points])
    a, b = px[0], px[-1]
    xi = a + (np.arange(n) + 0.5) * (b - a) / n
    q = np.interp(xi, px, pq)
    r = x - xi
    return float(np.sum(2 * q / np.pi * z**3 / (r * r + z * z) ** 2) * (b - a) / n)


def loads():
    # uniform_strip_centre: z = 0.2, 1, 5 under the centre of a 2 m strip of 100 kPa
    strip = [(-1.0, 100.0), (1.0, 100.0)]
    z, ds, u_left = stress_increase(strip, [0.0], 10.0, 0.4)
    rows = []
    for zt in [0.2, 1.0, 5.0]:
        i = int(np.abs(z - zt).argmin())
        alpha = 2 * np.arctan(1 / z[i])
        exact = 100 * (alpha + np.sin(alpha)) / np.pi
        rows.append((f"{z[i]:.1f}", f"{exact:.6f}", f"{ds[0, i]:.6f}", f"{ds[0, i] - exact:+.1e}"))
    table("uniform_strip_centre: stress under the centre of a 2 m strip of 100 kPa [kPa]",
          ["z [m]", "closed form", "model", "difference"], rows)
    print(f"largest excess pore pressure left at the end of the run: {u_left:.1e} kPa")

    xs = [0.0, 1.0, 2.0, 4.0]
    z, ds, _ = stress_increase(strip, xs, 10.0, 0.05)
    fig, ax = plt.subplots(figsize=(7, 4.2))
    worst = 0.0
    for i, x in enumerate(xs):
        exact = strip_exact(x, z, 1.0, 100.0)
        worst = max(worst, np.abs(ds[i] - exact).max())
        ax.plot(ds[i], z, color=MODEL, label="model" if i == 0 else None)
        ax.plot(exact, z, color=REFERENCE, linestyle="--", label="closed form" if i == 0 else None)
        k = int(np.abs(z - (0.45 + 0.9 * i)).argmin())
        ax.annotate(f"x = {x:g} m", (exact[k], z[k]), textcoords="offset points",
                    xytext=(5, -3) if i else (-50, 12), fontsize=9, color=DARK)
    print(f"uniform strip, x = {xs}, {len(z)} depths each: max |difference| = {worst:.1e} kPa")
    ax.invert_yaxis()
    style(ax, "vertical stress increase [kPa]", "depth z [m]")
    ax.legend(loc="lower right")
    save(fig, "strip_load")

    # trapezoid_numerical: the five points of the test, one cell centred on each depth
    trapezoid = [(-14.0, 0.0), (-5.0, 54.0), (5.0, 54.0), (14.0, 0.0)]
    rows = []
    for x, zt in [(0.0, 0.5), (7.0, 2.0), (14.0, 4.0), (25.0, 8.0), (-9.0, 1.0)]:
        zc, ds, _ = stress_increase(trapezoid, [x], 2 * zt, 2 * zt)
        num = flamant_numeric(trapezoid, x, zt)
        rows.append((f"{x:g}", f"{zc[0]:g}", f"{num:.5f}", f"{ds[0, 0]:.5f}", f"{ds[0, 0] - num:+.1e}"))
    table("trapezoid_numerical: stress under a trapezoidal load of 54 kPa [kPa]",
          ["x [m]", "z [m]", "numerical integration", "model", "difference"], rows)

    xs = [0.0, 7.0, 14.0, 25.0]
    z, ds, _ = stress_increase(trapezoid, xs, 20.0, 0.25)
    fig, ax = plt.subplots(figsize=(7, 4.2))
    worst = 0.0
    for i, x in enumerate(xs):
        num = np.array([flamant_numeric(trapezoid, x, zz, n=20_000) for zz in z])
        worst = max(worst, np.abs(ds[i] - num).max())
        ax.plot(ds[i], z, color=MODEL, label="model" if i == 0 else None)
        ax.plot(num, z, color=REFERENCE, linestyle="--", label="numerical integration of Flamant" if i == 0 else None)
        k = int(np.abs(z - (3.0 + 4.0 * i)).argmin())
        ax.annotate(f"x = {x:g} m", (num[k], z[k]), textcoords="offset points", xytext=(5, -3), fontsize=9, color=DARK)
    print(f"trapezoid, x = {xs}, {len(z)} depths each: max |difference| = {worst:.1e} kPa")
    ax.invert_yaxis()
    style(ax, "vertical stress increase [kPa]", "depth z [m]")
    ax.legend(loc="lower right")
    save(fig, "trapezoid_load")

    # limits
    rows = []
    for x, want in [(0.0, 54.0), (-9.5, 27.0)]:
        _, ds, _ = stress_increase(trapezoid, [x], 2e-3, 2e-3)
        rows.append((f"trapezoid, x = {x:g} m, z = 0.001 m", f"{want:g}", f"{ds[0, 0]:.5f}", "0.01"))
    zc, ds, _ = stress_increase([(-1e6, 10.0), (1e6, 10.0)], [3.0], 40.0, 40.0)
    rows.append((f"strip of 2e6 m, x = 3 m, z = {zc[0]:g} m", "10", f"{ds[0, 0]:.7f}", "0.001"))
    table("limits [kPa]", ["case", "expected", "model", "tolerance of the test"], rows)


def wide_load():
    """Documentation check next to wide_load_matches_1d: the settlement no
    longer changes when the strip is made wider."""

    def layer_soil(name, b, kv):
        return dict(name=name, gamma_unsat=15.0, gamma_sat=15.0, a=b / 10, b=b, c=b / 20, kv=kv, kh=kv, pop=10.0)

    rows, ref = [], None
    widths = [1e6, 1e5, 1e4, 1e3, 1e2, 2e1]
    for half in widths:
        case = dict(
            surface=[[-50.0, 0.0], [50.0, 0.0]], phreatic_level=-0.5,
            settings=dict(strain="natural", bottom="drained", dz=0.25, dt0=0.01, growth=1.15, dt_max=250.0),
            soil=[layer_soil("top", 0.3, 1e-3), layer_soil("bottom", 0.1, 1e-4)],
            layer=[dict(soil="top", base=[[-50.0, -1.0], [0.0, -3.0], [50.0, -1.0]]),
                   dict(soil="bottom", base=[[-50.0, -8.0], [50.0, -8.0]])],
            load=[dict(time=0.0, points=[[-half, 50.0], [half, 50.0]])],
            output=dict(xs=[10.0], times=[100.0, 3000.0]),
        )
        s = iso.run(case).settlement[0]
        ref = s if ref is None else ref
        rows.append((f"{half:g}", f"{s[0]:.5f}", f"{s[1]:.5f}", f"{s[1] / ref[1] - 1:+.1e}"))
    table("Strip width and settlement at x = 10 m [m]",
          ["half-width [m]", "t = 100 days", "t = 3000 days", "relative to 1e6 m, t = 3000"], rows)


# ------------------------------------------------------------ water balance

def water_balance():
    """Documentation check: settlement against the water that left through
    the drained surface, summed over the steps."""
    rows = []
    kv, h, dz = 1e-3, 5.0, 0.1
    for strain in ["linear", "natural"]:
        clay = soil("clay", 0.01, 0.1, 0.004, kv, kv, gamma=16.0, ocr=1.2)

        def case(times):
            return build([(clay, h)], strain=strain, bottom="impervious", dz=dz, grid=(0.01, 1.15, 250.0),
                         t_end=5000.0, times=times, loads=[uniform_load(40.0, t_end=30.0)])

        t = np.asarray(iso.run(case([5000.0])).timeseries(0)["t"])
        res = iso.run(case(t))  # a profile at every step; output times do not change the steps
        settle = np.asarray(res.timeseries(0)["settlement"])
        assert np.array_equal(np.asarray(res.timeseries(0)["t"]), t)
        out = 0.0
        for i in range(1, len(t)):
            p = res.profile(0, i)
            h_top = dz * (np.exp(-p["eps"][0]) if strain == "natural" else 1.0)
            out += (t[i] - t[i - 1]) * 2 * kv * p["u"][0] / (GAMMA_W * h_top)
        rows.append((strain, len(t) - 1, f"{settle[-1]:.6f}", f"{out:.6f}", f"{settle[-1] - out:+.1e}",
                     f"{res.u_avg[0, -1]:.3f}"))
    table("Water balance at t = 5000 days",
          ["strain", "steps", "settlement [m]", "outflow through the surface [m]", "difference [m]",
           "average u left [kPa]"], rows)


if __name__ == "__main__":
    print(f"cv = {CV:.5f} m2/day, Tv = 1 at {days(1.0):.1f} days")
    terzaghi()
    terzaghi_profile()
    olson_ramp()
    hansbo()
    creep()
    submerged_fill()
    submerged_crust()
    loads()
    wide_load()
    carrillo()
    double_drainage()
    water_balance()
