"""Figures of docs/theory/constitutive.md.

Run from the repository root:

    python3 docs/scripts/constitutive_figures.py

Needs numpy, matplotlib and isotache_settlement. Writes
docs/assets/figures/constitutive_isotaches.png and
docs/assets/figures/constitutive_creep_check.png, and prints the numbers of
the check table in the page.

Soil parameters are illustrative, not site data.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import isotache_settlement as iso

OUT = Path("docs/assets/figures")
MODEL, REF, GREY = "#0b7285", "#e8590c", "#868e96"
GAMMA_W = 9.81
WIDE = 5000.0  # half width of the load [m]: wide enough to be uniform


def case(strain, layers, loads=(), times=(1.0,), dz=0.25, grid=None):
    """Flat section, water table at the surface, drained at both ends."""
    settings = {"strain": strain, "bottom": "drained", "dz": dz}
    settings.update(grid or {})
    soils, sec_layers, base = [], [], 0.0
    for i, (thickness, soil) in enumerate(layers):
        base -= thickness
        name = f"soil{i}"
        soils.append({"name": name, "kv": 1e3, "kh": 1e3, **soil})
        sec_layers.append({"soil": name, "base": [[-100.0, base], [100.0, base]]})
    return {
        "surface": [[-100.0, 0.0], [100.0, 0.0]],
        "phreatic_level": 0.0,
        "settings": settings,
        "soil": soils,
        "layer": sec_layers,
        "load": [
            {"time": t0, "t_end": t1, "points": [[-WIDE, 0.0], [-WIDE + 1.0, q], [WIDE - 1.0, q], [WIDE, 0.0]]}
            for t0, t1, q in loads
        ],
        "output": {"xs": [0.0], "times": list(times)},
    }


def style(ax):
    ax.grid(True, color="#dee2e6", linewidth=0.6)
    ax.set_axisbelow(True)


def isotaches():
    """State path of one clay cell under a ramp load, on the isotache pattern."""
    a, b, c, ocr = 0.012, 0.12, 0.006, 1.5
    beta = (b - a) / c
    sand = {"gamma_unsat": 20.0, "gamma_sat": 20.0, "a": 1e-5, "b": 1e-4, "c": 0.0, "ocr": 1.0}
    clay = {"gamma_unsat": 15.0, "gamma_sat": 15.0, "a": a, "b": b, "c": c, "ocr": ocr}
    times = np.unique(np.concatenate([np.linspace(0.5, 100.0, 200), np.geomspace(100.0, 1e4, 60)]))
    grid = {"dt0": 1e-3, "growth": 1.05, "dt_max": 1e9}
    res = iso.run(case("natural", [(10.0, sand), (1.0, clay)], [(0.0, 100.0, 150.0)], times, dz=1.0, grid=grid))
    cell = [res.profile(0, it) for it in range(len(times))]
    se = np.array([p["sig_eff"][-1] for p in cell])
    eps = np.array([p["eps"][-1] for p in cell])
    se0 = 10.0 * (20.0 - GAMMA_W) + 0.5 * (15.0 - GAMMA_W)
    sigp0 = ocr * se0

    fig, ax = plt.subplots(figsize=(7.0, 4.2))
    s = np.geomspace(se0, 300.0, 100)
    for k, tau in enumerate([1.0, 10.0, 100.0, 1000.0, 1e4]):
        # isotache of intrinsic time tau: eps = a ln(s/s0) + (b - a) ln(s/sigp0) + c ln(tau/tau0)
        line = a * np.log(s / se0) + (b - a) * np.log(s / sigp0) + c * np.log(tau)
        ax.plot(s, line, "--", color=REF if k == 0 else GREY, linewidth=1.4 if k == 0 else 0.9,
                label="reference isotache, tau = tau0 = 1 day" if k == 0 else ("isotaches, tau = 10 ... 10 000 day" if k == 1 else None))
        ax.annotate(f"{tau:g} d", (s[-1], line[-1]), xytext=(4, 0), textcoords="offset points", va="center", fontsize=8,
                    color=REF if k == 0 else GREY)
    ax.plot(np.concatenate([[se0], se]), np.concatenate([[0.0], eps]), "-", color=MODEL, linewidth=2.0,
            label="model, one cell: 150 kPa in 100 days, then creep to 10 000 days")
    ax.axvline(sigp0, color="#adb5bd", linewidth=0.8, linestyle=":")
    ax.annotate("sigp0", (sigp0, 0.0), xytext=(3, -10), textcoords="offset points", fontsize=8, color="#495057")
    ax.set_xscale("log")
    ax.set_xlim(se0 * 0.95, 340.0)
    ax.set_ylim(0.145, -0.01)
    ax.set_xlabel("vertical effective stress sig_eff [kPa]")
    ax.set_ylabel("natural strain eps [-]")
    ax.set_xticks([110, 150, 200, 250, 300])
    ax.set_xticklabels(["110", "150", "200", "250", "300"])
    ax.minorticks_off()
    style(ax)
    ax.legend(loc="lower left", fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(OUT / "constitutive_isotaches.png", dpi=160, facecolor="white")
    plt.close(fig)


def creep_check():
    """Drained creep without load against eps = c ln(1 + OCR^-beta t/tau0)."""
    a, b, c, h = 0.01, 0.1, 0.01, 1.0
    beta = (b - a) / c
    fig, ax = plt.subplots(figsize=(7.0, 4.2))
    print("drained creep, linear strain, a = 0.01, b = 0.1, c = 0.01, default time grid")
    print("OCR   t [day]   model eps   closed form   difference")
    for k, ocr in enumerate([1.0, 1.2, 1.5]):
        soil = {"gamma_unsat": 15.0, "gamma_sat": 15.0, "a": a, "b": b, "c": c, "ocr": ocr}
        col = iso.column(case("linear", [(h, soil)], times=[1e4]), x=0.0)
        t = np.asarray(col.t)
        model = np.asarray(col.settlement) / h
        exact = c * np.log1p(ocr**-beta * t)
        ax.plot(t[1:], model[1:], "-", color=MODEL, linewidth=1.8, label="model" if k == 0 else None)
        ax.plot(t[1:], exact[1:], "--", color=REF, linewidth=1.3, label="closed form" if k == 0 else None)
        ax.annotate(f"OCR = {ocr:g}", (t[-1], model[-1]), xytext=(-4, -4), textcoords="offset points", ha="right",
                    va="bottom", fontsize=8)
        for tp in [1.0, 10.0, 100.0, 1000.0, 1e4]:
            m = float(np.interp(tp, t, model))
            e = c * np.log1p(ocr**-beta * tp)
            print(f"{ocr:<5g} {tp:<9g} {m:.5f}     {e:.5f}       {100 * (m / e - 1):+.2f} %")
    ax.set_xscale("log")
    ax.set_xlim(1e-2, 1e4)
    ax.invert_yaxis()
    ax.set_xlabel("time [day]")
    ax.set_ylabel("linear strain eps [-]")
    style(ax)
    ax.legend(loc="lower left", fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(OUT / "constitutive_creep_check.png", dpi=160, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    isotaches()
    creep_check()
