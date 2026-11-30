"""Deformed cross-section of the reclamation example at the output times.

Run from the repository root:

    cargo run --release -- run examples/reclamation/case.toml -o out/reclamation
    python3 examples/reclamation/plot.py [out/reclamation]

Needs numpy and matplotlib. Reads the profile files written by `isotache
run`, writes examples/reclamation/deformed.png and prints the numbers
quoted in the README. The fill is a load in the model: its top is drawn as
the level as placed minus the settlement of the seabed below it.
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

DOCS = Path(__file__).resolve().parents[2] / "docs" / "assets" / "figures"

from make_case import HERE, SEABED, STAGES, TIMES, WATER, XS, top

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else "out/reclamation")

def fmt(v): return f"{v:g}"
LAYER_Z0 = [0.0, 4.0, 12.0]                     # depths of the interfaces below the seabed
labels = ["End of lift 1 (fill to -1 m CD)", "End of lift 3 (fill to +5 m CD), drains in since day 120",
          "End of lift 4 (fill to +7 m CD)", "30 years"]
fig, axes = plt.subplots(4, 1, figsize=(12, 13.5), sharex=True, constrained_layout=True)
xf = np.linspace(-80, 80, 641)
surf = np.genfromtxt(OUT / "settlement.csv", delimiter=",", skip_header=1)[:, 1:]
for ax, t, lab in zip(axes, TIMES, labels):
    X, Y, U, iface = [], [], [], []
    for x in XS:
        p = np.genfromtxt(OUT / f"profile_x{fmt(x)}_t{fmt(t)}.csv", delimiter=",", names=True)
        z0 = np.r_[0.0, p["z0_m"], 12.0]
        d = np.r_[np.nan, p["depth_m"], 12.0]
        d[0] = surf[list(XS).index(x), list(TIMES).index(t)]   # settlement of the surface
        u = np.r_[0.0, p["u_kPa"], 0.0]
        X.append(np.full(z0.size, x)); Y.append(SEABED - d); U.append(u)
        iface.append(SEABED - np.interp(LAYER_Z0, z0, d))
    X, Y, U, iface = map(np.array, (X, Y, U, iface))
    pc = ax.pcolormesh(X, Y, U, shading="gouraud", cmap="YlGnBu", vmin=0, vmax=120, rasterized=True)
    ax.fill_between(XS, -19.5, -17, color="#d9c9a3"); ax.text(-78, -18.7, "dense sand", fontsize=8)
    # fill: design top of the lifts placed so far, lowered by the settlement
    s = np.interp(xf, XS, SEABED - iface[:, 0])
    done = [l for l, t0, t1 in STAGES if t1 <= t]
    base = SEABED - s
    for lvl in done:
        ax.fill_between(xf, base, np.maximum(top(lvl, xf) - s, base), color="#e8c56a", ec="#8a6d1c", lw=0.5)
        base = np.maximum(top(lvl, xf) - s, base)
    ax.plot(xf, top(done[-1], xf), "k--", lw=0.8, label="as placed (no settlement)")
    for k, z in enumerate(LAYER_Z0[:2]):
        ax.axhline(SEABED - z, color="k", ls=":", lw=0.8, label="original seabed and layer boundary" if k == 0 else None)
        ax.plot(XS, iface[:, k], "k", lw=1.2, label="deformed seabed and layer boundary" if k == 0 else None)
    ax.axhline(-17, color="k", lw=1.2)
    ax.plot(xf, np.where(base < WATER, WATER, np.nan), color="#2b6cb0", lw=1)
    ax.text(-79, WATER + 0.3, "water +1 m CD", color="#2b6cb0", fontsize=8)
    if t >= 120:
        xd = np.arange(-34.8, 34.81, 1.2)          # real spacing
        ax.vlines(xd, -17, np.interp(xd, xf, SEABED - s), color="#c2410c", lw=0.7,
                  label="vertical drain (PVD), 1.2 m spacing")
        ax.annotate("", (-35, 7.6), (35, 7.6), arrowprops=dict(arrowstyle="<->", color="#c2410c", lw=1))
        ax.text(0, 7.75, "drain zone", color="#c2410c", ha="center", va="bottom", fontsize=8)
    i0 = np.argmin(abs(XS))
    print(f"t = {t:g} d: settlement at x = 0 {SEABED - iface[i0, 0]:.2f} m, top of fill "
          f"{done[-1] - (SEABED - iface[i0, 0]):+.2f} m CD, largest excess pore pressure {U.max():.0f} kPa")
    ax.set_title(f"t = {t:g} days: {lab}.  Settlement at centre {SEABED - iface[i0, 0]:.2f} m, "
                 f"top of fill at {done[-1] - (SEABED - iface[i0, 0]):+.2f} m CD", loc="left", fontsize=10)
    ax.set_ylabel("elevation [m CD]"); ax.set_ylim(-19.5, 9.5); ax.set_xlim(-80, 80); ax.set_aspect(2)
h, l = axes[1].get_legend_handles_labels()
axes[0].legend(h, l, loc="upper right", fontsize=8, ncol=2, frameon=False)
axes[-1].set_xlabel("x [m]   (vertical scale 2x)")
fig.colorbar(pc, ax=axes, shrink=0.4, pad=0.01, label="excess pore pressure [kPa]")
fig.suptitle("Staged sand bund on soft marine clay, seabed -5 m CD: deformed geometry (isotache1d, illustrative parameters)", fontsize=12)
for path in (HERE / "deformed.png", DOCS / "example_reclamation_deformed.png"):  # the second is the copy of the documentation site
    fig.savefig(path, dpi=120)
