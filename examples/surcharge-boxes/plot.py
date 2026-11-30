"""Figures of the work box example.

Run from the repository root:

    cargo run --release -- run examples/surcharge-boxes/case.toml -o out/surcharge-boxes
    python3 examples/surcharge-boxes/plot.py [out/surcharge-boxes]

Needs numpy and matplotlib. Reads the files written by `isotache run`,
writes deformed.png and slope.png next to this script and prints the
numbers quoted in the README. The cap and the surcharge are loads in the
model: their tops are drawn as the level as placed minus the settlement of
the seabed.
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

DOCS = Path(__file__).resolve().parents[2] / "docs" / "assets" / "figures"

from make_case import (BOX, BOXES, CAP, CLAY, HERE, PLATFORM, SEABED, T_CAP, T_DRAINS, TIMES, WATER, X_MAX, X_MIN, XS,
                       surcharge_height)

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else "out/surcharge-boxes")
SAND, DRAIN, BLUE = "#e8c56a", "#c2410c", "#2b6cb0"
BASE = SEABED - CLAY
# verticals of the time curves: (x, label, colour, line style); the same colours mark them in the cross-sections
VERTS = [(25.0, "x = 25 m, centre of box A", "#083344", "-"),
         (44.0, "x = 44 m, in A, under the slope of B", "#1098ad", "-"),
         (50.0, "x = 50 m, boundary of A and B", "#c2255c", "-"),
         (56.0, "x = 56 m, in B, under the slope of A", "#e8590c", "-"),
         (75.0, "x = 75 m, centre of box B", "#868e96", "-"),
         (100.0, "x = 100 m, boundary of B and C", "#c2255c", "--"),
         (125.0, "x = 125 m, centre of box C", "#083344", "--")]


def fmt(v):
    return f"{v:g}"


def deformed():
    labels = ["cap placed, drains in for 30 days, before the surcharge on A", "end of the surcharge on A",
              "surcharge moved from A to B", "surcharge moved from B to C", "270 days after the removal from C"]
    surf = np.genfromtxt(OUT / "settlement.csv", delimiter=",", skip_header=1)[:, 1:]
    xf = np.linspace(X_MIN, X_MAX, 1151)
    fig, axes = plt.subplots(len(TIMES), 1, figsize=(12, 13.5), sharex=True, layout="constrained")
    for it, (ax, t, label) in enumerate(zip(axes, TIMES, labels)):
        X, Y, U = [], [], []
        for ix, x in enumerate(XS):
            p = np.genfromtxt(OUT / f"profile_x{fmt(x)}_t{fmt(t)}.csv", delimiter=",", names=True)
            d = np.r_[surf[ix, it], p["depth_m"], CLAY]
            X.append(np.full(d.size, x)); Y.append(SEABED - d); U.append(np.r_[0.0, p["u_kPa"], 0.0])
        X, Y, U = map(np.array, (X, Y, U))
        pc = ax.pcolormesh(X, Y, U, shading="gouraud", cmap="YlGnBu", vmin=0, vmax=70, rasterized=True)
        ax.fill_between(XS, BASE - 2, BASE, color="#d9c9a3")
        s = np.interp(xf, XS, surf[:, it])
        ax.fill_between(xf, SEABED - s, PLATFORM - s, color=SAND, alpha=0.6, ec="#8a6d1c", lw=0.5)      # cap
        h = surcharge_height(t, xf)
        ax.fill_between(xf, PLATFORM - s, PLATFORM - s + h, where=h > 0, color=SAND, ec="#8a6d1c", lw=0.5)
        ax.plot(xf, PLATFORM + h, "k--", lw=0.8, label="top of fill as placed (no settlement)")
        ax.axhline(SEABED, color="k", ls=":", lw=0.8, label="original seabed")
        ax.plot(xf, SEABED - s, "k", lw=1.2, label="deformed seabed")
        ax.axhline(BASE, color="k", lw=1.2)
        xd = np.arange(X_MIN + 0.5, X_MAX, 1.0)
        ax.vlines(xd, BASE, np.interp(xd, xf, SEABED - s), color=DRAIN, lw=0.35, alpha=0.6,
                  label="vertical drain (PVD), 1.0 m spacing")
        for k, (xv, _, col, ls) in enumerate(VERTS):                                     # verticals of slope.png
            top = PLATFORM - np.interp(xv, xf, s) + surcharge_height(t, xv)
            ax.plot([xv, xv], [BASE, top + 1.0], color=col, lw=1.6, ls=ls, label="verticals of the time curves" if k == 0 else None)
            ax.plot(xv, top + 1.0, "v", color=col, ms=5)
        ax.axhline(WATER, color=BLUE, lw=0.9, ls="-.", label="water level 0 m CD")
        for name, x0, *_ in BOXES:
            for xb in (x0, x0 + BOX):
                ax.plot([xb, xb], [7.2, 8.6], color="#555", lw=0.8)
            ax.text(x0 + BOX / 2, 7.9, f"box {name}", ha="center", va="center", fontsize=9, color="#333")
        i = int(np.argmax(U.max(axis=1)))
        print(f"t = {t:g} d: largest excess pore pressure {U.max():.0f} kPa at x = {XS[i]:g} m; "
              f"settlement {surf[:, it].min():.2f} to {surf[:, it].max():.2f} m")
        ax.set_title(f"t = {t:g} days: {label}", loc="left", fontsize=10)
        ax.set_ylabel("elevation [m CD]"); ax.set_ylim(BASE - 2, 9); ax.set_xlim(X_MIN, X_MAX); ax.set_aspect(2)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside lower center", fontsize=8.5, ncol=6, frameon=False)
    axes[-1].set_xlabel("x [m]   (vertical scale 2x)")
    fig.colorbar(pc, ax=axes, shrink=0.35, pad=0.01, label="excess pore pressure [kPa]")
    fig.suptitle("Sand cap and a surcharge that moves from box to box: deformed geometry "
                 "(isotache1d, illustrative parameters)", fontsize=12)
    for path in (HERE / "deformed.png", DOCS / "example_surcharge_boxes_deformed.png"):  # the second is the copy of the documentation site
        fig.savefig(path, dpi=120)


def slope():
    """Surcharge, largest excess pore pressure and settlement against time across the boundaries of the boxes."""
    fig, (a1, a2, a3) = plt.subplots(3, 1, figsize=(10, 10.5), sharex=True, layout="constrained",
                                     gridspec_kw={"height_ratios": [1, 2, 2]})
    t_end = TIMES[-1]
    tt = np.linspace(0, t_end, 2 * int(t_end) + 1)
    for x, label, col, ls in VERTS:
        ts = np.genfromtxt(OUT / f"timeseries_x{fmt(x)}.csv", delimiter=",", names=True)
        h = surcharge_height(tt, x)
        a1.plot(tt, h, color=col, lw=1.6, ls=ls)
        a2.plot(ts["t_day"], ts["u_max_kPa"], color=col, lw=1.6, ls=ls, label=label)
        a3.plot(ts["t_day"], ts["settlement_m"], color=col, lw=1.6, ls=ls)
        t_s = [BOXES[0][2]] + [bx[4] for bx in BOXES] + [t_end]
        s = np.interp(t_s, ts["t_day"], ts["settlement_m"])
        u = np.interp(t_s, ts["t_day"], ts["u_max_kPa"])
        m = ts["t_day"] > T_DRAINS
        k = np.flatnonzero(m)[ts["u_max_kPa"][m].argmax()]
        print(f"x = {x:g} m: {np.sum(h) * (tt[1] - tt[0]):.0f} m day of surcharge; settlement "
              + ", ".join(f"{v:.2f} m at {tv:g} d" for v, tv in zip(s, t_s))
              + f"; largest u_max after the drains {ts['u_max_kPa'][k]:.0f} kPa at {ts['t_day'][k]:.0f} d; u_max "
              + ", ".join(f"{v:.0f} kPa at {tv:g} d" for v, tv in zip(u[1:4], t_s[1:4]))
              + f"; smallest u_max {ts['u_max_kPa'].min():.0f} kPa")
    for ax in (a1, a2, a3):
        ax.grid(True, color="#dee2e6", lw=0.8); ax.set_axisbelow(True)
        ax.axvspan(*T_CAP, color="#adb5bd", alpha=0.3, lw=0)
        ax.axvline(T_DRAINS, color=DRAIN, lw=1, ls="--")
        for _, _, p0, p1, r0, r1 in BOXES:
            ax.axvspan(p0, p1, color="#adb5bd", alpha=0.3, lw=0); ax.axvspan(r0, r1, color="#adb5bd", alpha=0.3, lw=0)
    a1.text(np.mean(T_CAP), 4.3, "cap", ha="center", fontsize=8, color="#495057")
    a1.text(T_DRAINS + 3, 4.3, "drains", fontsize=8, color=DRAIN)
    for name, _, p0, p1, r0, r1 in BOXES:
        a1.text((p1 + r0) / 2, 4.3, f"surcharge on {name}", ha="center", fontsize=8, color="#495057")
    a1.set_ylabel("surcharge height [m]"); a1.set_ylim(0, 4.9)
    a2.set_ylabel("largest excess pore pressure\nin the vertical [kPa]"); a2.legend(fontsize=8.5, frameon=False, loc="upper right")
    a3.set_ylabel("settlement of the seabed [m]"); a3.invert_yaxis()
    a3.set_xlabel("time [day]"); a3.set_xlim(0, t_end)
    fig.suptitle("Across the boundaries of the boxes", fontsize=12)
    for path in (HERE / "slope.png", DOCS / "example_surcharge_boxes_slope.png"):  # the second is the copy of the documentation site
        fig.savefig(path, dpi=120)


if __name__ == "__main__":
    deformed()
    slope()
