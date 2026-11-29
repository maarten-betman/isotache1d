"""Figures of the work box example.

Run from the repository root:

    cargo run --release -- run examples/surcharge-boxes/case.toml -o out/surcharge-boxes
    python3 examples/surcharge-boxes/plot.py [out/surcharge-boxes]

Needs numpy and matplotlib. Reads the files written by `isotache run`,
writes deformed.png and slope.png next to this script and prints the
numbers quoted in the README. The surcharge is a load in the model: its
top is drawn as the level as placed minus the settlement of the platform.
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from make_case import BOX, BOXES, CAP, CLAY, HERE, PLATFORM, TIMES, WATER, X_MAX, X_MIN, XS, height

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else "out/surcharge-boxes")
SAND, DRAIN, BLUE = "#e8c56a", "#c2410c", "#2b6cb0"
BASE = PLATFORM - CAP - CLAY


def fmt(v):
    return f"{v:g}"


def placed(t):
    """Number of boxes whose surcharge is complete at time t."""
    return sum(t1 <= t for _, _, _, t1 in BOXES)


def deformed():
    panels = [(120.0, "A surcharged for 75 days, before B"), (135.0, "B placed against the slope of A"),
              (225.0, "C placed against the slope of B"), (730.0, "2 years")]
    surf = np.genfromtxt(OUT / "settlement.csv", delimiter=",", skip_header=1)[:, 1:]
    interfaces = [0.0, CAP, CAP + CLAY]
    xf = np.linspace(X_MIN, X_MAX, 1151)
    fig, axes = plt.subplots(len(panels), 1, figsize=(12, 11.5), sharex=True, constrained_layout=True)
    for ax, (t, label) in zip(axes, panels):
        it = TIMES.index(t)
        X, Y, U, iface = [], [], [], []
        for ix, x in enumerate(XS):
            p = np.genfromtxt(OUT / f"profile_x{fmt(x)}_t{fmt(t)}.csv", delimiter=",", names=True)
            z0 = np.r_[0.0, p["z0_m"], CAP + CLAY]
            d = np.r_[surf[ix, it], p["depth_m"], CAP + CLAY]
            X.append(np.full(z0.size, x)); Y.append(PLATFORM - d); U.append(np.r_[0.0, p["u_kPa"], 0.0])
            iface.append(PLATFORM - np.interp(interfaces, z0, d))
        X, Y, U, iface = map(np.array, (X, Y, U, iface))
        pc = ax.pcolormesh(X, Y, U, shading="gouraud", cmap="YlGnBu", vmin=0, vmax=70, rasterized=True)
        ax.fill_between(XS, iface[:, 1], iface[:, 0], color=SAND, alpha=0.55, lw=0)       # sand cap
        ax.fill_between(XS, BASE - 2, BASE, color="#d9c9a3")
        s = np.interp(xf, XS, PLATFORM - iface[:, 0])
        n = placed(t)
        for k in range(1, n + 1):                                                         # surcharges
            ax.fill_between(xf, PLATFORM - s + height(k - 1, xf), PLATFORM - s + height(k, xf),
                            color=SAND, ec="#8a6d1c", lw=0.5)
        ax.plot(xf, PLATFORM + height(n, xf), "k--", lw=0.8, label="as placed (no settlement)")
        for k in (0, 1):
            ax.axhline(PLATFORM - interfaces[k], color="k", ls=":", lw=0.8,
                       label="original platform and top of clay" if k == 0 else None)
            ax.plot(XS, iface[:, k], "k", lw=1.2, label="deformed platform and top of clay" if k == 0 else None)
        ax.axhline(BASE, color="k", lw=1.2)
        xd = np.arange(X_MIN + 0.4, X_MAX, 1.2)
        ax.vlines(xd, BASE, np.interp(xd, xf, PLATFORM - s), color=DRAIN, lw=0.35, alpha=0.6,
                  label="vertical drain (PVD), 1.2 m spacing")
        ax.axhline(WATER, color=BLUE, lw=0.8, ls="-.", label="water level 0 m CD")
        for name, x0, _, _ in BOXES:
            for xb in (x0, x0 + BOX):
                ax.plot([xb, xb], [7.2, 8.6], color="#555", lw=0.8)
            ax.text(x0 + BOX / 2, 7.9, f"box {name}", ha="center", va="center", fontsize=9, color="#333")
        i = int(np.argmax(U.max(axis=1)))
        print(f"t = {t:g} d: largest excess pore pressure {U.max():.0f} kPa at x = {XS[i]:g} m")
        ax.set_title(f"t = {t:g} days: {label}", loc="left", fontsize=10)
        ax.set_ylabel("elevation [m CD]"); ax.set_ylim(BASE - 2, 9); ax.set_xlim(X_MIN, X_MAX); ax.set_aspect(2)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside lower center", fontsize=8.5, ncol=5, frameon=False)
    axes[-1].set_xlabel("x [m]   (vertical scale 2x)")
    fig.colorbar(pc, ax=axes, shrink=0.4, pad=0.01, label="excess pore pressure [kPa]")
    fig.suptitle("Work boxes surcharged one after the other: deformed geometry (isotache1d, illustrative parameters)", fontsize=12)
    fig.savefig(HERE / "deformed.png", dpi=120)


def slope():
    """Settlement and largest excess pore pressure against time, from box A across its slope into box B."""
    verts = [(25.0, "x = 25 m, centre of box A", "#083344"), (50.0, "x = 50 m, boundary A/B, crest of A", "#0b7285"),
             (56.0, "x = 56 m, middle of the slope of A", "#e8590c"), (62.0, "x = 62 m, toe of the slope of A", "#f59f00"),
             (75.0, "x = 75 m, centre of box B", "#868e96")]
    fig, (a1, a2, a3) = plt.subplots(3, 1, figsize=(10, 10), sharex=True, constrained_layout=True,
                                     gridspec_kw={"height_ratios": [1, 2, 2]})
    tt = np.linspace(0, 730, 1461)
    for x, label, col in verts:
        ts = np.genfromtxt(OUT / f"timeseries_x{fmt(x)}.csv", delimiter=",", names=True)
        h = sum((height(n, x) - height(n - 1, x)) * np.clip((tt - t0) / (t1 - t0), 0, 1)
                for n, (_, _, t0, t1) in enumerate(BOXES, start=1))
        a1.plot(tt, h, color=col, lw=1.6)
        a2.plot(ts["t_day"], ts["u_max_kPa"], color=col, lw=1.6, label=label)
        a3.plot(ts["t_day"], ts["settlement_m"], color=col, lw=1.6)
        s = np.interp([120, 210, 730], ts["t_day"], ts["settlement_m"])
        print(f"x = {x:g} m: surcharge {height(1, x):.1f} m with A, {height(2, x):.1f} m with A and B; "
              f"settlement {s[0]:.2f} m at 120 d, {s[1]:.2f} m at 210 d, {s[2]:.2f} m at 730 d; "
              f"largest u_max {ts['u_max_kPa'].max():.0f} kPa at {ts['t_day'][ts['u_max_kPa'].argmax()]:.0f} d")
    for ax in (a1, a2, a3):
        ax.grid(True, color="#dee2e6", lw=0.8); ax.set_axisbelow(True)
        for name, _, t0, t1 in BOXES:
            ax.axvspan(t0, t1, color="#adb5bd", alpha=0.3, lw=0)
    for name, _, t0, t1 in BOXES:
        a1.text((t0 + t1) / 2, 4.25, f"{name} placed", ha="center", fontsize=8, color="#495057")
    a1.set_ylabel("surcharge height [m]"); a1.set_ylim(0, 4.8)
    a2.set_ylabel("largest excess pore pressure\nin the vertical [kPa]"); a2.legend(fontsize=8.5, frameon=False)
    a3.set_ylabel("settlement of the platform [m]"); a3.invert_yaxis()
    a3.set_xlabel("time [day]"); a3.set_xlim(0, 730)
    fig.suptitle("Under the slope of surcharge A, which lies in box B", fontsize=12)
    fig.savefig(HERE / "slope.png", dpi=120)


if __name__ == "__main__":
    deformed()
    slope()
