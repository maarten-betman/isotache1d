"""Figures of the Monte Carlo guide: fan chart and trough with a band.

Run from the repository root (takes about 15 seconds):

    python3 docs/scripts/guide_montecarlo.py

Writes docs/assets/figures/guide_montecarlo_fan.png and
docs/assets/figures/guide_montecarlo_trough.png.

The case is `examples/embankment.toml` with its own `variation` tables and
`[monte_carlo]` settings (200 realisations, seed 1). Only the output times
are replaced by a dense series, which does not change the time grid of the
calculation.
"""
import tomllib
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import isotache_settlement as iso

CASE = Path("examples/embankment.toml")
OUT = Path("docs/assets/figures")
MODEL = "#0b7285"
DARK = "#343a40"


def style(ax):
    ax.set_facecolor("white")
    ax.grid(True, which="major", color="#dee2e6", linewidth=0.8)
    ax.grid(True, which="minor", color="#f1f3f5", linewidth=0.5)
    ax.set_axisbelow(True)
    ax.invert_yaxis()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    with open(CASE, "rb") as f:
        case = tomllib.load(f)
    # 49 output times from 1 to 10 000 days; 10 000 is the last one
    times = np.logspace(0.0, 4.0, 49)
    times[-1] = 10000.0
    # the second load stage starts at 90 days: sample the kink exactly
    times = np.sort(np.append(times, 90.0))
    case["output"]["times"] = times.tolist()

    mc = iso.monte_carlo(case)
    mean_run = iso.run(case)
    ix = int(np.argmin(np.abs(mc.xs)))

    fig, ax = plt.subplots(figsize=(7, 4.2))
    ax.fill_between(mc.times, mc.p5[ix], mc.p95[ix], color=MODEL, alpha=0.22, linewidth=0, label="P5 to P95")
    ax.plot(mc.times, mc.p5[ix], color=MODEL, linewidth=0.8)
    ax.plot(mc.times, mc.p95[ix], color=MODEL, linewidth=0.8)
    ax.plot(mc.times, mc.p50[ix], color=MODEL, linewidth=1.8, label="P50 (median)")
    ax.plot(mean_run.times, mean_run.settlement[ix], color=DARK, linewidth=1.0, linestyle=":", label="one run with the mean parameters")
    ax.axvline(90.0, color="#868e96", linewidth=0.8, linestyle=":")
    ax.set_xscale("log")
    ax.set_xlim(1.0, 10000.0)
    ax.set_xlabel("time [day]")
    ax.set_ylabel("settlement [m]")
    ax.set_title(f"Example case, x = 0 m: {mc.realisations} realisations, seed 1", fontsize=10)
    style(ax)
    ax.legend(loc="lower left", frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "guide_montecarlo_fan.png", dpi=160, facecolor="white")
    plt.close(fig)

    it = len(mc.times) - 1
    fig, ax = plt.subplots(figsize=(7, 4.2))
    ax.fill_between(mc.xs, mc.p5[:, it], mc.p95[:, it], color=MODEL, alpha=0.22, linewidth=0, label="P5 to P95")
    ax.plot(mc.xs, mc.p5[:, it], color=MODEL, linewidth=0.8)
    ax.plot(mc.xs, mc.p95[:, it], color=MODEL, linewidth=0.8)
    ax.plot(mc.xs, mc.p50[:, it], color=MODEL, linewidth=1.8, marker="o", markersize=3, label="P50 (median)")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("settlement [m]")
    ax.set_title(f"Example case: settlement trough at {mc.times[it]:g} days, {mc.realisations} realisations", fontsize=10)
    style(ax)
    ax.legend(loc="lower left", frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "guide_montecarlo_trough.png", dpi=160, facecolor="white")
    plt.close(fig)

    print(f"x = {mc.xs[ix]:g} m, {mc.realisations} realisations, {mc.clamped} clamped")
    for t in (10.0, 100.0, 1000.0, 10000.0):
        j = int(np.argmin(np.abs(mc.times - t)))
        print(
            f"t = {mc.times[j]:7.0f} d: P5 {mc.p5[ix, j]:.3f}  P50 {mc.p50[ix, j]:.3f}  P95 {mc.p95[ix, j]:.3f}"
            f"  mean parameters {mean_run.settlement[ix, j]:.3f} m"
        )


if __name__ == "__main__":
    main()
