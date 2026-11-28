"""Figures of the home page: the example case `examples/embankment.toml`.

Run from the repository root:

    python3 docs/scripts/index_example.py

Writes docs/assets/figures/index_settlement_time.png and
docs/assets/figures/index_trough.png.
"""
import tomllib
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import isotache_settlement as iso

CASE = Path("examples/embankment.toml")
OUT = Path("docs/assets/figures")
# all lines are model results: one colour family, solid lines
SHADES = ["#0b7285", "#3bc9db", "#083344", "#74c0fc"]


def style(ax):
    ax.set_facecolor("white")
    ax.grid(True, which="major", color="#dee2e6", linewidth=0.8)
    ax.grid(True, which="minor", color="#f1f3f5", linewidth=0.5)
    ax.set_axisbelow(True)
    ax.invert_yaxis()


def settlement_against_time():
    with open(CASE, "rb") as f:
        case = tomllib.load(f)
    xs = [-10.0, 0.0, 10.0]
    case["output"]["xs"] = xs
    res = iso.run(case)

    fig, ax = plt.subplots(figsize=(7, 4.2))
    labels = ["x = -10 m (left slope)", "x = 0 m (centre line)", "x = 10 m (right slope)"]
    for ix, (label, colour) in enumerate(zip(labels, SHADES)):
        series = res.timeseries(ix)
        # the first record is t = 0, which a log axis cannot show
        ax.plot(series["t"][1:], series["settlement"][1:], color=colour, linewidth=1.8, label=label)
    ax.axvline(90.0, color="#868e96", linewidth=0.8, linestyle=":")
    ax.annotate("stage 2\nat 90 days", xy=(90.0, 0.05), xytext=(110.0, 0.05), va="top", fontsize=8, color="#495057")
    ax.set_xscale("log")
    ax.set_xlim(0.01, 10000.0)
    ax.set_xlabel("time [day]")
    ax.set_ylabel("settlement [m]")
    ax.set_title("Example case: settlement against time", fontsize=10)
    style(ax)
    ax.legend(loc="lower left", frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "index_settlement_time.png", dpi=160, facecolor="white")
    plt.close(fig)
    for ix, x in enumerate(xs):
        print(f"x = {x:6.1f} m: settlement at {res.times[-1]:g} days = {res.settlement[ix, -1]:.3f} m")


def trough():
    res = iso.run(CASE)
    fig, ax = plt.subplots(figsize=(7, 4.2))
    for it, (t, colour) in enumerate(zip(res.times, SHADES)):
        ax.plot(res.xs, res.settlement[:, it], color=colour, linewidth=1.8, marker="o", markersize=3, label=f"{t:g} days")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("settlement [m]")
    ax.set_title("Example case: settlement trough at the output times", fontsize=10)
    style(ax)
    ax.legend(loc="lower left", frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "index_trough.png", dpi=160, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    settlement_against_time()
    trough()
