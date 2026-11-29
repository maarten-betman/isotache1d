"""Figure and numbers of docs/theory/strength.md.

Run from the repository root:

    python3 docs/scripts/strength_figures.py

Needs numpy, matplotlib and isotache_settlement. Writes
docs/assets/figures/strength_profiles.png and prints the numbers of the
tables in the page.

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
WIDE = 5000.0  # half width of the load [m]: wide enough to be uniform
S, M = 0.25, 0.8
# (start, end, load) of the stages [day, day, kPa]: two lifts, then part of
# the second lift is taken away again
STAGES = [(0.0, 20.0, 30.0), (300.0, 320.0, 30.0), (1000.0, 1010.0, -20.0)]
TIMES = [0.0, 300.0, 1000.0, 3000.0, 30000.0]
LABELS = ["start", "day 300: before lift 2", "day 1000: before unloading", "day 3000", "day 30 000"]


def case(yield_stress, times=TIMES):
    """8 m of clay, water table at the surface, drained at both ends."""
    clay = {
        "name": "clay",
        "gamma_unsat": 15.0,
        "gamma_sat": 15.0,
        "a": 0.02,
        "b": 0.2,
        "c": 0.008,
        "kv": 5e-3,
        "kh": 5e-3,
        "pop": 10.0,
        "shansep": {"s": S, "m": M},
    }
    return {
        "surface": [[-100.0, 0.0], [100.0, 0.0]],
        "phreatic_level": 0.0,
        "settings": {"strain": "natural", "bottom": "drained", "dz": 0.1, "yield_stress": yield_stress},
        "soil": [clay],
        "layer": [{"soil": "clay", "base": [[-100.0, -8.0], [100.0, -8.0]]}],
        "load": [
            {"time": t0, "t_end": t1, "points": [[-WIDE, 0.0], [-WIDE + 1.0, q], [WIDE - 1.0, q], [WIDE, 0.0]]}
            for t0, t1, q in STAGES
        ],
        "output": {"xs": [0.0], "times": list(times)},
    }


def style(ax):
    ax.grid(True, color="#dee2e6", linewidth=0.6)
    ax.set_axisbelow(True)


def main():
    res = {rule: iso.run(case(rule)) for rule in ("max-stress", "isotache")}
    np.testing.assert_array_equal(res["max-stress"].settlement, res["isotache"].settlement)
    prof = {rule: [r.profile(0, it) for it in range(len(TIMES))] for rule, r in res.items()}

    # the output is the formula on the stress state of the same profile, up
    # to the linear interpolation between two time steps
    apart = 0.0
    for p in prof["max-stress"]:
        formula = S * p["sig_eff"] ** (1 - M) * p["sig_yield"] ** M
        np.testing.assert_allclose(p["su"], formula, rtol=1e-6)
        apart = max(apart, float(np.max(np.abs(p["su"] / formula - 1.0))))

    mid = int(np.argmin(np.abs(prof["max-stress"][0]["z0"] - 4.05)))
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.0, 4.6))
    shades = ["#adb5bd", "#66a9b5", MODEL, "#0b4f5c", "#000000"]
    for it, (p, label, colour) in enumerate(zip(prof["max-stress"], LABELS, shades)):
        if it != 3:  # day 3000 lies on day 30 000
            left.plot(p["su"], p["z0"], color=colour, label=label)
    last = prof["isotache"][-1]
    left.plot(last["su"], last["z0"], color=REF, linestyle="--", label='day 30 000, yield_stress = "isotache"')
    left.invert_yaxis()
    left.set_xlabel("undrained shear strength su [kPa]")
    left.set_ylabel("depth below the original surface at t = 0 [m]")
    left.set_xlim(0.0, 52.0)
    left.legend(fontsize=8, loc="upper right")
    style(left)

    # strength at mid-depth against time
    times = np.unique(np.concatenate([np.linspace(0.0, 1200.0, 241), np.geomspace(1200.0, 30000.0, 60)]))
    series = {rule: iso.run(case(rule, times)) for rule in ("max-stress", "isotache")}
    for rule, colour, line in (("max-stress", MODEL, "-"), ("isotache", REF, "--")):
        su = [series[rule].profile(0, it)["su"][mid] for it in range(len(times))]
        right.plot(np.maximum(times, 1.0), su, color=colour, linestyle=line, label=f'yield_stress = "{rule}"')
    right.set_xscale("log")
    right.set_xlabel("time [day]")
    right.set_ylabel("su at 4.05 m depth [kPa]")
    right.legend(fontsize=8, loc="upper left")
    style(right)
    fig.tight_layout()
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / "strength_profiles.png", dpi=160)

    print(f"settlement at the output times [m]: {np.round(res['max-stress'].settlement[0], 3).tolist()}")
    print(f"largest relative difference between su and the formula on the same row: {apart:.1e}")
    ratio = prof["isotache"][-1]["su"][mid] / prof["max-stress"][-1]["su"][mid]
    print(f"isotache over max-stress at the end, same cell: {ratio:.3f}")
    print(f"cell at z0 = {prof['max-stress'][0]['z0'][mid]:.2f} m")
    print("time [day] | u | sig_eff | sig_yield | su (max-stress) | sig_yield | su (isotache)")
    for it, t in enumerate(TIMES):
        a, b = prof["max-stress"][it], prof["isotache"][it]
        print(
            f"{t:8.0f} | {a['u'][mid]:6.2f} | {a['sig_eff'][mid]:6.2f} | {a['sig_yield'][mid]:6.2f} | "
            f"{a['su'][mid]:6.2f} | {b['sig_yield'][mid]:6.2f} | {b['su'][mid]:6.2f}"
        )
    se0 = prof["max-stress"][0]["sig_eff"][mid]
    print(f"hand check at the start: S * se0^(1-m) * (se0 + pop)^m = {S * se0 ** (1 - M) * (se0 + 10.0) ** M:.2f}")
    drained = se0 + 60.0
    print(f"hand check, both lifts fully consolidated: S * (se0 + 60) = {S * drained:.2f}")
    print(f"hand check after unloading: S * (se0 + 40)^(1-m) * (se0 + 60)^m = {S * (se0 + 40.0) ** (1 - M) * drained ** M:.2f}")


if __name__ == "__main__":
    main()
