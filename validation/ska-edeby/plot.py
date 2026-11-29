"""Skå-Edeby test field: model against the observed settlement of areas I, II, IV.

Run from the repository root:

    python3 validation/ska-edeby/plot.py

Reads validation/ska-edeby/case.toml (area I, drains at 0.9 m) and derives
the other areas from it by changing only the drain spacing, the presence of
drains and the half-width of the strip load. Writes
docs/assets/figures/ska-edeby_blind.png and ska-edeby_calibrated.png and
prints the numbers used in docs/validation/ska-edeby.md.

Needs numpy, matplotlib and isotache_settlement (Python 3.11+ for tomllib).
"""

import copy
import csv
import pathlib
import tomllib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import isotache_settlement as iso

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent.parent
FIGS = ROOT / "docs" / "assets" / "figures"

C_MODEL = "#0b7285"
C_OBS = "#343a40"

FILL_RADIUS = {"I": 35.0, "II": 17.5, "IV": 17.5}  # m
CLAY = 12.0  # m

# series -> (drain spacing in m or None, test area)
AREAS = {
    "I-0.9": (0.9, "I"),
    "I-1.5": (1.5, "I"),
    "I-2.2": (2.2, "I"),
    "II-1.5": (1.5, "II"),
    "IV": (None, "IV"),
}
TITLES = {
    "I-0.9": "Area I, drains at 0.9 m",
    "I-1.5": "Area I, drains at 1.5 m",
    "I-2.2": "Area I, drains at 2.2 m",
    "II-1.5": "Area II, drains at 1.5 m",
    "IV": "Area IV, no drains",
}
TABLE_TIMES = [100.0, 200.0, 500.0, 1000.0, 2000.0, 5000.0, 9000.0]


# ---------------------------------------------------------------- load width

def circle_centre(radius, z):
    """Vertical stress increase / q under the centre of a circular load."""
    return 1.0 - (1.0 + (radius / z) ** 2) ** -1.5


def strip_centre(half_width, z):
    """Vertical stress increase / q under the centre of a strip load."""
    alpha = np.arctan(half_width / z)
    return 2.0 / np.pi * (alpha + np.sin(alpha) * np.cos(alpha))


def equivalent_half_width(radius):
    """Strip half-width with the centre-line stress closest to the circle's
    over the clay (least squares on 24 depths), to 0.01 m."""
    z = np.linspace(0.25, CLAY - 0.25, 24)
    widths = np.arange(5.0, 60.0, 0.01)
    err = [np.sqrt(np.mean((strip_centre(b, z) - circle_centre(radius, z)) ** 2)) for b in widths]
    i = int(np.argmin(err))
    return round(float(widths[i]), 2), float(err[i])


# ------------------------------------------------------------------ variants

def variant(base, series, half_width, fk=1.0, dpop=0.0, kh_ks=None, loaded=True, fb=1.0):
    """The case of one series. `fk` multiplies kv and kh of all soils, `dpop`
    is added to POP of all soils, `kh_ks` replaces the smear ratio, `fb`
    multiplies a, b and c of all soils."""
    spacing, area = AREAS[series]
    case = copy.deepcopy(base)
    if spacing is None:
        case.pop("drains")
    else:
        case["drains"]["spacing"] = spacing
        if kh_ks is not None:
            case["drains"]["kh_ks"] = kh_ks
    hw = half_width[area]
    if loaded:
        for load in case["load"]:
            q = load["points"][1][1]
            load["points"] = [[-hw - 0.01, 0.0], [-hw, q], [hw, q], [hw + 0.01, 0.0]]
    else:
        case["load"] = []
    for soil in case["soil"]:
        soil["kv"] *= fk
        soil["kh"] *= fk
        soil["pop"] += dpop
        for key in ("a", "b", "c"):
            soil[key] *= fb
    return case


def solve(case):
    col = iso.column(case, x=0.0)
    return np.asarray(col.t), np.asarray(col.settlement)


def read_observed():
    obs = {}
    with open(HERE / "observed.csv") as f:
        for row in csv.DictReader(line for line in f if not line.startswith("#")):
            obs.setdefault(row["series"], []).append((float(row["t_day"]), float(row["settlement_m"])))
    return {k: np.array(v) for k, v in obs.items()}


def rms(curve, o):
    t, s = curve
    return float(np.sqrt(np.mean((np.interp(o[:, 0], t, s) - o[:, 1]) ** 2)))


# --------------------------------------------------------------- calibration

def refine(cost, lo, hi, rounds=4, n=9):
    """Minimum of cost(x, y) on a box by repeated grid search."""
    best = None
    for _ in range(rounds):
        xs = np.linspace(lo[0], hi[0], n)
        ys = np.linspace(lo[1], hi[1], n)
        for x in xs:
            for y in ys:
                e = cost(x, y)
                if best is None or e < best[0]:
                    best = (e, x, y)
        dx, dy = (hi[0] - lo[0]) / (n - 1), (hi[1] - lo[1]) / (n - 1)
        lo = (best[1] - dx, best[2] - dy)
        hi = (best[1] + dx, best[2] + dy)
    return best


def refine1(cost, lo, hi, rounds=4, n=11):
    best = None
    for _ in range(rounds):
        for x in np.linspace(lo, hi, n):
            e = cost(x)
            if best is None or e < best[0]:
                best = (e, x)
        dx = (hi - lo) / (n - 1)
        lo, hi = best[1] - dx, best[1] + dx
    return best


# -------------------------------------------------------------------- output

def table(title, curves, obs):
    print(f"\n{title}")
    print(f"{'series':8s} {'t [d]':>6s} {'observed':>9s} {'model':>7s} {'diff':>7s} {'diff %':>7s}")
    for name in AREAS:
        t, s = curves[name]
        o = obs[name]
        for tt in TABLE_TIMES:
            if tt < o[0, 0] or tt > o[-1, 0]:
                continue
            so = float(np.interp(np.log(tt), np.log(o[:, 0]), o[:, 1]))
            sm = float(np.interp(tt, t, s))
            print(f"{name:8s} {tt:6.0f} {so:9.2f} {sm:7.2f} {sm - so:+7.2f} {100 * (sm - so) / so:+7.0f}")
        print(f"{name:8s} rms over all {len(o)} readings: {rms(curves[name], o):.3f} m")


def figure(path, curves, obs, label):
    fig, axes = plt.subplots(2, 3, figsize=(7.0, 4.2), sharex=True, sharey=True)
    flat = axes.ravel()
    for ax, name in zip(flat, AREAS):
        t, s = curves[name]
        o = obs[name]
        ax.plot(t[t >= 10], s[t >= 10], "-", color=C_MODEL, lw=1.6, label=label)
        ax.plot(o[:, 0], o[:, 1], "o", color=C_OBS, ms=2.6, mfc="none", mew=0.8, label="observed")
        ax.set_title(TITLES[name], fontsize=8)
        ax.set_xscale("log")
        ax.set_xlim(10, 1e4)
        ax.grid(True, which="both", color="#dee2e6", lw=0.5)
        ax.tick_params(labelsize=7)
    flat[0].set_ylim(2.0, 0.0)
    for ax in axes[:, 0]:
        ax.set_ylabel("settlement [m]", fontsize=8)
    for ax in (flat[3], flat[4]):
        ax.set_xlabel("time [day]", fontsize=8)
    flat[2].tick_params(labelbottom=True)
    flat[2].set_xlabel("time [day]", fontsize=8)
    handles, labels = flat[0].get_legend_handles_labels()
    flat[5].axis("off")
    flat[5].legend(handles, labels, loc="center", fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=160, facecolor="white")
    plt.close(fig)
    print(f"wrote {path.relative_to(ROOT)}")


def main():
    with open(HERE / "case.toml", "rb") as f:
        base = tomllib.load(f)
    obs = read_observed()

    half_width = {}
    print("Equivalent strip (centre-line stress increase / q over 0-12 m)")
    for area, radius in FILL_RADIUS.items():
        hw, err = equivalent_half_width(radius)
        half_width[area] = hw
        print(
            f"  area {area}: R = {radius} m -> half-width {hw} m (rms {err:.4f}); "
            f"at 12 m: circle {circle_centre(radius, CLAY):.3f}, strip {strip_centre(hw, CLAY):.3f}, "
            f"strip as wide as the fill {strip_centre(radius, CLAY):.3f}"
        )

    # 1. blind run
    blind = {name: solve(variant(base, name, half_width)) for name in AREAS}
    table("Blind run: settlement [m]", blind, obs)
    figure(FIGS / "ska-edeby_blind.png", blind, obs, "model, blind")

    t, s = solve(variant(base, "IV", half_width, loaded=False))
    print("\nBlind parameters, no load: settlement [m] at 1000, 9000 d:", np.round(np.interp([1000.0, 9000.0], t, s), 3))

    # 2. calibrated run
    # step A: permeability multiplier and POP shift on area IV (no drains)
    e, fk, dpop = refine(lambda x, y: rms(solve(variant(base, "IV", half_width, fk=x, dpop=y)), obs["IV"]), (0.5, 0.0), (3.0, 30.0))
    print(f"\nCalibration A (area IV): k multiplier {fk:.2f}, POP shift {dpop:+.1f} kPa, rms {e:.3f} m")

    # step B: smear ratio kh/ks (ds = 2 dw) on the three sectors of area I together
    sectors = ["I-0.9", "I-1.5", "I-2.2"]

    def cost_smear(r):
        errs = [rms(solve(variant(base, n, half_width, fk=fk, dpop=dpop, kh_ks=r)), obs[n]) for n in sectors]
        return float(np.sqrt(np.mean(np.square(errs))))

    for r in (1.0, 2.0, 3.0, 4.0, 6.0):
        print(f"  kh/ks = {r}: rms I-0.9, I-1.5, I-2.2, II-1.5 = " + ", ".join(
            f"{rms(solve(variant(base, n, half_width, fk=fk, dpop=dpop, kh_ks=r)), obs[n]):.3f}" for n in sectors + ["II-1.5"]))
    e, ratio = refine1(cost_smear, 1.0, 8.0)
    print(f"Calibration B (area I, three sectors): kh/ks {ratio:.2f}, combined rms {e:.3f} m")

    nosmear = {name: solve(variant(base, name, half_width, fk=fk, dpop=dpop)) for name in AREAS}
    table("Calibrated on area IV only (kh/ks = 1): settlement [m]", nosmear, obs)
    cal = {name: solve(variant(base, name, half_width, fk=fk, dpop=dpop, kh_ks=ratio)) for name in AREAS}
    table("Calibrated run (area IV, then smear): settlement [m]", cal, obs)
    figure(FIGS / "ska-edeby_calibrated.png", cal, obs, "model, calibrated")

    t, s = solve(variant(base, "IV", half_width, fk=fk, dpop=dpop, loaded=False))
    print("\nCalibrated parameters, no load: settlement [m] at 1000, 9000 d:", np.round(np.interp([1000.0, 9000.0], t, s), 3))

    print("\nCalibrated soil parameters:")
    for soil in variant(base, "I-0.9", half_width, fk=fk, dpop=dpop)["soil"]:
        print(f"  {soil['name']:20s} kv = kh = {soil['kv']:.2e} m/day, POP = {soil['pop']:.1f} kPa")

    # checks quoted in the discussion
    t, s = cal["I-0.9"]
    print("Calibrated, I-0.9: settlement at 1460 and 9040 d:", np.round(np.interp([1460.0, 9040.0], t, s), 3))
    alt = solve(variant(base, "IV", half_width, fb=0.7))
    print(f"Alternative (a, b, c x 0.7, POP and k as blind): rms area IV {rms(alt, obs['IV']):.3f} m, "
          f"at 9130 d {np.interp(9130.0, *alt):.2f} m, at 16400 d {np.interp(16400.0, *alt):.2f} m")
    for n in ("I-0.9", "I-1.5", "I-2.2", "II-1.5"):
        print(f"  same alternative, {n}: rms {rms(solve(variant(base, n, half_width, fb=0.7)), obs[n]):.3f} m")

    # area IV in 2002 (text value in Gunduz 2008, after Larsson 2007)
    for label, curves in (("blind", blind), ("calibrated", cal)):
        t, s = curves["IV"]
        print(f"Area IV, {label}: settlement at 9130 d {np.interp(9130.0, t, s):.2f} m, at 16400 d {np.interp(16400.0, t, s):.2f} m")


if __name__ == "__main__":
    main()
