"""Ballina trial embankment: model against published measurements.

Run from the repository root:

    python3 validation/ballina/plot.py              # figures and tables
    python3 validation/ballina/plot.py --calibrate  # also repeat the grid search

Needs numpy, matplotlib and isotache_settlement. Writes
docs/assets/figures/ballina_settlement.png and ballina_pore_pressure.png and
prints the numbers used in docs/validation/ballina.md.
"""

import copy
import sys
import tomllib
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import isotache_settlement as iso

HERE = Path(__file__).resolve().parent
FIGS = HERE.parents[1] / "docs" / "assets" / "figures"
MODEL, REF, MEAS = "#0b7285", "#e8590c", "#343a40"
CLAYS = ["clay_upper", "clay_middle", "clay_lower"]


def load(name):
    with open(HERE / name, "rb") as f:
        return tomllib.load(f)


def soil(case, name):
    return next(s for s in case["soil"] if s["name"] == name)


def run(case, times):
    c = copy.deepcopy(case)
    c["output"]["times"] = [float(t) for t in times]
    c["output"]["xs"] = [0.0]
    return iso.run(c)


def settlement(case, times):
    return run(case, times).settlement[0]


def pore_pressure(case, times, depth):
    """Excess pore pressure in the cell that started at `depth`."""
    r = run(case, times)
    out = []
    for it in range(len(times)):
        p = r.profile(0, it)
        out.append(np.interp(depth, p["z0"], p["u"]))
    return np.array(out)


def scaled(case, fk=1.0, r=1.0, fc=1.0):
    """k of the clays times fk, OCR - 1 times r, c times fc."""
    c = copy.deepcopy(case)
    for n in CLAYS:
        s = soil(c, n)
        s["kv"] *= fk
        s["kh"] *= fk
        s["ocr"] = 1.0 + r * (s["ocr"] - 1.0)
        s["c"] *= fc
    return c


def rms(a, b):
    return float(np.sqrt(np.mean((np.asarray(a) - np.asarray(b)) ** 2)))


blind = load("case.toml")
calib = load("case_calibrated.toml")
obs = np.loadtxt(HERE / "observed.csv", delimiter=",", comments="#", skiprows=13)
t_obs, s_obs = obs[:, 1], obs[:, 2]

pp_t = {"VWP6a": [], "VWP6c": []}
pp_u = {"VWP6a": [], "VWP6c": []}
for line in open(HERE / "observed_pore_pressure.csv"):
    if line.startswith("VWP"):
        name, _, t, u = line.strip().split(",")
        pp_t[name].append(float(t))
        pp_u[name].append(float(u))
pp_depth = {"VWP6a": 2.0, "VWP6c": 10.0}

# --- optional: repeat the two-parameter grid search -------------------------
if "--calibrate" in sys.argv:
    print("Grid search: rms [m] on the SP2 readings")
    rs = (0.0, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 1.0)
    print("  k factor | (OCR-1) factor: " + " ".join(f"{r:6.2f}" for r in rs))
    best = None
    for fk in (1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 4.0):
        row = []
        for r in rs:
            v = rms(settlement(scaled(blind, fk, r), t_obs), s_obs)
            row.append(v)
            if best is None or v < best[0]:
                best = (v, fk, r)
        print(f"  {fk:8.2f}                   " + " ".join(f"{v:6.3f}" for v in row))
    print(f"  best: rms {best[0]:.3f} m at k factor {best[1]}, (OCR-1) factor {best[2]}\n")

# --- settlement at the plate readings ---------------------------------------
sb = settlement(blind, t_obs)
sc = settlement(calib, t_obs)
print("Settlement at the centre line, SP2 [m]")
print("   t [d]  measured     blind    diff   calibrated    diff")
for t, m, b, c in zip(t_obs, s_obs, sb, sc):
    print(f"  {t:6.0f}    {m:6.3f}    {b:6.3f}  {b - m:+6.3f}     {c:6.3f}   {c - m:+6.3f}")
print(f"  rms difference: blind {rms(sb, s_obs):.3f} m, calibrated {rms(sc, s_obs):.3f} m")
print(f"  at the last reading: blind {sb[-1] / s_obs[-1] - 1:+.0%}, calibrated {sc[-1] / s_obs[-1] - 1:+.0%}\n")

# --- sensitivity of the blind run -------------------------------------------
def variant(label, case):
    s = settlement(case, [100.0, 1089.0])
    print(f"  {label:44s} {s[0]:6.3f}  {s[1]:6.3f}   rms {rms(settlement(case, t_obs), s_obs):.3f}")


print("Sensitivity of the blind run: settlement [m] at 100 d and 1089 d")
variant("blind", blind)
v = copy.deepcopy(blind)
v["settings"]["submergence"] = False
variant("submergence off", v)
v = copy.deepcopy(blind)
v["phreatic_level"] = -0.5
variant("phreatic level at -0.5 m", v)
variant("c from C_alpha = 0.04", scaled(blind, fc=0.04 / 0.06))
variant("c from C_alpha = 0.08", scaled(blind, fc=0.08 / 0.06))
variant("c = 0 in the clays", scaled(blind, fc=0.0))
variant("k of the clays x 3", scaled(blind, fk=3.0))
v = copy.deepcopy(blind)
for n in CLAYS:
    soil(v, n).pop("ck")
variant("no ck (constant permeability)", v)
v = copy.deepcopy(blind)
v["drains"].update(dw=0.0515, ds=0.4, kh_ks=10.0)
variant("drains of Sundstrom: dw .0515 ds .4 kh/ks 10", v)
v = copy.deepcopy(blind)
v["drains"]["t_install"] = 0.0
variant("drains active from t = 0", v)
long = run(blind, [1089.0, 3650.0, 36500.0])
print("  blind, later: " + ", ".join(f"{t:.0f} d {s:.3f} m (u_avg {u:.1f} kPa)"
                                     for t, s, u in zip(long.times, long.settlement[0], long.u_avg[0])))
p = run(blind, [1089.0]).profile(0, 0)
z = np.asarray(p["z0"])
print("  blind, strain at 1089 d per layer: " + ", ".join(
    f"{a}-{b} m {np.mean(np.asarray(p['eps'])[(z >= a) & (z < b)]):.3f}"
    for a, b in ((0, 1.5), (1.5, 4), (4, 6), (6, 10.7), (10.7, 14))))
print()

# --- pore pressure -----------------------------------------------------------
print("Excess pore pressure [kPa]")
for name in ("VWP6a", "VWP6c"):
    t = np.array(pp_t[name])
    ub = pore_pressure(blind, t, pp_depth[name])
    uc = pore_pressure(calib, t, pp_depth[name])
    print(f"  {name}, z = {pp_depth[name]} m")
    print("   t [d]  measured   blind  calibrated")
    for a, m, b, c in zip(t, pp_u[name], ub, uc):
        print(f"  {a:6.0f}    {m:6.1f}  {b:6.1f}      {c:6.1f}")

# --- figures -----------------------------------------------------------------
tt = np.unique(np.concatenate([np.linspace(1, 120, 120), np.linspace(120, 1100, 197)]))
fig, ax = plt.subplots(figsize=(7, 4.2))
ax.plot(tt, settlement(blind, tt), color=MODEL, label="model, blind run")
ax.plot(tt, settlement(calib, tt), color=MODEL, ls="-.", label="model, calibrated (k, OCR)")
ax.plot(t_obs, s_obs, "o", color=MEAS, mfc="none", ms=5,
        label="SP2 measured (read from Barron et al. 2022, Fig. 4)")
ax.axvline(59, color="0.6", lw=0.8, ls=":")
ax.text(64, 1.72, "end of filling", fontsize=8, color="0.4")
ax.set_xlim(0, 1100)
ax.set_ylim(1.8, 0)
ax.set_xlabel("Time since start of working platform [day]")
ax.set_ylabel("Settlement at centre line [m]")
ax.grid(True, color="0.9")
ax.legend(loc="upper right", fontsize=8)
fig.tight_layout()
fig.savefig(FIGS / "ballina_settlement.png", dpi=160, facecolor="white")

tl = np.unique(np.concatenate([np.linspace(1, 100, 100), np.geomspace(100, 1091, 80)]))
fig, axes = plt.subplots(1, 2, figsize=(7, 4.2), sharey=True)
for ax, name in zip(axes, ("VWP6a", "VWP6c")):
    ax.semilogx(tl, pore_pressure(blind, tl, pp_depth[name]), color=MODEL, label="model, blind run")
    ax.semilogx(tl, pore_pressure(calib, tl, pp_depth[name]), color=MODEL, ls="-.", label="model, calibrated")
    ax.semilogx(pp_t[name], pp_u[name], "o", color=MEAS, mfc="none", ms=4, label="measured (read from figure)")
    ax.set_title(f"{name}, z = {pp_depth[name]:.0f} m", fontsize=9)
    ax.set_xlabel("Time [day]")
    ax.set_xlim(10, 1100)
    ax.grid(True, which="both", color="0.92")
axes[0].set_ylabel("Excess pore pressure [kPa]")
axes[0].set_ylim(0, 60)
axes[1].legend(loc="upper right", fontsize=8)
fig.tight_layout()
fig.savefig(FIGS / "ballina_pore_pressure.png", dpi=160, facecolor="white")
print("\nfigures written to", FIGS)
