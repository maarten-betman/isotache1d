"""Bloemendalerpolder test embankments: model against the settlement gauges.

Run from the repository root:

    python3 validation/bloemendalerpolder/plot.py          # figures and tables
    python3 validation/bloemendalerpolder/plot.py --fit    # also repeat the calibration

Needs numpy, matplotlib and isotache_settlement. Writes
docs/assets/figures/bloemendalerpolder_*.png and prints the numbers used in
docs/validation/bloemendalerpolder.md.
"""

import copy
import csv
import math
import sys
import tomllib
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import isotache_settlement as iso

HERE = Path(__file__).resolve().parent
FIGS = HERE.parent.parent / "docs" / "assets" / "figures"
MODEL, REF, MEAS = "#0b7285", "#e8590c", "#343a40"
T_END = 10000.0
TABLE_TIMES = [9.0, 43.8, 92.6, 182.8, 308.1, 452.8, 821.6, 1171.5]


def read_csv(name):
    with open(HERE / name) as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


OBS = read_csv("observed.csv")
DSET = read_csv("dsettlement_postdiction.csv")


def observed(gauge):
    rows = [r for r in OBS if r["gauge"] == gauge]
    return (np.array([float(r["t_day"]) for r in rows]), np.array([float(r["settlement_m"]) for r in rows]),
            float(rows[0]["x_m"]), float(rows[0]["factor"]))


def dsettlement(emb, vertical):
    rows = [r for r in DSET if int(r["embankment"]) == emb and int(r["vertical"]) == vertical]
    return np.array([float(r["t_day"]) for r in rows]), np.array([float(r["settlement_m"]) for r in rows])


def load(name):
    with open(HERE / name, "rb") as f:
        return tomllib.load(f)


def column(case, x):
    r = iso.column(case, x=x, t_end=T_END)
    return np.asarray(r.t), np.asarray(r.settlement), np.asarray(r.u_max)


def rms(case, gauge):
    t_o, s_o, x, _ = observed(gauge)
    t, s, _ = column(case, x)
    return math.sqrt(np.mean((np.interp(t_o, t, s) - s_o) ** 2))


def table(title, gauge, runs):
    """Measured against computed at the reading times in TABLE_TIMES."""
    t_o, s_o, x, _ = observed(gauge)
    print(f"\n{title}, gauge {gauge} (x = {x:+.0f} m)")
    print("  t [day]  measured " + " ".join(f"{name:>22s}" for name, _ in runs))
    series = [column(case, x) for _, case in runs]
    for tt in TABLE_TIMES:
        so = np.interp(tt, t_o, s_o)
        cells = []
        for t, s, _ in series:
            sm = np.interp(tt, t, s)
            cells.append(f"{sm:8.2f} ({sm - so:+.2f}, {100 * (sm - so) / so:+4.0f}%)")
        print(f"  {tt:7.1f}  {so:8.2f} " + " ".join(f"{c:>22s}" for c in cells))
    print("  RMS over all 22 readings [m]: " + ", ".join(f"{name} {rms(case, gauge):.3f}" for name, case in runs))
    print("  at 10000 day [m]: " + ", ".join(f"{name} {s[-1]:.2f}" for (name, _), (t, s, _) in zip(runs, series)))
    print("  largest excess pore pressure at 365 day [kPa]: "
          + ", ".join(f"{name} {np.interp(365.0, t, u):.1f}" for (name, _), (t, s, u) in zip(runs, series)))


def figure(fname, title, emb, runs, note):
    fig, ax = plt.subplots(figsize=(7, 4.2))
    styles = [dict(lw=2.0), dict(lw=1.3, alpha=0.75), dict(lw=1.3, alpha=0.75, color="#74c0fc")]
    for (name, case), st in zip(runs, styles):
        t, s, _ = column(case, 6.0)
        kw = dict(color=MODEL, ls="-")
        kw.update(st)
        ax.plot(t, s, label=f"model, {name}", **kw)
    t, s, _ = column(runs[0][1], -6.0)
    ax.plot(t, s, color=MODEL, lw=1.0, ls="-", alpha=0.5, label=f"model, {runs[0][0]}, at gauge 7")
    td, sd = dsettlement(emb, 8)
    ax.plot(td, sd, color=REF, ls=(0, (4, 2)), lw=1.2, label="D-Settlement postdiction, Hoefsloot (2015b)" + note)
    for gauge, mk, fc in ((f"T{emb}-8", "o", MEAS), (f"T{emb}-7", "s", "white")):
        t_o, s_o, _, _ = observed(gauge)
        ax.plot(t_o, s_o, mk, color=MEAS, mfc=fc, ms=4.5, label=f"measured, gauge {gauge}")
    ax.set_xscale("log")
    ax.set_xlim(1.0, T_END)
    ax.set_ylim(2.6 if emb == 2 else 2.0, 0.0)
    ax.set_xlabel("time since first fill [day]")
    ax.set_ylabel("settlement [m]")
    ax.set_title(title, fontsize=10)
    ax.grid(True, which="both", color="#dee2e6", lw=0.5)
    ax.legend(fontsize=7, loc="lower left")
    fig.tight_layout()
    FIGS.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGS / fname, dpi=160, facecolor="white")
    plt.close(fig)
    print(f"wrote {FIGS / fname}")


def with_peat(case, **changes):
    c = copy.deepcopy(case)
    peat = next(s for s in c["soil"] if s["name"] == "peat")
    for k, v in changes.items():
        if v is None:
            peat.pop(k, None)
        else:
            peat[k] = v
    return c


def sensitivity(blind):
    print("\nSensitivity of the blind run of Embankment 1 at gauge T1-8")
    print("  variant                              s(183 d)  s(1171 d)  s(10000 d)  RMS [m]")
    no_sub = copy.deepcopy(blind)
    no_sub["settings"]["submergence"] = False
    for ld in no_sub["load"]:
        ld.pop("fill", None)
    clay = copy.deepcopy(blind)
    for s in clay["soil"]:
        if s["name"] == "clay":
            s["kv"] = s["kh"] = 6.98e-3
    variants = [("blind (ck = 0.30)", blind), ("ck = 0.25 (not converted)", with_peat(blind, ck=0.25)),
                ("constant permeability (no ck)", with_peat(blind, ck=None)), ("submergence off", no_sub),
                ("clay kv = 6.98e-3 m/day", clay), ("peat kv x 10", with_peat(blind, kv=4.32e-2, kh=4.32e-2))]
    for name, c in variants:
        t, s, _ = column(c, 6.0)
        print(f"  {name:36s} {np.interp(182.8, t, s):8.2f} {np.interp(1171.5, t, s):10.2f} {s[-1]:11.2f} {rms(c, 'T1-8'):8.3f}")


def calibrate(blind):
    """Peat kv on gauge T1-8 for a few values of ck; a, b, c and POP stay at the laboratory values."""
    print("\nCalibration of Embankment 1 on gauge T1-8 (peat kv multiplier fitted for each ck)")
    t_o, s_o, x, _ = observed("T1-8")
    plates = [[x, t, s] for t, s in zip(t_o, s_o)]
    for ck in (0.12, 0.15, 0.20, 0.30):
        c = with_peat(blind, ck=ck)
        c["settings"]["dz"] = 0.1
        c["settings"]["t_end"] = 1200.0
        f = iso.fit(c, plates, soils=["peat"], params=["k"])
        print(f"  ck = {ck:.2f}: kv multiplier {f.parameters[0]['value']:6.1f}, RMS {f.rms_start:.3f} -> {f.rms:.3f} m")


def main():
    e1_blind, e1_pub, e1_cal = load("case.toml"), load("case_e1_published.toml"), load("case_e1_calibrated.toml")
    e2_blind, e2_pub = load("case_e2_blind.toml"), load("case_e2_published.toml")
    runs1 = [("blind", e1_blind), ("published fit", e1_pub), ("calibrated", e1_cal)]
    runs2 = [("blind", e2_blind), ("published fit", e2_pub)]
    table("Embankment 1", "T1-8", runs1)
    table("Embankment 1", "T1-7", runs1)
    table("Embankment 2", "T2-8", runs2)
    table("Embankment 2", "T2-7", runs2)
    for emb, runs in ((1, runs1), (2, runs2)):
        for g in (7, 8):
            t_o, s_o, x, fac = observed(f"T{emb}-{g}")
            td, sd = dsettlement(emb, g)
            d = np.interp(t_o, td, sd) - s_o * fac
            print(f"D-Settlement postdiction against published (factored) T{emb}-{g}: RMS {math.sqrt(np.mean(d ** 2)):.3f} m")
    sensitivity(e1_blind)
    if "--fit" in sys.argv:
        calibrate(e1_blind)
    figure("bloemendalerpolder_emb1.png", "Bloemendalerpolder Embankment 1 (3.7 m peat, no drains)", 1, runs1,
           ",\nvertical 8")
    figure("bloemendalerpolder_emb2.png", "Bloemendalerpolder Embankment 2 (5.5 m peat, drains)", 2, runs2,
           ",\nvertical 8 (fitted to 0.9 x measured)")


if __name__ == "__main__":
    main()
