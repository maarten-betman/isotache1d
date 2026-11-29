"""Vasby (Lilla Mellosa) test fill without drains: model against the published record.

Run from the repository root:  python3 validation/vasby/plot.py
Needs numpy, matplotlib and isotache_settlement. Writes
docs/assets/figures/vasby_settlement.png and vasby_pore_pressure.png and
prints the numbers used in docs/validation/vasby.md.
"""

import copy
import math
import pathlib
import tomllib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import isotache_settlement as iso

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent.parent
FIG = ROOT / "docs" / "assets" / "figures"
MODEL, REF, MEAS = "#0b7285", "#e8590c", "#343a40"
YEAR = 365.25

# output times for the profiles: surveys of 1968, 1979 and 2002
T_PROFILE = [21 * YEAR, 32 * YEAR, 55 * YEAR]
T_END = 57 * YEAR

# initial void ratio per soil, Gustafsson & Tian (2011) Table 6.1; used only
# for the alternative reading of their "ck" column
E0 = {
    "clay_0.8_2": 3.25, "clay_2_3": 3.25, "clay_3_5": 2.86, "clay_5_7": 2.60,
    "clay_7_9": 2.21, "clay_9_11": 1.95, "clay_11_13": 2.08, "clay_13_14": 1.82,
}


def load_case():
    with open(HERE / "case.toml", "rb") as f:
        case = tomllib.load(f)
    case["settings"]["t_end"] = T_END
    case["output"]["times"] = T_PROFILE
    return case


def read_csv(name):
    rows = []
    for line in (HERE / name).read_text().splitlines():
        if not line or line.startswith("#") or line[0].isalpha():
            continue
        rows.append([float(v) if v else float("nan") for v in line.split(",")])
    return np.array(rows)


def variant(base, k_factor=1.0, ck="case", submergence=True, load=True):
    c = copy.deepcopy(base)
    c["settings"]["submergence"] = submergence
    if not load:
        c["load"] = []
    for s in c["soil"]:
        if s["name"] == "crust":
            continue
        s["kv"] *= k_factor
        s["kh"] *= k_factor
        if ck == "none":
            s.pop("ck", None)
        elif ck == "void_ratio":
            s["ck"] = 3.0 / (1.0 + E0[s["name"]])
    return c


def settlement_at(case, t):
    col = iso.column(case, x=0.0)
    return np.interp(t, col.t, col.settlement), col


def strip_factor(b, z):
    al = math.atan(b / z)
    return 2.0 / math.pi * (al + math.sin(al) * math.cos(al))


def square_factor(b, z):
    m = b / z
    r = math.sqrt(2 * m * m + 1)
    num = 2 * m * m * r
    den = 2 * m * m - m**4 + 1
    ang = math.atan2(num, den)
    return 4.0 / (4 * math.pi) * (num / (2 * m * m + m**4 + 1) * (2 * m * m + 2) / (2 * m * m + 1) + ang)


def main():
    base = load_case()
    obs = read_csv("observed.csv")
    t_obs, s_obs = obs[:, 1], obs[:, 2]
    pp = read_csv("observed_pore_pressure.csv")

    def rms(case):
        s, _ = settlement_at(case, t_obs)
        return float(np.sqrt(np.mean((s - s_obs) ** 2)))

    # --- blind run -----------------------------------------------------
    s_blind, col_blind = settlement_at(base, t_obs)
    print("Blind run, RMS difference over %d readings: %.3f m" % (len(t_obs), rms(base)))

    # --- calibrated run: one factor on the permeability of all clay layers
    factors = np.round(np.arange(1.0, 4.01, 0.1), 2)
    errs = [rms(variant(base, k_factor=f)) for f in factors]
    f_best = float(factors[int(np.argmin(errs))])
    print("\nCalibration, common factor on kv of the clay layers:")
    for f, e in zip(factors, errs):
        if abs(f * 2 - round(f * 2)) < 1e-9 or f == f_best:
            print("  factor %.1f  RMS %.3f m" % (f, e))
    print("  best factor %.1f, RMS %.3f m" % (f_best, min(errs)))
    cal = variant(base, k_factor=f_best)
    s_cal, col_cal = settlement_at(cal, t_obs)

    # --- settlement table ----------------------------------------------
    print("\nSettlement at the centre [m]")
    print("  year  measured  blind   diff    calibrated  diff")
    for yr in [25 / YEAR, 1, 2, 5, 10, 16, 21, 32, 40, 50, 57]:
        i = int(np.argmin(np.abs(t_obs - yr * YEAR)))
        print("  %5.2f  %6.2f   %6.2f  %+5.2f    %6.2f    %+5.2f"
              % (t_obs[i] / YEAR, s_obs[i], s_blind[i], s_blind[i] - s_obs[i], s_cal[i], s_cal[i] - s_obs[i]))

    # --- sensitivity of the blind run ------------------------------------
    print("\nVariants of the blind run, settlement [m] at 21, 32, 57 years and RMS [m]")
    tt = np.array([21, 32, 57]) * YEAR
    variants = [
        ("blind (case.toml)", base),
        ("permeability constant (no ck)", variant(base, ck="none")),
        ("ck = 3/(1+e0) (other reading)", variant(base, ck="void_ratio")),
        ("submergence off", variant(base, submergence=False)),
        ("no load (creep from t = 0 only)", variant(base, load=False)),
    ]
    for name, c in variants:
        s, col = settlement_at(c, tt)
        r = rms(c) if c["load"] else float("nan")
        print("  %-34s %.2f  %.2f  %.2f   rms %.2f   u_max at 25 d %.1f kPa"
              % (name, s[0], s[1], s[2], r, float(np.interp(25.0, col.t, col.u_max))))

    # --- pore pressure profiles ------------------------------------------
    res_blind = iso.run(base)
    res_cal = iso.run(cal)
    print("\nExcess pore pressure [kPa]: largest value in the profile")
    print("  survey      measured  blind  calibrated")
    for it, yr in enumerate([21, 32, 57]):
        m = pp[pp[:, 0] == yr]
        print("  %d years   %6.1f   %6.1f   %6.1f"
              % (T_PROFILE[it] / YEAR, np.nanmax(m[:, 2]), res_blind.profile(0, it)["u"].max(),
                 res_cal.profile(0, it)["u"].max()))
    print("\nExcess pore pressure [kPa] at the measured depths (model at initial depth z0)")
    print("  years depth  measured  blind  calibrated")
    for it, yr in enumerate([21, 32, 57]):
        pb, pc = res_blind.profile(0, it), res_cal.profile(0, it)
        for row in pp[pp[:, 0] == yr]:
            print("  %3d  %5.2f   %5.1f    %5.1f   %5.1f"
                  % (T_PROFILE[it] / YEAR, row[1], row[2], np.interp(row[1], pb["z0"], pb["u"]),
                     np.interp(row[1], pc["z0"], pc["u"])))

    # --- strip against square ----------------------------------------------
    print("\nStress under the centre, share of the surface load (uniform load, half width 13.1 m)")
    print("  depth  strip  square")
    for z in [2.0, 5.0, 7.0, 10.0, 14.0]:
        print("  %4.1f   %.3f  %.3f" % (z, strip_factor(13.1, z), square_factor(13.1, z)))

    # --- figures -----------------------------------------------------------
    FIG.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(1, 2, figsize=(7.0, 4.2), sharey=True)
    for a, log in zip(ax, (False, True)):
        mask = col_blind.t > 0
        a.plot(col_blind.t[mask] / YEAR, col_blind.settlement[mask], color=MODEL, lw=1.8, label="model, blind")
        a.plot(col_cal.t[mask] / YEAR, col_cal.settlement[mask], color=MODEL, lw=1.2, ls="-.",
               label="model, kv x %.1f" % f_best)
        a.plot(t_obs / YEAR, s_obs, "o", color=MEAS, ms=3.5, label="measured (read from figure)")
        a.set_xlabel("time since start of filling [year]")
        a.grid(True, color="#dee2e6", lw=0.6)
        if log:
            a.set_xscale("log")
            a.set_xlim(0.05, 70)
        else:
            a.set_xlim(0, 60)
    ax[0].set_ylabel("settlement at the centre [m]")
    ax[0].set_ylim(2.2, 0)
    ax[0].legend(loc="lower left", fontsize=8)
    fig.suptitle("Vasby test fill without drains", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / "vasby_settlement.png", dpi=160, facecolor="white")
    plt.close(fig)

    fig, ax = plt.subplots(1, 3, figsize=(7.0, 4.2), sharey=True, sharex=True)
    for it, (a, yr) in enumerate(zip(ax, [21, 32, 57])):
        pb, pc = res_blind.profile(0, it), res_cal.profile(0, it)
        m = pp[pp[:, 0] == yr]
        a.plot(pb["u"], pb["z0"], color=MODEL, lw=1.8, label="model, blind")
        a.plot(pc["u"], pc["z0"], color=MODEL, lw=1.2, ls="-.", label="model, kv x %.1f" % f_best)
        xerr = None
        if not np.all(np.isnan(m[:, 3])):
            lo = np.where(np.isnan(m[:, 3]), 0.0, m[:, 2] - m[:, 3])
            hi = np.where(np.isnan(m[:, 4]), 0.0, m[:, 4] - m[:, 2])
            xerr = [lo, hi]
        a.errorbar(m[:, 2], m[:, 1], xerr=xerr, fmt="o", color=MEAS, ms=3.5, lw=0.8, capsize=2,
                   label="measured (read from figure)")
        a.set_title("%d (%d years)" % (1947 + round(T_PROFILE[it] / YEAR), round(T_PROFILE[it] / YEAR)), fontsize=9)
        a.set_xlabel("excess pore pressure [kPa]")
        a.grid(True, color="#dee2e6", lw=0.6)
    ax[0].set_ylabel("initial depth below surface [m]")
    ax[0].set_ylim(14, 0)
    ax[0].set_xlim(0, 40)
    handles, labels = ax[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=8, frameon=False)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(FIG / "vasby_pore_pressure.png", dpi=160, facecolor="white")
    plt.close(fig)
    print("\nfigures written to", FIG.relative_to(ROOT))


if __name__ == "__main__":
    main()
