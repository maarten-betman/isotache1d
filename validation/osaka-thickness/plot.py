"""Osaka Bay clay Ma11, specimens of 20, 100 and 200 mm: model against the
published measurements and against the published Soft Soil Creep computation.

Run from the repository root:  python3 validation/osaka-thickness/plot.py
Writes docs/assets/figures/osaka-thickness_*.png and prints the numbers of
docs/validation/osaka-thickness.md.
"""

import tomllib
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import isotache_settlement as iso

HERE = Path(__file__).resolve().parent
FIGS = HERE.parents[1] / "docs" / "assets" / "figures"
MODEL, REFERENCE, MEASURED = "#0b7285", "#e8590c", "#343a40"
SPECIMENS = {"H2": 0.02, "H10": 0.10, "H20": 0.20}   # height in m
MARKERS = {"H2": "o", "H10": "s", "H20": "^"}
E0_UNIFORM = 1.275
LOAD = 589.0                    # kPa, 489 -> 1078
TABLE_TIMES = [1.0, 10.0, 100.0, 1000.0, 10000.0]    # minutes


def read_csv(name):
    rows = {}
    for line in (HERE / name).read_text().splitlines():
        if line.startswith("#") or line.startswith("specimen"):
            continue
        spec, _, t, v = line.split(",")
        rows.setdefault(spec, []).append((float(t), float(v)))
    return {k: np.array(v) for k, v in rows.items()}


def load_case(kind, spec):
    with open(HERE / f"case_{kind}_{spec.lower()}.toml", "rb") as f:
        return tomllib.load(f)


def run(case, spec):
    """Time in minutes, average strain in %, largest excess pore pressure in kPa."""
    col = iso.column(case, x=0.0)
    return col.t[1:] * 1440.0, col.settlement[1:] / SPECIMENS[spec] * 100.0, col.u_max[1:]


def at(t, tm, y):
    return np.interp(np.log(t), np.log(tm), y)


def changed(case, k_factor=1.0, pop_shift=0.0):
    """The same change to every clay soil of a case."""
    for soil in case["soil"]:
        if soil["name"] != "ballast":
            soil["kv"] *= k_factor
            soil["kh"] *= k_factor
            soil["pop"] += pop_shift
    return case


def rms(case, spec, data):
    tm, eps, _ = run(case, spec)
    return float(np.sqrt(np.mean((at(data[:, 0], tm, eps) - data[:, 1]) ** 2)))


def search(make_case, spec, data, k_grid, pop_grid):
    best = (1e9, 1.0, 0.0)
    for kf in k_grid:
        for dp in pop_grid:
            best = min(best, (rms(changed(make_case(), kf, dp), spec, data), kf, dp))
    return best


def strain_axes(ax):
    ax.set_xscale("log")
    ax.set_xlim(0.1, 1e5)
    ax.set_ylim(11.0, 0.0)
    ax.set_xlabel("Time after loading (min)")
    ax.grid(True, which="major", color="#dee2e6", linewidth=0.6)
    ax.set_axisbelow(True)


def main():
    FIGS.mkdir(parents=True, exist_ok=True)
    observed = read_csv("observed.csv")
    ref_e = read_csv("reference_ssc.csv")
    reference = {s: np.column_stack([d[:, 0], (E0_UNIFORM - d[:, 1]) / (1 + E0_UNIFORM) * 100]) for s, d in ref_e.items()}

    # ---- 1. blind run against the measurements ---------------------------
    print("1. Blind run (elements, Table 3) against measured strain [%]")
    blind = {s: run(load_case("elements", s), s) for s in SPECIMENS}
    print("specimen  t_min  measured  computed  difference")
    for s in SPECIMENS:
        tm, eps, _ = blind[s]
        d = observed[s]
        for t in TABLE_TIMES + [d[-1, 0]]:
            m, c = at(t, d[:, 0], d[:, 1]), at(t, tm, eps)
            print(f"{s:8s} {t:7.0f} {m:8.2f} {c:9.2f} {c - m:+10.2f}")
        print(f"{s:8s} rms over all readings: {rms(load_case('elements', s), s, d):.2f} % strain")
        # time to reach 5 % strain
        t5m = np.exp(np.interp(5.0, d[:, 1], np.log(d[:, 0])))
        t5c = np.exp(np.interp(5.0, eps, np.log(tm)))
        print(f"{s:8s} time to 5 % strain: measured {t5m:.0f} min, computed {t5c:.0f} min, ratio {t5c / t5m:.2f}")

    # ---- 2. calibration on the thin specimen only ------------------------
    k_grid = np.round(np.arange(1.0, 2.61, 0.1), 2)
    pop_grid = np.arange(-60.0, 20.1, 5.0)
    err, kf, dp = search(lambda: load_case("elements", "H2"), "H2", observed["H2"], k_grid, pop_grid)
    print(f"\n2. Calibrated on H2 only: k factor {kf:.1f}, shift of preconsolidation stress {dp:+.0f} kPa, rms {err:.2f} %")
    calibrated = {s: run(changed(load_case("elements", s), kf, dp), s) for s in SPECIMENS}
    print("specimen  t_min  measured  computed  difference")
    for s in SPECIMENS:
        tm, eps, _ = calibrated[s]
        d = observed[s]
        for t in TABLE_TIMES + [d[-1, 0]]:
            m, c = at(t, d[:, 0], d[:, 1]), at(t, tm, eps)
            print(f"{s:8s} {t:7.0f} {m:8.2f} {c:9.2f} {c - m:+10.2f}")
        print(f"{s:8s} rms over all readings: {rms(changed(load_case('elements', s), kf, dp), s, d):.2f} % strain")

    fig, axes = plt.subplots(1, 2, figsize=(7.0, 4.2), sharey=True)
    for ax, runs, title in ((axes[0], blind, "Blind run"), (axes[1], calibrated, "k and preconsolidation fitted on H2")):
        for s in SPECIMENS:
            d = observed[s]
            ax.plot(d[:, 0], d[:, 1], MARKERS[s], color=MEASURED, markersize=3.5, markerfacecolor="white",
                    label=f"measured {s} ({SPECIMENS[s] * 1000:.0f} mm)")
            ax.plot(runs[s][0], runs[s][1], "-", color=MODEL, linewidth=1.5, label="model" if s == "H2" else None)
        strain_axes(ax)
        ax.set_title(title, fontsize=9)
    axes[0].set_ylabel("Average strain of the load stage (%)")
    axes[0].legend(fontsize=7, loc="lower left")
    for s, (x, y) in {"H2": (4.0, 2.6), "H10": (60.0, 1.3), "H20": (900.0, 2.6)}.items():
        axes[0].annotate(s, (x, y), fontsize=8, color=MODEL)
    fig.tight_layout()
    fig.savefig(FIGS / "osaka-thickness_strain.png", dpi=160, facecolor="white")
    plt.close(fig)

    # ---- 3. uniform void ratio against the published SSC computation -------
    print("\n3. Uniform initial void ratio against the published SSC computation, strain [%]")
    uniform = {s: run(load_case("uniform", s), s) for s in SPECIMENS}
    print("specimen  t_min  published  computed  difference")
    for s in SPECIMENS:
        tm, eps, _ = uniform[s]
        d = reference[s]
        for t in [10.0, 100.0, 1000.0, 10000.0, d[-1, 0]]:
            m, c = at(t, d[:, 0], d[:, 1]), at(t, tm, eps)
            print(f"{s:8s} {t:7.0f} {m:9.2f} {c:9.2f} {c - m:+10.2f}")
        print(f"{s:8s} rms: {rms(load_case('uniform', s), s, d):.2f} % strain")
    err, kf_r, dp_r = search(lambda: load_case("uniform", "H2"), "H2", reference["H2"], k_grid, pop_grid)
    print(f"change that brings the model onto the published H2 curve: k factor {kf_r:.1f}, shift {dp_r:+.0f} kPa, rms {err:.2f} %")
    shifted = {s: run(changed(load_case("uniform", s), kf_r, dp_r), s) for s in SPECIMENS}
    for s in SPECIMENS:
        print(f"{s:8s} rms with that change: {rms(changed(load_case('uniform', s), kf_r, dp_r), s, reference[s]):.2f} % strain")

    fig, ax = plt.subplots(figsize=(7.0, 4.2))
    for s in SPECIMENS:
        d = reference[s]
        ax.plot(d[:, 0], d[:, 1], linestyle=(0, (4, 2)), color=REFERENCE, linewidth=1.2, label="SSC in PLAXIS, Wu et al. (2025) Fig. 7(b)" if s == "H2" else None)
        ax.plot(uniform[s][0], uniform[s][1], "-", color=MODEL, linewidth=1.5, label="model, published input" if s == "H2" else None)
        ax.plot(shifted[s][0], shifted[s][1], "-", color=MODEL, linewidth=0.8, alpha=0.6,
                label=f"model, k x {kf_r:.1f}, preconsolidation {dp_r:+.0f} kPa" if s == "H2" else None)
    for s, (x, y) in {"H2": (3.0, 2.6), "H10": (50.0, 1.6), "H20": (1100.0, 2.6)}.items():
        ax.annotate(s, (x, y), fontsize=8, color=MODEL)
    strain_axes(ax)
    ax.set_ylabel("Average strain of the load stage (%)")
    ax.legend(fontsize=8, loc="lower left")
    fig.tight_layout()
    fig.savefig(FIGS / "osaka-thickness_reference.png", dpi=160, facecolor="white")
    plt.close(fig)

    # ---- 4. effect of thickness: pore pressure at the base, strain at EOP ---
    print("\n4. Uniform initial void ratio: base pore pressure and end of primary (2 % of the load left at the base)")
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 4.2))
    for s in SPECIMENS:
        tm, eps, u = uniform[s]
        i = np.argmax(u < 0.02 * LOAD)
        t_eop = np.exp(np.interp(np.log(0.02 * LOAD), np.log(u[i - 1:i + 1][::-1]), np.log(tm[i - 1:i + 1][::-1])))
        e_eop = at(t_eop, tm, eps)
        t_stall = tm[np.argmax(u < 0.99 * LOAD)]
        print(f"{s:4s} t_EOP = {t_eop:8.0f} min, strain at EOP = {e_eop:.2f} %, base pore pressure above 99 % of the load until {t_stall:.1f} min,"
              f" largest value {u.max():.1f} kPa, strain at 20000 min = {at(20000.0, tm, eps):.2f} %")
        axes[0].plot(tm, u, "-", color=MODEL, linewidth=1.5)
        axes[1].plot(tm, eps, "-", color=MODEL, linewidth=1.5)
        axes[1].plot([t_eop], [e_eop], "o", color=REFERENCE, markersize=5, label="end of primary (model)" if s == "H2" else None)
    for s, x in {"H2": 6.0, "H10": 150.0, "H20": 900.0}.items():
        axes[0].annotate(s, (x, 330.0), fontsize=8, color=MODEL)
    for ax in axes:
        ax.set_xscale("log")
        ax.set_xlim(0.1, 1e5)
        ax.set_xlabel("Time after loading (min)")
        ax.grid(True, which="major", color="#dee2e6", linewidth=0.6)
    axes[0].set_ylabel("Excess pore pressure at the base (kPa)")
    axes[1].set_ylabel("Average strain of the load stage (%)")
    axes[1].set_ylim(11.0, 0.0)
    axes[1].legend(fontsize=8, loc="lower left")
    fig.tight_layout()
    fig.savefig(FIGS / "osaka-thickness_pore_pressure.png", dpi=160, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
