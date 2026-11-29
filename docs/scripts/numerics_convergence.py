"""Convergence study for docs/theory/numerics.md.

Terzaghi consolidation of a 5 m clay layer, drained at the top and
impervious at the base, solved with isotache_settlement for a range of cell
sizes and time-grid parameters. The error is the difference in the average
degree of consolidation between the model and the series solution.

Run from the repository root:  python3 docs/scripts/numerics_convergence.py
Writes docs/assets/figures/numerics_convergence.png and prints the tables
of docs/theory/numerics.md.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import isotache_settlement as iso

GAMMA_W = 9.81
H = 5.0  # clay thickness = drainage length [m]
CAP = 0.1  # thickness of the stiff, permeable cap [m]
A = 0.01  # a of the clay (linear strain)
KV = 1.0e-4  # m/day
SE = 100.0  # uniform initial effective stress in the clay [kPa]
Q = 0.01  # load [kPa]; small, so that cv stays constant
CV = KV * SE / (GAMMA_W * A)  # m2/day
TVS = [0.05, 0.2, 0.8]
FINE_DT0, FINE_GROWTH = 1e-3, 1.00002  # time grid of the cell-size study

MODEL = "#0b7285"
REFERENCE = "#e8590c"


def case(dz, dt0, growth, dt_max, t_end):
    """Case dict. The cap weighs 100 kPa under water and the clay has no
    submerged weight, so the effective stress in the clay is 100 kPa at
    every depth. Creep is off (c = 0) and POP is large, so the clay is
    elastic with stiffness se/a."""
    cap = dict(name="cap", gamma_unsat=SE / CAP + GAMMA_W, gamma_sat=SE / CAP + GAMMA_W,
               a=1e-9, b=1e-8, c=0.0, kv=1e3, kh=1e3, pop=1e6)
    clay = dict(name="clay", gamma_unsat=GAMMA_W, gamma_sat=GAMMA_W,
                a=A, b=10 * A, c=0.0, kv=KV, kh=KV, pop=1e6)
    return dict(
        surface=[[-1.0, 0.0], [1.0, 0.0]],
        phreatic_level=0.0,
        settings=dict(strain="linear", bottom="impervious", dz=dz,
                      dt0=dt0, growth=growth, dt_max=dt_max, t_end=t_end),
        soil=[cap, clay],
        layer=[dict(soil="cap", base=[[-1.0, -CAP], [1.0, -CAP]]),
               dict(soil="clay", base=[[-1.0, -CAP - H], [1.0, -CAP - H]])],
        load=[dict(time=0.0, points=[[-1e7, Q], [1e7, Q]])],
        output=dict(xs=[0.0], times=[t_end]),
    )


def exact_u(tv):
    """Average excess pore pressure over the load, Terzaghi, one-way drainage."""
    m = (2 * np.arange(400) + 1) * np.pi / 2
    return float(np.sum(2 / m**2 * np.exp(-(m**2) * tv)))


def model_u(tv, dz, dt0, growth, dt_max=1e9):
    """Average excess pore pressure in the clay over the load at Tv. The run
    ends at the output time, so the value is a computed step, not an
    interpolation."""
    t = tv * H * H / CV
    res = iso.run(case(dz, dt0, growth, dt_max, t))
    prof = res.profile(0, 0)
    u = np.asarray(prof["u"])
    z = np.asarray(prof["z0"])
    steps = len(res.timeseries(0)["t"]) - 1
    return float(u[z > CAP].mean()) / Q, steps


def errors(dz, dt0, growth, dt_max=1e9):
    """Model minus exact average u/q at each Tv, and the number of steps of
    the last run."""
    out, steps = [], 0
    for tv in TVS:
        u, steps = model_u(tv, dz, dt0, growth, dt_max)
        out.append(u - exact_u(tv))
    return out, steps


def row(first, e):
    return f"| {first} | " + " | ".join(f"{v:+.2e}" for v in e) + " |"


def main():
    t1 = H * H / CV
    print(f"cv = {CV:.5f} m2/day, Tv = 1 at t = {t1:.1f} day")

    # 1. cell size, with a time grid fine enough to leave only the error
    # of the cells
    dzs = [1.0, 0.5, 0.25, 0.1, 0.05, 0.025]
    e_dz = []
    print("\ndz [m] | cells | error at Tv = 0.05, 0.2, 0.8")
    for dz in dzs:
        e, _ = errors(dz, FINE_DT0, FINE_GROWTH)
        e_dz.append(e)
        print(row(f"{dz} | {round(H / dz)}", e))

    # 2. growth factor, fine cells, default dt0
    growths = [2.0, 1.5, 1.3, 1.15, 1.05, 1.02, 1.01]
    e_g, n_g = [], []
    print("\ngrowth | steps to Tv = 0.8 | error at Tv = 0.05, 0.2, 0.8")
    for g in growths:
        e, steps = errors(0.025, 0.01, g)
        e_g.append(e)
        n_g.append(steps)
        print(row(f"{g} | {steps}", e))

    # 3. first step, fine cells, default growth
    dt0s = [10.0, 1.0, 0.1, 0.01, 1e-3, 1e-4]
    print("\ndt0 [day] | steps to Tv = 0.8 | error at Tv = 0.05, 0.2, 0.8")
    for dt0 in dt0s:
        e, steps = errors(0.025, dt0, 1.15)
        print(row(f"{dt0} | {steps}", e))

    # 4. largest step, fine cells, default dt0 and growth
    print("\ndt_max [day] | steps to Tv = 0.8 | error at Tv = 0.05, 0.2, 0.8")
    for dt_max in [250.0, 20.0, 5.0, 2.0, 1.0, 0.5]:
        e, steps = errors(0.025, 0.01, 1.15, dt_max)
        print(row(f"{dt_max} | {steps}", e))

    # 5. the defaults of the case file with the cell size of the example
    e, steps = errors(0.1, 0.01, 1.15)
    print(f"\ndz = 0.1, dt0 = 0.01, growth = 1.15: {steps} steps, errors "
          + ", ".join(f"{v:+.2e}" for v in e))

    e_dz, e_g = np.abs(np.array(e_dz)), np.abs(np.array(e_g))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7, 4.2))
    styles = ["-o", "-s", "-^"]
    for k, tv in enumerate(TVS):
        ax1.loglog(dzs, e_dz[:, k], styles[k], color=MODEL, ms=4, alpha=1 - 0.3 * k,
                   label=f"model, $T_v$ = {tv}")
        ax2.loglog(np.array(growths) - 1, e_g[:, k], styles[k], color=MODEL, ms=4,
                   alpha=1 - 0.3 * k, label=f"model, $T_v$ = {tv}")
    ref = np.array([dzs[0], dzs[-1]])
    ax1.loglog(ref, 0.3 * e_dz[0, 2] * (ref / dzs[0]) ** 2, "--", color=REFERENCE, label="slope 2")
    ref = np.array([growths[0] - 1, growths[-1] - 1])
    ax2.loglog(ref, 0.5 * e_g[-1, 0] * ref / (growths[-1] - 1), "--", color=REFERENCE, label="slope 1")
    ax1.set_xlabel("cell size dz [m]")
    ax1.set_ylabel("error in average $u/q$ [-]")
    ax1.set_title(f"dt0 = {FINE_DT0} day, growth = {FINE_GROWTH}", fontsize=9)
    ax2.set_xlabel("growth - 1 [-]")
    ax2.set_title("dz = 0.025 m, dt0 = 0.01 day", fontsize=9)
    for ax in (ax1, ax2):
        ax.grid(True, which="both", color="#dee2e6", lw=0.5)
        ax.legend(fontsize=8)
    fig.tight_layout()
    out = Path("docs/assets/figures/numerics_convergence.png")
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=160, facecolor="white")
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
