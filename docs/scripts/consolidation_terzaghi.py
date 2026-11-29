"""Degree of consolidation by hand against the Terzaghi model, for
docs/theory/consolidation.md.

One clay layer of 6 m, drained at the top and impervious at the base, under
an instant uniform load. Three variants: drains only (cv negligible),
drains with vertical flow, and vertical flow only.

Method A, by hand: the degree of consolidation U(t) of the layer from the
closed forms (Terzaghi series, Hansbo, Carrillo), the effective stress of
every sublayer set to s'0 + U(t) q, and the abc-isotache strain at that
stress history by quadrature. A second hand variant multiplies the drained
settlement (U = 1 from t = 0) by U(t). Nothing of the model is used.

Method B, the model: isotache_settlement with consolidation = "terzaghi".

Run from the repository root:  python3 docs/scripts/consolidation_terzaghi.py
Writes docs/assets/figures/consolidation_terzaghi.png and prints the tables
of docs/theory/consolidation.md.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import isotache_settlement as iso

GAMMA_W = 9.81
H = 6.0  # clay thickness = drainage length [m]
DZ = 0.05  # cell size of the model = sublayer of the hand calculation [m]
GAMMA = 15.0  # kN/m3, water table at the surface
A, B, C = 0.02, 0.15, 0.008  # linear strain
POP = 15.0  # kPa
CV, CH = 0.01, 0.02  # m2/day
Q = 40.0  # load [kPa]
TAU0 = 1.0  # day
T_END = 10000.0
TIMES = [10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0]

SPACING, DW, DS, KH_KS = 1.5, 0.066, 0.15, 3.0  # drains, triangular pattern
DE = 1.05 * SPACING
_N2, _S2 = (DE / DW) ** 2, (DS / DW) ** 2
# Hansbo (1981), full expression with smear
MU = (_N2 / (_N2 - 1) * (np.log(DE / DS) + KH_KS * np.log(DS / DW) - 0.75)
      + _S2 / (_N2 - 1) * (1 - _S2 / (4 * _N2))
      + KH_KS / (_N2 - 1) * ((_S2 * _S2 - 1) / (4 * _N2) - _S2 + 1))

MODEL = "#0b7285"
REFERENCE = "#e8590c"


def case(drains, cv):
    clay = dict(name="clay", gamma_unsat=GAMMA, gamma_sat=GAMMA, a=A, b=B, c=C,
                cv=cv, ch=CH, pop=POP)
    c = dict(
        surface=[[-1.0, 0.0], [1.0, 0.0]],
        phreatic_level=0.0,
        settings=dict(strain="linear", consolidation="terzaghi", bottom="impervious",
                      dz=DZ, dt0=1e-3, growth=1.02, dt_max=1e9, t_end=T_END),
        soil=[clay],
        layer=[dict(soil="clay", base=[[-1.0, -H], [1.0, -H]])],
        load=[dict(time=0.0, points=[[-1e7, Q], [1e7, Q]])],
        output=dict(xs=[0.0], times=[T_END]),
    )
    if drains:
        c["drains"] = dict(x_min=-1.0, x_max=1.0, spacing=SPACING, pattern="triangular",
                           dw=DW, ds=DS, kh_ks=KH_KS, length=H)
    return c


def degree_by_hand(t, drains, cv):
    """U(t) of the layer: Terzaghi series for single drainage, Hansbo for the
    drains, and Carrillo's product rule for the two together."""
    m = (2 * np.arange(2000) + 1) * np.pi / 2
    tv = cv * np.asarray(t)[:, None] / H**2
    uv = 1 - np.sum(2 / m**2 * np.exp(-(m**2) * tv), axis=1)
    if not drains:
        return uv
    uh = 1 - np.exp(-8 * CH * np.asarray(t) / (MU * DE**2))
    return 1 - (1 - uv) * (1 - uh)


def settlement_by_hand(t, u_deg):
    """Method A. Per sublayer: s' = s'0 + U(t) q, and the abc-isotache strain
        eps = a ln(s'/s'0) + c ln(1 + (1/tau0) int_0^t (s'/s'p0)^((b-a)/c) dt)
    which is the creep law integrated exactly; the integral by the trapezium
    rule on the fine time grid `t`. Linear strain: settlement = sum h eps."""
    z = (np.arange(round(H / DZ)) + 0.5) * DZ
    se0 = (GAMMA - GAMMA_W) * z
    se = se0[:, None] + u_deg[None, :] * Q
    rate = (se / (se0[:, None] + POP)) ** ((B - A) / C) / TAU0
    integral = np.concatenate(
        [np.zeros((len(z), 1)), np.cumsum(0.5 * (rate[:, 1:] + rate[:, :-1]) * np.diff(t), axis=1)], axis=1)
    eps = A * np.log(se / se0[:, None]) + C * np.log1p(integral)
    return DZ * eps.sum(axis=0)


def main():
    print(f"De = {DE:.3f} m, mu = {MU:.3f}, Tv = 1 at {H * H / CV:.0f} day, "
          f"Uh = 0.5 at {np.log(2) * MU * DE**2 / (8 * CH):.1f} day")
    # time grid of the hand calculation: dense near t = 0, where U ~ sqrt(t)
    th = np.concatenate([[0.0], np.geomspace(1e-6, T_END, 6000)])
    drained = settlement_by_hand(th, np.ones_like(th))
    variants = [("drains only", True, 1e-9), ("drains and vertical flow", True, CV),
                ("vertical flow only", False, CV)]
    fig, axes = plt.subplots(1, 3, figsize=(9.5, 3.8), sharey=True)
    for ax, (name, drains, cv) in zip(axes, variants):
        res = iso.column(case(drains, cv), 0.0)
        tm, sm = np.asarray(res.t), np.asarray(res.settlement)
        um = 1 - np.asarray(res.u_avg) / Q  # degree of consolidation of the model
        ua = degree_by_hand(th, drains, cv)
        sa = settlement_by_hand(th, ua)
        sd = ua * drained

        print(f"\n{name}: {len(tm) - 1} steps")
        print("| t [day] | U hand | U model | A: stress [m] | A: U x drained [m] | B: model [m] | B - A stress [m] |")
        for t in TIMES:
            u1, u2 = np.interp(t, th, ua), np.interp(t, tm, um)
            s1, s2, s3 = np.interp(t, th, sa), np.interp(t, tm, sm), np.interp(t, th, sd)
            print(f"| {t:.0f} | {u1:.4f} | {u2:.4f} | {s1:.4f} | {s3:.4f} | {s2:.4f} | {s2 - s1:+.4f} |")
        keep = tm > 0
        du = um[keep] - np.interp(tm[keep], th, ua)
        ds = sm[keep] - np.interp(tm[keep], th, sa)
        dd = sm[keep] - np.interp(tm[keep], th, sd)
        i, j, k = np.argmax(np.abs(du[1:])) + 1, np.argmax(np.abs(ds)), np.argmax(np.abs(dd))
        print(f"largest difference in U after the first step: {du[i]:+.4f} at {tm[keep][i]:.3g} day")
        print(f"largest difference in settlement, B - A stress: {ds[j]:+.4f} m at {tm[keep][j]:.3g} day")
        print(f"largest difference in settlement, B - A U x drained: {dd[k]:+.4f} m at {tm[keep][k]:.3g} day")

        # the model solid, the hand methods dashed, as in the validation figures
        ax.semilogx(tm[keep], sm[keep], color=MODEL, label="B, the model")
        ax.semilogx(th[1:], sa[1:], "--", color=REFERENCE, label="A by hand, U on the stress")
        ax.semilogx(th[1:], sd[1:], "--", color="#f08c00", label="A by hand, U x drained")
        ax.set_title(name, fontsize=9)
        ax.set_xlim(0.1, T_END)
        ax.set_xlabel("time [day]")
        ax.grid(True, which="both", color="#dee2e6", lw=0.5)
    print(f"\ndrained settlement (U = 1 from t = 0) at {T_END:.0f} day: {drained[-1]:.4f} m")

    axes[0].set_ylabel("settlement [m]")
    axes[0].invert_yaxis()
    axes[0].legend(fontsize=8, loc="lower left")
    fig.tight_layout()
    out = Path("docs/assets/figures/consolidation_terzaghi.png")
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=160, facecolor="white")
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
