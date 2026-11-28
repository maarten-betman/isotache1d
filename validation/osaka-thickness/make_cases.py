"""Write the case files of the Osaka Bay clay (Ma11) thickness benchmark.

Run from the repository root:  python3 validation/osaka-thickness/make_cases.py

All numbers come from Wu et al. (2025), Tables 2 and 3, except where the
comment says "assumed" or "read from Fig. 7(b)". See docs/validation/osaka-thickness.md.
"""

from pathlib import Path

HERE = Path(__file__).resolve().parent

# --- published input (Wu et al. 2025, Table 2 and its notes) ---------------
RHO_C = 0.30        # slope of the compression line in ln e - ln sigma'
RHO_R = 0.022       # slope of the recompression line in ln e - ln sigma'
RHO_ALPHA = 0.009   # creep slope in ln e - ln t
SIG_V0 = 489.0      # kPa, effective stress before the long-term stage
SIG_END = 1078.0    # kPa, stress of the long-term stage
SIG_P_REF = 720.0   # kPa, preconsolidation stress at the average void ratio
KV0_M_PER_S = 2.55e-10
CK_VOID_RATIO = 1.15    # k = kv0 * 10^((e - e0)/Ck)
E0_UNIFORM = 1.275      # read from Fig. 7(b), +/- 0.002

# Table 3: (initial void ratio, preconsolidation stress in kPa) per element
ELEMENTS = {
    "h2": (0.010, [(1.2267, 727), (1.2330, 713)]),
    "h10": (0.020, [(1.3102, 607), (1.2146, 814), (1.2390, 752), (1.2654, 692), (1.2346, 763)]),
    "h20": (0.020, [(1.2836, 738), (1.2842, 737), (1.3106, 681), (1.3165, 669), (1.2691, 772),
                    (1.2642, 784), (1.2721, 765), (1.3082, 685), (1.2940, 715), (1.3151, 672)]),
}
DURATION_DAY = {"h2": 14.7, "h10": 31.7, "h20": 52.5}   # long-term stage

# --- devices of this model (assumed) ---------------------------------------
GAMMA_W = 9.81
T_BALLAST = 0.1                       # m, layer that brings the clay to SIG_V0
GAMMA_BALLAST = SIG_V0 / T_BALLAST + GAMMA_W
GS = 2.67                             # specific gravity (Wu et al. 2025, text)
DZ = 0.0005                           # m


def clay(name, e0, sig_p):
    f = e0 / (1.0 + e0)
    gamma = (GS + e0) / (1.0 + e0) * GAMMA_W
    return f"""
[[soil]]
name = "{name}"
gamma_unsat = {gamma:.2f}
gamma_sat = {gamma:.2f}     # from Gs = {GS} and e0, saturated
a = {RHO_R * f:.6f}         # rho_r e0/(1+e0) = kappa*/2
b = {RHO_C * f:.6f}         # rho_c e0/(1+e0) = lambda*
c = {RHO_ALPHA * f:.6f}         # rho_alpha e0/(1+e0) = mu*
kv = {KV0_M_PER_S * 86400.0:.5e}    # {KV0_M_PER_S} m/s
kh = {KV0_M_PER_S * 86400.0:.5e}    # not used (no drains)
ck = {CK_VOID_RATIO / (1.0 + e0):.5f}          # Ck/(1+e0), Ck = {CK_VOID_RATIO}
pop = {sig_p - SIG_V0:.1f}         # preconsolidation stress {sig_p:.0f} kPa minus {SIG_V0:.0f} kPa
"""


def case(title, soils, layers, t_end):
    text = f"""# {title}
# Osaka Bay clay Ma11, inter-connected consolidation test of Watabe et al.
# (2008), input of Wu et al. (2025). Written by make_cases.py; do not edit.
# Units: m, day, kPa, kN/m3. One vertical at x = 0.

surface = [[-2000.0, 0.0], [2000.0, 0.0]]
phreatic_level = 0.0

[settings]
strain = "linear"       # the published parameters are used with strain on the height at {SIG_V0:.0f} kPa
bottom = "impervious"   # drained at the top only
dz = {DZ}
dt0 = 1e-7              # day; the first reading is at 0.1 min = 7e-5 day
growth = 1.05
dt_max = 1.0

# Ballast: brings the clay to {SIG_V0:.0f} kPa before loading. Stiff, without
# creep, very permeable. {T_BALLAST} m * ({GAMMA_BALLAST:.2f} - {GAMMA_W}) kN/m3 = {SIG_V0:.0f} kPa.
[[soil]]
name = "ballast"
gamma_unsat = {GAMMA_BALLAST:.2f}
gamma_sat = {GAMMA_BALLAST:.2f}
a = 1e-9
b = 2e-9
c = 0.0
kv = 100.0
kh = 100.0
ocr = 1000.0
{soils}
[[layer]]
soil = "ballast"
base = [[-2000.0, {-T_BALLAST:.4f}], [2000.0, {-T_BALLAST:.4f}]]
{layers}
# Long-term stage: {SIG_V0:.0f} -> {SIG_END:.0f} kPa at t = 0, 2000 m wide so that the stress is uniform.
[[load]]
time = 0.0
points = [[-1000.0, {SIG_END - SIG_V0:.1f}], [1000.0, {SIG_END - SIG_V0:.1f}]]

[output]
xs = [0.0]
times = [0.001, 0.01, 0.1, 1.0, 10.0, {t_end}]
"""
    return text


def layer(name, base):
    return f"""
[[layer]]
soil = "{name}"
base = [[-2000.0, {base:.4f}], [2000.0, {base:.4f}]]
"""


def main():
    for spec, (h_el, elements) in ELEMENTS.items():
        n = len(elements)
        height = n * h_el
        # uniform: the same void ratio and preconsolidation stress everywhere
        text = case(
            f"{spec.upper()}, {height * 1000:.0f} mm, uniform initial void ratio {E0_UNIFORM}",
            clay("ma11", E0_UNIFORM, SIG_P_REF),
            layer("ma11", -T_BALLAST - height),
            DURATION_DAY[spec],
        )
        (HERE / f"case_uniform_{spec}.toml").write_text(text)
        # elements: void ratio and preconsolidation stress of each element (Table 3),
        # element 1 at the drained top (assumed)
        soils = "".join(clay(f"element{i + 1}", e0, sp) for i, (e0, sp) in enumerate(elements))
        layers = "".join(layer(f"element{i + 1}", -T_BALLAST - (i + 1) * h_el) for i in range(n))
        text = case(
            f"{spec.upper()}, {height * 1000:.0f} mm, {n} elements of {h_el * 1000:.0f} mm with their own void ratio",
            soils, layers, DURATION_DAY[spec],
        )
        (HERE / f"case_elements_{spec}.toml").write_text(text)


if __name__ == "__main__":
    main()
