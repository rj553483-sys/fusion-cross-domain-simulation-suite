"""
Structural Validator (Paper III) - Phase 5 of the cross-domain suite.

PRIMARY criterion (aligned with paper-III-vacuum-vessel-mechanics v3.0.0):
physics-derived isotropic ductile qualification of the Inconel 718 shear-key pins.
  1. EM disruption loads from (I_halo, TPF, B_0, R_0, a):
       p_EM = K_peak * B_0,  F_lat = 0.5 * (TPF - 1) * I_halo * B_0 * (2 * a)
  2. 18-sector shear-key pin static stresses (cantilever bending sigma_1, bearing
     compression sigma_2, Jourawski circular-section transverse shear tau_13), with
     peak pin load F_pin = 2 * F_lat / N_pins.
  3. SDOF modal properties (m_eff from the vessel shell mass, k_eff from 18
     Timoshenko bending/shear pins) and the peak transient half-sine DAF over the
     50-200 Hz halo sweep, integrated with scipy.integrate.solve_ivp.
  4. Peak transient pin stresses = DAF * static stresses; isotropic von Mises
     equivalent stress and Tresca / ASME BPVC Section III stress intensity, with
     yield factors of safety against the cited Inconel 718 1030 K yield (940 MPa,
     Sorbom et al. 2015 Sec. 5.5.1) and SMC-045 RT minimum yield (1034.2 MPa).

At the Paper III v3.0.0 nominal case (I_halo = 1.8 MA, B_0 = 9.2 T, ARC geometry):
  DAF = 1.6469, peak pin stresses (sigma_1, sigma_2, tau_13) = (-444.88, -305.74, 296.59) MPa,
  sigma_vm = 647.52 MPa, Tresca S_int = 679.95 MPa,
  FoS_vM(1030 K) = 1.4517, FoS_Tresca(1030 K) = 1.3825.

LEGACY screening metric (retained for comparison only): 2D plane-stress anisotropic
Tsai-Wu polynomial f_TW and quadratic Strength Reserve Ratio SRR, evaluated on the
legacy shared-constants v2.1.0 anisotropic Inconel 718 strengths (X_T=965, X_C=1100,
Y_T=860, Y_C=980, S_13=550 MPa). No primary source is cited for those anisotropic
values. On the Paper III peak transient pin stress state the legacy metric gives
f_TW = 0.3442, SRR = 1.6170.

Legacy standalone reference state (-158.5, -110.0, 180.0 MPa nominal; DAF = 1.85),
kept only so the legacy Tsai-Wu functions retain their historical defaults:
  f_TW = 0.3674, SRR = 1.5969, sigma_vm = 632.76 MPa, vM reserve = 1.4856.
This legacy state is NOT the Phase 5 baseline.

Material reference:
  Inconel 718 elevated-temperature yield strength ~ 940 MPa (Sorbom et al. 2015 / ARC);
  Special Metals SMC-045 (AMS 5662/5663 RT minimum 0.2% yield 150 ksi = 1034.2 MPa).
"""

import math

from scipy.integrate import solve_ivp

# Legacy anisotropic Inconel 718 strengths (MPa), shared-constants schema v2.1.0.
# Used ONLY by the legacy Tsai-Wu screening comparison; no primary source is cited.
XT, XC = 965.0, 1100.0
YT, YC = 860.0, 980.0
S13 = 550.0

# Cited Inconel 718 yield strengths
INCONEL_718_YIELD_MPA = 940.0                 # 1030 K, Sorbom et al. 2015 Sec. 5.5.1
INCONEL_718_YIELD_RT_MIN_MPA = 150.0 * 6.894757  # 1034.21 MPa, SMC-045 AMS 5662/5663 min

# Legacy standalone reference state (NOT the Phase 5 baseline)
SIGMA1_REF, SIGMA2_REF, TAU13_REF, DAF_REF = -158.5, -110.0, 180.0, 1.85

# Paper III v3.0.0 ARC-class vacuum vessel & 18-sector shear-key support geometry
# (B. N. Sorbom et al., Fusion Eng. Des. 100 (2015) 378-405, Table 7 & Sec. 5.5.1)
ARC_VESSEL_GEOMETRY = {
    "R0_m": 3.30,
    "a_m": 1.13,
    "B0_T": 9.2,
    "Ip_MA": 7.8,
    "TPF": 2.0,
    "t_wall_m": 0.04,
    "N_sectors": 18,
    "d_pin_m": 0.14,
    "t_lug_m": 0.08,
    "e_pin_m": 0.035,
    "L_eff_m": 0.18,
}
I_HALO_NOMINAL_MA = 1.8   # Paper III v3.0.0 nominal halo-current case
RHO_INCONEL_718 = 8190.0  # kg/m^3, SMC-045
E_INCONEL_718_1030K_PA = 160.0e9  # Pa at ~1030 K, SMC-045
NU_INCONEL_718 = 0.29
SDOF_DAMPING_ZETA = 0.05


def tsai_wu_coefficients():
    F1 = 1.0 / XT - 1.0 / XC
    F2 = 1.0 / YT - 1.0 / YC
    F11 = 1.0 / (XT * XC)
    F22 = 1.0 / (YT * YC)
    F66 = 1.0 / (S13 ** 2)
    F12 = -0.5 * math.sqrt(F11 * F22)
    return F1, F2, F11, F22, F66, F12


def _quadratic_and_linear(sigma1, sigma2, tau13, DAF):
    F1, F2, F11, F22, F66, F12 = tsai_wu_coefficients()
    s1, s2, t13 = DAF * sigma1, DAF * sigma2, DAF * tau13
    A = F11 * s1 ** 2 + F22 * s2 ** 2 + 2.0 * F12 * s1 * s2 + F66 * t13 ** 2
    B = F1 * s1 + F2 * s2
    return A, B


def tsai_wu_polynomial(sigma1: float, sigma2: float, tau13: float, DAF: float = 1.0) -> float:
    """Exact unanchored Tsai-Wu tensor polynomial on the DAF-amplified stress state."""
    A, B = _quadratic_and_linear(sigma1, sigma2, tau13, DAF)
    return float(A + B)


def strength_reserve_quadratic(sigma1: float, sigma2: float, tau13: float, DAF: float = 1.0) -> float:
    """Exact positive root R of A*R^2 + B*R - 1 = 0 on the DAF-amplified stress state."""
    A, B = _quadratic_and_linear(sigma1, sigma2, tau13, DAF)
    if A <= 0.0:
        return math.inf
    return float((-B + math.sqrt(B ** 2 + 4.0 * A)) / (2.0 * A))


def calc_tsai_wu_metric(
    sigma1: float = SIGMA1_REF,
    sigma2: float = SIGMA2_REF,
    tau13: float = TAU13_REF,
    DAF: float = DAF_REF,
) -> float:
    """Computes the exact unanchored 3D anisotropic Tsai-Wu failure metric f_TW."""
    return tsai_wu_polynomial(sigma1, sigma2, tau13, DAF)


def calc_strength_reserve_ratio(
    sigma1: float = SIGMA1_REF,
    sigma2: float = SIGMA2_REF,
    tau13: float = TAU13_REF,
    DAF: float = DAF_REF,
) -> float:
    """Computes the exact unanchored Strength Reserve Ratio SRR from A*R^2 + B*R - 1 = 0."""
    return strength_reserve_quadratic(sigma1, sigma2, tau13, DAF)


def calc_von_mises_stress(
    sigma1: float = SIGMA1_REF,
    sigma2: float = SIGMA2_REF,
    tau13: float = TAU13_REF,
    DAF: float = DAF_REF,
) -> float:
    """Computes DAF-amplified plane-stress + transverse-shear von Mises stress (MPa)."""
    s1, s2, t13 = DAF * sigma1, DAF * sigma2, DAF * tau13
    return float(math.sqrt(s1 ** 2 - s1 * s2 + s2 ** 2 + 3.0 * (t13 ** 2)))


def calc_von_mises_reserve_ratio(
    sigma1: float = SIGMA1_REF,
    sigma2: float = SIGMA2_REF,
    tau13: float = TAU13_REF,
    DAF: float = DAF_REF,
    sigma_yield_MPa: float = INCONEL_718_YIELD_MPA,
) -> float:
    """Computes von Mises yield reserve ratio sigma_yield / sigma_vm."""
    vm = calc_von_mises_stress(sigma1, sigma2, tau13, DAF)
    if vm <= 0.0:
        return math.inf
    return float(sigma_yield_MPa / vm)


def validate_structural_tsaiwu(
    sigma1: float = SIGMA1_REF,
    sigma2: float = SIGMA2_REF,
    tau13: float = TAU13_REF,
    DAF: float = DAF_REF,
    sigma_yield_MPa: float = INCONEL_718_YIELD_MPA,
) -> dict:
    """Executes unanchored structural Tsai-Wu and von Mises yield validation check."""
    f_tw = calc_tsai_wu_metric(sigma1, sigma2, tau13, DAF)
    srr = calc_strength_reserve_ratio(sigma1, sigma2, tau13, DAF)
    vm_stress = calc_von_mises_stress(sigma1, sigma2, tau13, DAF)
    vm_reserve = calc_von_mises_reserve_ratio(sigma1, sigma2, tau13, DAF, sigma_yield_MPa)

    # Exact algebraic residual of the quadratic reserve equation A*R^2 + B*R - 1 = 0
    A, B = _quadratic_and_linear(sigma1, sigma2, tau13, DAF)
    residual = abs(A * (srr ** 2) + B * srr - 1.0) if math.isfinite(srr) else 0.0

    passed = (f_tw <= 1.0) and (srr >= 1.0) and (vm_reserve >= 1.0) and (residual < 0.001)

    return {
        "domain": "Vacuum Vessel Structural Mechanics & Yield",
        "material": "Inconel 718 Shear Key Pins",
        "yield_strength_MPa": float(sigma_yield_MPa),
        "DAF": round(float(DAF), 4),
        "sigma_1_MPa": round(float(sigma1), 4),
        "sigma_2_MPa": round(float(sigma2), 4),
        "tau_13_MPa": round(float(tau13), 4),
        "tsai_wu_metric_f_TW": round(f_tw, 6),
        "tsai_wu_passed": bool(f_tw <= 1.0),
        "strength_reserve_ratio_SRR": round(srr, 6),
        "srr_passed": bool(srr >= 1.0),
        "von_mises_stress_MPa": round(vm_stress, 4),
        "von_mises_reserve_ratio": round(vm_reserve, 6),
        "von_mises_passed": bool(vm_reserve >= 1.0),
        "residual_error": float(residual),
        "status": "PASSED" if passed else "FAILED",
    }


# =============================================================================
# PRIMARY: physics-derived Paper III v3.0.0 EM loads, pin stresses, SDOF DAF,
# and isotropic von Mises / Tresca qualification (ported from
# paper-III-vacuum-vessel-mechanics v3.0.0 src/solver.py and src/utils.py).
# =============================================================================

def compute_em_disruption_loads(I_halo_MA, TPF, B0_T, R0_m, a_m):
    """Lorentz surface pressure p_EM and net n=1 lateral halo force F_lat."""
    I_halo_A = float(I_halo_MA) * 1.0e6
    K_avg = I_halo_A / (2.0 * math.pi * R0_m)
    K_peak = TPF * K_avg
    p_EM_Pa = K_peak * B0_T
    F_lat_N = 0.5 * (TPF - 1.0) * I_halo_A * B0_T * (2.0 * a_m)
    return {
        "I_halo_MA": float(I_halo_MA),
        "p_EM_MPa": p_EM_Pa / 1.0e6,
        "F_lat_MN": F_lat_N / 1.0e6,
    }


def compute_shear_key_pin_stresses(F_lat_MN, N_pins, d_pin_m, t_lug_m, e_pin_m):
    """Static shear-key pin bending (sigma_1), bearing (sigma_2), Jourawski shear (tau_13)."""
    F_pin_N = (2.0 * float(F_lat_MN) * 1.0e6) / float(N_pins)
    A_pin = math.pi * (d_pin_m ** 2) / 4.0
    I_pin = math.pi * (d_pin_m ** 4) / 64.0
    return {
        "F_pin_peak_MN": F_pin_N / 1.0e6,
        "sigma_1_MPa": -(F_pin_N * e_pin_m * (d_pin_m / 2.0) / I_pin) / 1.0e6,
        "sigma_2_MPa": -(F_pin_N / (d_pin_m * t_lug_m)) / 1.0e6,
        "tau_13_MPa": (4.0 / 3.0) * (F_pin_N / A_pin) / 1.0e6,
    }


def compute_sdof_modal_properties(geom=None):
    """SDOF effective modal mass, lateral stiffness, and natural frequency."""
    g = geom or ARC_VESSEL_GEOMETRY
    A_vv = 4.0 * (math.pi ** 2) * g["R0_m"] * g["a_m"]
    M_vv = RHO_INCONEL_718 * A_vv * g["t_wall_m"]
    m_eff = 0.5 * M_vv
    E = E_INCONEL_718_1030K_PA
    nu = NU_INCONEL_718
    G = E / (2.0 * (1.0 + nu))
    kappa_s = 6.0 * (1.0 + nu) / (7.0 + 6.0 * nu)
    A_pin = math.pi * (g["d_pin_m"] ** 2) / 4.0
    I_pin = math.pi * (g["d_pin_m"] ** 4) / 64.0
    L_eff = g["L_eff_m"]
    k_shear = kappa_s * G * A_pin / L_eff
    k_bend = 12.0 * E * I_pin / (L_eff ** 3)
    k_pin = 1.0 / (1.0 / k_shear + 1.0 / k_bend)
    k_eff = 0.5 * g["N_sectors"] * k_pin
    omega_n = math.sqrt(k_eff / m_eff)
    return {
        "m_eff_kg": m_eff,
        "k_eff_N_m": k_eff,
        "f_n_Hz": omega_n / (2.0 * math.pi),
    }


def sdof_transient_half_sine_daf(t_d_s, m_eff, k_eff, zeta=SDOF_DAMPING_ZETA):
    """Peak SDOF response to a unit half-sine pulse, via scipy.integrate.solve_ivp."""
    omega_n = math.sqrt(k_eff / m_eff)
    T_n = 2.0 * math.pi / omega_n
    c_eff = 2.0 * zeta * math.sqrt(k_eff * m_eff)
    t_end = max(2.5 * t_d_s, 2.5 * T_n)

    def rhs(t, y):
        u, v = y
        F = math.sin(math.pi * t / t_d_s) if t <= t_d_s else 0.0
        return [v, (F - c_eff * v - k_eff * u) / m_eff]

    def zero_velocity_event(t, y):
        return y[1]

    zero_velocity_event.direction = 0
    sol = solve_ivp(
        rhs, (0.0, t_end), [0.0, 0.0], method="RK45",
        rtol=1.0e-10, atol=1.0e-13, max_step=min(t_d_s, T_n) / 40.0,
        events=zero_velocity_event,
    )
    vals = [abs(float(u)) for u in sol.y[0]]
    if sol.y_events and len(sol.y_events[0]) > 0:
        vals.extend(abs(float(ev[0])) for ev in sol.y_events[0])
    return max(vals) * k_eff


_PEAK_DAF_CACHE = {}


def peak_transient_daf(geom=None, n_freq=31):
    """Peak half-sine transient DAF over the 50-200 Hz halo sweep (Paper III v3.0.0)."""
    g = geom or ARC_VESSEL_GEOMETRY
    key = (g["R0_m"], g["a_m"], g["t_wall_m"], g["N_sectors"], g["d_pin_m"], g["L_eff_m"], n_freq)
    if key in _PEAK_DAF_CACHE:
        return _PEAK_DAF_CACHE[key]
    modal = compute_sdof_modal_properties(g)
    best = (-1.0, None)
    for i in range(n_freq):
        f = 50.0 + (200.0 - 50.0) * i / (n_freq - 1)
        t_d = 1.0 / (2.0 * f)
        d = sdof_transient_half_sine_daf(t_d, modal["m_eff_kg"], modal["k_eff_N_m"])
        if d > best[0]:
            best = (d, f)
    res = {"DAF_peak": best[0], "frequency_Hz": best[1], "f_n_Hz": modal["f_n_Hz"]}
    _PEAK_DAF_CACHE[key] = res
    return res


def principal_stresses_plane(sigma_1, sigma_2, tau_13):
    avg = 0.5 * (sigma_1 + sigma_2)
    rad = math.sqrt((0.5 * (sigma_1 - sigma_2)) ** 2 + tau_13 ** 2)
    return tuple(sorted((avg + rad, avg - rad, 0.0), reverse=True))


def tresca_stress_intensity(sigma_1, sigma_2, tau_13):
    """ASME BPVC Section III Tresca stress intensity S_int = sigma_max - sigma_min."""
    s_max, _, s_min = principal_stresses_plane(sigma_1, sigma_2, tau_13)
    return float(s_max - s_min)


def validate_structural_primary(
    I_halo_MA: float = I_HALO_NOMINAL_MA,
    B0_T: float = ARC_VESSEL_GEOMETRY["B0_T"],
    Ip_MA: float = ARC_VESSEL_GEOMETRY["Ip_MA"],
    R0_m: float = ARC_VESSEL_GEOMETRY["R0_m"],
    a_m: float = ARC_VESSEL_GEOMETRY["a_m"],
    sigma_yield_MPa: float = INCONEL_718_YIELD_MPA,
) -> dict:
    """Phase 5 primary check: Paper III v3.0.0 physics-derived isotropic qualification.

    The nominal halo current (1.8 MA, Paper III) is scaled with the plasma current
    ratio Ip / 7.8 MA; the toroidal field B_0 enters the Lorentz force directly.
    """
    g = dict(ARC_VESSEL_GEOMETRY)
    g["R0_m"], g["a_m"] = float(R0_m), float(a_m)
    I_halo_eff = float(I_halo_MA) * float(Ip_MA) / ARC_VESSEL_GEOMETRY["Ip_MA"]
    loads = compute_em_disruption_loads(I_halo_eff, g["TPF"], float(B0_T), g["R0_m"], g["a_m"])
    pin = compute_shear_key_pin_stresses(
        loads["F_lat_MN"], g["N_sectors"], g["d_pin_m"], g["t_lug_m"], g["e_pin_m"]
    )
    daf_info = peak_transient_daf(g)
    # Paper III v3.0.0 applies the sweep DAF rounded to 4 decimals (as tabulated)
    daf = round(daf_info["DAF_peak"], 4)

    s1_0, s2_0, t13_0 = pin["sigma_1_MPa"], pin["sigma_2_MPa"], pin["tau_13_MPa"]
    s1, s2, t13 = s1_0 * daf, s2_0 * daf, t13_0 * daf

    vm = math.sqrt(s1 ** 2 - s1 * s2 + s2 ** 2 + 3.0 * t13 ** 2)
    tresca = tresca_stress_intensity(s1, s2, t13)
    fos_vm = sigma_yield_MPa / vm
    fos_tresca = sigma_yield_MPa / tresca
    fos_vm_rt = INCONEL_718_YIELD_RT_MIN_MPA / vm

    # Legacy Tsai-Wu screening comparison on the same peak transient stress state
    f_tw = tsai_wu_polynomial(s1, s2, t13, 1.0)
    srr = strength_reserve_quadratic(s1, s2, t13, 1.0)
    A, B = _quadratic_and_linear(s1, s2, t13, 1.0)
    residual = abs(A * srr ** 2 + B * srr - 1.0) if math.isfinite(srr) else 0.0

    passed = (fos_vm >= 1.0) and (fos_tresca >= 1.0) and (residual < 0.001)

    return {
        "domain": "Vacuum Vessel Structural Mechanics & Yield",
        "material": "Inconel 718 Shear Key Pins",
        "primary_criterion": "Isotropic von Mises / Tresca yield (Paper III v3.0.0 physics-derived loads)",
        "yield_strength_MPa": float(sigma_yield_MPa),
        "halo_current_MA": round(I_halo_eff, 4),
        "toroidal_field_B0_T": float(B0_T),
        "p_EM_MPa": round(loads["p_EM_MPa"], 4),
        "F_lat_MN": round(loads["F_lat_MN"], 4),
        "sdof_natural_frequency_Hz": round(daf_info["f_n_Hz"], 2),
        "peak_daf_frequency_Hz": round(daf_info["frequency_Hz"], 1),
        "DAF": round(float(daf), 4),
        "pin_static_stress_MPa": {
            "sigma_1": round(s1_0, 2),
            "sigma_2": round(s2_0, 2),
            "tau_13": round(t13_0, 2),
        },
        "sigma_1_MPa": round(s1, 2),
        "sigma_2_MPa": round(s2, 2),
        "tau_13_MPa": round(t13, 2),
        "von_mises_stress_MPa": round(vm, 4),
        "tresca_stress_intensity_MPa": round(tresca, 4),
        "von_mises_reserve_ratio": round(fos_vm, 6),
        "yield_FoS_1030K_von_mises": round(fos_vm, 4),
        "yield_FoS_1030K_tresca": round(fos_tresca, 4),
        "yield_FoS_RT_SMC045_von_mises": round(fos_vm_rt, 4),
        "von_mises_passed": bool(fos_vm >= 1.0),
        "tresca_passed": bool(fos_tresca >= 1.0),
        "legacy_tsai_wu_screening": {
            "note": (
                "Legacy 2D anisotropic Tsai-Wu screening comparison on the peak transient "
                "pin stress state; anisotropic strengths from shared constants v2.1.0 with "
                "no primary Inconel 718 citation. Not a qualification criterion."
            ),
            "tsai_wu_metric_f_TW": round(f_tw, 6),
            "strength_reserve_ratio_SRR": round(srr, 6),
        },
        "tsai_wu_metric_f_TW": round(f_tw, 6),
        "tsai_wu_passed": bool(f_tw <= 1.0),
        "strength_reserve_ratio_SRR": round(srr, 6),
        "srr_passed": bool(srr >= 1.0),
        "residual_error": float(residual),
        "status": "PASSED" if passed else "FAILED",
    }
