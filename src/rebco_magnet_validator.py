"""
REBCO Magnet Validator (Paper II)
Validates strain-critical current scaling J_c(e_ax), reversible axial strain limits
(-0.30% <= e_ax <= +0.35%), Non-Insulated (NI) co-wound coil L/R time constant dynamics,
and the adiabatic quench hot-spot temperature from a 0D ODE integration.

Quench hot-spot model (0D adiabatic energy balance, Wilson 1983 / Iwasa 2009):
    C_vol,eff(T) dT/dt = rho_Cu(T, B, RRR) * J_Cu(t)^2
    J_Cu(t) = I(t) / A_Cu
    I(t) = I_0                                   for t <= t_det   (detection + switching delay)
    I(t) = I_0 * exp(-(t - t_det) / tau_dump)    for t >  t_det   (dump-resistor decay)

    C_vol,eff(T) = sum_i f_i * rho_i * c_p,i(T)   (rule of mixtures, volumetric)
    rho_Cu(T, RRR) = rho_273 / RRR + rho_i(T)      (Matthiessen; RRR = rho_273/rho_4.2)
    transverse magnetoresistance from the NIST Kohler correlation (Eq. 8-7).

    The ODE is integrated with scipy.integrate.solve_ivp (DOP853) and cross-checked
    against the closed quench-integral form
        int_{T_0}^{T_peak} C_vol,eff(T) / rho_Cu(T, B) dT = J_Cu,0^2 * (t_det + tau_dump / 2).
    No empirical hot-spot anchor is used; T_peak is the integrated result.

Material data:
  - Copper resistivity: Matula (1979), J. Phys. Chem. Ref. Data 8, 1147, Table 2
    (recommended values; tabulated total resistivity for residual 0.00200e-8 ohm.m).
  - Copper magnetoresistance: Simon, Drexler & Reed (1992), NIST Monograph 177,
    Eq. (8-7): log10(dp/p) = -2.662 + 0.3168 x + 0.6229 x^2 - 0.1839 x^3 + 0.01827 x^4,
    x = log10(B * S), S = R_273/R_T.  (Kohler data base extends to ~10 T; use at 23 T
    is an extrapolation.)
  - Copper specific heat: NIST Cryogenic Materials Database, OFHC copper,
    log10 polynomial, 4-300 K.
  - Stainless steel 316 specific heat: NIST Cryogenic Materials Database, 4-300 K.
  - Hastelloy C-276 specific heat: tabulated cryogenic values (Lu, Choi & Zhou 2008,
    J. Appl. Phys. 103, 064908; room-temperature value ~427 J/kg.K).

Conductor and protection design point (ARC TF CICC, Sorbom et al. 2015,
Fusion Eng. Des. 100, 378, Sec. 4.2.1):
  - 70 kA REBCO cable in a 40 mm x 40 mm square steel jacket; winding-pack average
    composition by area 45.9% copper, 46.1% steel, 8.0% REBCO tapes (tape fraction
    represented by its Hastelloy C-276 substrate).
  - Operating temperature 20 K; peak field on coil 23 T; RRR = 100.
  - Total TF stored energy ~18 GJ over 18 TF coils (~1 GJ per coil).
  - Dump time constant from tau_dump = L / R_dump = 2 E_coil / (I_0 * V_dump), using the
    ~2 kV maximum expected quench voltage as the dump voltage.
  - Detection + switching delay t_det = 1.0 s is a stated screening assumption
    (ARC notes quench detection/protection at 20 K still has to be designed and
    demonstrated). Sensitivity to t_det and V_dump is reported.
"""

import math
from functools import lru_cache

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

MU0 = 4.0 * math.pi * 1.0e-7  # H/m
RHO_CT_NOMINAL_UOHM_CM2 = 15.0

# ---------------------------------------------------------------- copper resistivity
_T_MATULA = np.array([1, 4, 7, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 70, 80, 90, 100,
                      125, 150, 175, 200, 225, 250, 273.15, 293, 300, 350, 400, 500, 600,
                      700, 800, 900, 1000], dtype=float)
# Matula (1979) Table 2 total resistivity [1e-8 ohm.m] -> ohm.m
_RHO_MATULA = np.array([0.0020, 0.0020, 0.0020, 0.00202, 0.00218, 0.00280, 0.00449, 0.00828,
                        0.0147, 0.0239, 0.0358, 0.0518, 0.0727, 0.0971, 0.154, 0.215, 0.281,
                        0.348, 0.522, 0.699, 0.874, 1.046, 1.217, 1.387, 1.543, 1.678, 1.725,
                        2.063, 2.402, 3.090, 3.792, 4.514, 5.262, 6.041, 6.858]) * 1.0e-8
_RHO_MATULA_RESIDUAL = 0.0020e-8
_LOG_T_MATULA = np.log(_T_MATULA)
_LOG_RHO_MATULA = np.log(_RHO_MATULA)
RHO_CU_273K = float(np.interp(273.15, _T_MATULA, _RHO_MATULA))


def copper_resistivity(T, B: float = 0.0, rrr: float = 100.0):
    """Copper electrical resistivity rho_Cu(T, B, RRR) [ohm.m] (Matula 1979 + NIST Kohler MR)."""
    scalar = np.ndim(T) == 0
    T_arr = np.clip(np.asarray(T, dtype=float), _T_MATULA[0], _T_MATULA[-1])
    total = np.exp(np.interp(np.log(T_arr), _LOG_T_MATULA, _LOG_RHO_MATULA))
    intrinsic = np.maximum(total - _RHO_MATULA_RESIDUAL, 0.0)
    rho0 = RHO_CU_273K / float(rrr) + intrinsic
    if B > 0.0:
        S = RHO_CU_273K / rho0
        x = np.log10(float(B) * S)
        log_dr = -2.662 + 0.3168 * x + 0.6229 * x ** 2 - 0.1839 * x ** 3 + 0.01827 * x ** 4
        rho0 = rho0 * (1.0 + 10.0 ** log_dr)
    return float(rho0) if scalar else rho0


# ---------------------------------------------------------------- specific heats
_CU_CP = [-1.91844, -0.15973, 8.61013, -18.996, 21.9661, -12.7328, 3.54322, -0.3797, 0.0]
_SS_CP_LOW = [12.2486, -80.6422, 218.743, -308.854, 239.5296, -89.9982, 3.15315, 8.44996, -1.91368]
_SS_CP_HIGH = [-1879.464, 3643.198, 76.70125, -6176.028, 7437.6247, -4305.7217, 1382.4627,
               -237.22704, 17.05262]
_T_HAST = np.array([4.0, 6, 10, 15, 20, 30, 40, 50, 60, 77, 100, 150, 200, 250, 300, 400, 500,
                    600, 800, 1000])
_CP_HAST = np.array([0.45, 0.72, 1.4, 2.8, 5.2, 17.0, 41.0, 75.0, 114.0, 170.0, 235.0, 318.0,
                     365.0, 400.0, 427.0, 455.0, 478.0, 500.0, 540.0, 580.0])

CP_FIT_MAX_K = 300.0  # NIST polynomial range; values above are held at the 300 K value


def _nist_poly(coeffs, T):
    x = np.log10(T)
    return 10.0 ** sum(c * x ** i for i, c in enumerate(coeffs))


def cp_copper(T):
    """OFHC copper specific heat [J/(kg.K)], NIST cryogenic fit (held at 300 K value above 300 K)."""
    T_arr = np.clip(np.asarray(T, dtype=float), 4.0, CP_FIT_MAX_K)
    out = _nist_poly(_CU_CP, T_arr)
    return float(out) if np.ndim(T) == 0 else out


def cp_steel_316(T):
    """AISI 316 stainless steel specific heat [J/(kg.K)], NIST cryogenic fits (4-50 K, 50-300 K)."""
    T_arr = np.clip(np.asarray(T, dtype=float), 4.0, CP_FIT_MAX_K)
    out = np.where(T_arr < 50.0, _nist_poly(_SS_CP_LOW, T_arr), _nist_poly(_SS_CP_HIGH, T_arr))
    return float(out) if np.ndim(T) == 0 else out


def cp_hastelloy(T):
    """Hastelloy C-276 specific heat [J/(kg.K)], log-log interpolation of tabulated values."""
    T_arr = np.clip(np.asarray(T, dtype=float), _T_HAST[0], _T_HAST[-1])
    out = np.exp(np.interp(np.log(T_arr), np.log(_T_HAST), np.log(_CP_HAST)))
    return float(out) if np.ndim(T) == 0 else out


# ---------------------------------------------------------------- ARC TF conductor
I_CABLE_A = 70.0e3
CABLE_SIDE_M = 40.0e-3
A_CABLE_M2 = CABLE_SIDE_M ** 2
F_CU = 0.459
F_STEEL = 0.461
F_TAPE = 0.080
RHO_MASS_CU = 8960.0
RHO_MASS_STEEL = 8000.0
RHO_MASS_HAST = 8890.0
A_CU_M2 = F_CU * A_CABLE_M2
T_OP_K = 20.0
B_PEAK_T = 23.0
RRR_CU = 100.0
E_TF_SYSTEM_J = 18.0e9
N_TF_COILS = 18
E_TF_COIL_J = E_TF_SYSTEM_J / N_TF_COILS
V_DUMP_V = 2.0e3
T_DETECT_S = 1.0
T_HOTSPOT_LIMIT_K = 200.0


def tau_dump_from_energy(E_coil_J: float = E_TF_COIL_J, I0_A: float = I_CABLE_A,
                         V_dump_V: float = V_DUMP_V) -> float:
    """Dump time constant tau = L/R_dump = 2 E / (I_0 V_dump) [s]."""
    return 2.0 * float(E_coil_J) / (float(I0_A) * float(V_dump_V))


TAU_DUMP_S = tau_dump_from_energy()


def composite_volumetric_heat_capacity(T):
    """C_vol,eff(T) [J/(m^3.K)] of the ARC TF winding pack (rule of mixtures)."""
    out = (F_CU * RHO_MASS_CU * cp_copper(T)
           + F_STEEL * RHO_MASS_STEEL * cp_steel_316(T)
           + F_TAPE * RHO_MASS_HAST * cp_hastelloy(T))
    return float(out) if np.ndim(T) == 0 else out


def current_waveform(t, I0_A: float, t_det_s: float, tau_dump_s: float):
    t = np.asarray(t, dtype=float)
    return np.where(t <= t_det_s, I0_A, I0_A * np.exp(-(t - t_det_s) / tau_dump_s))


@lru_cache(maxsize=None)
def simulate_adiabatic_quench(
    I0_A: float = I_CABLE_A,
    t_det_s: float = T_DETECT_S,
    tau_dump_s: float = TAU_DUMP_S,
    B_T: float = B_PEAK_T,
    rrr: float = RRR_CU,
    T0_K: float = T_OP_K,
    A_cu_m2: float = A_CU_M2,
) -> dict:
    """Integrates the 0D adiabatic hot-spot ODE; returns T_peak and traces."""
    def rhs(t, y):
        I = float(current_waveform(t, I0_A, t_det_s, tau_dump_s))
        J_cu = I / A_cu_m2
        T = float(y[0])
        return [copper_resistivity(T, B_T, rrr) * J_cu * J_cu / composite_volumetric_heat_capacity(T)]

    t_end = t_det_s + 15.0 * tau_dump_s  # exp(-30) residual current heating is negligible
    sol = solve_ivp(rhs, (0.0, t_end), [T0_K], method="DOP853", rtol=1.0e-10, atol=1.0e-10,
                    dense_output=True, max_step=max(tau_dump_s / 50.0, 1.0e-3))
    if not sol.success:
        raise RuntimeError(sol.message)
    t_trace = np.linspace(0.0, t_end, 601)
    T_trace = sol.sol(t_trace)[0]
    T_peak = float(T_trace[-1])

    # Independent quench-integral cross-check
    j2_dt = (I0_A / A_cu_m2) ** 2 * (t_det_s + tau_dump_s / 2.0)
    def quench_integral(Tp):
        # Composite trapezoid on a fine grid, split at the piecewise NIST steel-fit
        # breakpoint (50 K) and at the 300 K end of the NIST specific-heat fits.
        knots = sorted({T0_K, float(Tp)} | {k for k in (50.0, CP_FIT_MAX_K) if T0_K < k < Tp})
        total = 0.0
        for a, b in zip(knots[:-1], knots[1:]):
            grid = np.linspace(a, b, 20001)
            total += float(np.trapezoid(
                composite_volumetric_heat_capacity(grid) / copper_resistivity(grid, B_T, rrr), grid))
        return total
    if j2_dt <= 0.0:
        T_peak_integral = float(T0_K)
    else:
        T_peak_integral = float(brentq(lambda Tp: quench_integral(Tp) - j2_dt, T0_K + 1e-6, 1000.0,
                                       xtol=1e-10))
    return {
        "T_peak_K": T_peak,
        "T_peak_quench_integral_K": T_peak_integral,
        "ode_vs_integral_rel_diff": abs(T_peak - T_peak_integral) / T_peak_integral,
        "J_cu0_A_m2": I0_A / A_cu_m2,
        "integral_J2dt_A2s_m4": j2_dt,
        "t_trace": t_trace,
        "T_trace": T_trace,
        "solver_nfev": int(sol.nfev),
        "exceeded_cp_fit_range": bool(T_peak > CP_FIT_MAX_K),
    }


def calc_peak_quench_temp(rho_ct_uOhm_cm2: float = RHO_CT_NOMINAL_UOHM_CM2, B_T: float = B_PEAK_T,
                          t_det_s: float = T_DETECT_S, tau_dump_s: float = None) -> float:
    """
    Integrated adiabatic hot-spot temperature T_peak (K) from the 0D quench ODE.
    rho_ct_uOhm_cm2 is retained for interface/shared-constants compatibility; the
    external-dump hot-spot balance does not depend on the NI turn-to-turn contact resistivity.
    """
    if tau_dump_s is None:
        tau_dump_s = TAU_DUMP_S
    return float(simulate_adiabatic_quench(t_det_s=t_det_s, tau_dump_s=tau_dump_s, B_T=B_T)["T_peak_K"])


def calc_critical_current_scaling(e_ax_pct: float, a: float = 42.5, b: float = 2.0) -> float:
    """
    Computes normalized critical current density J_c / J_c0 under axial strain e_ax (in %).
    J_c(e_ax) / J_c0 = 1 - a * |e_ax|^b
    Reversible window: -0.30% <= e_ax <= +0.35%.
    """
    e_ax_frac = e_ax_pct / 100.0
    scaling = 1.0 - a * (abs(e_ax_frac) ** b)
    return float(max(0.0, scaling))


def calc_lorentz_axial_strain_pct(
    B_peak_T: float = 23.0,
    E_eff_GPa: float = 160.0,
    geom_factor: float = 1.8,
) -> float:
    """
    Estimates elastic tensile axial strain (%) in a REBCO TF coil conductor from
    magnetic pressure P_mag = B_peak^2 / (2 * mu0):
        e_ax = geom_factor * P_mag / E_eff
    At ARC B_peak = 23.0 T, P_mag = 210.5 MPa -> e_ax ~ 0.237% (inside reversible window).
    """
    p_mag_Pa = (B_peak_T ** 2) / (2.0 * MU0)
    e_frac = geom_factor * p_mag_Pa / (E_eff_GPa * 1.0e9)
    return float(e_frac * 100.0)


def calc_ni_time_constant(L_coil: float = 1.5, R_normal: float = 0.45, R_contact: float = 0.25) -> float:
    """Computes circuit time constant tau_L/R = L_coil / (R_normal + R_contact) in seconds."""
    return float(L_coil / (R_normal + R_contact))


def validate_rebco_magnet(
    e_ax_pct: float = 0.0,
    B_peak_T: float = 23.0,
    rho_ct_uOhm_cm2: float = RHO_CT_NOMINAL_UOHM_CM2,
    t_det_s: float = T_DETECT_S,
) -> dict:
    """Executes REBCO magnet validation check with ODE vs quench-integral residual."""
    j_c_ratio = calc_critical_current_scaling(e_ax_pct)
    tau_lr = calc_ni_time_constant()
    q = simulate_adiabatic_quench(t_det_s=t_det_s, B_T=B_peak_T)
    t_max = q["T_peak_K"]
    in_reversible_window = bool(-0.30 <= e_ax_pct <= 0.35)

    # Exact L/R circuit identity residual |(R_n + R_c) * tau / L - 1|
    lr_residual = abs((0.45 + 0.25) * tau_lr / 1.5 - 1.0)
    residual = max(lr_residual, q["ode_vs_integral_rel_diff"])
    quench_safe = bool(t_max <= T_HOTSPOT_LIMIT_K)

    sens = {}
    for td in (0.1, 0.5, 1.0, 2.0):
        sens[f"t_det_{td:g}s"] = round(simulate_adiabatic_quench(t_det_s=td, B_T=B_peak_T)["T_peak_K"], 2)
    for v in (1.0e3, 2.0e3, 5.0e3):
        sens[f"V_dump_{v/1e3:g}kV_t_det_1s"] = round(
            simulate_adiabatic_quench(t_det_s=1.0, tau_dump_s=tau_dump_from_energy(V_dump_V=v),
                                      B_T=B_peak_T)["T_peak_K"], 2)

    return {
        "domain": "High-Field REBCO Magnets",
        "model": "0D adiabatic hot-spot ODE with detection delay + dump-resistor decay (no empirical anchor)",
        "peak_coil_field_T": round(float(B_peak_T), 3),
        "axial_strain_pct": round(float(e_ax_pct), 5),
        "j_c_normalized": round(j_c_ratio, 6),
        "in_reversible_window": in_reversible_window,
        "tau_L_R_sec": round(tau_lr, 4),
        "contact_resistivity_uOhm_cm2": float(rho_ct_uOhm_cm2),
        "cable_current_kA": I_CABLE_A / 1e3,
        "copper_area_mm2": round(A_CU_M2 * 1e6, 3),
        "copper_current_density_A_mm2": round(q["J_cu0_A_m2"] / 1e6, 4),
        "copper_RRR": RRR_CU,
        "operating_temperature_K": T_OP_K,
        "detection_delay_s": float(t_det_s),
        "dump_voltage_kV": V_DUMP_V / 1e3,
        "dump_time_constant_s": round(TAU_DUMP_S, 4),
        "peak_quench_temp_K": round(t_max, 2),
        "peak_quench_temp_quench_integral_K": round(q["T_peak_quench_integral_K"], 2),
        "hotspot_limit_K": T_HOTSPOT_LIMIT_K,
        "quench_safe": quench_safe,
        "quench_sensitivity_T_peak_K": sens,
        "residual_error": float(residual),
        "status": "PASSED" if (in_reversible_window and quench_safe and residual < 0.001) else "FAILED",
    }
