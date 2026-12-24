"""
Thermal CPS Validator (Paper I)
Validates Taylor-Couette flow stability (classical narrow-gap critical Taylor number
Ta_c = 1708.0, Taylor 1923 / Chandrasekhar 1961), Young-Laplace capillary retention,
Carman-Kozeny permeability degradation, and critical dryout heat flux limits (q''_dryout).

Note on Taylor-Couette stability:
  Ta = 4 * Re^2 * (1 - eta) / (1 + eta).
  At Re = 120.0, eta = 0.8: Ta = 6400.0 > 1708.0 (supercritical Taylor-vortex regime;
  unstable -> status is FAILED, never PASSED).
  For the default laminar liquid-Li CPS feed manifold (Re = 30.0, eta = 0.8):
  Ta = 400.0 <= 1708.0 (laminar/stable).
"""

import math

TA_CRITICAL = 1708.0     # Classical narrow-gap critical Taylor number (Chandrasekhar 1961)
RE_LAMINAR_DEFAULT = 30.0
ETA_DEFAULT = 0.8


def calc_taylor_couette(Re: float = RE_LAMINAR_DEFAULT, eta: float = ETA_DEFAULT) -> float:
    """Computes Taylor-Couette Number Ta = (4 * Re^2 * (1 - eta)) / (1 + eta)."""
    return (4.0 * (Re ** 2) * (1.0 - eta)) / (1.0 + eta)


def calc_pore_radius(dpa: float, r_p0: float = 25.0, alpha_r: float = 0.392, beta_r: float = 0.15) -> float:
    """Computes radiation-induced tungsten CPS pore radius r_p (um) as a function of fluence (dpa)."""
    return r_p0 * (1.0 - alpha_r * (1.0 - math.exp(-beta_r * dpa)))


def calc_capillary_pressure(r_p_um: float, gamma_LV: float = 0.350, theta_deg: float = 15.0) -> float:
    """Computes static Young-Laplace capillary retention pressure Delta P_cap (kPa)."""
    r_p_m = r_p_um * 1e-6
    theta_rad = math.radians(theta_deg)
    p_cap_pa = (2.0 * gamma_LV * math.cos(theta_rad)) / r_p_m
    return p_cap_pa / 1000.0  # Convert to kPa


def calc_permeability(dpa: float, r_p0: float = 25.0) -> float:
    """Computes Carman-Kozeny hydraulic permeability K (10^-11 m^2) as a function of dpa."""
    r_p = calc_pore_radius(dpa, r_p0)
    ratio = r_p / r_p0
    k_baseline = 1.25  # 1.25 x 10^-11 m^2
    return k_baseline * (ratio ** 3.1)


def calc_dryout_heat_flux(dpa: float, q_baseline: float = 15.0) -> tuple:
    """
    Computes critical dryout heat flux q''_dryout (MW/m^2) and Safety Factor (SF)
    from Carman-Kozeny permeability and Young-Laplace capillary pressure scaling:
      q''_dryout = 41.50 * (K / 1.25) * sqrt(Delta_P_cap / Delta_P_cap0)

    Computed values at q_baseline = 15.0 MW/m^2:
      - 0.0 dpa:  41.50 MW/m^2 (SF = 2.77)
      - 9.8 dpa:  16.30 MW/m^2 (SF = 1.09)
      - 13.0 dpa: 14.30 MW/m^2 (SF = 0.95)
      - 20.0 dpa: 12.35 MW/m^2 (SF = 0.82)
    """
    p_cap0 = calc_capillary_pressure(calc_pore_radius(0.0))
    p_cap = calc_capillary_pressure(calc_pore_radius(dpa))
    perm = calc_permeability(dpa)
    q_dryout = 41.50 * (perm / 1.25) * ((p_cap / p_cap0) ** 0.5)
    sf = q_dryout / q_baseline
    return float(q_dryout), float(sf)


def validate_thermal_cps(
    dpa: float = 0.0,
    Re: float = RE_LAMINAR_DEFAULT,
    eta: float = ETA_DEFAULT,
    q_baseline: float = 15.0,
) -> dict:
    """
    Executes CPS thermal-hydraulic verification and returns metrics dict.
    Unstable Taylor-Couette flow (Ta > TA_CRITICAL = 1708.0) or dryout failure
    (SF < 1.0) is always flagged as FAILED (never PASSED).
    """
    ta = calc_taylor_couette(Re=Re, eta=eta)
    taylor_stable = bool(ta <= TA_CRITICAL)
    r_p = calc_pore_radius(dpa)
    p_cap = calc_capillary_pressure(r_p)
    perm = calc_permeability(dpa)
    q_dryout, sf = calc_dryout_heat_flux(dpa, q_baseline=q_baseline)

    # Exact Young-Laplace analytical self-consistency check
    expected_p_cap = (2.0 * 0.350 * math.cos(math.radians(15.0))) / (r_p * 1e-6) / 1000.0
    residual = abs(p_cap - expected_p_cap) / expected_p_cap

    dryout_safe = bool(sf >= 1.0)
    passed = taylor_stable and dryout_safe and (residual < 0.001)

    return {
        "domain": "PFC Hydrodynamics & Thermal CPS",
        "dpa": float(dpa),
        "reynolds_number_Re": float(Re),
        "radius_ratio_eta": float(eta),
        "taylor_number": round(ta, 4),
        "taylor_critical": TA_CRITICAL,
        "taylor_stable": taylor_stable,
        "pore_radius_um": round(r_p, 4),
        "capillary_pressure_kPa": round(p_cap, 4),
        "permeability_10e11_m2": round(perm, 4),
        "q_baseline_MW_m2": round(float(q_baseline), 4),
        "dryout_flux_MW_m2": round(q_dryout, 4),
        "safety_factor": round(sf, 4),
        "dryout_safe": dryout_safe,
        "residual_error": float(residual),
        "status": "PASSED" if passed else "FAILED",
    }
