"""
Thermal CPS Validator (Paper I)
Validates Taylor-Couette flow stability (classical narrow-gap critical Taylor number
Ta_c = 1708.0, Taylor 1923 / Chandrasekhar 1961), Young-Laplace capillary retention,
Carman-Kozeny permeability with explicit dpa-dependent porosity/tortuosity degradation,
and the capillary-pumping (Darcy-evaporation) dryout heat flux limit q''_dryout.

Dryout model (1D steady momentum-energy balance through the wick):
    Steady evaporation at the plasma-facing surface draws liquid lithium through the
    wick at superficial velocity u = q'' / (rho_Li * h_fg). Darcy's law gives the
    viscous pressure drop (mu_Li / K) * u * L_wick. At the capillary pumping limit the
    available capillary head equals the viscous drop plus the hydrostatic head:

        dP_cap = 2 * sigma(T) * cos(theta) / r_eff
               = (mu_Li(T) / K) * (q''_dryout / (rho_Li(T) * h_fg)) * L_wick
                 + rho_Li(T) * g * H_wick

    =>  q''_dryout = (dP_cap - rho_Li * g * H_wick) * K * rho_Li * h_fg / (mu_Li * L_wick)

    No empirical dryout anchor is used; q''_dryout follows directly from the balance.

Liquid-lithium properties (temperature dependent), Davison (1968), NASA TN D-4650:
    rho(T)   = 562 - 0.100 * T                                   [kg/m^3]   Eq. (1)
    sigma(T) = 0.447 - 1.07e-4 * T - 1.35e-8 * T^2                [N/m]      Eq. (6)
    log10 mu = -3.080 + 57.63 / T - 5.172e-4 * T                 [Pa.s]     (Fig. 9)
Latent heat of vaporization: h_fg = 147 kJ/mol / 6.941 g/mol = 21.18 MJ/kg
    (standard enthalpy of vaporization of Li; WebElements / CRC compilation).

Wick geometry (screening design point, stated explicitly):
    L_wick = H_wick = 1.0 mm  -- CPS mesh thickness of the COMPASS liquid-metal
        divertor module (Dejarnac et al. 2020, Nucl. Mater. Energy 25, 100801);
        EU-DEMO CPS armour is 1-3 mm (Rindt et al. 2021, Fusion Eng. Des. 173, 112812).
    r_eff,0 = 25 um, theta = 15 deg (repository CPS design point).
    Carman-Kozeny: K = eps^3 * d_p^2 / (180 * (1 - eps)^2), with solid grain/wire
        diameter d_p = 50 um (twice the pristine pore radius) and pristine porosity
        eps_0 = 0.5592, the porosity at which Carman-Kozeny reproduces the repository
        pristine permeability K_0 = 1.25e-11 m^2.
Radiation degradation (explicit porosity + tortuosity model):
    Pore compaction r_eff(dpa) follows the repository compaction law. For a fixed areal
    density of pores the open area scales as r_eff^2, so eps(dpa) = eps_0 (r_eff/r_eff,0)^2.
    Tortuosity follows the Bruggeman relation tau = eps^(-1/2); since Carman-Kozeny
    already embeds tau(eps), the extra degradation relative to the pristine state is
    [tau(eps_0) / tau(eps)]^2 = eps / eps_0.

Validity note: the balance assumes steady Darcy flow of liquid driven only by
capillarity, all incident heat removed by evaporation, no vapour-flow pressure drop,
no MHD drag and no vapour shielding. It is an upper bound on capillary supply; real
CPS limits are often set by surface temperature, evaporation, mesh mechanics or
cooling limits (published COMPASS / Pilot-PSI / EU-DEMO range ~10-25 MW/m^2).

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

# --- Liquid lithium properties (Davison 1968, NASA TN D-4650) ---
T_LI_REF_K = 673.15                  # 400 degC CPS operating reference temperature
H_FG_LI_J_KG = 147.0e3 / 6.941e-3    # 21.179 MJ/kg
G_M_S2 = 9.80665
LI_MELTING_K = 453.7
LI_BOILING_K = 1608.0

# --- Wick geometry ---
R_EFF_0_UM = 25.0
THETA_DEG = 15.0
L_WICK_M = 1.0e-3
H_WICK_M = 1.0e-3
D_PARTICLE_M = 50.0e-6
K_PRISTINE_M2 = 1.25e-11
CARMAN_KOZENY_CONST = 180.0


def li_density(T_K: float = T_LI_REF_K) -> float:
    """Liquid lithium density rho(T) [kg/m^3], Davison (1968) Eq. (1)."""
    return 562.0 - 0.100 * float(T_K)


def li_surface_tension(T_K: float = T_LI_REF_K) -> float:
    """Liquid lithium surface tension sigma(T) [N/m], Davison (1968) Eq. (6)."""
    T = float(T_K)
    return 0.447 - 1.07e-4 * T - 1.35e-8 * T * T


def li_viscosity(T_K: float = T_LI_REF_K) -> float:
    """Liquid lithium dynamic viscosity mu(T) [Pa.s], Davison (1968) Fig. 9."""
    T = float(T_K)
    return 10.0 ** (-3.080 + 57.63 / T - 5.172e-4 * T)


def calc_taylor_couette(Re: float = RE_LAMINAR_DEFAULT, eta: float = ETA_DEFAULT) -> float:
    """Computes Taylor-Couette Number Ta = (4 * Re^2 * (1 - eta)) / (1 + eta)."""
    return (4.0 * (Re ** 2) * (1.0 - eta)) / (1.0 + eta)


def calc_pore_radius(dpa: float, r_p0: float = R_EFF_0_UM, alpha_r: float = 0.392, beta_r: float = 0.15) -> float:
    """Computes radiation-induced tungsten CPS pore radius r_p (um) as a function of fluence (dpa)."""
    return r_p0 * (1.0 - alpha_r * (1.0 - math.exp(-beta_r * dpa)))


def calc_capillary_pressure(r_p_um: float, gamma_LV: float = None, theta_deg: float = THETA_DEG,
                            T_K: float = T_LI_REF_K) -> float:
    """Young-Laplace capillary retention pressure dP_cap = 2 sigma(T) cos(theta) / r_eff (kPa)."""
    if gamma_LV is None:
        gamma_LV = li_surface_tension(T_K)
    r_p_m = r_p_um * 1e-6
    theta_rad = math.radians(theta_deg)
    p_cap_pa = (2.0 * gamma_LV * math.cos(theta_rad)) / r_p_m
    return p_cap_pa / 1000.0  # Convert to kPa


def carman_kozeny_permeability(eps: float, d_p_m: float = D_PARTICLE_M) -> float:
    """Carman-Kozeny permeability K = eps^3 d_p^2 / (180 (1 - eps)^2) [m^2]."""
    return (eps ** 3) * (d_p_m ** 2) / (CARMAN_KOZENY_CONST * (1.0 - eps) ** 2)


def pristine_porosity() -> float:
    """Porosity eps_0 solving Carman-Kozeny(eps_0, d_p) = K_PRISTINE_M2 (bisection)."""
    lo, hi = 1.0e-4, 0.9999
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if carman_kozeny_permeability(mid) < K_PRISTINE_M2:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


EPS_0 = pristine_porosity()


def calc_porosity(dpa: float) -> float:
    """dpa-dependent porosity eps(dpa) = eps_0 * (r_eff(dpa) / r_eff,0)^2."""
    ratio = calc_pore_radius(dpa) / calc_pore_radius(0.0)
    return EPS_0 * ratio * ratio


def calc_tortuosity_ratio(dpa: float) -> float:
    """Bruggeman tortuosity relative to pristine, tau(dpa) / tau_0 = sqrt(eps_0 / eps(dpa))."""
    return math.sqrt(EPS_0 / calc_porosity(dpa))


def calc_permeability_m2(dpa: float) -> float:
    """Carman-Kozeny permeability [m^2] with porosity and tortuosity degradation."""
    eps = calc_porosity(dpa)
    k_ck = carman_kozeny_permeability(eps)
    tort_factor = 1.0 / calc_tortuosity_ratio(dpa) ** 2  # = eps / eps_0
    return k_ck * tort_factor


def calc_permeability(dpa: float, r_p0: float = R_EFF_0_UM) -> float:
    """Permeability K (units of 10^-11 m^2) as a function of dpa (Carman-Kozeny + degradation)."""
    return calc_permeability_m2(dpa) * 1.0e11


def dryout_balance(dpa: float = 0.0, T_K: float = T_LI_REF_K, L_wick_m: float = L_WICK_M,
                   H_wick_m: float = H_WICK_M, theta_deg: float = THETA_DEG) -> dict:
    """Solves the 1D Darcy-evaporation capillary pumping limit; returns all terms (SI)."""
    sigma = li_surface_tension(T_K)
    rho = li_density(T_K)
    mu = li_viscosity(T_K)
    r_eff_m = calc_pore_radius(dpa) * 1e-6
    dp_cap = 2.0 * sigma * math.cos(math.radians(theta_deg)) / r_eff_m
    dp_hyd = rho * G_M_S2 * H_wick_m
    K = calc_permeability_m2(dpa)
    driving = dp_cap - dp_hyd
    q_dry = driving * K * rho * H_FG_LI_J_KG / (mu * L_wick_m) if driving > 0.0 else 0.0
    # Momentum-balance residual: viscous + hydrostatic pressure drop at q_dry vs dP_cap
    u_liq = q_dry / (rho * H_FG_LI_J_KG)
    dp_visc = (mu / K) * u_liq * L_wick_m
    residual = abs(dp_visc + dp_hyd - dp_cap) / dp_cap
    return {
        "T_K": float(T_K),
        "sigma_N_m": sigma,
        "rho_kg_m3": rho,
        "mu_Pa_s": mu,
        "h_fg_J_kg": H_FG_LI_J_KG,
        "r_eff_m": r_eff_m,
        "porosity": calc_porosity(dpa),
        "tortuosity_ratio": calc_tortuosity_ratio(dpa),
        "permeability_m2": K,
        "dp_cap_Pa": dp_cap,
        "dp_hydrostatic_Pa": dp_hyd,
        "superficial_liquid_velocity_m_s": u_liq,
        "q_dryout_W_m2": q_dry,
        "momentum_balance_residual": residual,
    }


def calc_dryout_heat_flux(dpa: float, q_baseline: float = 15.0, T_K: float = T_LI_REF_K,
                          L_wick_m: float = L_WICK_M) -> tuple:
    """
    Critical dryout heat flux q''_dryout (MW/m^2) from the 1D Darcy-evaporation
    capillary pumping limit, and Safety Factor SF = q''_dryout / q_baseline.
    """
    b = dryout_balance(dpa, T_K=T_K, L_wick_m=L_wick_m, H_wick_m=L_wick_m)
    q_dryout = b["q_dryout_W_m2"] / 1.0e6
    sf = q_dryout / q_baseline
    return float(q_dryout), float(sf)


def lateral_feed_length_for_flux(q_MW_m2: float, dpa: float = 0.0, T_K: float = T_LI_REF_K) -> float:
    """
    In-plane (lateral) liquid feed path length L [m] at which the capillary pumping
    limit equals q (hydrostatic term along a horizontal path neglected):
        L = dP_cap * K * rho * h_fg / (mu * q)
    """
    b = dryout_balance(dpa, T_K=T_K)
    return b["dp_cap_Pa"] * b["permeability_m2"] * b["rho_kg_m3"] * H_FG_LI_J_KG / (
        b["mu_Pa_s"] * q_MW_m2 * 1.0e6)


def validate_thermal_cps(
    dpa: float = 0.0,
    Re: float = RE_LAMINAR_DEFAULT,
    eta: float = ETA_DEFAULT,
    q_baseline: float = 15.0,
    T_K: float = T_LI_REF_K,
) -> dict:
    """
    Executes CPS thermal-hydraulic verification and returns metrics dict.
    Unstable Taylor-Couette flow (Ta > TA_CRITICAL = 1708.0) or dryout failure
    (SF < 1.0) is always flagged as FAILED (never PASSED).
    """
    ta = calc_taylor_couette(Re=Re, eta=eta)
    taylor_stable = bool(ta <= TA_CRITICAL)
    r_p = calc_pore_radius(dpa)
    p_cap = calc_capillary_pressure(r_p, T_K=T_K)
    perm = calc_permeability(dpa)
    q_dryout, sf = calc_dryout_heat_flux(dpa, q_baseline=q_baseline, T_K=T_K)
    bal = dryout_balance(dpa, T_K=T_K)

    # Momentum-balance residual of the Darcy-evaporation dryout solution,
    # combined with the Young-Laplace identity residual.
    expected_p_cap = (2.0 * li_surface_tension(T_K) * math.cos(math.radians(THETA_DEG))) / (r_p * 1e-6) / 1000.0
    yl_residual = abs(p_cap - expected_p_cap) / expected_p_cap
    residual = max(yl_residual, bal["momentum_balance_residual"])

    dryout_safe = bool(sf >= 1.0)
    passed = taylor_stable and dryout_safe and (residual < 0.001)

    return {
        "domain": "PFC Hydrodynamics & Thermal CPS",
        "model": "1D Darcy-evaporation capillary pumping limit (no empirical dryout anchor)",
        "dpa": float(dpa),
        "li_temperature_K": float(T_K),
        "li_surface_tension_N_m": round(bal["sigma_N_m"], 6),
        "li_density_kg_m3": round(bal["rho_kg_m3"], 4),
        "li_viscosity_Pa_s": float(f"{bal['mu_Pa_s']:.6e}"),
        "li_latent_heat_MJ_kg": round(H_FG_LI_J_KG / 1.0e6, 4),
        "wick_thickness_mm": round(L_WICK_M * 1e3, 4),
        "reynolds_number_Re": float(Re),
        "radius_ratio_eta": float(eta),
        "taylor_number": round(ta, 4),
        "taylor_critical": TA_CRITICAL,
        "taylor_stable": taylor_stable,
        "pore_radius_um": round(r_p, 4),
        "capillary_pressure_kPa": round(p_cap, 4),
        "hydrostatic_head_Pa": round(bal["dp_hydrostatic_Pa"], 4),
        "porosity": round(bal["porosity"], 6),
        "tortuosity_ratio": round(bal["tortuosity_ratio"], 6),
        "permeability_10e11_m2": round(perm, 4),
        "q_baseline_MW_m2": round(float(q_baseline), 4),
        "dryout_flux_MW_m2": round(q_dryout, 4),
        "safety_factor": round(sf, 4),
        "dryout_safe": dryout_safe,
        "lateral_feed_length_for_25MW_m2_mm": round(lateral_feed_length_for_flux(25.0, dpa, T_K) * 1e3, 4),
        "lateral_feed_length_for_10MW_m2_mm": round(lateral_feed_length_for_flux(10.0, dpa, T_K) * 1e3, 4),
        "residual_error": float(residual),
        "status": "PASSED" if passed else "FAILED",
    }
