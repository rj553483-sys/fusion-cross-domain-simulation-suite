"""Lead Investigator Pass 2: first-principles dryout (Phase 2) and quench ODE (Phase 4)."""

import math
from pathlib import Path

import numpy as np
import pytest

from src import rebco_magnet_validator as reb
from src import thermal_cps_validator as cps

ROOT = Path(__file__).resolve().parents[1]


# ------------------------------------------------------------ Phase 2 dryout
def test_davison_lithium_properties_at_melting_point():
    # Davison (1968) Table: at melting point 453.7 K, rho = 516 kg/m3, sigma = 0.396 N/m,
    # mu = 6.45e-4 Pa.s (correlation values)
    assert cps.li_density(453.7) == pytest.approx(516.0, abs=0.7)
    assert cps.li_surface_tension(453.7) == pytest.approx(0.396, abs=0.002)
    assert cps.li_viscosity(453.7) == pytest.approx(6.45e-4, rel=0.01)
    assert cps.H_FG_LI_J_KG == pytest.approx(21.18e6, rel=1e-3)


def test_carman_kozeny_pristine_porosity_reproduces_permeability():
    eps0 = cps.pristine_porosity()
    assert 0.0 < eps0 < 1.0
    assert cps.carman_kozeny_permeability(eps0) == pytest.approx(cps.K_PRISTINE_M2, rel=1e-9)
    assert cps.calc_permeability(0.0) == pytest.approx(1.25, rel=1e-9)


def test_dryout_satisfies_darcy_evaporation_momentum_balance():
    for dpa in (0.0, 5.0, 9.8, 13.0, 20.0):
        b = cps.dryout_balance(dpa)
        u = b["q_dryout_W_m2"] / (b["rho_kg_m3"] * b["h_fg_J_kg"])
        lhs = (b["mu_Pa_s"] / b["permeability_m2"]) * u * cps.L_WICK_M + b["dp_hydrostatic_Pa"]
        assert lhs == pytest.approx(b["dp_cap_Pa"], rel=1e-12)
        # closed form
        q = (b["dp_cap_Pa"] - b["dp_hydrostatic_Pa"]) * b["permeability_m2"] * b["rho_kg_m3"] \
            * b["h_fg_J_kg"] / (b["mu_Pa_s"] * cps.L_WICK_M)
        assert b["q_dryout_W_m2"] == pytest.approx(q, rel=1e-12)


def test_dryout_scales_inversely_with_wick_length_and_decreases_with_damage():
    q1 = cps.calc_dryout_heat_flux(0.0, L_wick_m=1.0e-3)[0]
    q2 = cps.calc_dryout_heat_flux(0.0, L_wick_m=2.0e-3)[0]
    assert q2 == pytest.approx(0.5 * q1, rel=1e-3)  # hydrostatic term is ~0.02% of dP_cap
    qs = [cps.calc_dryout_heat_flux(d)[0] for d in (0.0, 5.0, 9.8, 13.0, 20.0)]
    assert all(a > b for a, b in zip(qs, qs[1:]))
    ks = [cps.calc_permeability(d) for d in (0.0, 5.0, 9.8, 13.0, 20.0)]
    assert all(a > b for a, b in zip(ks, ks[1:]))
    taus = [cps.calc_tortuosity_ratio(d) for d in (0.0, 9.8, 20.0)]
    assert taus[0] == pytest.approx(1.0) and taus[0] < taus[1] < taus[2]


def test_no_empirical_dryout_anchor_remains():
    src = (ROOT / "src" / "thermal_cps_validator.py").read_text(encoding="utf-8")
    assert "41.50 *" not in src and "41.50 * (" not in src
    assert "q_dryout = 41.50" not in src


# ------------------------------------------------------------ Phase 4 quench
def test_copper_resistivity_rrr100_and_matula_reference():
    rho4 = reb.copper_resistivity(4.0, 0.0, 100.0)
    assert reb.RHO_CU_273K / rho4 == pytest.approx(100.0, rel=1e-9)
    # Matula Table 2: intrinsic 1.723e-8 ohm.m at 300 K; RRR=100 adds rho_273/100
    assert reb.copper_resistivity(300.0, 0.0, 100.0) == pytest.approx(
        1.723e-8 + reb.RHO_CU_273K / 100.0, rel=1e-6)
    # Magnetoresistance increases resistivity and is stronger at low T
    assert reb.copper_resistivity(20.0, 23.0) > reb.copper_resistivity(20.0, 0.0)


def test_nist_copper_specific_heat_reference_points():
    assert reb.cp_copper(20.0) == pytest.approx(7.5, rel=0.02)
    assert reb.cp_copper(300.0) == pytest.approx(385.0, rel=0.03)


def test_dump_time_constant_from_arc_stored_energy():
    # tau = 2E/(I V) = 2 * 1e9 J / (70 kA * 2 kV)
    assert reb.TAU_DUMP_S == pytest.approx(2.0e9 / (70e3 * 2e3), rel=1e-12)


def test_quench_ode_matches_quench_integral_and_is_unanchored():
    q = reb.simulate_adiabatic_quench()
    assert q["ode_vs_integral_rel_diff"] < 1e-6
    assert q["T_peak_K"] > reb.T_OP_K
    assert not q["exceeded_cp_fit_range"]
    # Monotonic in detection delay and dump time
    assert reb.simulate_adiabatic_quench(t_det_s=0.5)["T_peak_K"] < q["T_peak_K"] \
        < reb.simulate_adiabatic_quench(t_det_s=2.0)["T_peak_K"]
    assert reb.simulate_adiabatic_quench(tau_dump_s=10.0)["T_peak_K"] < q["T_peak_K"]
    src = (ROOT / "src" / "rebco_magnet_validator.py").read_text(encoding="utf-8")
    assert "base_temp = 185.0" not in src


def test_quench_zero_current_gives_no_heating():
    q = reb.simulate_adiabatic_quench(I0_A=0.0)
    assert q["T_peak_K"] == pytest.approx(reb.T_OP_K, abs=1e-9)
