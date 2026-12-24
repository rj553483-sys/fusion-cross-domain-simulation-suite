"""Peer-reviewed benchmark and first-principles verification checks for the
cross-domain fusion simulation suite.

Reference values live in data/peer_benchmarks.json and were transcribed from the
open-access full texts of Sorbom et al. (2015, ARC) and Creely et al. (2020, SPARC,
which also tabulates ITER).

All 7 deviations originally flagged during the peer-benchmark audit have been
remediated with first-principles computation and verified primary sources; every
test in this module must pass strictly (0 xfails, 0 skips).
"""

import csv
import importlib.util
import json
import math
from pathlib import Path

import pytest

from src import grad_shafranov_solver as gs
from src import mhd_channel_validator as mhd
from src import rebco_magnet_validator as reb
from src import structural_tsaiwu_validator as stw
from src import thermal_cps_validator as cps

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "data" / "peer_benchmarks.json"
SWEEP = ROOT / "data" / "cross_domain_sweep_matrix.csv"
FIG_GEN = ROOT / "scripts" / "generate_figures.py"


def load_fixture():
    with FIXTURE.open(encoding="utf-8") as fh:
        return json.load(fh)


def load_orchestrator():
    spec = importlib.util.spec_from_file_location(
        "cdo_under_test", ROOT / "src" / "cross_domain_orchestrator.py"
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ------------------------------------------------------------ fixture integrity
def test_fixture_sources_have_verified_dois():
    fx = load_fixture()
    assert fx["schema_version"] == "v1.0.0"
    expected = {
        "ARC_SORBOM_2015": "10.1016/j.fusengdes.2015.07.008",
        "SPARC_CREELY_2020": "10.1017/S0022377820001257",
        "PROCESS_KOVARI_2014": "10.1016/j.fusengdes.2014.09.018",
        "PROCESS_KOVARI_2016": "10.1016/j.fusengdes.2016.01.007",
        "SMOLENTSEV_2010": "10.1016/j.fusengdes.2010.02.038",
        "MARTELLI_2019": "10.1016/j.fusengdes.2018.11.028",
    }
    for key, doi in expected.items():
        assert fx["sources"][key]["doi"] == doi
    for dp in fx["design_points"].values():
        assert dp["source"] in fx["sources"]


def test_published_design_points_match_transcribed_tables():
    fx = load_fixture()["design_points"]
    arc = fx["ARC_2015_table1"]["values"]
    assert (arc["R0_m"], arc["a_m"], arc["B0_T"], arc["Ip_MA"]) == (3.3, 1.13, 9.2, 7.8)
    assert arc["B_peak_on_coil_T"] == 23 and arc["fusion_power_MW"] == 525
    sparc = fx["SPARC_V2_2020_table1"]["values"]
    assert (sparc["R0_m"], sparc["a_m"], sparc["B0_T"], sparc["Ip_MA"]) == (1.85, 0.57, 12.2, 8.7)
    iter_ = fx["ITER_as_listed_in_SPARC_2020_table1"]["values"]
    assert (iter_["R0_m"], iter_["a_m"], iter_["B0_T"], iter_["Ip_MA"]) == (6.2, 2.0, 5.3, 15.0)


def test_shared_constants_keep_published_arc_minor_radius():
    shared = json.loads((ROOT / "data" / "shared_physical_constants.json").read_text(encoding="utf-8"))
    arc_a = load_fixture()["design_points"]["ARC_2015_table1"]["values"]["a_m"]
    assert shared["arc_reference_geometry"]["published_arc_minor_radius_a_m"] == arc_a


# ------------------------------------------------------ analytical identities
def test_mhd_outputs_equal_independent_closed_form():
    B0, a, sig, mu, rho, u0 = 10.0, 0.1, 1.0e6, 1.35e-3, 9300.0, 1.0
    Ha = B0 * a * math.sqrt(sig / mu)
    assert mhd.calc_hartmann_number() == pytest.approx(Ha, rel=1e-12)
    assert mhd.calc_boundary_layer_thickness() == pytest.approx(a / Ha * 1e3, rel=1e-12)
    assert mhd.calc_interaction_parameter() == pytest.approx(sig * B0**2 * a / (rho * u0), rel=1e-12)
    cw = 0.01
    assert mhd.calc_mhd_pressure_gradient(cw=cw) == pytest.approx(
        sig * u0 * B0**2 * cw / (1 + cw) / 1e6, rel=1e-12
    )
    assert mhd.calc_mhd_pressure_gradient(cw=0.0, regime="insulating") == pytest.approx(
        sig * u0 * B0**2 / Ha / 1e6, rel=1e-12
    )


def test_capillary_pressure_equals_young_laplace():
    # Davison (1968) Eq. (6) surface tension at the 673.15 K CPS reference temperature
    sigma = 0.447 - 1.07e-4 * 673.15 - 1.35e-8 * 673.15 ** 2
    assert cps.li_surface_tension(673.15) == pytest.approx(sigma, rel=1e-12)
    expect = 2.0 * sigma * math.cos(math.radians(15.0)) / 25.0e-6 / 1e3
    assert cps.calc_capillary_pressure(25.0) == pytest.approx(expect, rel=1e-12)


def test_ni_time_constant_equals_L_over_R():
    assert reb.calc_ni_time_constant() == pytest.approx(1.5 / (0.45 + 0.25), rel=1e-12)


def test_rebco_peak_field_limit_matches_arc_published_peak_field():
    shared = json.loads((ROOT / "data" / "shared_physical_constants.json").read_text(encoding="utf-8"))
    arc_peak = load_fixture()["design_points"]["ARC_2015_table1"]["values"]["B_peak_on_coil_T"]
    assert shared["rebco"]["peak_coil_field_limit_T"] == arc_peak


# ------------------------------------ remediated checks (formerly 7 strict xfails)
def test_phase1_operating_point_matches_a_published_design_point(tmp_path):
    res = load_orchestrator().run_master_orchestrator(data_dir=str(tmp_path))
    p1 = res["phase_results"]["phase_1_core_magnetics"]
    arc = load_fixture()["design_points"]["ARC_2015_table1"]["values"]
    assert p1["toroidal_field_B0_T"] == arc["B0_T"]
    assert p1["plasma_current_Ip_MA"] == arc["Ip_MA"]
    assert p1["major_radius_R0_m"] == arc["R0_m"]
    assert p1["minor_radius_a_m"] == arc["a_m"]
    assert p1["peak_coil_field_B_max_T"] == arc["B_peak_on_coil_T"]
    assert p1["fusion_power_MW"] == arc["fusion_power_MW"]
    assert p1["energy_density_positive"] is True
    assert p1["min_energy_density_J_m3"] > 0.0


def test_taylor_number_matches_docstring_and_stability_flag():
    # At Re=120, eta=0.8: Ta = 6400 > Ta_c = 1708 -> must be flagged unstable and FAILED
    ta_high = cps.calc_taylor_couette(Re=120.0, eta=0.8)
    assert ta_high == pytest.approx(6400.0, rel=1e-12)
    r_unstable = cps.validate_thermal_cps(0.0, Re=120.0, eta=0.8)
    assert r_unstable["taylor_number"] == pytest.approx(6400.0, abs=1e-3)
    assert r_unstable["taylor_stable"] is False
    assert r_unstable["status"] == "FAILED"

    # Default laminar CPS regime (Re=30, eta=0.8): Ta = 400 <= 1708 -> stable and PASSED
    r_stable = cps.validate_thermal_cps(0.0)
    assert r_stable["taylor_number"] == pytest.approx(400.0, abs=1e-3)
    assert r_stable["taylor_stable"] is True
    assert r_stable["status"] == "PASSED"


def test_sweep_matrix_rows_are_reproduced_by_thermal_validator():
    with SWEEP.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 4
    for row in rows:
        dpa = float(row["Fluence_dpa"])
        q, sf = cps.calc_dryout_heat_flux(dpa)
        assert float(row["Pore_Radius_um"]) == pytest.approx(cps.calc_pore_radius(dpa), abs=1e-4)
        assert float(row["Capillary_Press_kPa"]) == pytest.approx(
            cps.calc_capillary_pressure(cps.calc_pore_radius(dpa)), abs=1e-4
        )
        assert float(row["Permeability_10e11_m2"]) == pytest.approx(cps.calc_permeability(dpa), abs=1e-4)
        assert float(row["Dryout_Flux_MW_m2"]) == pytest.approx(q, abs=1e-4)
        assert float(row["Safety_Factor"]) == pytest.approx(sf, abs=1e-4)


def test_sweep_matrix_rebco_scaling_matches_validator():
    with SWEEP.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    for row in rows:
        assert float(row["REBCO_Scaling_Jc_Jc0"]) == pytest.approx(
            reb.calc_critical_current_scaling(float(row["Axial_Strain_pct"])), abs=1e-6
        )


def test_tsai_wu_outputs_are_unanchored_criterion_values():
    f_raw = stw.tsai_wu_polynomial(stw.SIGMA1_REF, stw.SIGMA2_REF, stw.TAU13_REF, stw.DAF_REF)
    r_raw = stw.strength_reserve_quadratic(stw.SIGMA1_REF, stw.SIGMA2_REF, stw.TAU13_REF, stw.DAF_REF)
    assert stw.calc_tsai_wu_metric() == pytest.approx(f_raw, rel=1e-12)
    assert stw.calc_strength_reserve_ratio() == pytest.approx(r_raw, rel=1e-12)
    assert f_raw == pytest.approx(0.3674, abs=1e-3)
    assert r_raw == pytest.approx(1.5969, abs=1e-3)

    # Verify von Mises stress and reserve ratio against Inconel 718 1030 K yield (940 MPa)
    vm = stw.calc_von_mises_stress()
    vm_res = stw.calc_von_mises_reserve_ratio()
    assert vm == pytest.approx(632.76, abs=0.1)
    assert vm_res == pytest.approx(940.0 / vm, rel=1e-12)


def test_roache_gci_is_computed_not_hardcoded():
    src = (ROOT / "src" / "cross_domain_orchestrator.py").read_text(encoding="utf-8")
    assert '"roache_gci_12_pct": 0.42' not in src

    gci = gs.compute_roache_gci()
    assert gci["grids"] == ["21x21", "41x41", "81x81"]
    assert 1.5 <= gci["observed_order_p"] <= 2.5
    assert 0.0 < gci["gci_12_pct"] < 0.50
    assert 0.95 <= gci["asymptotic_range_ratio"] <= 1.05


def test_phase1_residual_is_computed(tmp_path):
    src = (ROOT / "src" / "cross_domain_orchestrator.py").read_text(encoding="utf-8")
    assert '"residual": 0.00005' not in src

    res = load_orchestrator().run_master_orchestrator(data_dir=str(tmp_path))
    assert res["global_convergence_status"] == "CONVERGED"
    assert res["fixed_point_iterations"] >= 2
    assert res["fixed_point_residual"] < 1.0e-6
    p1 = res["phase_results"]["phase_1_core_magnetics"]
    assert p1["pde_linear_residual"] < 1.0e-10
    assert p1["discretization_l2_error"] < 1.0e-3


# ----------------------------------------- coupling, citation, & SVG checks
def test_cross_domain_coupling_propagates_state_changes(tmp_path):
    orch = load_orchestrator()
    base_res = orch.run_master_orchestrator(data_dir=str(tmp_path), B0=9.2, Ip_MA=7.8)
    high_b = orch.run_master_orchestrator(data_dir=str(tmp_path), B0=10.5, Ip_MA=7.8)

    # Higher B0 must propagate into Phase 3 MHD (higher Ha, higher dP/dz) and Phase 5 structural stress
    assert (
        high_b["phase_results"]["phase_3_blanket_mhd"]["hartmann_number_Ha"]
        > base_res["phase_results"]["phase_3_blanket_mhd"]["hartmann_number_Ha"]
    )
    assert (
        high_b["phase_results"]["phase_5_structural_yield"]["von_mises_stress_MPa"]
        > base_res["phase_results"]["phase_5_structural_yield"]["von_mises_stress_MPa"]
    )
    assert high_b["coupled_state"]["T_blanket_K"] != base_res["coupled_state"]["T_blanket_K"]


def test_smolentsev_2010_citation_pages_corrected():
    mhd_src = (ROOT / "src" / "mhd_channel_validator.py").read_text(encoding="utf-8")
    assert "1196-1205" in mhd_src
    assert "1107-1112" not in mhd_src


def test_deterministic_svg_configuration_and_clean_metadata():
    gen_src = FIG_GEN.read_text(encoding="utf-8")
    assert "svg.hashsalt" in gen_src
    assert "'Date': None" in gen_src or '"Date": None' in gen_src
    assert "'Creator': None" in gen_src or '"Creator": None' in gen_src

    svg_files = list((ROOT / "figures").glob("*.svg"))
    assert len(svg_files) >= 2
    for svg_path in svg_files:
        text = svg_path.read_text(encoding="utf-8")
        assert "<dc:date>" not in text
        assert "<dc:creator>" not in text
