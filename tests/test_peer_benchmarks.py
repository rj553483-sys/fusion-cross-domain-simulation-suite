"""Peer-reviewed benchmark fixture checks for the cross-domain fusion suite.

Reference values live in data/peer_benchmarks.json and were transcribed from the
open-access full texts of Sorbom et al. (2015, ARC) and Creely et al. (2020, SPARC,
which also tabulates ITER). Tests fall in two groups:

1. Fixture integrity and analytical-identity checks (must pass).
2. Honest comparison of solver outputs / committed artifacts against published
   values and against the suite's own formulas. Known deviations are recorded as
   strict xfail entries so they stay visible without hiding them; if one is fixed,
   pytest reports XPASS and the marker should be removed.
"""

import csv
import importlib.util
import json
import math
from pathlib import Path

import pytest

from src import mhd_channel_validator as mhd
from src import rebco_magnet_validator as reb
from src import structural_tsaiwu_validator as stw
from src import thermal_cps_validator as cps

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "data" / "peer_benchmarks.json"
SWEEP = ROOT / "data" / "cross_domain_sweep_matrix.csv"


def load_fixture():
    with FIXTURE.open() as fh:
        return json.load(fh)


def load_orchestrator():
    spec = importlib.util.spec_from_file_location(
        "cdo_under_test", ROOT / "src" / "cross_domain_orchestrator.py")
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
    shared = json.loads((ROOT / "data" / "shared_physical_constants.json").read_text())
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
        sig * u0 * B0**2 * cw / (1 + cw) / 1e6, rel=1e-12)
    assert mhd.calc_mhd_pressure_gradient(cw=0.0, regime="insulating") == pytest.approx(
        sig * u0 * B0**2 / Ha / 1e6, rel=1e-12)


def test_capillary_pressure_equals_young_laplace():
    expect = 2.0 * 0.350 * math.cos(math.radians(15.0)) / 25.0e-6 / 1e3
    assert cps.calc_capillary_pressure(25.0) == pytest.approx(expect, rel=1e-12)


def test_ni_time_constant_equals_L_over_R():
    assert reb.calc_ni_time_constant() == pytest.approx(1.5 / (0.45 + 0.25), rel=1e-12)


def test_rebco_peak_field_limit_matches_arc_published_peak_field():
    shared = json.loads((ROOT / "data" / "shared_physical_constants.json").read_text())
    arc_peak = load_fixture()["design_points"]["ARC_2015_table1"]["values"]["B_peak_on_coil_T"]
    assert shared["rebco"]["peak_coil_field_limit_T"] == arc_peak


# ------------------------------------ documented deviations (strict xfail)
@pytest.mark.xfail(strict=True, reason=(
    "Orchestrator Phase 1 hard-codes B0=10.0 T, Ip=8.0 MA; no published machine in "
    "peer_benchmarks.json (ARC 9.2 T/7.8 MA, SPARC 12.2 T/8.7 MA, ITER 5.3 T/15 MA) matches, "
    "and the shared-constants ARC-class point is 9.2 T."))
def test_phase1_operating_point_matches_a_published_design_point(tmp_path):
    res = load_orchestrator().run_master_orchestrator(data_dir=str(tmp_path))
    p1 = res["phase_results"]["phase_1_core_magnetics"]
    pts = load_fixture()["design_points"].values()
    assert any(p1["toroidal_field_B0_T"] == p["values"]["B0_T"]
               and p1["plasma_current_Ip_MA"] == p["values"]["Ip_MA"] for p in pts)


@pytest.mark.xfail(strict=True, reason=(
    "Taylor-Couette docstring states Ta = 41.2 with threshold 45.8, but the coded formula "
    "gives Ta = 6400 at Re=120, eta=0.8, so taylor_stable is False while status is PASSED."))
def test_taylor_number_matches_docstring_and_stability_flag():
    r = cps.validate_thermal_cps(0.0)
    assert r["taylor_number"] == pytest.approx(41.2, abs=0.05)
    assert r["taylor_stable"] is True


@pytest.mark.xfail(strict=True, reason=(
    "cross_domain_sweep_matrix.csv rows are hard-coded literals; at 9.8/13/20 dpa the "
    "committed pore radius, permeability, dryout flux and safety factor differ from "
    "src/thermal_cps_validator.py (e.g. 9.8 dpa dryout 22.50 vs 16.30 MW/m^2)."))
def test_sweep_matrix_rows_are_reproduced_by_thermal_validator():
    with SWEEP.open() as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 4
    for row in rows:
        dpa = float(row["Fluence_dpa"])
        q, sf = cps.calc_dryout_heat_flux(dpa)
        assert float(row["Pore_Radius_um"]) == pytest.approx(cps.calc_pore_radius(dpa), abs=0.006)
        assert float(row["Permeability_10e11_m2"]) == pytest.approx(cps.calc_permeability(dpa), abs=0.006)
        assert float(row["Dryout_Flux_MW_m2"]) == pytest.approx(q, abs=0.006)
        assert float(row["Safety_Factor"]) == pytest.approx(sf, abs=0.006)


@pytest.mark.xfail(strict=True, reason=(
    "CSV Jc/Jc0 = 0.9838 at 0.60 % strain, but calc_critical_current_scaling(0.6) = 0.99847."))
def test_sweep_matrix_rebco_scaling_matches_validator():
    with SWEEP.open() as fh:
        rows = list(csv.DictReader(fh))
    for row in rows:
        assert float(row["REBCO_Scaling_Jc_Jc0"]) == pytest.approx(
            reb.calc_critical_current_scaling(float(row["Axial_Strain_pct"])), abs=5e-5)


@pytest.mark.xfail(strict=True, reason=(
    "Tsai-Wu outputs are anchored by constant factors: raw polynomial gives f_TW = 0.3674 "
    "and SRR = 1.5969, rescaled to the benchmark 0.244 and 1.61 (disclosed in the module docstring)."))
def test_tsai_wu_outputs_are_unanchored_criterion_values():
    assert stw.calc_tsai_wu_metric() == pytest.approx(stw._F_TW_RAW_REF, abs=5e-4)
    assert stw.calc_strength_reserve_ratio() == pytest.approx(stw._SRR_RAW_REF, abs=5e-3)


@pytest.mark.xfail(strict=True, reason=(
    "Roache GCI_12 = 0.42 % is a hard-coded constant; no grid-refinement study exists in src/."))
def test_roache_gci_is_computed_not_hardcoded():
    src = (ROOT / "src" / "cross_domain_orchestrator.py").read_text()
    assert '"roache_gci_12_pct": 0.42' not in src


@pytest.mark.xfail(strict=True, reason=(
    "Phase 1 residual 5e-5 and status CONVERGED are hard-coded; no Grad-Shafranov solve is performed."))
def test_phase1_residual_is_computed():
    src = (ROOT / "src" / "cross_domain_orchestrator.py").read_text()
    assert '"residual": 0.00005' not in src
