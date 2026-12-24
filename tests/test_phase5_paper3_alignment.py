"""Phase 5 alignment with paper-III-vacuum-vessel-mechanics v3.0.0 (physics-derived isotropic primary check)."""

import pytest

from src import structural_tsaiwu_validator as stw
from tests.test_peer_benchmarks import load_orchestrator


def test_phase5_nominal_reproduces_paper_iii_v3_primary_values():
    r = stw.validate_structural_primary()
    assert r["halo_current_MA"] == pytest.approx(1.8)
    assert r["DAF"] == pytest.approx(1.6469, abs=5e-5)
    assert (r["sigma_1_MPa"], r["sigma_2_MPa"], r["tau_13_MPa"]) == (
        pytest.approx(-444.88, abs=0.005),
        pytest.approx(-305.74, abs=0.005),
        pytest.approx(296.59, abs=0.005),
    )
    assert r["von_mises_stress_MPa"] == pytest.approx(647.52, abs=0.005)
    assert r["tresca_stress_intensity_MPa"] == pytest.approx(679.95, abs=0.005)
    assert r["yield_FoS_1030K_von_mises"] == pytest.approx(1.4517, abs=5e-5)
    assert r["yield_FoS_1030K_tresca"] == pytest.approx(1.3825, abs=5e-5)
    assert r["legacy_tsai_wu_screening"]["tsai_wu_metric_f_TW"] == pytest.approx(0.3442, abs=5e-5)
    assert r["legacy_tsai_wu_screening"]["strength_reserve_ratio_SRR"] == pytest.approx(1.6170, abs=5e-5)
    assert r["status"] == "PASSED"


def test_phase5_primary_pass_is_governed_by_isotropic_criteria():
    r = stw.validate_structural_primary()
    assert r["von_mises_passed"] and r["tresca_passed"]
    assert "isotropic" in r["primary_criterion"].lower()
    assert "no primary Inconel 718 citation" in r["legacy_tsai_wu_screening"]["note"]
    # ARC worst-case unmitigated halo current 0.40 * 7.8 MA = 3.12 MA exceeds 1030 K yield
    worst = stw.validate_structural_primary(I_halo_MA=0.40 * 7.8)
    assert worst["von_mises_stress_MPa"] == pytest.approx(1122.36, abs=0.01)
    assert worst["status"] == "FAILED"


def test_orchestrator_phase5_uses_paper_iii_primary(tmp_path):
    res = load_orchestrator().run_master_orchestrator(data_dir=str(tmp_path))
    p5 = res["phase_results"]["phase_5_structural_yield"]
    assert p5["DAF"] == pytest.approx(1.6469, abs=5e-5)
    assert p5["von_mises_stress_MPa"] == pytest.approx(647.52, abs=0.005)
    assert p5["yield_FoS_1030K_von_mises"] == pytest.approx(1.4517, abs=5e-5)
    src = open(load_orchestrator().__file__, encoding="utf-8").read()
    assert "DAF_REF" not in src and "SIGMA1_REF" not in src


def test_legacy_tsai_wu_reference_state_values_documented():
    assert stw.calc_tsai_wu_metric() == pytest.approx(0.3674, abs=1e-3)
    assert stw.calc_strength_reserve_ratio() == pytest.approx(1.5969, abs=1e-3)
    doc = stw.__doc__
    assert "0.3674" in doc and "1.5969" in doc and "647.52" in doc
    assert "NOT the Phase 5 baseline" in doc
