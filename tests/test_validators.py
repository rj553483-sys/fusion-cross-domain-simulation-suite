"""Unit tests for the cross-domain fusion simulation validators."""

import math
import numpy as np
import pytest

from src.mhd_channel_validator import (
    CW_FCI_REF,
    MU_REF,
    calc_boundary_layer_thickness,
    calc_hartmann_number,
    calc_interaction_parameter,
    calc_mhd_pressure_gradient,
    calc_shercliff_jet_factor,
    calc_shercliff_velocity_profile,
    validate_mhd_channel,
)
from src.structural_tsaiwu_validator import (
    calc_strength_reserve_ratio,
    calc_tsai_wu_metric,
    validate_structural_tsaiwu,
)


def _increasing(seq):
    return all(a < b for a, b in zip(seq, seq[1:]))


def _decreasing(seq):
    return all(a > b for a, b in zip(seq, seq[1:]))


# ---------------------------------------------------------------- MHD physical accuracy
def test_hartmann_number_exact_physical():
    # Martelli et al. (2019) mu = 1.35e-3 Pa.s at 723 K
    ha_default = calc_hartmann_number()
    assert 25000.0 <= ha_default <= 31623.0
    assert ha_default == pytest.approx(27216.5527, rel=1e-4)

    # Physical endpoints across mu = 1.0e-3 .. 1.6e-3 Pa.s
    assert calc_hartmann_number(mu_fluid=1.6e-3) == pytest.approx(25000.0, rel=1e-6)
    assert calc_hartmann_number(mu_fluid=1.0e-3) == pytest.approx(31622.7766, rel=1e-4)


def test_hartmann_boundary_layer_um():
    delta_mm = calc_boundary_layer_thickness()
    delta_um = delta_mm * 1000.0
    assert 3.16 <= delta_um <= 4.00
    assert delta_um == pytest.approx(3.6742, rel=1e-3)


def test_pressure_gradient_regimes():
    # Bare conducting wall cw = 0.01 -> 0.9901 MPa/m
    dp_cond = calc_mhd_pressure_gradient(cw=0.01, regime="conducting")
    assert dp_cond == pytest.approx(0.990099, rel=1e-4)

    # FCI-mitigated conducting wall cw = 0.0045203 -> 0.45 MPa/m
    dp_fci = calc_mhd_pressure_gradient(cw=CW_FCI_REF, regime="conducting")
    assert dp_fci == pytest.approx(0.45, rel=1e-3)

    # Insulating-wall Shercliff limit cw = 0
    dp_ins = calc_mhd_pressure_gradient(cw=0.0, regime="insulating")
    assert dp_ins == pytest.approx(100.0 / calc_hartmann_number(), rel=1e-5)
    assert dp_ins < dp_fci < dp_cond

    # Quadratic B0 scaling
    assert calc_mhd_pressure_gradient(B0=20.0) == pytest.approx(4 * calc_mhd_pressure_gradient(B0=10.0))


def test_interaction_parameter_monotonic():
    assert calc_interaction_parameter() == pytest.approx(1075.2688, rel=1e-4)
    assert _increasing([calc_interaction_parameter(B0=b) for b in (2, 5, 10, 20)])
    assert _decreasing([calc_interaction_parameter(u0=u) for u in (0.5, 1.0, 2.0)])


def test_shercliff_jet_factor_and_profile():
    assert _increasing([calc_shercliff_jet_factor(h) for h in (100, 500, 25000)])
    y = np.linspace(-1.0, 1.0, 101)
    u = calc_shercliff_velocity_profile(y)
    assert np.all(np.isfinite(u))
    assert u[50] == pytest.approx(1.0, rel=1e-6)


def test_validator_responds_to_physical_parameters():
    base = validate_mhd_channel()
    stronger = validate_mhd_channel(B0=20.0)
    assert base["status"] == "PASSED"
    assert base["dynamic_viscosity_Pa_s"] == pytest.approx(MU_REF)
    assert stronger["hartmann_number_Ha"] == pytest.approx(2 * base["hartmann_number_Ha"], rel=1e-4)
    assert stronger["boundary_layer_delta_H_mm"] < base["boundary_layer_delta_H_mm"]
    assert stronger["mhd_pressure_gradient_MPa_m"] > base["mhd_pressure_gradient_MPa_m"]


# ---------------------------------------------------------------- structural monotonicity
def test_tsai_wu_increases_with_stress_magnitude():
    ks = (0.5, 0.75, 1.0, 1.25, 1.5)
    assert _increasing([calc_tsai_wu_metric(-158.5 * k, -110.0 * k, 180.0 * k) for k in ks])


def test_tsai_wu_increases_with_shear_and_daf():
    assert _increasing([calc_tsai_wu_metric(tau13=t) for t in (50, 100, 180, 250, 300)])
    assert _increasing([calc_tsai_wu_metric(DAF=d) for d in (1.0, 1.3, 1.6, 1.85, 2.0)])


def test_srr_decreases_with_stress_magnitude():
    ks = (0.5, 0.75, 1.0, 1.25, 1.5)
    assert _decreasing([calc_strength_reserve_ratio(-158.5 * k, -110.0 * k, 180.0 * k) for k in ks])


def test_srr_decreases_with_shear_and_daf():
    assert _decreasing([calc_strength_reserve_ratio(tau13=t) for t in (50, 100, 180, 250, 300)])
    assert _decreasing([calc_strength_reserve_ratio(DAF=d) for d in (1.0, 1.3, 1.6, 1.85, 2.0)])


def test_zero_stress_is_safe():
    assert calc_tsai_wu_metric(0.0, 0.0, 0.0) == 0.0
    assert math.isinf(calc_strength_reserve_ratio(0.0, 0.0, 0.0))


def test_structural_validator_baseline():
    res = validate_structural_tsaiwu(-158.5, -110.0, 180.0, DAF=1.85)
    assert res["status"] == "PASSED"
