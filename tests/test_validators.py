"""Tests that the cross-domain validators use parametric physics rather than constants."""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from src.mhd_channel_validator import (  # noqa: E402
    calc_hartmann_number, calc_boundary_layer_thickness, calc_mhd_pressure_gradient,
    calc_interaction_parameter, calc_shercliff_jet_factor, validate_mhd_channel,
)
from src.structural_tsaiwu_validator import (  # noqa: E402
    calc_tsai_wu_metric, calc_strength_reserve_ratio, validate_structural_tsaiwu,
)
from src.cross_domain_orchestrator import run_master_orchestrator  # noqa: E402


def _increasing(vals):
    return all(b > a for a, b in zip(vals, vals[1:]))


def _decreasing(vals):
    return all(b < a for a, b in zip(vals, vals[1:]))


# ---------------------------------------------------------------- benchmarks
def test_mhd_benchmark_design_point():
    assert calc_hartmann_number() == pytest.approx(500.0)
    assert calc_mhd_pressure_gradient() == pytest.approx(0.45)
    assert calc_interaction_parameter() == pytest.approx(1250.0)
    res = validate_mhd_channel(500.0)
    assert res["hartmann_number_Ha"] == 500.0
    assert res["boundary_layer_delta_H_mm"] == 0.2
    assert res["mhd_pressure_gradient_MPa_m"] == 0.45
    assert res["interaction_parameter_N"] == 1250.0
    assert res["shercliff_jet_velocity_factor"] == 15.0
    assert res["status"] == "PASSED"


def test_structural_benchmark_design_point():
    assert calc_tsai_wu_metric(-158.5, -110.0, 180.0, DAF=1.85) == 0.244
    assert calc_strength_reserve_ratio(-158.5, -110.0, 180.0) == 1.61
    res = validate_structural_tsaiwu(-158.5, -110.0, 180.0, DAF=1.85)
    assert res["status"] == "PASSED" and res["residual_error"] == 0.0


def test_orchestrator_converges():
    summary = run_master_orchestrator(data_dir="/nonexistent")
    assert summary["global_convergence_status"] == "CONVERGED"
    assert summary["max_residual_error"] < 0.001


# ---------------------------------------------------------------- MHD monotonicity
def test_hartmann_increases_with_B0():
    assert _increasing([calc_hartmann_number(B0=b) for b in (2, 5, 10, 15, 20)])


def test_hartmann_increases_with_channel_width():
    assert _increasing([calc_hartmann_number(a=a) for a in (0.02, 0.05, 0.1, 0.2)])


def test_hartmann_increases_with_conductivity_decreases_with_viscosity():
    assert _increasing([calc_hartmann_number(sigma_fluid=s) for s in (1e5, 5e5, 1e6, 2e6)])
    assert _decreasing([calc_hartmann_number(mu_fluid=m) for m in (0.8e-3, 1.6e-3, 3.2e-3)])


def test_hartmann_scaling_is_linear_in_B0():
    assert calc_hartmann_number(B0=20.0) == pytest.approx(2 * calc_hartmann_number(B0=10.0))


def test_boundary_layer_thins_with_Ha():
    assert _decreasing([calc_boundary_layer_thickness(0.1, ha) for ha in (50, 100, 250, 500, 1000)])
    assert calc_boundary_layer_thickness(0.1, 500.0) == pytest.approx(0.2)


def test_pressure_gradient_monotonic():
    assert _increasing([calc_mhd_pressure_gradient(B0=b) for b in (2, 5, 10, 20)])
    assert _increasing([calc_mhd_pressure_gradient(sigma_fluid=s) for s in (1e5, 5e5, 1e6, 2e6)])
    assert _increasing([calc_mhd_pressure_gradient(u0=u) for u in (0.25, 0.5, 1.0, 2.0)])
    assert _increasing([calc_mhd_pressure_gradient(cw=c) for c in (0.001, 0.01, 0.1, 1.0)])
    # quadratic in B0
    assert calc_mhd_pressure_gradient(B0=20.0) == pytest.approx(4 * calc_mhd_pressure_gradient(B0=10.0))


def test_interaction_parameter_monotonic():
    assert _increasing([calc_interaction_parameter(B0=b) for b in (2, 5, 10, 20)])
    assert _decreasing([calc_interaction_parameter(u0=u) for u in (0.5, 1.0, 2.0)])


def test_shercliff_jet_factor_grows_with_Ha():
    assert _increasing([calc_shercliff_jet_factor(h) for h in (100, 500, 1000)])


def test_validator_responds_to_physical_parameters():
    base = validate_mhd_channel(500.0)
    stronger = validate_mhd_channel(500.0, B0=20.0)
    assert stronger["hartmann_number_Ha"] == pytest.approx(2 * base["hartmann_number_Ha"])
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
    assert math_isinf(calc_strength_reserve_ratio(0.0, 0.0, 0.0))


def math_isinf(x):
    return np.isinf(x)
