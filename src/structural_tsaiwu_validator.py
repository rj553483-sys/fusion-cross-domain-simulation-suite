"""
Structural Tsai-Wu & von Mises Validator (Paper III)
Validates the unanchored 3D anisotropic Tsai-Wu failure metric f_TW <= 1.0,
unanchored quadratic Strength Reserve Ratio SRR >= 1.0, and isotropic von Mises
yield reserve ratio for Inconel 718 shear key pin interlocks under asymmetric
halo-current disruption loads.

No artificial benchmark rescaling/anchoring is applied:
  f_TW = F1*s1 + F2*s2 + F11*s1^2 + F22*s2^2 + 2*F12*s1*s2 + F66*t13^2,  s = DAF * sigma
  A*R^2 + B*R - 1 = 0  =>  SRR = (-B + sqrt(B^2 + 4*A)) / (2*A)
  sigma_vm = sqrt(s1^2 - s1*s2 + s2^2 + 3*t13^2)

At the baseline stress state (-158.5, -110.0, 180.0 MPa; DAF = 1.85):
  f_TW = 0.3674 (unanchored), SRR = 1.5969 (unanchored),
  sigma_vm = 632.76 MPa, von Mises reserve vs. Inconel 718 1030 K yield (940 MPa) = 1.4856.

Material reference:
  Inconel 718 elevated-temperature yield strength ~ 940 MPa (ARC / Special Metals SMC-045;
  room-temperature minimum 1034 MPa).
"""

import math

# Inconel 718 anisotropic strengths (MPa) — matches data/shared_physical_constants.json
XT, XC = 965.0, 1100.0
YT, YC = 860.0, 980.0
S13 = 550.0

# Cited Inconel 718 elevated-temperature yield strength at 1030 K (Special Metals SMC-045 / ARC)
INCONEL_718_YIELD_MPA = 940.0

# Baseline nominal coordinate stresses (MPa) and resonant DAF
SIGMA1_REF, SIGMA2_REF, TAU13_REF, DAF_REF = -158.5, -110.0, 180.0, 1.85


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
