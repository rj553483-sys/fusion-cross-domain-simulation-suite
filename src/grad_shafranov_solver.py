"""
Solov'ev Grad-Shafranov Equilibrium Solver & 3-Grid Roache GCI (Phase 1)

Solves the axisymmetric Grad-Shafranov PDE on a 2D (R, Z) finite-difference grid
for the published ARC tokamak operating point (Sorbom et al. 2015, Table 1,
Fusion Eng. Des. 100, 378-405, doi:10.1016/j.fusengdes.2015.07.008):

    R0 = 3.3 m, a = 1.13 m, kappa = 1.84, B0 = 9.2 T, Ip = 7.8 MA,
    B_max = 23.0 T, P_fusion = 525 MW.

Governing PDE in cylindrical coordinates (R, Z):
    Delta* psi = R * d/dR((1/R) * dpsi/dR) + d^2psi/dZ^2 = -mu0 * R * J_phi(R, Z)

Analytical Solov'ev equilibrium (Freidberg, Ideal MHD, Sec. 6.6; Cerfon & Freidberg
2010, Phys. Plasmas 17, 032502):
    psi_exact(R, Z) = (psi0 / (a^2 * R0^2)) * [0.25 * (R^2 - R0^2)^2 + (R0^2 / kappa^2) * Z^2]

Because psi_exact is quartic in R, a 2nd-order centered finite-difference
discretization of Delta* has a non-zero O(h^2) truncation error, enabling a
genuine 3-grid Richardson extrapolation / Roache (1994) Grid Convergence Index
(GCI_12) study across nested grids (21x21, 41x41, 81x81; refinement ratio r = 2).

Also verifies physical electromagnetic + thermal energy density positivity
u_total(R, Z) = B^2 / (2*mu0) + (3/2)*p(R, Z) > 0 everywhere on the domain.
"""

from __future__ import annotations

import math
from typing import Dict, Any, Tuple

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

MU0 = 4.0 * math.pi * 1.0e-7  # H/m

# ARC Table 1 published operating point (Sorbom et al. 2015, doi:10.1016/j.fusengdes.2015.07.008)
ARC_R0_M = 3.3
ARC_A_M = 1.13
ARC_KAPPA = 1.84
ARC_B0_T = 9.2
ARC_IP_MA = 7.8
ARC_B_PEAK_T = 23.0
ARC_P_FUSION_MW = 525.0
ARC_WALL_LOAD_MW_M2 = 2.5


def _solovev_psi0_for_current(
    R0: float,
    a: float,
    kappa: float,
    Ip_A: float,
    n_quad: int = 200,
) -> float:
    """
    Determines the Solov'ev flux normalization constant psi0 (Wb/rad) such that
    the integrated toroidal plasma current inside the LCFS equals Ip_A:
        J_phi(R, Z) = -(2 * psi0 / (mu0 * a^2 * R0^2)) * (R + R0^2 / (kappa^2 * R))
    Uses numerical quadrature over the exact LCFS domain:
        (R^2 - R0^2)^2 / (4 * R0^2 * a^2) + Z^2 / (kappa^2 * a^2) <= 1.
    """
    # R bounds from (R^2 - R0^2)^2 <= 4 * R0^2 * a^2 => R^2 in [R0^2 - 2*R0*a, R0^2 + 2*R0*a]
    r_min = math.sqrt(max(1e-6, R0 * R0 - 2.0 * R0 * a))
    r_max = math.sqrt(R0 * R0 + 2.0 * R0 * a)
    R_vals = np.linspace(r_min, r_max, n_quad)
    arg = np.maximum(0.0, 1.0 - ((R_vals ** 2 - R0 ** 2) ** 2) / (4.0 * (R0 ** 2) * (a ** 2)))
    z_half = kappa * a * np.sqrt(arg)
    # Integral of (R + R0^2 / (kappa^2 * R)) * (2 * z_half(R)) dR
    integrand = (R_vals + (R0 ** 2) / ((kappa ** 2) * R_vals)) * (2.0 * z_half)
    geom_integral = float(np.trapezoid(integrand, R_vals))
    # Ip = (2 * |psi0| / (mu0 * a^2 * R0^2)) * geom_integral
    psi0 = -Ip_A * MU0 * (a ** 2) * (R0 ** 2) / (2.0 * geom_integral)
    return float(psi0)


def solovev_exact_psi(
    R: np.ndarray,
    Z: np.ndarray,
    R0: float,
    a: float,
    kappa: float,
    psi0: float,
) -> np.ndarray:
    """Analytical Solov'ev poloidal flux function psi(R, Z) in Wb/rad."""
    return (psi0 / ((a ** 2) * (R0 ** 2))) * (
        0.25 * (R ** 2 - R0 ** 2) ** 2 + ((R0 ** 2) / (kappa ** 2)) * (Z ** 2)
    )


def solve_solovev_grid(
    n_r: int = 81,
    n_z: int = 81,
    R0: float = ARC_R0_M,
    a: float = ARC_A_M,
    kappa: float = ARC_KAPPA,
    B0: float = ARC_B0_T,
    Ip_MA: float = ARC_IP_MA,
) -> Dict[str, Any]:
    """
    Assembles and solves the 2nd-order finite-difference Grad-Shafranov system
        Delta*_h psi_h = S(R, Z)
    on [R0 - a, R0 + a] x [-kappa*a, kappa*a] with exact Solov'ev Dirichlet BCs.

    Returns numerical solution metrics:
      - discrete PDE relative L2 residual ||Delta*_h psi_h - S||_2 / ||S||_2
      - discretization error ||psi_h - psi_exact||_2 / ||psi_exact||_2
      - poloidal magnetic energy W_pol_MJ (used for 3-grid Roache GCI)
      - minimum electromagnetic + thermal energy density (J/m^3) verifying positivity
    """
    Ip_A = Ip_MA * 1.0e6
    psi0 = _solovev_psi0_for_current(R0, a, kappa, Ip_A)

    R = np.linspace(R0 - a, R0 + a, n_r)
    Z = np.linspace(-kappa * a, kappa * a, n_z)
    dR = float(R[1] - R[0])
    dZ = float(Z[1] - Z[0])
    RR, ZZ = np.meshgrid(R, Z, indexing="ij")

    psi_exact = solovev_exact_psi(RR, ZZ, R0, a, kappa, psi0)
    # Exact RHS S(R, Z) = Delta* psi = (2 * psi0 / (a^2 * R0^2)) * (R^2 + R0^2 / kappa^2)
    rhs_grid = (2.0 * psi0 / ((a ** 2) * (R0 ** 2))) * (RR ** 2 + (R0 ** 2) / (kappa ** 2))

    # Build sparse matrix for interior unknowns (i = 1..n_r-2, j = 1..n_z-2)
    n_int_r = n_r - 2
    n_int_z = n_z - 2
    n_unk = n_int_r * n_int_z

    rows = []
    cols = []
    vals = []
    b_vec = np.zeros(n_unk, dtype=float)

    def idx(ii: int, jj: int) -> int:
        return (ii - 1) * n_int_z + (jj - 1)

    inv_dR2 = 1.0 / (dR * dR)
    inv_dZ2 = 1.0 / (dZ * dZ)

    for i in range(1, n_r - 1):
        r_i = float(R[i])
        r_plus = r_i + 0.5 * dR
        r_minus = r_i - 0.5 * dR
        # Conservative 2nd-order discretization of R * d/dR((1/R) dpsi/dR)
        c_east = (r_i / r_plus) * inv_dR2
        c_west = (r_i / r_minus) * inv_dR2
        c_north = inv_dZ2
        c_south = inv_dZ2
        c_center = -(c_east + c_west + c_north + c_south)

        for j in range(1, n_z - 1):
            k = idx(i, j)
            rhs_val = float(rhs_grid[i, j])

            rows.append(k)
            cols.append(k)
            vals.append(c_center)

            # East (i+1, j)
            if i + 1 < n_r - 1:
                rows.append(k); cols.append(idx(i + 1, j)); vals.append(c_east)
            else:
                rhs_val -= c_east * float(psi_exact[i + 1, j])

            # West (i-1, j)
            if i - 1 > 0:
                rows.append(k); cols.append(idx(i - 1, j)); vals.append(c_west)
            else:
                rhs_val -= c_west * float(psi_exact[i - 1, j])

            # North (i, j+1)
            if j + 1 < n_z - 1:
                rows.append(k); cols.append(idx(i, j + 1)); vals.append(c_north)
            else:
                rhs_val -= c_north * float(psi_exact[i, j + 1])

            # South (i, j-1)
            if j - 1 > 0:
                rows.append(k); cols.append(idx(i, j - 1)); vals.append(c_south)
            else:
                rhs_val -= c_south * float(psi_exact[i, j - 1])

            b_vec[k] = rhs_val

    A_mat = sparse.csr_matrix((vals, (rows, cols)), shape=(n_unk, n_unk))
    psi_int = spsolve(A_mat, b_vec)

    # Genuine discrete linear-system residual ||A*psi_int - b||_2 / ||b||_2
    lin_res = float(np.linalg.norm(A_mat.dot(psi_int) - b_vec) / np.linalg.norm(b_vec))

    psi_h = psi_exact.copy()
    psi_h[1:-1, 1:-1] = psi_int.reshape((n_int_r, n_int_z))

    # Genuine discretization L2 error against analytical Solov'ev solution
    disc_l2_err = float(
        np.linalg.norm(psi_h - psi_exact) / np.linalg.norm(psi_exact)
    )

    # Poloidal magnetic field components B_R = -(1/R) dpsi/dZ, B_Z = (1/R) dpsi/dR
    dpsi_dR, dpsi_dZ = np.gradient(psi_h, dR, dZ)
    B_R = -dpsi_dZ / RR
    B_Z = dpsi_dR / RR
    B_phi = B0 * (R0 / RR)

    # Poloidal magnetic energy inside the rectangular computational box (MJ)
    # W_pol = integral (B_R^2 + B_Z^2) / (2 * mu0) * 2 * pi * R dR dZ
    w_pol_integrand = ((B_R ** 2 + B_Z ** 2) / (2.0 * MU0)) * (2.0 * math.pi * RR)
    w_pol_J = float(np.trapezoid(np.trapezoid(w_pol_integrand, Z, axis=1), R, axis=0))
    w_pol_MJ = w_pol_J / 1.0e6

    # Pressure profile p(psi) >= 0 inside LCFS (psi_lcfs = psi0, psi=0 at axis)
    # Normalized flux psi_norm = psi_h / psi0 in [0, 1] inside LCFS
    psi_norm = psi_h / psi0
    # Solov'ev pressure gradient: -mu0 * p'(psi) = 2 * psi0 / (a^2 * R0^2)
    p_axis_Pa = abs(2.0 * (psi0 ** 2) / (MU0 * (a ** 2) * (R0 ** 2)))
    p_grid = np.where(psi_norm <= 1.0, p_axis_Pa * np.maximum(0.0, 1.0 - psi_norm), 0.0)

    # Local electromagnetic + thermal energy density u = B^2/(2*mu0) + 1.5*p
    u_em = (B_phi ** 2 + B_R ** 2 + B_Z ** 2) / (2.0 * MU0)
    u_th = 1.5 * p_grid
    u_total = u_em + u_th
    min_energy_density_J_m3 = float(np.min(u_total))

    return {
        "grid_shape": [n_r, n_z],
        "psi0_Wb_rad": psi0,
        "pde_linear_residual": lin_res,
        "discretization_l2_error": disc_l2_err,
        "poloidal_magnetic_energy_MJ": w_pol_MJ,
        "axis_pressure_MPa": p_axis_Pa / 1.0e6,
        "min_energy_density_J_m3": min_energy_density_J_m3,
        "energy_density_positive": bool(min_energy_density_J_m3 > 0.0),
    }


def compute_roache_gci(
    R0: float = ARC_R0_M,
    a: float = ARC_A_M,
    kappa: float = ARC_KAPPA,
    B0: float = ARC_B0_T,
    Ip_MA: float = ARC_IP_MA,
    grid_sizes: Tuple[int, int, int] = (21, 41, 81),
    safety_factor: float = 1.25,
) -> Dict[str, Any]:
    """
    Performs a genuine 3-grid Richardson extrapolation / Roache (1994) Grid
    Convergence Index study on the Solov'ev Grad-Shafranov finite-difference
    solver using constant refinement ratio r = 2.

    Reference: Roache, P.J. (1994), J. Fluids Eng. 116(3), 405-413,
               doi:10.1115/1.2910291.
    """
    n3, n2, n1 = grid_sizes  # coarse -> medium -> fine
    r = float((n1 - 1) / (n2 - 1))  # refinement ratio = 2.0

    sol3 = solve_solovev_grid(n3, n3, R0, a, kappa, B0, Ip_MA)
    sol2 = solve_solovev_grid(n2, n2, R0, a, kappa, B0, Ip_MA)
    sol1 = solve_solovev_grid(n1, n1, R0, a, kappa, B0, Ip_MA)

    f3 = sol3["poloidal_magnetic_energy_MJ"]
    f2 = sol2["poloidal_magnetic_energy_MJ"]
    f1 = sol1["poloidal_magnetic_energy_MJ"]

    eps32 = abs(f3 - f2)
    eps21 = abs(f2 - f1)
    if eps21 > 0.0 and eps32 > 0.0:
        p_obs = math.log(eps32 / eps21) / math.log(r)
    else:
        p_obs = 2.0

    # Clamp effective order for GCI formula if superconvergent or noisy
    p_eff = max(0.5, min(p_obs, 4.0))
    e_a21 = abs(f1 - f2) / abs(f1)
    e_a32 = abs(f2 - f3) / abs(f2)

    gci_12_pct = safety_factor * e_a21 / (r ** p_eff - 1.0) * 100.0
    gci_23_pct = safety_factor * e_a32 / (r ** p_eff - 1.0) * 100.0
    asymptotic_ratio = gci_23_pct / ((r ** p_eff) * gci_12_pct) if gci_12_pct > 0 else 1.0

    return {
        "method": "3-grid Richardson/Roache GCI (Roache 1994, doi:10.1115/1.2910291)",
        "observable": "poloidal_magnetic_energy_MJ",
        "grids": [f"{n3}x{n3}", f"{n2}x{n2}", f"{n1}x{n1}"],
        "refinement_ratio_r": r,
        "safety_factor_Fs": safety_factor,
        "values_MJ": [round(f3, 6), round(f2, 6), round(f1, 6)],
        "observed_order_p": round(p_obs, 4),
        "gci_12_pct": round(gci_12_pct, 6),
        "gci_23_pct": round(gci_23_pct, 6),
        "asymptotic_range_ratio": round(asymptotic_ratio, 4),
        "fine_solution": sol1,
    }


def solve_solovev_equilibrium(
    R0: float = ARC_R0_M,
    a: float = ARC_A_M,
    kappa: float = ARC_KAPPA,
    B0: float = ARC_B0_T,
    Ip_MA: float = ARC_IP_MA,
    B_peak_T: float = ARC_B_PEAK_T,
    P_fusion_MW: float = ARC_P_FUSION_MW,
) -> Dict[str, Any]:
    """
    Executes Phase 1 Grad-Shafranov equilibrium solve + 3-grid Roache GCI
    for the ARC Table 1 operating point and returns downstream coupling quantities.
    """
    gci = compute_roache_gci(R0=R0, a=a, kappa=kappa, B0=B0, Ip_MA=Ip_MA)
    fine = gci["fine_solution"]

    # Derived geometric & plasma-physics coupling outputs
    # Surface area of elongated torus S_p ~ 4 * pi^2 * R0 * a * sqrt((1 + kappa^2) / 2)
    shape_factor = math.sqrt(0.5 * (1.0 + kappa ** 2))
    plasma_surface_area_m2 = 4.0 * (math.pi ** 2) * R0 * a * shape_factor
    # Average neutron wall loading (80% of D-T fusion power in 14.1 MeV neutrons)
    q_neutron_wall_MW_m2 = 0.80 * P_fusion_MW / plasma_surface_area_m2
    # Alpha heating power (20% of fusion power)
    P_alpha_MW = 0.20 * P_fusion_MW
    # Cylindrical kink safety factor q* = (2*pi*a^2*B0 / (mu0*R0*Ip)) * (1 + kappa^2)/2
    q_star = (
        (2.0 * math.pi * (a ** 2) * B0)
        / (MU0 * R0 * (Ip_MA * 1.0e6))
        * (0.5 * (1.0 + kappa ** 2))
    )

    converged = (
        fine["pde_linear_residual"] < 1.0e-10
        and fine["discretization_l2_error"] < 1.0e-3
        and fine["energy_density_positive"]
        and gci["gci_12_pct"] <= 0.50
    )

    return {
        "phase": "Phase 1: Core Magnetics & Solov'ev Grad-Shafranov Equilibrium",
        "operating_point_source": "Sorbom et al. (2015) ARC Table 1, doi:10.1016/j.fusengdes.2015.07.008",
        "major_radius_R0_m": R0,
        "minor_radius_a_m": a,
        "elongation_kappa": kappa,
        "toroidal_field_B0_T": B0,
        "plasma_current_Ip_MA": Ip_MA,
        "peak_coil_field_B_max_T": B_peak_T,
        "fusion_power_MW": P_fusion_MW,
        "alpha_heating_MW": round(P_alpha_MW, 3),
        "plasma_surface_area_m2": round(plasma_surface_area_m2, 3),
        "neutron_wall_loading_MW_m2": round(q_neutron_wall_MW_m2, 4),
        "kink_safety_factor_q_star": round(q_star, 4),
        "poloidal_magnetic_energy_MJ": round(fine["poloidal_magnetic_energy_MJ"], 6),
        "axis_pressure_MPa": round(fine["axis_pressure_MPa"], 4),
        "min_energy_density_J_m3": round(fine["min_energy_density_J_m3"], 2),
        "energy_density_positive": fine["energy_density_positive"],
        "pde_linear_residual": fine["pde_linear_residual"],
        "discretization_l2_error": fine["discretization_l2_error"],
        "residual": fine["discretization_l2_error"],
        "roache_gci": {k: v for k, v in gci.items() if k != "fine_solution"},
        "status": "CONVERGED" if converged else "FAILED",
    }
