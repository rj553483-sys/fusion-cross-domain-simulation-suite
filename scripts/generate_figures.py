#!/usr/bin/env python3
"""Publication-grade figure generator for the Unified Cross-Domain Simulation Suite."""
import json
import os
import sys

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))

import matplotlib
matplotlib.use('Agg')
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np

from src.mhd_channel_validator import (
    CW_FCI_REF,
    CW_REF,
    calc_mhd_pressure_gradient,
    calc_pb17li_conductivity,
    calc_pb17li_viscosity,
)
from src.rebco_magnet_validator import calc_critical_current_scaling
from src.structural_tsaiwu_validator import calc_strength_reserve_ratio
from src.thermal_cps_validator import calc_dryout_heat_flux

# Deterministic SVG output: stable element IDs across runs (matplotlib >= 3.x)
matplotlib.rcParams['svg.hashsalt'] = 'fusion-cross-domain-simulation-suite'
SVG_METADATA = {'Date': None, 'Creator': None}

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 10, 'axes.titlesize': 11.2, 'axes.titleweight': 'bold',
    'axes.labelsize': 10.2, 'axes.labelweight': 'bold', 'xtick.labelsize': 9.2, 'ytick.labelsize': 9.2,
    'legend.fontsize': 8.2, 'legend.frameon': True, 'legend.framealpha': 0.94, 'legend.edgecolor': '#cbd5e1',
    'axes.grid': True, 'grid.color': '#e2e8f0', 'grid.linestyle': '--', 'grid.linewidth': 0.7,
    'axes.spines.top': False, 'figure.facecolor': 'white', 'axes.facecolor': 'white',
    'savefig.bbox': 'tight', 'savefig.pad_inches': 0.15,
})
NAVY, BLUE, TEAL, CRIMSON, AMBER, SLATE, PURPLE = (
    '#0f172a', '#1d4ed8', '#0f766e', '#b91c1c', '#b45309', '#475569', '#6d28d9'
)

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
FIG_DIR = os.path.join(ROOT, 'figures')
DATA_DIR = os.path.join(ROOT, 'data')
os.makedirs(FIG_DIR, exist_ok=True)

with open(os.path.join(DATA_DIR, 'master_system_verification.json'), encoding='utf-8') as f:
    master = json.load(f)
p = master['phase_results']
p1 = p['phase_1_core_magnetics']
p2 = p['phase_2_pfc_hydrodynamics']
p3 = p['phase_3_blanket_mhd']
p4 = p['phase_4_disruption_transients']
p5 = p['phase_5_structural_yield']

# FIGURE 1: 5-Phase Coupled Multiphysics Architecture & Verified Handshake Pipeline
fig, ax = plt.subplots(figsize=(13.2, 5.2), dpi=300)
ax.set_xlim(0, 13.2)
ax.set_ylim(0, 5.2)
ax.axis('off')

ax.text(
    6.6, 4.88,
    'Unified 5-Phase Fusion Multiphysics Verification Pipeline (ARC Coupled Fixed-Point Orchestrator)',
    ha='center', va='center', fontsize=12.0, fontweight='bold', color=NAVY,
)
ax.text(
    6.6, 4.48,
    f"Status: {master['global_convergence_status']}  |  "
    f"Fixed-Point: {master['fixed_point_iterations']} iters (res={master['fixed_point_residual']:.1e})  |  "
    f"3-Grid Roache GCI_12: {master['roache_gci_12_pct']:.4f}% (p={p1['roache_gci']['observed_order_p']:.2f})",
    ha='center', va='center', fontsize=9.2, fontweight='bold', color=TEAL,
    bbox=dict(boxstyle='round,pad=0.3', fc='#ecfdf5', ec=TEAL, lw=1.2),
)

boxes = [
    (0.20, '#eff6ff', BLUE, 'Phase 1\nSolov\'ev GS (ARC)',
     f"B0 = {p1['toroidal_field_B0_T']:.1f} T, Ip = {p1['plasma_current_Ip_MA']:.1f} MA\n"
     f"R0 = {p1['major_radius_R0_m']:.1f} m, a = {p1['minor_radius_a_m']:.2f} m\n"
     f"W_pol = {p1['poloidal_magnetic_energy_MJ']:.2f} MJ\n"
     f"u_min = {p1['min_energy_density_J_m3']/1e6:.1f} MJ/m3 > 0"),
    (2.80, '#ecfdf5', TEAL, 'Phase 2 (Paper I)\nLiquid Li CPS',
     f"Ta = {p2['taylor_number']:.0f} <= {p2['taylor_critical']:.0f}\n"
     f"dP = {p2['capillary_pressure_kPa']:.2f} kPa\n"
     f"q'' = {p2['dryout_flux_MW_m2']:.2f} MW/m2\n"
     f"SF = {p2['safety_factor']:.2f} (q={p2['q_baseline_MW_m2']:.1f})"),
    (5.40, '#fffbeb', AMBER, 'Phase 3 (Paper IV)\nPb-17Li MHD',
     f"T_blk = {p3['blanket_temperature_K']:.1f} K\n"
     f"Ha = {p3['hartmann_number_Ha']:,.1f}\n"
     f"Cond: {p3['mhd_pressure_gradient_MPa_m']:.4f} MPa/m\n"
     f"FCI: {p3['mhd_pressure_gradient_fci_MPa_m']:.4f} MPa/m"),
    (8.00, '#f5f3ff', PURPLE, 'Phase 4 (Paper II)\nREBCO Quench',
     f"B_max = {p4['peak_coil_field_T']:.1f} T\n"
     f"e_ax = {p4['axial_strain_pct']:.3f}%\n"
     f"tau_L/R = {p4['tau_L_R_sec']:.2f} s\n"
     f"T_peak = {p4['peak_quench_temp_K']:.2f} K (ODE, limit 200 K)"),
    (10.60, '#fef2f2', CRIMSON, 'Phase 5 (Paper III)\nVessel Pin Yield',
     f"Inconel 718 (isotropic)\n"
     f"DAF = {p5['DAF']:.4f}\n"
     f"VM = {p5['von_mises_stress_MPa']:.1f} MPa (FoS={p5['von_mises_reserve_ratio']:.2f})\n"
     f"Legacy f_TW = {p5['tsai_wu_metric_f_TW']:.4f} (screening)"),
]

for idx, (x, fc, ec, title, body) in enumerate(boxes):
    rect = mpatches.FancyBboxPatch(
        (x, 1.35), 2.30, 2.70, boxstyle='round,pad=0.06,rounding_size=0.14',
        facecolor=fc, edgecolor=ec, linewidth=2.0,
    )
    ax.add_patch(rect)
    ax.text(x + 1.15, 3.60, title, ha='center', va='center', fontsize=9.1, fontweight='bold', color=ec)
    ax.plot([x + 0.14, x + 2.16], [3.14, 3.14], color=ec, lw=0.9, alpha=0.5)
    ax.text(x + 1.15, 2.24, body, ha='center', va='center', fontsize=8.3, color=NAVY, linespacing=1.45)
    if idx < 4:
        ax.annotate(
            '', xy=(x + 2.58, 2.70), xytext=(x + 2.33, 2.70),
            arrowprops=dict(arrowstyle='->,head_width=0.32,head_length=0.32', color=SLATE, lw=2.0),
        )

ax.annotate(
    '', xy=(1.35, 1.25), xytext=(11.75, 1.25),
    arrowprops=dict(
        arrowstyle='->,head_width=0.32,head_length=0.32', color=NAVY, lw=1.8,
        connectionstyle='arc3,rad=-0.07',
    ),
)
ax.text(
    6.6, 0.22,
    f"Coupled Fixed-Point Loop (ARC Sorbom et al. 2015: R0=3.3 m, a=1.13 m, B0=9.2 T, Ip=7.8 MA)  |  "
    f"Energy Density u_em + u_th > 0 Verified",
    ha='center', va='center', fontsize=8.4, fontweight='bold', color=SLATE,
)

plt.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'cross_domain_pipeline_300dpi.png'), dpi=300)
fig.savefig(os.path.join(FIG_DIR, 'cross_domain_pipeline_vector.svg'), metadata=SVG_METADATA)
plt.close(fig)

# FIGURE 2: 4-Panel Coupled Cross-Domain Sweep Verification (directly from validators)
fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.2), dpi=300)

ax = axes[0, 0]
dpa_vals = np.linspace(0.0, 20.0, 100)
q_vals = [calc_dryout_heat_flux(float(d), q_baseline=15.0)[0] for d in dpa_vals]
ax.plot(dpa_vals, q_vals, color=TEAL, lw=2.4, label=r"$q''_{mathrm{dryout}}(mathrm{dpa})$ (Darcy-evaporation limit)")
ax.axhline(15.0, color=CRIMSON, ls='--', lw=1.5, label=r'Baseline Load (15.0 MW/m$^2$)')
ax.axhspan(10.0, 25.0, color=AMBER, alpha=0.18, label=r'COMPASS/Pilot-PSI/EU-DEMO range (10-25 MW/m$^2$)')
ax.set_yscale('log')
ax.set_xlabel('Neutron Fluence (dpa)')
ax.set_ylabel(r"Dryout Heat Flux (MW/m$^2$)")
ax.set_title('(a) Phase 2: Liquid-Li CPS Dryout Envelope')
ax.legend(fontsize=8.0)

ax = axes[0, 1]
T_blk = p3['blanket_temperature_K']
B0_arc = p1['toroidal_field_B0_T']
sig_T = calc_pb17li_conductivity(T_blk)
mu_T = calc_pb17li_viscosity(T_blk)
dp_cond = calc_mhd_pressure_gradient(sig_T, 1.0, B0_arc, CW_REF, regime='conducting')
dp_fci = calc_mhd_pressure_gradient(sig_T, 1.0, B0_arc, CW_FCI_REF, regime='conducting')
dp_ins = calc_mhd_pressure_gradient(sig_T, 1.0, B0_arc, 0.0, regime='insulating', Ha=p3['hartmann_number_Ha'])
bars = ax.bar(
    ['Bare Wall\n(cw=0.01)', 'FCI Wall\n(cw=0.00452)', 'Insulating\n(cw=0)'],
    [dp_cond, dp_fci, dp_ins],
    color=[CRIMSON, AMBER, TEAL],
)
ax.set_yscale('log')
ax.set_ylabel('|dP/dz| (MPa/m, log scale)')
ax.set_title(f"(b) Phase 3: Pb-17Li MHD at ARC B0={B0_arc:.1f} T (Ha={p3['hartmann_number_Ha']:,.0f})")
for bar, val in zip(bars, [dp_cond, dp_fci, dp_ins]):
    ax.text(bar.get_x() + bar.get_width() / 2.0, val * 1.18, f"{val:.4f}", ha='center', fontsize=8.2)

ax = axes[1, 0]
e_pct = np.linspace(-0.6, 0.6, 200)
jc = [calc_critical_current_scaling(float(e)) for e in e_pct]
ax.axvspan(-0.30, 0.35, color='#ecfdf5', alpha=0.8, label='Reversible Window [-0.30%, +0.35%]')
ax.plot(e_pct, jc, color=PURPLE, lw=2.4, label=r'$J_c(\varepsilon)/J_{c0}$ (solver)')
ax.axvline(p4['axial_strain_pct'], color=BLUE, ls=':', lw=1.5,
           label=f"ARC Coupled ({p4['axial_strain_pct']:.3f}%)")
ax.set_xlabel('Axial Strain (%)')
ax.set_ylabel(r'Normalized $J_c / J_{c0}$')
ax.set_ylim(0.995, 1.001)
ax.set_title(rf"(c) Phase 4: REBCO Strain Window ($T_{{peak}}$ = {p4['peak_quench_temp_K']:.2f} K, ODE)")
ax.legend(fontsize=8.0, loc='lower center')

ax = axes[1, 1]
daf_s = np.linspace(1.0, 2.5, 100)
s1, s2, t13 = (p5['pin_static_stress_MPa'][k] for k in ('sigma_1', 'sigma_2', 'tau_13'))
srr_s = [calc_strength_reserve_ratio(s1, s2, t13, float(d)) for d in daf_s]
ax.plot(daf_s, srr_s, color=CRIMSON, lw=2.4, label='Legacy Tsai-Wu SRR(DAF), screening only')
ax.axhline(1.0, color=NAVY, ls='--', lw=1.4, label='Yield Threshold (SRR = 1.0)')
ax.axvline(p5['DAF'], color=AMBER, ls=':', lw=1.5,
           label=f"Paper III peak transient (DAF={p5['DAF']:.4f}, legacy SRR={p5['strength_reserve_ratio_SRR']:.2f})")
ax.set_xlabel('Dynamic Amplification Factor (DAF)')
ax.set_ylabel('Strength Reserve Ratio (SRR)')
ax.set_title(f"(d) Phase 5: Pin von Mises FoS = {p5['von_mises_reserve_ratio']:.2f} (Legacy Tsai-Wu SRR vs. DAF)")
ax.legend(fontsize=8.0)

fig.suptitle(
    'Unified Multi-Physics Suite: Coupled ARC Verification Envelope (Unanchored First-Principles Solvers)',
    fontsize=12.6, fontweight='bold', y=1.01,
)
plt.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'cross_domain_sweep_300dpi.png'), dpi=300)
fig.savefig(os.path.join(FIG_DIR, 'cross_domain_sweep_vector.svg'), metadata=SVG_METADATA)
plt.close(fig)
print("Suite figures generated cleanly.")
