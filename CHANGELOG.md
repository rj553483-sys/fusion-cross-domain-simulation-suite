# Changelog

## v2.3.1 — 2026-12-24 (Batch 2 checklist)

- Added a body-prose scope caveat explaining the Figure 2 phrase "Unanchored First-Principles Solvers" and the legacy Tsai-Wu screening values. Confirmed the Executive Summary baseline is B0 = 9.2 T (no 9.27 remains). Fixed light code backgrounds that hid repository names in the dark Section 4 table header. Added REPRODUCIBILITY.md, LICENSE-CC-BY-4.0.txt, and a README Scope & Limitations box.


## Unreleased — 2026-12-24 (Phase 5 aligned with Paper III v3.0.0; cross-repo MHD operating-point note)

### Changed
- **Phase 5 structural check (`src/structural_tsaiwu_validator.py`, `src/cross_domain_orchestrator.py`):** Replaced the legacy screening inputs (hardcoded nominal stresses `-158.5, -110.0, 180.0 MPa` scaled by `(Ip*B0)/80`, a blanket thermal factor, and empirical `DAF = 1.85` adjusted by `tau_L/R`) with the physics-derived model of `paper-III-vacuum-vessel-mechanics` v3.0.0: EM Lorentz loads from `(I_halo, TPF, B0, R0, a)`, 18-sector shear-key pin static stresses, SDOF modal properties, and the peak half-sine transient DAF over the 50-200 Hz sweep (`solve_ivp`). The primary criterion is now isotropic von Mises / Tresca yield. Coupled ARC baseline: `I_halo = 1.8 MA`, `DAF = 1.6469`, peak pin von Mises `647.52 MPa`, Tresca `679.95 MPa`, FoS `1.4517` (vM) / `1.3825` (Tresca) vs 940 MPa at 1030 K, identical to Paper III v3.0.0. The legacy anisotropic Tsai-Wu metric is retained only as a labeled legacy screening comparison (`f_TW = 0.3442`, `SRR = 1.617`), with no primary citation for the anisotropic Inconel 718 strengths.
- **Stale docstring fixed:** the validator docstring quoted the legacy standalone values `0.3674 / 1.5969` as the baseline while the coupled output was `0.2830 / 1.798`; it now documents the Paper III-aligned baseline and labels the legacy values.
- **Docs/figures:** README ledger row, new Phase 5 alignment section, `scripts/build_docs.py` Phase 5 row, and figure labels updated. Added `tests/test_phase5_paper3_alignment.py` (4 tests): **48/48 passing**.
- **Cross-repository note:** README explains why Paper IV (`B0 = 10 T`, Martelli 2019 properties, exact Hunt square duct: `Ha = 31,766.1`, `dP/dz = 0.5411 MPa/m`) and suite Phase 3 (`B0 = 9.2 T`, `T = 702.8 K`, suite property anchors, conducting-wall correlation: `Ha = 24,436.3`, `dP/dz = 0.8448 MPa/m`) differ.
- `data/shared_physical_constants.json` unchanged.

## v2.3.0 — 2026-12-24 (Lead Investigator Pass 2: First-Principles Dryout & Quench Hot Spot)

### Fixed & Replaced
- **Phase 2 capillary dryout (`src/thermal_cps_validator.py`):** Removed the empirical scaling anchored at `41.50 MW/m^2`. `q''_dryout` is now solved from the 1D Darcy–evaporation momentum–energy balance `dP_cap = 2 sigma(T) cos(theta)/r_eff = (mu/K) [q''/(rho h_fg)] L_wick + rho g H_wick`, with Carman–Kozeny permeability, Davison (1968) temperature-dependent Li `sigma(T)`, `mu(T)`, `rho(T)` at 673.15 K, `h_fg = 21.18 MJ/kg`, 1.0 mm wick (COMPASS mesh thickness), and explicit dpa-dependent porosity (`eps = eps_0 (r_eff/r_eff,0)^2`) and Bruggeman tortuosity degradation. Computed `q''_dryout` = 8212.80 MW/m^2 (0 dpa), 243.75 (9.8 dpa), 159.52 (13.0 dpa), 100.55 (20.0 dpa). This through-wick capillary supply limit lies far above the published COMPASS / Pilot-PSI / EU-DEMO ~10–25 MW/m^2 range, which is set by surface temperature, mesh mechanics and cooling limits not represented by the capillary balance; the README reports this discrepancy explicitly. Capillary pressure now uses Davison `sigma(673.15 K) = 0.3689 N/m` (28.50 kPa at 25 um) instead of the fixed 0.350 N/m.
- **Phase 4 quench hot spot (`src/rebco_magnet_validator.py`):** Removed the empirical power law anchored at `185 K`. `T_peak` is now obtained by integrating the 0D adiabatic ODE `C_vol,eff(T) dT/dt = rho_Cu(T, B, RRR) J_Cu(t)^2` with `solve_ivp` (DOP853) over the detection delay and dump-resistor decay, cross-checked with the quench-integral form (relative difference 5.7e-9). Uses Matula (1979) Cu resistivity, NIST Monograph 177 Kohler magnetoresistance, RRR = 100, NIST OFHC Cu and 316 stainless specific heats, and Hastelloy C-276 specific heat, on the ARC TF CICC (70 kA, 40x40 mm^2, 45.9% Cu). `tau_dump = 14.29 s` from ~1 GJ/coil and ~2 kV; `t_det = 1.0 s` is a stated assumption. Computed `T_peak = 191.86 K` (< 200 K), with sensitivity to `t_det` and `V_dump` reported in the output JSON.
- **Sweep label:** `Dryout Parity` (13.0 dpa) renamed `High Fluence (13 dpa)` because the first-principles dryout limit no longer crosses the 15 MW/m^2 baseline in the sweep.
- **Docs, figures, tests:** README ledger and new first-principles section; `scripts/build_docs.py` ledger rows; figure labels now read solver values (`T_peak = 191.86 K (ODE)`), panel (a) uses a log axis with the 10–25 MW/m^2 published band. Added `tests/test_first_principles_pass2.py` (10 tests) and updated the Young–Laplace test for Davison `sigma(T)`: **44/44 passing, 0 xfails, 0 skips**. `data/shared_physical_constants.json` unchanged (SHA-256 `2e3ad1a0…aec`).

## v2.2.0 — 2026-12-24 (First-Principles Physics Remediation & True Multiphysics Coupling)

### Fixed & Replaced
- **Real Coupled Fixed-Point Orchestrator (`src/cross_domain_orchestrator.py`):** Replaced the sequential uncoupled runner with a genuinely coupled 5-phase fixed-point loop on the published **ARC Table 1** operating point (Sorbom et al. 2015, $R_0 = 3.3\text{ m}, a = 1.13\text{ m}, \kappa = 1.84, B_0 = 9.2\text{ T}, I_p = 7.8\text{ MA}, B_{\max} = 23.0\text{ T}, P_f = 525\text{ MW}$, `doi:10.1016/j.fusengdes.2015.07.008`). State variables ($B_0, I_p, q_{\text{wall}}, q_{\text{div}}, T_{\text{blanket}}, \text{Ha}, dP/dz, B_{\max}, \varepsilon_{\text{ax}}, \sigma_{\text{vm}}$) are passed between domains until relative fixed-point residual $< 10^{-6}$ (converges in 4 iterations). Removed wall-clock timestamp from `data/master_system_verification.json` for deterministic output.
- **2D Solov'ev Grad-Shafranov PDE Solver & 3-Grid Roache GCI (`src/grad_shafranov_solver.py`):** Replaced the hard-coded Phase 1 dict (`B0 = 10.0, Ip = 8.0, residual = 0.00005`) and hard-coded `roache_gci_12_pct = 0.42` with a sparse finite-difference solver for $\Delta^* \psi = -\mu_0 R J_\phi$ on nested $21\times 21$, $41\times 41$, and $81\times 81$ grids ($p_{\text{obs}} = 1.9546$, $\text{GCI}_{12} = 0.0853\%$, asymptotic ratio $1.002$). Replaced the uncomputed `T_00 >= 0` claim with a real domain-wide electromagnetic + thermal energy-density positivity check ($u_{\text{em}} + u_{\text{th}} \ge 19.35\text{ MJ/m}^3 > 0$).
- **Solver-Generated Sweep CSV (`data/cross_domain_sweep_matrix.csv`):** Eliminated all hard-coded literal CSV rows; every row is now computed directly from `validate_thermal_cps`, `validate_rebco_magnet`, `validate_structural_tsaiwu`, and `validate_mhd_channel`.
- **Taylor–Couette Stability (`src/thermal_cps_validator.py`):** Corrected docstring and critical threshold to classical narrow-gap $Ta_c = 1708.0$ (Taylor 1923 / Chandrasekhar 1961). Supercritical `Re = 120, eta = 0.8` ($Ta = 6400.0 > 1708.0$) is strictly flagged `taylor_stable = False, status = "FAILED"` (never `PASSED`); default laminar CPS feed (`Re = 30, eta = 0.8`) yields $Ta = 400.0 \le 1708.0$. Removed stale `target_p_cap` residual hack.
- **Unanchored Structural Tsai–Wu & von Mises (`src/structural_tsaiwu_validator.py`):** Dropped the artificial `0.244`/`1.61` rescaling anchors. Reports true unanchored $f_{\text{TW}}$ and quadratic $\text{SRR}$ plus isotropic von Mises stress and yield reserve against cited Inconel 718 elevated-temperature yield ($940\text{ MPa}$, Special Metals SMC-045 / ARC).
- **Citation & Metadata Fixes:** Corrected Smolentsev et al. (2010) page numbers in `src/mhd_channel_validator.py` from `1107-1112` to Crossref-verified `1196-1205` (`doi:10.1016/j.fusengdes.2010.02.038`). Synchronized package version to `2.2.0` across `src/__init__.py`, `pyproject.toml`, and `CITATION.cff`.
- **Tests & Deterministic Figures:** Resolved all 7 former strict xfails in `tests/test_peer_benchmarks.py` into passing first-principles tests and added coupling, citation, and deterministic SVG metadata checks (**34/34 passing, 0 xfails, 0 skips**). Regenerated deterministic vector SVGs directly from solver outputs.

## Repository Metadata Polish - 2026-12-24

- Added live GitHub Actions CI badge to `README.md` and a Zenodo DOI badge.
- Synchronized `CITATION.cff` (author Jacob James Rasmussen, ORCID 0009-0009-7084-6523).
- Added `.zenodo.json` deposition metadata (used by Zenodo for any future archived release).

## Deterministic SVG Output — 2026-12-24 (Final Compliance Cleanup)

- **`scripts/generate_figures.py`**: set `matplotlib.rcParams['svg.hashsalt'] = 'fusion-cross-domain-simulation-suite'` so Matplotlib's internal SVG element IDs are stable across runs, and passed `metadata={"Date": None, "Creator": None}` to every `.svg` `savefig(...)` call so the generation timestamp and Matplotlib creator string are omitted.
- Regenerated the 2 committed `figures/*_vector.svg` file(s). Two consecutive runs produce byte-identical SVGs (identical SHA-256). Compared with the previous committed SVGs, the drawing content is unchanged after normalizing the Matplotlib timestamp/creator metadata and internal element IDs.
- No solver, physics, or numerical result was changed.

## Compliance Pass — 2026-12-24 (GitHub Repository Compliance Checklist)

### Added
- **Scope & Status banner** near the top of `README.md` (tier classification, explicit 0D/1D screening vs. 3D FEM/CFD/MHD validity boundary, MIT code vs. CC BY 4.0 prose/figures licensing note).
- **`pyproject.toml`** (setuptools, `requires-python = ">=3.10"`, CI baseline Python 3.12, `src` package) so `pip install -e .` works without `PYTHONPATH` hacks.
- **`.gitignore`** ignoring `__pycache__/`, `*.py[cod]`, `.pytest_cache/`, `.venv/`, packaging artifacts, and locally generated `docs/*.pdf` and `figures/*_300dpi.png` (rebuilt via `scripts/build_docs.py` / `scripts/generate_figures.py`; distributed through release archives).
- **`src/constants_loader.py`** and **`tests/test_shared_constants.py`**: load `data/shared_physical_constants.json`, validate schema `v2.1.0`, required SI keys/units and unit conversions, confirm the file is byte-identical to the canonical mirror (SHA-256 `2e3ad1a0…aec`), and assert this repository's solver parameters match the shared reference. Implemented design-point values (ARC-class `a = 1.10 m`) are kept explicitly separate from literature reference values (published ARC `a = 1.13 m`). No solver output was changed.

### Changed
- **CI** (`.github/workflows/python-test.yml`): `actions/checkout@v4`, `actions/setup-python@v5` (`"3.12"`), `pip install -r requirements.txt` + `pip install -e . --no-deps`, shared-constants JSON schema check, `python -m src.constants_loader`, solver run, and `python -m pytest -v`.
- **README**: reproduction commands use `python -m pytest -v`; test count updated from 12/12 to 17/17 (adds 5 shared-constants compliance tests); added Artifact Policy & Licensing section.

## v2.0.0 — 2026-12-23 (Lab-Standard Publication Figures, Typeset PDFs & README Upgrade)

### Upgraded
- Added reproducible `scripts/generate_figures.py` generating 300-DPI PNG and crisp vector SVG publication figures directly from the fixed solvers.
- Rebuilt all `docs/*.pdf` manuscripts and technical artifacts via WeasyPrint with journal-grade typesetting, formatted equations, verified benchmark tables, embedded figures, physical discussions, and peer-reviewed DOIs (exported in release archive).
- Upgraded `README.md` to national-lab standard with badges, governing equations, verified benchmark tables, embedded vector figure previews, and exact reproduction commands.

## v2.0.0 — 2026-12-23 (Peer-Reviewed MHD Physics & Cross-Domain Reconciliation)

### Fixed
- **Removed Artificial Hartmann Normalisation:** Replaced the `HA_BENCHMARK = 500` rescaling in `src/mhd_channel_validator.py` with the exact physical Hartmann number $Ha = B_0 a \sqrt{\sigma/\mu} = 27{,}216.6$ (physical range $25{,}000\text{--}31{,}623$, $\delta_H = 3.16\text{--}4.00\,\mu\text{m}$).
- **Pb-17Li Dynamic Viscosity:** Updated `MU_REF` to $1.35 \times 10^{-3}\text{ Pa}\cdot\text{s}$ at $723\text{ K}$ ($450\,^\circ\text{C}$) per Martelli et al. (2019, *Fusion Eng. Des.* 138, 183, doi:10.1016/j.fusengdes.2018.11.028).
- **MHD Pressure Drop Regimes:** Removed the `DP_DZ_BENCHMARK = 0.45` rescaling and explicitly separated conducting-wall ($c_w = 0.01 \rightarrow 0.9901\text{ MPa/m}$), FCI-mitigated ($c_{w,\text{eff}} = 0.00452 \rightarrow 0.4500\text{ MPa/m}$), and insulating-wall Shercliff ($c_w = 0 \rightarrow 0.00367\text{ MPa/m}$) regimes per Smolentsev et al. (2010, 2018).
- **Overflow-Safe Velocity Profile:** Added exponential asymptotic form for $Ha \ge 50$ in `calc_shercliff_velocity_profile` so $Ha \sim 2.7\times 10^4$ never overflows `cosh`.
- **Orchestrator Path & Matrix Sync:** Fixed default `data_dir` in `src/cross_domain_orchestrator.py` and synced `data/cross_domain_sweep_matrix.csv` and `data/master_system_verification.json` with exact Phase 3 outputs.

### Updated
- `tests/test_validators.py` updated to verify exact physical $Ha$, $\delta_H$, Martelli viscosity, all three $dP/dz$ regimes, and overflow-free high-$Ha$ profiles.
