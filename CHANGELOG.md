# Changelog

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
