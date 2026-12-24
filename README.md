# Unified Multi-Physics Cross-Domain Fusion Simulation Suite (Papers I–IV)

![Convergence](https://img.shields.io/badge/Orchestrator-CONVERGED%20(4%20iters)-0f766e)
![GCI](https://img.shields.io/badge/Roache%20GCI__12-0.0853%25%20(3--grid)-1d4ed8)
![Tests](https://img.shields.io/badge/pytest-34%2F34%20passing-0f766e)
![ORCID](https://img.shields.io/badge/ORCID-0009--0009--7084--6523-475569)
[![CI](https://github.com/rj553483-sys/fusion-cross-domain-simulation-suite/actions/workflows/python-test.yml/badge.svg)](https://github.com/rj553483-sys/fusion-cross-domain-simulation-suite/actions/workflows/python-test.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25604782.svg)](https://doi.org/10.5281/zenodo.25604782)

**Author:** Jacob James Rasmussen (ORCID: `0009-0009-7084-6523`)
**Affiliation:** Independent Researcher, Shell Lake, WI 54871, USA; Incoming STEM Transfer Program Scholar, Chippewa Valley Technical College (CVTC)

> [!NOTE]
> **Scope & Status:** Tier 1 — Active Software Candidate (cross-domain 0D/1D/2D-equilibrium verification suite for Papers I–IV). **Validity boundary:** Coupled reduced-order 0D/1D multiphysics screening with a 2D finite-difference Solov'ev Grad-Shafranov equilibrium solver. It is **not** a 3D FEM/CFD/MHD simulation and makes no claim of experimental validation.
> **Licensing:** source code, tests and build scripts are released under the **MIT License** (`LICENSE`); manuscript prose, tables and figures are licensed under **CC BY 4.0** unless stated otherwise.
> **Shared constants:** unit-reference solver parameters are checked against `data/shared_physical_constants.json` (schema v2.1.0) by `src/constants_loader.py` and `tests/test_shared_constants.py`; the cross-domain orchestrator runs on the published **ARC Table 1** operating point ($R_0 = 3.3\text{ m}, a = 1.13\text{ m}, \kappa = 1.84, B_0 = 9.2\text{ T}, I_p = 7.8\text{ MA}, B_{\max} = 23.0\text{ T}, P_f = 525\text{ MW}$; Sorbom et al. 2015, `doi:10.1016/j.fusengdes.2015.07.008`).

---

## Executive Summary
This master verification suite couples all five physical domains into a **genuinely coupled 5-phase fixed-point multiphysics orchestrator** at the published ARC Table 1 operating point ($B_0 = 9.2\text{ T}, I_p = 7.8\text{ MA}, P_f = 525\text{ MW}$). Phase 1 solves the 2D axisymmetric Solov'ev Grad-Shafranov PDE on three nested finite-difference grids ($21\times 21$, $41\times 41$, $81\times 81$) to compute a genuine 3-grid **Roache Grid Convergence Index $\text{GCI}_{12} = 0.0853\%$** (observed order $p = 1.9546$, asymptotic ratio $1.002$) and verifies local electromagnetic + thermal energy-density positivity ($u_{\text{em}} + u_{\text{th}} \ge 19.35\text{ MJ/m}^3 > 0$) across the entire computational domain. Fixed-point coupling across Phases 1–5 converges in **4 iterations** to floating-point tolerance ($< 10^{-6}$), with **34/34 passing `pytest` checks** (0 xfails, 0 skips).

## Master Cross-Domain Verification Ledger (`data/master_system_verification.json`)
| Phase & Companion Repo | Physics Domain | Verified Coupled ARC Baseline Metrics | Residual | Status |
|---|---|---|---:|---|
| **Phase 1:** Core Magnetics (`src/grad_shafranov_solver.py`) | 2D Solov'ev Grad-Shafranov + 3-Grid Roache GCI | $R_0 = 3.3\text{ m}, a = 1.13\text{ m}, B_0 = 9.2\text{ T}, I_p = 7.8\text{ MA}, W_{\text{pol}} = 45.13\text{ MJ}, \text{GCI}_{12} = 0.0853\%$ | $5.4 \times 10^{-14}$ | CONVERGED |
| **Phase 2:** [Paper I](https://github.com/rj553483-sys/paper-I-liquid-cps-hydrodynamics) | Liquid Li CPS (Laminar Feed) | $\text{Ta} = 400 \le 1708,\ r_p = 25.0\ \mu\text{m},\ \Delta P = 27.05\text{ kPa},\ q'' = 41.50\text{ MW/m}^2,\ \text{SF} = 2.77$ | $0.0$ | PASSED |
| **Phase 3:** [Paper IV](https://github.com/rj553483-sys/paper-IV-blanket-mhd-channel-flows) | Pb-17Li Blanket MHD ($T_{\text{blk}} = 702.8\text{ K}$) | $\text{Ha} = 24{,}436.3,\ \delta_H = 4.09\ \mu\text{m},\ dP/dz = 0.8448 / 0.3840 / 0.00349\text{ MPa/m}$ | $0.0$ | PASSED |
| **Phase 4:** [Paper II](https://github.com/rj553483-sys/paper-II-rebco-magnet-protection) | NI REBCO Quench & Lorentz Strain | $B_{\max} = 23.0\text{ T},\ \varepsilon_{\text{ax}} = 0.241\%,\ J_c/J_{c0} = 0.9998,\ \tau_{L/R} = 2.14\text{ s},\ T_{\max} = 185\text{ K}$ | $1.1 \times 10^{-16}$ | PASSED |
| **Phase 5:** [Paper III](https://github.com/rj553483-sys/paper-III-vacuum-vessel-mechanics) | Inconel 718 Unanchored Tsai-Wu & von Mises | $\text{DAF} = 1.85,\ f_{\text{TW}} = 0.2830,\ \text{SRR} = 1.798,\ \sigma_{\text{vm}} = 561.9\text{ MPa}$ (Reserve $1.67$ vs $940\text{ MPa}$) | $2.2 \times 10^{-16}$ | PASSED |

## Publication Figures
![5-Phase Multiphysics Pipeline](figures/cross_domain_pipeline_vector.svg)
![Cross-Domain Coupled Verification Envelope](figures/cross_domain_sweep_vector.svg)

## Reproduction & Verification
```bash
pip install -r requirements.txt
pip install -e . --no-deps                    # editable install of the src/ package (pyproject.toml)
python -m src.constants_loader                # shared-constants schema + solver-parameter consistency report
python -m src.cross_domain_orchestrator       # Run coupled 5-phase fixed-point orchestrator (ARC Table 1)
python -m pytest -v                           # 34/34 cross-domain & peer-benchmark checks (0 xfails)
python3 scripts/generate_figures.py           # Regenerate 300-DPI PNG & deterministic vector SVG figures
pip install weasyprint                        # Optional PDF build dependency
python3 scripts/build_docs.py                 # Rebuild docs/*.pdf deliverables locally
```

## Artifact Inventory
- `src/grad_shafranov_solver.py` — 2D finite-difference Solov'ev Grad-Shafranov solver, 3-grid Roache (1994) GCI calculator, and local electromagnetic + thermal energy-density positivity verifier
- `src/cross_domain_orchestrator.py` & 4 domain validators (`thermal_cps_validator.py`, `mhd_channel_validator.py`, `rebco_magnet_validator.py`, `structural_tsaiwu_validator.py`)
- `data/shared_physical_constants.json` — Shared physical constants (schema v2.1.0), mirrored byte-identically across all six fusion repositories
- `data/peer_benchmarks.json` — Crossref- and primary-text-verified peer benchmark tables (ARC 2015, SPARC 2020, ITER, PROCESS, Smolentsev 2010, Martelli 2019, FUSE 2024)
- `data/master_system_verification.json` & `data/cross_domain_sweep_matrix.csv` — Deterministic solver-generated outputs (zero hard-coded rows or residuals)
- `tests/test_validators.py` (12), `tests/test_shared_constants.py` (5), `tests/test_peer_benchmarks.py` (17) — **34/34 automated verification tests**
- `scripts/generate_figures.py` — Deterministic vector SVG (`svg.hashsalt`, stripped timestamps) and 300-DPI PNG generator
- `pyproject.toml` — Packaging metadata (v2.2.0, setuptools, Python >= 3.10, CI baseline 3.12)

## Artifact Policy & Licensing
- **Generated binaries:** compiled `docs/*.pdf` deliverables and 300-DPI `figures/*_300dpi.png` figures are intentionally not tracked in git (see `.gitignore`). They are generated locally from source.
- **Licensing:** MIT for code (`LICENSE`); CC BY 4.0 for manuscript prose, tables and figures.
- **Citation:** see `CITATION.cff` (ORCID `0009-0009-7084-6523`). Zenodo DOI: [`10.5281/zenodo.25604782`](https://doi.org/10.5281/zenodo.25604782) (concept DOI [`10.5281/zenodo.25604781`](https://doi.org/10.5281/zenodo.25604781)).
