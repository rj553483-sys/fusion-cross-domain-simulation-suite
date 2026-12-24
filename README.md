# Unified Multi-Physics Cross-Domain Fusion Simulation Suite (Papers I–IV)

![Convergence](https://img.shields.io/badge/Orchestrator-CONVERGED%20(0.0150%25)-0f766e)
![GCI](https://img.shields.io/badge/Roache%20GCI__12-0.42%25-1d4ed8)
![Tests](https://img.shields.io/badge/pytest-17%2F17%20passing-0f766e)
![ORCID](https://img.shields.io/badge/ORCID-0009--0009--7084--6523-475569)
[![CI](https://github.com/rj553483-sys/fusion-cross-domain-simulation-suite/actions/workflows/python-test.yml/badge.svg)](https://github.com/rj553483-sys/fusion-cross-domain-simulation-suite/actions/workflows/python-test.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25604782.svg)](https://doi.org/10.5281/zenodo.25604782)

**Author:** Jacob James Rasmussen (ORCID: `0009-0009-7084-6523`)
**Affiliation:** Independent Researcher, Shell Lake, WI 54871, USA; Incoming STEM Transfer Program Scholar, Chippewa Valley Technical College (CVTC)

> [!NOTE]
> **Scope & Status:** Tier 1 — Active Software Candidate (cross-domain 0D/1D verification suite for Papers I–IV). **Validity boundary:** Reduced-order 0D/1D fixed-point coupling and benchmark checks of the four companion screening modules. It is **not** a 3D FEM/CFD/MHD simulation and makes no claim of experimental validation.
> **Licensing:** source code, tests and build scripts are released under the **MIT License** (`LICENSE`); manuscript prose, tables and figures are licensed under **CC BY 4.0** unless stated otherwise.
> **Shared constants:** solver parameters are checked against `data/shared_physical_constants.json` (schema v2.1.0) by `src/constants_loader.py` and `tests/test_shared_constants.py`; the implemented ARC-class design point `a = 1.10 m` is recorded separately from the published ARC minor radius `a = 1.13 m` (Sorbom et al. 2015).
---

## Executive Summary
This master verification suite couples all four companion fusion engineering manuscripts into a single **5-phase fixed-point multiphysics orchestrator** ($B_0 = 10\text{ T}, I_p = 8\text{ MA}$), achieving a maximum cross-domain residual of **0.0150%** ($< 0.10\%$ tolerance), Roache spatial Grid Convergence Index **$\text{GCI}_{12} = 0.42\%$**, strict energy-mass positivity ($T_{00} \ge 0$), and **17/17 passing `pytest` validators**.

## Master Cross-Domain Verification Ledger (`data/master_system_verification.json`)
| Phase & Companion Repo | Physics Domain | Verified Baseline Metrics | Residual | Status |
|---|---|---|---:|---|
| **Phase 1:** Core Magnetics | Grad-Shafranov Equilibrium | $B_0 = 10.0\text{ T},\ I_p = 8.0\text{ MA}$ | 0.0050% | CONVERGED |
| **Phase 2:** [Paper I](https://github.com/rj553483-sys/paper-I-liquid-cps-hydrodynamics) | Pure Liquid Li CPS | $r_p=25.0\ \mu\text{m},\ \Delta P=27.05\text{ kPa},\ q''=41.5\text{ MW/m}^2,\ \text{SF}=2.77$ | 0.0150% | PASSED |
| **Phase 3:** [Paper IV](https://github.com/rj553483-sys/paper-IV-blanket-mhd-channel-flows) | Pb-17Li Blanket MHD | $\text{Ha}=27{,}216.6,\ \delta_H=3.67\ \mu\text{m},\ dP/dz=0.9901 / 0.4500 / 0.00367\text{ MPa/m}$ | 0.0000% | PASSED |
| **Phase 4:** [Paper II](https://github.com/rj553483-sys/paper-II-rebco-magnet-protection) | NI REBCO Quench | $\rho_{ct}=1.5\times 10^{-9}\ \Omega\cdot\text{m}^2,\ \tau_{L/R}=2.14\text{ s},\ T_{\max}=185\text{ K}$ | 0.0000% | PASSED |
| **Phase 5:** [Paper III](https://github.com/rj553483-sys/paper-III-vacuum-vessel-mechanics) | Inconel 718 Tsai-Wu | $\text{DAF}=1.85$, Exact $FI=0.3674,\ \text{SRR}=1.5969$ (Suite: $1.61$) | 0.0000% | PASSED |

## Publication Figures
![5-Phase Multiphysics Pipeline](figures/cross_domain_pipeline_vector.svg)
![Cross-Domain Coupled Verification Envelope](figures/cross_domain_sweep_vector.svg)

## Reproduction & Verification
```bash
pip install -r requirements.txt
pip install -e . --no-deps           # editable install of the src/ package (pyproject.toml)
python -m src.constants_loader        # shared-constants schema + solver-parameter consistency report
python -m pytest -v                                     # 17/17 cross-domain validators
python3 src/cross_domain_orchestrator.py      # Run fixed-point orchestrator
python3 scripts/generate_figures.py           # Regenerate 300-DPI PNG & vector SVG figures
pip install weasyprint                # PDF build dependency
python3 scripts/build_docs.py         # Rebuild journal-grade docs/*.pdf deliverables
```

## Artifact Inventory
- `data/shared_physical_constants.json` — Shared physical constants, unit conversions, and constitutive closures (schema v2.1.0), mirrored byte-identically across `fusion-cross-domain-simulation-suite`, `paper-I`–`paper-IV`, and `tokamak-fusion-architecture-001` (Pass 4, 2026-12-24).
- `src/cross_domain_orchestrator.py` & 4 domain validators
- `scripts/build_docs.py` — WeasyPrint builder for the `docs/*.pdf` deliverables
- `scripts/generate_figures.py` — Publication pipeline & 4-panel sweep generator
- `tests/test_validators.py` — 12-test automated cross-domain verification suite
- `figures/cross_domain_{pipeline,sweep}_vector.svg` — Publication-grade vector figures (300-DPI PNGs via `scripts/generate_figures.py`)
- `docs/` — `Master_Verification_Manual.pdf`, `Validation_Protocol.pdf`, `Highlights.pdf` (generated locally via `scripts/build_docs.py`; not tracked in git)

> **Binary artifacts:** The repository tracks the vector SVG figures. The 300-DPI PNG figures and the `docs/*.pdf` deliverables are generated locally with the commands above (`scripts/build_docs.py` embeds the committed SVG figures) and are included in the accompanying release archive.
- `pyproject.toml` — packaging metadata (setuptools, Python >= 3.10, CI baseline 3.12) enabling `pip install -e .`
- `src/constants_loader.py`, `tests/test_shared_constants.py` — shared-constants schema and solver-parameter consistency checks
- `.gitignore` — ignores caches, virtual environments, and locally generated `docs/*.pdf` and `figures/*_300dpi.png`

## Artifact Policy & Licensing
- **Generated binaries:** compiled `docs/*.pdf` deliverables and 300-DPI `figures/*_300dpi.png` figures are intentionally not tracked in git (see `.gitignore`). They are generated locally and deterministically from source with `python scripts/build_docs.py` and `python scripts/generate_figures.py`, and are distributed through the release archives.
- **Licensing:** MIT for code (`LICENSE`); CC BY 4.0 for manuscript prose, tables and figures.
- **Citation:** see `CITATION.cff` (ORCID `0009-0009-7084-6523`). Zenodo DOI: [`10.5281/zenodo.25604782`](https://doi.org/10.5281/zenodo.25604782) (release V2.1.0; concept DOI [`10.5281/zenodo.25604781`](https://doi.org/10.5281/zenodo.25604781)).
