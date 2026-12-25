# Unified Multi-Physics Cross-Domain Fusion Simulation Suite (Papers I–IV)

## Scope & Limitations

> **(a) Claim tested:** whether the coupled 5-phase fixed-point orchestrator (core Grad–Shafranov equilibrium, Paper I liquid-Li CPS, Paper IV Pb-17Li MHD, Paper II REBCO quench, Paper III vessel pins) converges at the ARC Table 1 baseline (B0 = 9.2 T) and reproduces the per-phase solver metrics recorded in `data/master_system_verification.json`.  
> **(b) Not proven:** this is reduced-order 0D/1D screening plus a 2D finite-difference Grad–Shafranov equilibrium, not a 3D FEM/CFD/MHD simulation and not an experimental validation; the legacy Tsai–Wu values are screening comparisons only, and "unanchored" means no post-hoc rescaling, not experimental anchoring.  
> **(c) Would falsify it:** a failure of fixed-point convergence or of the test suite, a 3-grid GCI12 above the 1.0% threshold, or experimental / 3D-code results at the ARC operating point that disagree with the reported phase metrics beyond their stated tolerances.  


![Convergence](https://img.shields.io/badge/Orchestrator-CONVERGED%20(4%20iters)-0f766e)
![GCI](https://img.shields.io/badge/Roache%20GCI__12-0.0853%25%20(3--grid)-1d4ed8)
![Tests](https://img.shields.io/badge/pytest-48%2F48%20passing-0f766e)
![ORCID](https://img.shields.io/badge/ORCID-0009--0009--7084--6523-475569)
[![CI](https://github.com/rj553483-sys/fusion-cross-domain-simulation-suite/actions/workflows/python-test.yml/badge.svg)](https://github.com/rj553483-sys/fusion-cross-domain-simulation-suite/actions/workflows/python-test.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25604781.svg)](https://doi.org/10.5281/zenodo.25604781)

**Author:** Jacob J. Rasmussen (ORCID: `0009-0009-7084-6523`)
**Affiliation:** Jacob J. Rasmussen — Independent Researcher, Wisconsin, USA

> [!NOTE]
> **Scope & Status:** Tier 1 — Active Software Candidate (cross-domain 0D/1D/2D-equilibrium verification suite for Papers I–IV). **Validity boundary:** Coupled reduced-order 0D/1D multiphysics screening with a 2D finite-difference Solov'ev Grad-Shafranov equilibrium solver. It is **not** a 3D FEM/CFD/MHD simulation and makes no claim of experimental validation.
> **Licensing:** source code, tests and build scripts are released under the **MIT License** (`LICENSE`); manuscript prose, tables and figures are licensed under **CC BY 4.0** unless stated otherwise.
> **Shared constants:** unit-reference solver parameters are checked against `data/shared_physical_constants.json` (schema v2.1.0) by `src/constants_loader.py` and `tests/test_shared_constants.py`; the cross-domain orchestrator runs on the published **ARC Table 1** operating point ($R_0 = 3.3\text{ m}, a = 1.13\text{ m}, \kappa = 1.84, B_0 = 9.2\text{ T}, I_p = 7.8\text{ MA}, B_{\max} = 23.0\text{ T}, P_f = 525\text{ MW}$; Sorbom et al. 2015, `doi:10.1016/j.fusengdes.2015.07.008`).

---

## Executive Summary
This master verification suite couples all five physical domains into a **genuinely coupled 5-phase fixed-point multiphysics orchestrator** at the published ARC Table 1 operating point ($B_0 = 9.2\text{ T}, I_p = 7.8\text{ MA}, P_f = 525\text{ MW}$). Phase 1 solves the 2D axisymmetric Solov'ev Grad-Shafranov PDE on three nested finite-difference grids ($21\times 21$, $41\times 41$, $81\times 81$) to compute a genuine 3-grid **Roache Grid Convergence Index $\text{GCI}_{12} = 0.0853\%$** (observed order $p = 1.9546$, asymptotic ratio $1.002$) and verifies local electromagnetic + thermal energy-density positivity ($u_{\text{em}} + u_{\text{th}} \ge 19.35\text{ MJ/m}^3 > 0$) across the entire computational domain. Fixed-point coupling across Phases 1–5 converges in **4 iterations** to floating-point tolerance ($< 10^{-6}$), with **48/48 passing `pytest` checks** (0 xfails, 0 skips).

## Master Cross-Domain Verification Ledger (`data/master_system_verification.json`)
| Phase & Companion Repo | Physics Domain | Verified Coupled ARC Baseline Metrics | Residual | Status |
|---|---|---|---:|---|
| **Phase 1:** Core Magnetics (`src/grad_shafranov_solver.py`) | 2D Solov'ev Grad-Shafranov + 3-Grid Roache GCI | $R_0 = 3.3\text{ m}, a = 1.13\text{ m}, B_0 = 9.2\text{ T}, I_p = 7.8\text{ MA}, W_{\text{pol}} = 45.13\text{ MJ}, \text{GCI}_{12} = 0.0853\%$ | $5.4 \times 10^{-14}$ | CONVERGED |
| **Phase 2:** [Paper I](https://github.com/rj553483-sys/paper-I-liquid-cps-hydrodynamics) | Liquid Li CPS (Laminar Feed), 1D Darcy–evaporation capillary limit | $\text{Ta} = 400 \le 1708,\ r_p = 25.0\ \mu\text{m},\ \Delta P_{\text{cap}} = 28.50\text{ kPa},\ q''_{\text{dryout}} = 8212.80\text{ MW/m}^2,\ \text{SF} = 548.63$ | $1.3 \times 10^{-16}$ | PASSED |
| **Phase 3:** [Paper IV](https://github.com/rj553483-sys/paper-IV-blanket-mhd-channel-flows) | Pb-17Li Blanket MHD ($T_{\text{blk}} = 702.8\text{ K}$) | $\text{Ha} = 24{,}436.3,\ \delta_H = 4.09\ \mu\text{m},\ dP/dz = 0.8448 / 0.3840 / 0.00349\text{ MPa/m}$ | $0.0$ | PASSED |
| **Phase 4:** [Paper II](https://github.com/rj553483-sys/paper-II-rebco-magnet-protection) | ARC TF CICC adiabatic quench ODE & Lorentz strain | $B_{\max} = 23.0\text{ T},\ \varepsilon_{\text{ax}} = 0.241\%,\ J_c/J_{c0} = 0.9998,\ \tau_{\text{dump}} = 14.29\text{ s},\ T_{\text{peak}} = 191.86\text{ K}$ | $5.7 \times 10^{-9}$ | PASSED |
| **Phase 5:** [Paper III](https://github.com/rj553483-sys/paper-III-vacuum-vessel-mechanics) | Inconel 718 shear-key pins: physics-derived EM loads + SDOF transient DAF, **primary isotropic von Mises / Tresca** (Paper III v3.0.0) | $I_{\text{halo}} = 1.8\text{ MA},\ \text{DAF} = 1.6469,\ \sigma_{\text{vm}} = 647.52\text{ MPa},\ S_{\text{int}} = 679.95\text{ MPa}$; FoS $= 1.4517$ (vM) / $1.3825$ (Tresca) vs $940\text{ MPa}$ at $1030\text{ K}$. Legacy Tsai-Wu screening only: $f_{\text{TW}} = 0.3442,\ \text{SRR} = 1.617$ | $2.2 \times 10^{-16}$ | PASSED |

## First-Principles Phase 2 & Phase 4 Models (v2.3.0)

**Phase 2 — capillary-pumping dryout limit (`src/thermal_cps_validator.py`).** The former scaling anchored at $41.50\text{ MW/m}^2$ is removed. $q''_{\text{dryout}}$ is solved from the 1D steady Darcy–evaporation momentum–energy balance

$$\Delta P_{\text{cap}} = \frac{2\sigma(T)\cos\theta}{r_{\text{eff}}} = \frac{\mu_{\text{Li}}(T)}{K}\frac{q''_{\text{dryout}}}{\rho_{\text{Li}}(T)\,h_{fg}}L_{\text{wick}} + \rho_{\text{Li}}(T)\,g\,H_{\text{wick}},$$

with Carman–Kozeny permeability $K = \varepsilon^3 d_p^2 / [180(1-\varepsilon)^2]$, Davison (1968, NASA TN D-4650) correlations for $\sigma(T)$, $\mu(T)$, $\rho(T)$ evaluated at $T = 673.15\text{ K}$, and $h_{fg} = 147\text{ kJ/mol} = 21.18\text{ MJ/kg}$. Wick thickness $L_{\text{wick}} = H_{\text{wick}} = 1.0\text{ mm}$ (COMPASS CPS mesh thickness, Dejarnac et al. 2020). Radiation damage reduces porosity as $\varepsilon(\text{dpa}) = \varepsilon_0 (r_{\text{eff}}/r_{\text{eff},0})^2$ with Bruggeman tortuosity $\tau = \varepsilon^{-1/2}$.

| Fluence | $r_{\text{eff}}$ (µm) | Porosity | $K$ (10⁻¹¹ m²) | $q''_{\text{dryout}}$ (MW/m²) |
|---|---:|---:|---:|---:|
| 0.0 dpa | 25.00 | 0.5592 | 1.2500 | 8212.80 |
| 9.8 dpa | 17.45 | 0.2725 | 0.0259 | 243.75 |
| 13.0 dpa | 16.59 | 0.2464 | 0.0161 | 159.52 |
| 20.0 dpa | 15.69 | 0.2202 | 0.0096 | 100.55 |

**Honest comparison with experiment.** The computed through-wick capillary supply limit ($\sim 8.2\times 10^3\text{ MW/m}^2$ pristine, $\sim 10^2\text{ MW/m}^2$ at 20 dpa) is two to three orders of magnitude above the published COMPASS / Pilot-PSI / EU-DEMO range of $\sim 10\text{–}25\text{ MW/m}^2$ (Dejarnac et al. 2020: Li CPS undamaged to $12\text{ MW/m}^2$, mesh damaged at $16\text{–}18\text{ MW/m}^2$; Morgan et al. 2017: $18.1\text{ MW/m}^2$; Rindt et al. 2021: $26.5\text{ MW/m}^2$ design maximum). This is physically expected: for a 1 mm wick the capillary head ($\approx 28.5\text{ kPa}$) can drive far more evaporative mass flux than those heat loads require, and Rindt et al. (2021) likewise estimate the CPS supply flow to exceed the evaporation flux by orders of magnitude. The published limits are set by surface temperature/evaporation, mesh thermo-mechanics, and cooling limits, which this 1D capillary balance does not model. Equivalently, the capillary limit would fall to $25\text{ MW/m}^2$ only for an in-plane liquid feed path of $\approx 329\text{ mm}$ (pristine) and to $10\text{ MW/m}^2$ for $\approx 821\text{ mm}$. The capillary pumping limit is therefore reported as an upper bound on liquid supply, not as a prediction of the experimental damage threshold.

**Phase 4 — adiabatic quench hot spot (`src/rebco_magnet_validator.py`).** The empirical power law anchored at $185\text{ K}$ is removed. $T_{\text{peak}}$ is obtained by integrating the 0D ODE $C_{\text{vol,eff}}(T)\,dT/dt = \rho_{\text{Cu}}(T,B,\text{RRR})\,J_{\text{Cu}}(t)^2$ with `scipy.integrate.solve_ivp` (DOP853) over $I(t) = I_0$ for $t \le t_{\text{det}}$ and $I_0\exp[-(t-t_{\text{det}})/\tau_{\text{dump}}]$ afterwards, and cross-checked against the quench-integral form (agreement $6\times 10^{-9}$ relative).

- Conductor: ARC TF CICC, $I_0 = 70\text{ kA}$ in a $40\times 40\text{ mm}^2$ jacket, 45.9% Cu / 46.1% steel / 8.0% REBCO tape by area (Sorbom et al. 2015, Sec. 4.2.1); $A_{\text{Cu}} = 734.4\text{ mm}^2$, $J_{\text{Cu},0} = 95.3\text{ A/mm}^2$; $T_0 = 20\text{ K}$, $B = 23\text{ T}$, RRR = 100.
- Properties: Matula (1979) copper resistivity with Matthiessen RRR scaling; NIST Monograph 177 Kohler magnetoresistance (Eq. 8-7; database extends to ~10 T, so 23 T is an extrapolation); NIST cryogenic specific-heat fits for OFHC copper and 316 stainless steel; tabulated Hastelloy C-276 specific heat for the tape substrate.
- Protection: $\tau_{\text{dump}} = 2E_{\text{coil}}/(I_0 V_{\text{dump}}) = 14.29\text{ s}$ from ~1 GJ per coil (18 GJ / 18 TF coils) and the ~2 kV maximum expected quench voltage; detection + switching delay $t_{\text{det}} = 1.0\text{ s}$ is a **stated screening assumption** (ARC notes that 20 K quench detection/protection remains to be designed).
- Result: **$T_{\text{peak}} = 191.86\text{ K}$** (< 200 K). Sensitivity: $t_{\text{det}} = 0.1/0.5/2.0\text{ s} \rightarrow 166.73/177.54/223.45\text{ K}$; $V_{\text{dump}} = 1/5\text{ kV} \rightarrow 559.64/95.10\text{ K}$ (the 1 kV case exceeds the 300 K range of the NIST specific-heat fits, where $c_p$ is held at its 300 K value, so it is indicative only). The result depends strongly on assumed protection parameters and on the external-dump scenario; it does not model NI radial current redistribution.

## Phase 5 Structural Alignment with Paper III v3.0.0

Phase 5 (`src/structural_tsaiwu_validator.py`, `validate_structural_primary`) now uses the physics-derived structural model of [`paper-III-vacuum-vessel-mechanics`](https://github.com/rj553483-sys/paper-III-vacuum-vessel-mechanics) v3.0.0:

1. **EM loads** from $(I_{\text{halo}}, \text{TPF}, B_0, R_0, a)$: $p_{\text{EM}} = K_{\text{peak}} B_0$ and $F_{\text{lat}} = \tfrac12(\text{TPF}-1) I_{\text{halo}} B_0 (2a)$. The nominal Paper III halo current $I_{\text{halo}} = 1.8\text{ MA}$ is scaled by $I_p / 7.8\text{ MA}$, and $B_0$ enters the Lorentz force directly, so Phase 1 operating-point changes propagate into Phase 5.
2. **Pin static stresses** for the 18 shear-key pins (cantilever bending $\sigma_1$, bearing $\sigma_2$, Jourawski circular-section shear $\tau_{13}$).
3. **SDOF transient DAF**: modal properties from the vessel shell mass and the 18 Timoshenko bending/shear pins ($f_n = 158.99\text{ Hz}$), with the peak half-sine transient DAF over the $50\text{–}200\text{ Hz}$ sweep integrated by `scipy.integrate.solve_ivp`.
4. **Primary criterion**: isotropic von Mises equivalent stress and Tresca / ASME BPVC Section III stress intensity at the peak transient, with yield factors of safety against the cited Inconel 718 $1030\text{ K}$ yield ($940\text{ MPa}$, Sorbom et al. 2015).

| Phase 5 quantity (coupled ARC baseline) | Value |
|---|---:|
| $I_{\text{halo}}$ / $B_0$ | $1.8\text{ MA}$ / $9.2\text{ T}$ |
| Peak transient DAF (at $95\text{ Hz}$) | $1.6469$ |
| Peak pin $(\sigma_1, \sigma_2, \tau_{13})$ | $(-444.88, -305.74, 296.59)\text{ MPa}$ |
| von Mises $\sigma_{\text{vm}}$ / Tresca $S_{\text{int}}$ | $647.52$ / $679.95\text{ MPa}$ |
| FoS vs $940\text{ MPa}$ ($1030\text{ K}$): von Mises / Tresca | $1.4517$ / $1.3825$ |
| FoS vs SMC-045 RT minimum $1034.2\text{ MPa}$: von Mises | $1.5972$ |
| Legacy Tsai-Wu screening $f_{\text{TW}}$ / SRR (comparison only) | $0.3442$ / $1.617$ |

These reproduce the Paper III v3.0.0 nominal $1.8\text{ MA}$ case exactly. The previous Phase 5 scaled hardcoded legacy nominal stresses $(-158.5, -110.0, 180.0\text{ MPa})$ by $(I_p B_0)/(8\text{ MA}\cdot 10\text{ T})$, a blanket thermal factor, and an empirical $\text{DAF} = 1.85$ adjusted by $\tau_{L/R}$; those inputs are removed. The legacy anisotropic Tsai-Wu metric is retained **only as a legacy screening comparison**: it uses the shared-constants v2.1.0 anisotropic Inconel 718 strengths, for which no primary source is cited, and it is not used for the pass/fail status. The legacy standalone reference state $(-158.5, -110.0, 180.0\text{ MPa};\ \text{DAF}=1.85)$ gives $f_{\text{TW}} = 0.3674$, $\text{SRR} = 1.5969$, $\sigma_{\text{vm}} = 632.76\text{ MPa}$; it is not the Phase 5 baseline. The validator module docstring previously quoted these legacy values as if they were the baseline, while the coupled orchestrator output was $f_{\text{TW}} = 0.2830$, $\text{SRR} = 1.798$, $\sigma_{\text{vm}} = 561.9\text{ MPa}$; the docstring now states both legacy values and the Paper III-aligned baseline explicitly.

## Cross-Repository Note: Phase 3 MHD Operating Point vs. Paper IV

Phase 3 of this suite and [`paper-IV-blanket-mhd-channel-flows`](https://github.com/rj553483-sys/paper-IV-blanket-mhd-channel-flows) report different Hartmann numbers and pressure gradients because they evaluate different operating points, Pb-17Li property sets, and pressure-drop models. Neither result supersedes the other.

| | Paper IV (standalone benchmark) | This suite, Phase 3 (coupled ARC baseline) |
|---|---|---|
| Toroidal field $B_0$ | $10\text{ T}$ | $9.2\text{ T}$ (ARC Table 1, Sorbom et al. 2015) |
| Pb-17Li temperature | $723.15\text{ K}$ | $702.8\text{ K}$ (coupled blanket energy balance) |
| Property basis | Martelli et al. (2019) Table 1: $\sigma = 8.312\times 10^5\text{ S/m}$, $\mu = 8.237\times 10^{-4}\text{ Pa}\cdot\text{s}$ | Suite correlations anchored at $\sigma(723\text{ K}) = 1.0\times 10^6\text{ S/m}$, $\mu(723\text{ K}) = 1.35\times 10^{-3}\text{ Pa}\cdot\text{s}$: $\sigma = 1.0081\times 10^6\text{ S/m}$, $\mu = 1.429\times 10^{-3}\text{ Pa}\cdot\text{s}$ |
| Wall conductance ratios $c_w$ (conducting / SiC FCI / insulating) | $0.01$ / $0.00452$ / $0$ | $0.01$ / $0.0045203$ / $0$ |
| Pressure-drop model | Exact Hunt (1965) Case II square-duct Fourier series ($b/a = 1$, insulating side walls); Shercliff (1953) series for the insulating duct | Conducting-wall and FCI: $dP/dz = \sigma u_0 B_0^2 c_w/(1+c_w)$ (the Hunt infinite-parallel-plate limit); insulating: $dP/dz = \sigma u_0 B_0^2/\mathrm{Ha}$ |
| $\mathrm{Ha} = B_0 a\sqrt{\sigma/\mu}$ ($a = 0.1\text{ m}$) | $31{,}766.1$ | $24{,}436.3$ |
| Conducting-wall $|dP/dz|$ | $0.5411\text{ MPa/m}$ | $0.8448\text{ MPa/m}$ |
| FCI $|dP/dz|$ | $0.3043\text{ MPa/m}$ | $0.3840\text{ MPa/m}$ |
| Insulating $|dP/dz|$ | $0.002629\text{ MPa/m}$ | $0.00349\text{ MPa/m}$ |

For reference, evaluating the Paper IV Hunt solver with Martelli (2019) properties at the suite operating point ($B_0 = 9.2\text{ T}$, $702.8\text{ K}$) gives $\mathrm{Ha} = 28{,}075.2$ and $|dP/dz| = 0.4722\text{ MPa/m}$. The suite's conducting-wall correlation equals the Hunt parallel-plate ($b/a \to \infty$) limit, which Paper IV reports as $0.8230\text{ MPa/m}$ at its own $10\text{ T}$ benchmark.

## Publication Figures
![5-Phase Multiphysics Pipeline](figures/cross_domain_pipeline_vector.svg)
![Cross-Domain Coupled Verification Envelope](figures/cross_domain_sweep_vector.svg)

## Reproduction & Verification
```bash
pip install -r requirements.txt
pip install -e . --no-deps                    # editable install of the src/ package (pyproject.toml)
python -m src.constants_loader                # shared-constants schema + solver-parameter consistency report
python -m src.cross_domain_orchestrator       # Run coupled 5-phase fixed-point orchestrator (ARC Table 1)
python -m pytest -v                           # 48/48 cross-domain, peer-benchmark & first-principles checks (0 xfails)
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
- `tests/test_validators.py` (12), `tests/test_shared_constants.py` (5), `tests/test_peer_benchmarks.py` (17), `tests/test_first_principles_pass2.py` (10), `tests/test_phase5_paper3_alignment.py` (4) — **48/48 automated verification tests**
- `scripts/generate_figures.py` — Deterministic vector SVG (`svg.hashsalt`, stripped timestamps) and 300-DPI PNG generator
- `pyproject.toml` — Packaging metadata (v2.3.0, setuptools, Python >= 3.10, CI baseline 3.12)

## Artifact Policy & Licensing
- **Generated binaries:** compiled `docs/*.pdf` deliverables and 300-DPI `figures/*_300dpi.png` figures are intentionally not tracked in git (see `.gitignore`). They are generated locally from source.
- **Licensing:** MIT for code (`LICENSE`); CC BY 4.0 for manuscript prose, tables and figures.
- **Citation:** see `CITATION.cff` (ORCID `0009-0009-7084-6523`). Zenodo concept DOI: [`10.5281/zenodo.25604781`](https://doi.org/10.5281/zenodo.25604781) (concept DOI [`10.5281/zenodo.25604781`](https://doi.org/10.5281/zenodo.25604781)).
