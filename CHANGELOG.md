# Changelog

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
