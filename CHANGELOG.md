# Changelog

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
