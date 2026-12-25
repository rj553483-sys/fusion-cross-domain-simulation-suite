# Reproducibility Map — fusion-cross-domain-simulation-suite v2.3.1

Author: Jacob J. Rasmussen — Independent Researcher, Wisconsin, USA (ORCID 0009-0009-7084-6523)

## Environment

```bash
python -m pip install -r requirements.txt
python -m pytest -q            # 48 tests at the v2.3.x baseline
```

Dependencies are listed in `requirements.txt` (and `pyproject.toml`). No random seeds are used by the deterministic solvers below.

## Artifact map

| Artifact | Generator | Inputs | Command |
|---|---|---|---|
| `figures/cross_domain_pipeline_vector.svg` (+ `_300dpi.png`) — manuscript Figure 1 | `scripts/generate_figures.py` | `data/master_system_verification.json` | `python scripts/generate_figures.py` |
| `figures/cross_domain_sweep_vector.svg` (+ `_300dpi.png`) — manuscript Figure 2 | `scripts/generate_figures.py` | `data/cross_domain_sweep_matrix.csv` | `python scripts/generate_figures.py` |
| Master verification ledger (manuscript Section 2 table) | `src/cross_domain_orchestrator.py` and the phase validators in `src/` | `data/shared_physical_constants.json` | `python -m src.cross_domain_orchestrator` |
| `docs/Master_Verification_Manual.pdf`, `docs/Validation_Protocol.pdf`, `docs/Highlights.pdf` | `scripts/build_docs.py` | `figures/*_vector.svg`, `data/*.json` | `python scripts/build_docs.py` |
| Cross-repository MHD operating-point table (manuscript Section 4) | `scripts/build_docs.py` | values documented in the manuscript text and `data/master_system_verification.json` | `python scripts/build_docs.py` |

## Integrity

Run `python -m pytest -q` after regenerating figures. The committed manuscript PDF is `docs/Master_Verification_Manual.pdf`.
