# Changelog

All notable changes to **MD Studio** are documented in this file.

## [1.4.0] - 2026-11-30

### Security & Hardening
- Added strict `job_id` validation (`validate_job_id`) and resolved-path boundary checks in `job_path()` to prevent path traversal and protect internal `_logs/` directories across file-serving and delete endpoints.
- Changed default Flask bind address to `127.0.0.1` for local runs (retaining `0.0.0.0` automatically in Google Colab or via `MD_STUDIO_HOST`) and added `MD_STUDIO_PORT` environment variable support.

### Documentation, Testing & GitHub Pages
- Added interactive GitHub Pages site (`docs/`) combining an academic CV portfolio landing page with a transparent, browser-based **Interactive MD Studio Preview** powered by 3Dmol.js and RCSB PDB `4HJO` (EGFR).
- Added unit and smoke test suite (`tests/test_smoke.py`) and GitHub Actions CI workflow (`.github/workflows/ci.yml`).
- Consolidated repository documentation, added MIT `LICENSE`, and added `.gitignore`.

## [1.3.0] - 2026-08-12

### Added
- **Batch Screening tab**: Screen multi-ligand libraries (`.sdf`, `.smi`, `.csv`, `.txt`, or pasted SMILES) in either *Docking only* (AutoDock Vina) or *Docking + short MD + MM/GBSA* mode with bounded thread-pool concurrency, live polling, and CSV export.
- **Ligand protonation & tautomer enumeration**: Integrated RDKit `TautomerEnumerator` + `dimorphite-dl` to enumerate pH-appropriate microstates before AM1-BCC charge assignment.
- **MM/GBSA binding free energy & per-residue decomposition**: Integrated `gmx_MMPBSA` directly on finished GROMACS trajectories (`md.tpr`/`md.xtc`/`topol.top`).
- **Unified GROMACS engine**: Consolidated both protein-only and docked protein–ligand tracks onto a single native GROMACS (`gmx pdb2gmx` + `acpype`) pipeline with Pause/Resume/Kill checkpointing and configurable MD output directory.

### Fixed
- Fixed `pdbfixer` CLI flags (`--keep-heterogens`) when removing crystallographic waters.
- Fixed `PDB2PQR` → `gmx pdb2gmx` handoff by emitting a standard PDB (`--pdb-output`) alongside `.pqr`, and ensured the docking track reuses PROPKA3-protonated receptors.
- Fixed `NaN` JSON serialization in ligand-free RMSD summaries.
- Filtered internal `_logs` folder from job listings and added disk-backed state fallback for batch runs across server restarts.
- Fixed active-site metadata staleness when re-docking or uploading a new receptor PDB, and resolved a `/stop` TOCTOU race condition.
- Exported `LD_LIBRARY_PATH`, `AMBERHOME`, and `CONDA_PREFIX` alongside `PATH` during cached conda environment activation.
