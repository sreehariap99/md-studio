# MD Studio — GROMACS & Structure-Based Docking Workbench

**MD Studio** is a browser-based, Maestro-styled workbench for end-to-end protein–ligand docking, native **GROMACS** molecular dynamics, trajectory analysis, and **MM/GBSA** binding free energy calculations. Every pipeline stage executes real compiled scientific tools through a lightweight Flask backend—either on a local Linux machine or on Google Colab with Google Drive persistence.

> **Interactive Web Demo & Author Portfolio (GitHub Pages):** Enable GitHub Pages from the `/docs` folder in your repository settings (`Settings → Pages → Deploy from branch → main / docs`) to serve both the author's academic CV (`docs/index.html`) and an interactive **3Dmol.js MD Studio preview** (`docs/demo.html`) using public RCSB PDB `4HJO` (EGFR). Because GitHub Pages hosts static files only, live GROMACS/Vina execution runs locally or via Google Colab.

## Pipeline Overview

```
Receptor (.pdb) ──► PDBFixer ──► PDB2PQR / PROPKA3 (pH 7.4)
                                         │
Ligand (SMILES/.sdf) ──► RDKit + dimorphite-dl (pH 7.4 microstates)
                                         │
                                         ▼
                        AutoDock Vina (Grid Box + Pose Ranking)
                                         │
                                         ▼
           AmberTools (GAFF2 + AM1-BCC) ──► acpype ──► Merge with gmx pdb2gmx
                                         │
                                         ▼
         GROMACS Staged MD: editconf → solvate → genion → EM → NVT → NPT → Production
                                         │
                                         ▼
     MDAnalysis (RMSD, RMSF, Rg, H-bonds, Contacts) + gmx_MMPBSA (ΔG & Per-Residue)
```

## Key Capabilities

- **Dual workflows on one GROMACS engine:** Supports both **Docking → Complex → MD** and **Protein-only MD**, converging on a single staged `gmx grompp`/`mdrun` runner with Pause/Resume (`-cpi`/`.cpt`), Kill, Restart, and live ns/day + ETA parsing.
- **Scientifically grounded ligand preparation:** Enumerates tautomers (RDKit) and pH-dependent protonation microstates (`dimorphite-dl`) prior to GAFF2 + AM1-BCC parameterization so net charges remain consistent downstream.
- **Batch virtual screening:** Screens multi-ligand libraries (`.sdf`, `.smi`, `.csv`, `.txt`) in *Docking-only* or *Docking + short MD + MM/GBSA* mode with bounded thread-pool concurrency and CSV export.
- **Interactive 3D viewer & analysis:** 3Dmol.js receptor/ligand visualization, live docking grid box overlay, trajectory frame scrubbing, thermodynamic checks (`gmx energy`), MDAnalysis plots, and `gmx_MMPBSA` per-residue decomposition.
- **Local or Google Colab execution:** Identical `backend/app.py` and frontend run locally on Linux or in `colab/MD_Studio_Colab.ipynb` with jobs persisted to Google Drive.

## Quick Start (Local Linux)

### 1. Install scientific tools

```bash
# GROMACS
sudo apt update && sudo apt install -y gromacs

# Conda environment with structural biology & analysis stack
conda create -n mdstudio python=3.11 -y
conda activate mdstudio
conda install -c conda-forge -c bioconda \
  pdbfixer rdkit openbabel vina ambertools acpype gmx_mmpbsa \
  mdanalysis pandas matplotlib fpocket -y
pip install pdb2pqr
```

### 2. Install Python backend requirements & launch

```bash
cd backend
pip install -r requirements.txt
python app.py
```

Open **http://127.0.0.1:5050** in your browser.
*(Optional environment variables: `MD_STUDIO_HOST`, `MD_STUDIO_PORT`, `MD_STUDIO_JOBS_DIR`, `MD_STUDIO_DEPS_DIR`, `MD_STUDIO_OUTPUT_DIR`.)*

## Run on Google Colab

1. Upload the `md-studio/` folder to Google Drive (e.g., `My Drive/md-studio`).
2. Open `colab/MD_Studio_Colab.ipynb` in Google Colab and run the cells in order.
3. Access the UI via Colab's built-in port forwarding or an ngrok tunnel; all job workspaces persist in Google Drive.

## Repository Structure

```text
md-studio/
├── backend/
│   ├── app.py                  # Flask API orchestrating GROMACS, Vina, AmberTools, MDAnalysis
│   └── requirements.txt        # Python dependencies
├── frontend/
│   ├── index.html              # Maestro-styled workbench UI
│   ├── dependencies.html       # Tool/environment check & cache manager
│   └── static/js/app.js        # Frontend state, 3Dmol.js viewer, and live polling
├── colab/
│   └── MD_Studio_Colab.ipynb   # Google Colab launcher with Drive persistence
├── docs/                       # GitHub Pages site (Academic CV + Interactive 3D Demo)
│   ├── index.html              # Author CV & Research Portfolio
│   └── demo.html               # Static interactive MD Studio preview (PDB 4HJO)
├── tests/
│   ├── test_smoke.py           # Backend validation, security, and artifact smoke tests
│   └── split_pane_runtime_test.js
├── EXTENSION_GUIDE.md          # Guide for adding new pipeline stages
├── CHANGELOG.md                # Release history and fixes
└── LICENSE                     # MIT License
```

## Running Tests

```bash
# Standard library test runner (no extra packages needed)
python3 -m unittest discover -s tests -v

# Or with pytest (used in GitHub Actions CI)
pytest -v
```

## Scope & Limitations

- **Native execution required:** GROMACS, AutoDock Vina, and AmberTools are compiled binaries and cannot execute inside a browser or on static GitHub Pages.
- **Local subprocess model:** Designed for single-workstation or Colab execution rather than HPC schedulers (Slurm/PBS).
- **Security:** Flask debug mode is intentionally disabled (`debug=False`), local runs default to `127.0.0.1`, and job IDs are strictly validated against path traversal.

## Author & License

Developed by **Sreehari A P** ([LinkedIn](https://www.linkedin.com/in/sreehari-a-p-4242b5240) · sreehari.a.prasad@gmail.com).
Released under the [MIT License](LICENSE).
