"""
MD Studio backend
------------------
A thin Flask wrapper around real command-line tools:
  - PDBFixer      (protein structure repair)
  - PDB2PQR/PROPKA3 (protonation states)
  - GROMACS (gmx pdb2gmx / editconf / solvate / genion / grompp / mdrun)

This process must run on a machine that already has GROMACS and the
Python tools installed — either your own Linux box (see ../README.md) or
a Google Colab runtime (see ../colab/MD_Studio_Colab.ipynb). It does not
simulate or fake any output — every endpoint shells out to the real binary
and returns the real stdout/stderr. If a tool isn't installed, the endpoint
fails with a clear error rather than pretending to succeed.

This same process now ALSO serves the frontend (index.html + static/js),
so the whole app is one URL — no separate "open this HTML file" step, and
no CORS issues since frontend and API share an origin.

Job workspaces live under JOBS_DIR, which defaults to a local ./jobs
folder but can be pointed at a Google Drive path via the MD_STUDIO_JOBS_DIR
environment variable, so work persists across Colab sessions.

Run locally:
    pip install -r requirements.txt
    python app.py
Then open http://localhost:5050 in a browser.

Run on Colab: see colab/MD_Studio_Colab.ipynb — it sets MD_STUDIO_JOBS_DIR
to a Drive path, installs GROMACS/PDBFixer/PDB2PQR, and tunnels this same
app.py to a public URL.
"""

import concurrent.futures
import csv
import glob
import importlib
import io
import json
import logging
import math
import os
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
import traceback
import uuid
import zipfile
from logging.handlers import RotatingFileHandler
from pathlib import Path

from flask import Flask, Response, jsonify, request, send_file, send_from_directory
from flask_cors import CORS

BASE_DIR = Path(__file__).resolve().parent
FRONTEND_DIR = (BASE_DIR / ".." / "frontend").resolve()

# --------------------------------------------------------------------------
# Settings — persisted to a small JSON file next to app.py so paths survive
# restarts without needing environment variables. All are editable from
# Settings in the UI (or POST /api/settings) with no restart required;
# MD_STUDIO_JOBS_DIR etc. are still honored as one-time initial defaults, so
# existing Colab notebooks/launch scripts keep working the first time, but
# after that the saved settings file (not the notebook) is the source of
# truth — editing a directory in the UI is what sticks, permanently, without
# ever needing to touch the notebook again.
#
#   jobs_dir          Where every job's files live (this is the "default
#                      directory for every file to save"). Local ./jobs, or a
#                      Drive path on Colab.
#   deps_dir           Where the actual installed tool environment (GROMACS,
#                      AmberTools, RDKit, ...) lives. On Colab this MUST be
#                      local disk — Drive's FUSE mount can't set the
#                      executable permissions conda/mamba need — so it's
#                      wiped every runtime restart no matter what. That's
#                      exactly what deps_archive_dir (below) exists to work
#                      around.
#   deps_cache_dir     Where mamba/conda's own downloaded package files
#                      (.tar.bz2/.conda) are cached (via CONDA_PKGS_DIRS).
#                      Put this on Drive so a from-scratch package download
#                      only ever happens once — after that, reinstalling
#                      into a fresh deps_dir just unpacks already-downloaded
#                      files with no network use.
#   deps_archive_dir   Where a single packed copy of the *entire finished*
#                      deps_dir environment is stored, as one tarball, once
#                      an install completes. Put this on Drive. On every
#                      later session, if deps_dir is empty (fresh runtime)
#                      and a matching archive is found here, it's extracted
#                      straight to deps_dir in well under a minute — no
#                      package resolution, no download, no reinstall loop at
#                      all. This is what makes "terminate session, come
#                      back" free instead of a multi-minute reinstall.
#   checkpoint_dir     Where GROMACS mdrun checkpoint (.cpt) files are
#                      written. Empty/null = default, i.e. inside each job's
#                      own folder.
#   md_output_dir      Optional second destination for finished MD simulation
#                      output (trajectories, logs, final structures,
#                      topology/parameter files). Empty/null = disabled, i.e.
#                      those files stay only in the job's own workspace under
#                      jobs_dir. When set, every completed MD-producing stage
#                      also copies its key output files into
#                      <md_output_dir>/<job title>_<job id>/.
# --------------------------------------------------------------------------
SETTINGS_FILE = BASE_DIR / "md_studio_settings.json"


def _env_bool(name: str, default: bool) -> bool:
    """Parses an env var as a boolean the forgiving way (1/true/yes/on),
    falling back to `default` for anything unset or unrecognized — never
    raises, so a typo'd env var can't crash startup."""
    v = os.environ.get(name)
    if v is None:
        return default
    return v.strip().lower() in ("1", "true", "yes", "on")


DEFAULT_SETTINGS = {
    "jobs_dir": os.environ.get("MD_STUDIO_JOBS_DIR", str(BASE_DIR / "jobs")),
    "deps_dir": os.environ.get("MD_STUDIO_DEPS_DIR", str(BASE_DIR / "deps")),
    "deps_cache_dir": os.environ.get("MD_STUDIO_DEPS_CACHE_DIR", str(BASE_DIR / "deps_cache")),
    "deps_archive_dir": os.environ.get("MD_STUDIO_DEPS_ARCHIVE_DIR", str(BASE_DIR / "deps_archive")),
    "checkpoint_dir": "",  # "" = alongside each job (default)
    "md_output_dir": os.environ.get("MD_STUDIO_OUTPUT_DIR", ""),  # "" = disabled
    # Master software switch for GPU use, independent of whether GPU
    # hardware is actually attached. Colab in particular only attaches a
    # GPU when the *runtime type* is set to one (Runtime -> Change runtime
    # type) — this flag is About "should MD Studio try to use one if
    # present", not "is one present"; that's system_gpu_status() below.
    # Defaults OFF so a fresh install/session never silently reserves a
    # Colab GPU runtime (which burns limited GPU quota) for steps that
    # don't need it — the user opts in per-run via the UI checkbox, or
    # flips this default in Settings / the notebook toggle.
    "gpu_enabled": _env_bool("MD_STUDIO_GPU_ENABLED", False),
}


def load_settings() -> dict:
    if SETTINGS_FILE.exists():
        try:
            saved = json.loads(SETTINGS_FILE.read_text())
            return {**DEFAULT_SETTINGS, **{k: v for k, v in saved.items() if k in DEFAULT_SETTINGS}}
        except Exception:
            pass
    return dict(DEFAULT_SETTINGS)


def save_settings(cfg: dict):
    SETTINGS_FILE.write_text(json.dumps(cfg, indent=2))


SETTINGS = load_settings()
JOBS_DIR = Path(SETTINGS["jobs_dir"])
DEPS_DIR = Path(SETTINGS["deps_dir"])
DEPS_CACHE_DIR = Path(SETTINGS["deps_cache_dir"])
DEPS_ARCHIVE_DIR = Path(SETTINGS["deps_archive_dir"])
CHECKPOINT_DIR = Path(SETTINGS["checkpoint_dir"]) if SETTINGS["checkpoint_dir"] else None
MD_OUTPUT_DIR = Path(SETTINGS["md_output_dir"]) if SETTINGS.get("md_output_dir") else None
GPU_ENABLED = bool(SETTINGS.get("gpu_enabled", False))
JOBS_DIR.mkdir(parents=True, exist_ok=True)
DEPS_DIR.mkdir(parents=True, exist_ok=True)
DEPS_CACHE_DIR.mkdir(parents=True, exist_ok=True)
DEPS_ARCHIVE_DIR.mkdir(parents=True, exist_ok=True)
if CHECKPOINT_DIR:
    CHECKPOINT_DIR.mkdir(parents=True, exist_ok=True)
if MD_OUTPUT_DIR:
    MD_OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# --------------------------------------------------------------------------
# Job Files (portable "save project" archives) and per-job custom locations
# --------------------------------------------------------------------------
# Normally every job lives at JOBS_DIR/<job_id>. Two features below let a
# job live somewhere else entirely — a user-chosen folder picked at
# "New Job" time, or a folder a Job File (see below) was opened/extracted
# into — without breaking anything that assumes jobs live under JOBS_DIR
# (job listing, deletion, etc.). JOB_LOCATIONS is a small on-disk registry
# mapping job_id -> absolute folder path for exactly those "external" jobs.
# It's kept in BASE_DIR (not JOBS_DIR) so it survives a user later pointing
# jobs_dir somewhere else in Settings.
JOB_LOCATIONS_FILE = BASE_DIR / "md_studio_job_locations.json"
JOB_FILE_EXT = ".mdstudiojob"           # the portable "job file" extension
JOB_FILE_MANIFEST_NAME = "job_manifest.json"  # written inside every Job File


def _load_job_locations() -> dict:
    if JOB_LOCATIONS_FILE.exists():
        try:
            return json.loads(JOB_LOCATIONS_FILE.read_text())
        except Exception:
            pass
    return {}


def _save_job_locations():
    try:
        JOB_LOCATIONS_FILE.write_text(json.dumps(JOB_LOCATIONS, indent=2))
    except OSError as e:
        log_error("job_locations", f"failed to save job-locations registry: {e}")


JOB_LOCATIONS: dict[str, str] = _load_job_locations()


def _safe_slug(text: str, fallback: str) -> str:
    slug = re.sub(r"[^A-Za-z0-9_.-]+", "_", text or "").strip("_")
    return slug or fallback


def _is_drive_path(p: Path) -> bool:
    """Best-effort check for whether a path lives on a Colab Drive mount
    (persists across sessions) vs local disk (wiped on runtime restart) —
    used purely to give the user an honest badge in Settings, not to block
    anything."""
    s = str(p)
    return "/drive/" in s or s.startswith("/content/drive")


def _dir_info(p: Path) -> dict:
    """Small status blob for a configured directory: does it exist, is it
    writable, is it on Drive, how much free space is there. Used by both
    GET /api/settings and the archive status endpoint so the UI can show
    honest, current information instead of just echoing back a string."""
    info = {"path": str(p), "exists": p.exists(), "is_drive": _is_drive_path(p),
            "writable": False, "free_gb": None}
    try:
        p.mkdir(parents=True, exist_ok=True)
        probe = p / ".md_studio_write_test"
        probe.write_text("ok")
        probe.unlink()
        info["writable"] = True
    except Exception:
        pass
    try:
        usage = shutil.disk_usage(str(p))
        info["free_gb"] = round(usage.free / (1024 ** 3), 1)
    except Exception:
        pass
    return info

app = Flask(__name__, static_folder=None)  # we hand-route static files below
CORS(app)  # harmless to keep even though frontend+API now share an origin

# --------------------------------------------------------------------------
# Error logging — every error surfaced anywhere in the app (a failed
# subprocess/tool call, an unhandled worker exception, a bad request, an uncaught
# Flask exception, or a JS error reported from the browser) is written to
# a single rotating log file, in addition to wherever it already showed up
# (the job console, an HTTP error response, etc). This is what backs the
# "Export Error Log" button in the File menu and the /api/errors/export
# endpoint below.
#
# Lives under JOBS_DIR (so on Colab it's on your Drive, same as job data,
# and survives runtime restarts) rather than next to app.py.
# --------------------------------------------------------------------------
error_logger = logging.getLogger("md_studio.errors")
error_logger.setLevel(logging.INFO)
_error_file_handler: RotatingFileHandler | None = None


def _point_error_log_at(jobs_dir: Path) -> Path:
    """(Re)configures the error_logger's file handler to write inside the
    given jobs_dir. Called at startup and again whenever jobs_dir changes
    via Settings, so the error log always lives alongside current job data."""
    global _error_file_handler
    log_dir = jobs_dir / "_logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    log_file = log_dir / "errors.log"
    if _error_file_handler is not None:
        error_logger.removeHandler(_error_file_handler)
        _error_file_handler.close()
    _error_file_handler = RotatingFileHandler(str(log_file), maxBytes=5_000_000, backupCount=5)
    _error_file_handler.setFormatter(logging.Formatter("%(asctime)s [%(levelname)s] %(message)s"))
    error_logger.addHandler(_error_file_handler)
    return log_file


ERROR_LOG_FILE = _point_error_log_at(JOBS_DIR)


def log_error(source: str, message: str, job_id: str | None = None):
    """Central place every backend error funnels through on its way to
    errors.log. `source` is a short tag (e.g. 'subprocess', 'worker',
    'http', 'frontend') so the exported log can be filtered/grepped."""
    tag = f"[{source}]" + (f"[job={job_id}]" if job_id else "")
    error_logger.error(f"{tag} {message}")


def human_duration(seconds: float) -> str:
    """Format a seconds count as e.g. '2h 14m' for ETA displays."""
    seconds = max(0, seconds or 0)
    days, seconds = divmod(seconds, 86400)
    hours, seconds = divmod(seconds, 3600)
    minutes, seconds = divmod(seconds, 60)
    parts = []
    if days: parts.append(f"{int(days)}d")
    if hours: parts.append(f"{int(hours)}h")
    if minutes and not days: parts.append(f"{int(minutes)}m")
    if not parts: parts.append(f"{int(seconds)}s")
    return " ".join(parts)


# In-memory registry of running/completed processes, per job.
# Structure: { job_id: { "log": [...], "status": "idle|running|done|error", "returncode": int } }
JOB_STATE: dict[str, dict] = {}
JOB_LOCK = threading.Lock()

# Results of the trajectory-analysis stage, per job:
# { job_id: { "rmsd": {"status":..., "summary":{...}, "files":[...]}, "rmsf": {...}, ... } }
ANALYSIS_STATE: dict[str, dict] = {}
ANALYSIS_LOCK = threading.Lock()

# Live GROMACS mdrun subprocess handles, per job, so Pause/Kill/Resume can
# reach a running process. Structure:
# { job_id: { "proc": Popen, "stage": str, "phase": "running|pause_requested|killed" } }
MDRUN_REGISTRY: dict[str, dict] = {}
MDRUN_LOCK = threading.Lock()

# Batch Screening: a "batch" is owned by a parent job (the one with a
# prepared receptor + docking box) and fans out into one ordinary child job
# per ligand, each independently viewable/killable/inspectable through the
# normal per-job UI. Structure:
# { parent_job_id: { "status": "idle|creating|running|done|error|cancelled",
#                     "mode": "dock_only|dock_and_mmgbsa",
#                     "children": [ {id, label, smiles, status, formal_charge,
#                                    dock_affinity, mmgbsa_dg, error}, ... ],
#                     "cancel_requested": bool } }
BATCH_STATE: dict[str, dict] = {}
BATCH_LOCK = threading.Lock()

# --------------------------------------------------------------------------
# Generic Stop / Restart support for every run_logged()-driven step (prep,
# ligand prep, pocket detection, docking, complex build, MM/GBSA, ...) —
# i.e. everything that ISN'T GROMACS mdrun (mdrun has its own richer
# pause/resume-from-checkpoint machinery in MDRUN_REGISTRY above).
#
# These tools have no checkpoint format of their own, so "pause" isn't
# meaningful for them. What IS provided, uniformly, for every one of them:
#   - Stop:    kill the current subprocess right now.
#   - Restart: kill it if still running, delete that step's known output
#              file(s) so no stale/partial file lingers, then run the exact
#              same step again from scratch.
#
# Structure: { job_id: { "proc": Popen, "step": str, "started_at": float,
#                         "phase": "running|stop_requested" } }
PROC_REGISTRY: dict[str, dict] = {}
PROC_LOCK = threading.Lock()

# Rough total-units heuristics per step name, purely to render a progress
# bar for tools that don't print their own step-N-of-M progress. Where a
# tool DOES print real progress (Vina's 20-tick '*' bar, gmx_MMPBSA's frame
# counter), that's parsed live instead — see _PROGRESS_PARSERS below. This
# table is only the fallback: an expected-duration guess used to move an
# elapsed-time-based bar at a plausible pace, capped at 95% until the
# process actually exits, so it never falsely claims "100%" for work that's
# still running.
_STEP_EXPECTED_SECONDS = {
    "pdbfixer": 20,
    "pdb2pqr+propka": 30,
    "gmx pdb2gmx": 15,
    "gmx editconf": 5,
    "gmx solvate": 10,
    "gmx grompp (pre-genion)": 10,
    "gmx genion": 10,
    "fpocket (cavity detection)": 25,
    "obabel (receptor -> pdbqt)": 10,
    "obabel (ligand -> pdbqt)": 8,
    "obabel (best pose -> pdb)": 5,
    "vina": 60,
    "acpype": 45,
    "gmx_MMPBSA (binding free energy)": 180,
}

# Live-progress line parsers for tools that print their own incremental
# progress, keyed by a substring match against the step name. Each parser
# takes one output line and returns a 0-100 float (or None if that line
# carries no progress info). Checked in run_logged()'s per-line loop.
_VINA_TICK_RE = re.compile(r"\*")


def _parse_vina_progress(line: str) -> float | None:
    """AutoDock Vina prints a fixed 20-character '*' progress bar while
    searching, e.g. '****    ' filling in left-to-right — count '*' chars
    on the most recent such line to get an exact 0-100% for the search
    phase itself (poses/scoring afterward are fast and left under 100%)."""
    stripped = line.strip()
    if set(stripped) <= {"*"} and 0 < len(stripped) <= 20:
        return min(95.0, (len(stripped) / 20.0) * 100.0)
    return None


_MMPBSA_FRAME_RE = re.compile(r"[Ff]rame\s+(\d+)\s*(?:/|of)\s*(\d+)")


def _parse_mmpbsa_progress(line: str) -> float | None:
    """gmx_MMPBSA logs 'Frame X of N' (or 'Frame X/N') as it processes the
    trajectory — a direct, exact percent."""
    m = _MMPBSA_FRAME_RE.search(line)
    if m:
        try:
            cur, total = int(m.group(1)), int(m.group(2))
            if total > 0:
                return min(99.0, (cur / total) * 100.0)
        except (ValueError, ZeroDivisionError):
            return None
    return None


_PROGRESS_PARSERS = (
    ("vina", _parse_vina_progress),
    ("mmpbsa", _parse_mmpbsa_progress),
)


def _progress_parser_for(step: str):
    step_lower = step.lower()
    for key, parser in _PROGRESS_PARSERS:
        if key in step_lower:
            return parser
    return None


# Which files a given step produces, so Restart can delete them before
# re-running — otherwise a killed/failed run's partial output could be
# mistaken for a fresh, complete one by a later step. Deliberately listed
# per logical step name (matches the `step` string passed to run_logged),
# not per-route, since several routes/pipelines reuse the same step names.
_STEP_OUTPUT_FILES = {
    "pdbfixer": ["fixed.pdb"],
    "pdb2pqr+propka": ["protonated.pdb", "protonated.pqr"],
    "gmx pdb2gmx": ["processed.gro", "topol.top", "topol.top.bak",
                     "posre.itp", "protein_only_for_gmx.pdb"],
    "gmx editconf": ["boxed.gro"],
    "gmx solvate": ["solvated.gro", "topol.top.postsolvate"],
    "gmx grompp (pre-genion)": ["ions.tpr", "mdout.mdp"],
    "gmx genion": ["solvated_ions.gro"],
    "fpocket (cavity detection)": ["pocket_detect_input.pdb", "pocket_detect_input_out"],
    "obabel (receptor -> pdbqt)": ["receptor.pdbqt", "receptor_src_for_obabel.pdb"],
    "obabel (ligand -> pdbqt)": ["ligand.pdbqt"],
    "vina": ["docked_poses.pdbqt", "docking_scores.json"],
    "obabel (best pose -> pdb)": ["best_pose.pdb"],
    "acpype": ["ligand.acpype"],
    "gmx_MMPBSA (binding free energy)": ["FINAL_RESULTS_MMPBSA.dat", "gmx_MMPBSA.log", "COM.csv"],
}


def _stop_proc_for_job(job_id: str) -> bool:
    """Kills whatever subprocess is currently running for this job, if any
    (works for both the generic PROC_REGISTRY and, for symmetry, is safe to
    call even if the job's current step is actually an mdrun — mdrun has
    its own dedicated Stop path in /md/kill, but this generic one is a
    reasonable fallback too). Returns True if something was actually
    signaled."""
    with PROC_LOCK:
        entry = PROC_REGISTRY.get(job_id)
        if not entry:
            return False
        entry["phase"] = "stop_requested"
        proc = entry["proc"]
    try:
        if os.name == "nt":
            proc.terminate()
        else:
            os.killpg(os.getpgid(proc.pid), signal.SIGTERM)
    except (ProcessLookupError, PermissionError):
        pass
    return True


# --------------------------------------------------------------------------
# Serve the frontend from this same process (one URL for everything)
# --------------------------------------------------------------------------

@app.route("/")
def serve_frontend():
    return send_from_directory(str(FRONTEND_DIR), "index.html")


@app.route("/dependencies")
def serve_dependencies_page():
    """Standalone dependency download/retrieval page — deliberately kept
    separate from the main MD Studio single-page app, since installing
    (a slow, one-time, whole-environment operation) is a different kind
    of task from running simulations."""
    return send_from_directory(str(FRONTEND_DIR), "dependencies.html")


@app.route("/static/<path:filename>")
def serve_frontend_static(filename):
    return send_from_directory(str(FRONTEND_DIR / "static"), filename)


# --------------------------------------------------------------------------
# Settings — jobs/deps/checkpoint directories, editable from the UI
# --------------------------------------------------------------------------

@app.route("/api/settings", methods=["GET"])
def get_settings():
    return jsonify({
        "jobs_dir": str(JOBS_DIR),
        "deps_dir": str(DEPS_DIR),
        "deps_cache_dir": str(DEPS_CACHE_DIR),
        "deps_archive_dir": str(DEPS_ARCHIVE_DIR),
        "checkpoint_dir": str(CHECKPOINT_DIR) if CHECKPOINT_DIR else "",
        "md_output_dir": str(MD_OUTPUT_DIR) if MD_OUTPUT_DIR else "",
        "gpu_enabled": GPU_ENABLED,
        "defaults": DEFAULT_SETTINGS,
        "info": {
            "jobs_dir": _dir_info(JOBS_DIR),
            "deps_dir": _dir_info(DEPS_DIR),
            "deps_cache_dir": _dir_info(DEPS_CACHE_DIR),
            "deps_archive_dir": _dir_info(DEPS_ARCHIVE_DIR),
        },
    })


@app.route("/api/settings", methods=["POST"])
def update_settings():
    """Updates any of jobs_dir / deps_dir / deps_cache_dir / deps_archive_dir
    / checkpoint_dir / md_output_dir. Takes effect immediately for this
    running process (no restart needed — deps_cache_dir and deps_archive_dir
    in particular are read fresh on every install/archive call, not cached
    at startup) and is persisted to md_studio_settings.json so it survives
    the next restart too, permanently, without ever touching the notebook
    again. Any path that doesn't exist yet is created; a path that can't be
    created/written to is rejected with a clear error instead of silently
    failing later."""
    global JOBS_DIR, DEPS_DIR, DEPS_CACHE_DIR, DEPS_ARCHIVE_DIR, CHECKPOINT_DIR, MD_OUTPUT_DIR, GPU_ENABLED, SETTINGS, ERROR_LOG_FILE
    opts = request.get_json(force=True, silent=True) or {}

    new_jobs_dir = opts.get("jobs_dir", str(JOBS_DIR)).strip()
    new_deps_dir = opts.get("deps_dir", str(DEPS_DIR)).strip()
    new_deps_cache_dir = opts.get("deps_cache_dir", str(DEPS_CACHE_DIR)).strip()
    new_deps_archive_dir = opts.get("deps_archive_dir", str(DEPS_ARCHIVE_DIR)).strip()
    new_checkpoint_dir = opts.get("checkpoint_dir", str(CHECKPOINT_DIR) if CHECKPOINT_DIR else "").strip()
    new_md_output_dir = opts.get("md_output_dir", str(MD_OUTPUT_DIR) if MD_OUTPUT_DIR else "").strip()
    # bool(...) tolerates true/false, "true"/"false", 1/0, missing key, etc.
    # without raising, since this arrives as arbitrary client JSON.
    new_gpu_enabled = bool(opts.get("gpu_enabled", GPU_ENABLED))

    def _try_mkdir(p: Path, label: str):
        try:
            p.mkdir(parents=True, exist_ok=True)
            probe = p / ".md_studio_write_test"
            probe.write_text("ok")
            probe.unlink()
        except Exception as e:
            raise ValueError(f"{label} '{p}' is not usable: {e}")

    try:
        jobs_path = Path(new_jobs_dir)
        deps_path = Path(new_deps_dir)
        deps_cache_path = Path(new_deps_cache_dir)
        deps_archive_path = Path(new_deps_archive_dir)
        checkpoint_path_ = Path(new_checkpoint_dir) if new_checkpoint_dir else None
        md_output_path = Path(new_md_output_dir) if new_md_output_dir else None
        _try_mkdir(jobs_path, "jobs_dir")
        _try_mkdir(deps_path, "deps_dir")
        _try_mkdir(deps_cache_path, "deps_cache_dir")
        _try_mkdir(deps_archive_path, "deps_archive_dir")
        if checkpoint_path_:
            _try_mkdir(checkpoint_path_, "checkpoint_dir")
        if md_output_path:
            _try_mkdir(md_output_path, "md_output_dir")
    except ValueError as e:
        return jsonify({"error": str(e)}), 400

    JOBS_DIR = jobs_path
    DEPS_DIR = deps_path
    DEPS_CACHE_DIR = deps_cache_path
    DEPS_ARCHIVE_DIR = deps_archive_path
    CHECKPOINT_DIR = checkpoint_path_
    MD_OUTPUT_DIR = md_output_path
    GPU_ENABLED = new_gpu_enabled
    ERROR_LOG_FILE = _point_error_log_at(JOBS_DIR)

    SETTINGS = {
        "jobs_dir": str(JOBS_DIR),
        "deps_dir": str(DEPS_DIR),
        "deps_cache_dir": str(DEPS_CACHE_DIR),
        "deps_archive_dir": str(DEPS_ARCHIVE_DIR),
        "checkpoint_dir": str(CHECKPOINT_DIR) if CHECKPOINT_DIR else "",
        "md_output_dir": str(MD_OUTPUT_DIR) if MD_OUTPUT_DIR else "",
        "gpu_enabled": GPU_ENABLED,
    }
    save_settings(SETTINGS)
    log_error("settings", f"Settings updated: {SETTINGS}")
    note = ("Jobs created before this change stay where they were; existing jobs are not moved "
            "automatically. If you changed deps_dir, the currently-installed environment (if any) "
            "stays at the old location — use Check & Auto-Fix Dependencies on the Dependencies page "
            "to install into the new one (instant if a matching archive exists in deps_archive_dir).")
    return jsonify({**SETTINGS, "note": note})


@app.route("/api/settings/reset", methods=["POST"])
def reset_settings():
    """Restores every setting to its built-in default."""
    return _apply_default_settings()


def _apply_default_settings():
    global JOBS_DIR, DEPS_DIR, DEPS_CACHE_DIR, DEPS_ARCHIVE_DIR, CHECKPOINT_DIR, MD_OUTPUT_DIR, GPU_ENABLED, SETTINGS, ERROR_LOG_FILE
    JOBS_DIR = Path(DEFAULT_SETTINGS["jobs_dir"])
    DEPS_DIR = Path(DEFAULT_SETTINGS["deps_dir"])
    DEPS_CACHE_DIR = Path(DEFAULT_SETTINGS["deps_cache_dir"])
    DEPS_ARCHIVE_DIR = Path(DEFAULT_SETTINGS["deps_archive_dir"])
    CHECKPOINT_DIR = None
    MD_OUTPUT_DIR = Path(DEFAULT_SETTINGS["md_output_dir"]) if DEFAULT_SETTINGS.get("md_output_dir") else None
    GPU_ENABLED = bool(DEFAULT_SETTINGS.get("gpu_enabled", False))
    JOBS_DIR.mkdir(parents=True, exist_ok=True)
    DEPS_DIR.mkdir(parents=True, exist_ok=True)
    DEPS_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    DEPS_ARCHIVE_DIR.mkdir(parents=True, exist_ok=True)
    if MD_OUTPUT_DIR:
        MD_OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    ERROR_LOG_FILE = _point_error_log_at(JOBS_DIR)
    SETTINGS = {"jobs_dir": str(JOBS_DIR), "deps_dir": str(DEPS_DIR),
                "deps_cache_dir": str(DEPS_CACHE_DIR), "deps_archive_dir": str(DEPS_ARCHIVE_DIR),
                "checkpoint_dir": "", "md_output_dir": str(MD_OUTPUT_DIR) if MD_OUTPUT_DIR else "",
                "gpu_enabled": GPU_ENABLED}
    save_settings(SETTINGS)
    return jsonify(SETTINGS)


# --------------------------------------------------------------------------
# Dependency cache — check what's installed, and reuse a previously
# downloaded tool/conda environment from deps_dir instead of reinstalling.
#
# Every package MD Studio needs is installed one-at-a-time (not as one big
# `mamba create ... pkg1 pkg2 pkg3` call) specifically so that:
#   1. A partial/interrupted install can be detected and resumed package-
#      by-package instead of restarting the whole multi-GB install.
#   2. The install loop can be paused between packages and resumed later
#      (see /api/deps/install/pause and /api/deps/install/resume) — you
#      can't pause a single `conda create` mid-flight, but you can pause
#      *between* packages in a loop.
#   3. Each package can be version-checked individually against a pinned
#      minimum-known-good version, so "update if needed" only touches the
#      packages that are actually behind, not everything.
# --------------------------------------------------------------------------

REQUIRED_TOOLS = ["gmx", "pdbfixer", "pdb2pqr30", "obabel", "vina",
                  "antechamber", "parmchk2", "acpype", "gmx_MMPBSA"]
REQUIRED_PY_PACKAGES = [("rdkit", "rdkit"), ("MDAnalysis", "MDAnalysis"),
                         ("pandas", "pandas"), ("matplotlib", "matplotlib"),
                         ("numpy", "numpy")]
# Not required for the app to run — only gates the "Enumerate States"
# protonation-state step (Ligand & Pocket tab) and its automatic use inside
# Batch Screening. Missing this just means tautomer enumeration (RDKit-only)
# still works but protonation-state enumeration across a pH range doesn't.
OPTIONAL_PY_PACKAGES = [("dimorphite_dl", "dimorphite-dl")]

# --------------------------------------------------------------------------
# Pinned minimum-known-good versions. This is the "should this be updated"
# source of truth: a package already installed but below its pin is treated
# as needing an update, not just present/absent. Conda packages are checked
# via `<manager> list -p <env> <name>` (parsed for the installed version);
# pip-only packages (dimorphite-dl) are checked via `pip show`.
#
# Bump these deliberately when a newer version is verified to work with
# this app's GROMACS pipeline — this is the one place version policy lives,
# so /api/deps/status, /api/deps/install (fresh installs), and
# /api/deps/update (existing-env fixups) all stay in agreement.
# --------------------------------------------------------------------------
CONDA_PACKAGE_PINS = {
    "gromacs":     {"min_version": "2023.3", "channel_pkg": "gromacs"},
    "rdkit":       {"min_version": "2023.09", "channel_pkg": "rdkit"},
    "pdbfixer":    {"min_version": "1.9", "channel_pkg": "pdbfixer"},
    "pdb2pqr":     {"min_version": "3.6.1", "channel_pkg": "pdb2pqr"},
    "parmed":      {"min_version": "4.2.2", "channel_pkg": "parmed"},
    "mdanalysis":  {"min_version": "2.6.1", "channel_pkg": "mdanalysis"},
    "acpype":      {"min_version": "2023.9.7", "channel_pkg": "acpype"},
    "gmx_mmpbsa":  {"min_version": "1.6.1", "channel_pkg": "gmx_mmpbsa"},
    "vina":        {"min_version": "1.2.5", "channel_pkg": "vina"},
    "openbabel":   {"min_version": "3.1.1", "channel_pkg": "openbabel"},
    "ambertools":  {"min_version": "23.3", "channel_pkg": "ambertools"},
    "pandas":      {"min_version": "2.0", "channel_pkg": "pandas"},
    "matplotlib":  {"min_version": "3.7", "channel_pkg": "matplotlib"},
    "fpocket":     {"min_version": "4.0", "channel_pkg": "fpocket"},
}
# Order matters only for readability/log clarity — installed sequentially.
CONDA_PACKAGE_ORDER = ["gromacs", "rdkit", "pdbfixer", "pdb2pqr", "parmed",
                        "mdanalysis", "acpype", "gmx_mmpbsa", "vina",
                        "openbabel", "ambertools", "pandas", "matplotlib",
                        # fpocket is bioconda-only (not on PyPI/apt) and was
                        # missing from this auto-provisioning list even
                        # though README.md documents it as part of the
                        # standard install line — meaning a fresh
                        # environment built purely by the app's own
                        # installer never got it, and "Detect binding
                        # pockets" would fail with "not found on PATH" no
                        # matter what. Installing it here keeps the
                        # auto-installer and the documented manual install
                        # in sync.
                        "fpocket"]
PIP_PACKAGE_PINS = {
    "dimorphite-dl": {"min_version": "1.2.4", "import_name": "dimorphite_dl", "optional": True},
}


def _parse_version(v: str):
    """Loose version tuple parser: '2023.3.1' -> (2023, 3, 1). Non-numeric
    trailing segments (e.g. '3.7.0rc1') are truncated at the first
    non-numeric chunk so comparisons don't crash on odd version strings."""
    parts = []
    for chunk in re.split(r"[.\-+]", str(v)):
        m = re.match(r"^\d+", chunk)
        if not m:
            break
        parts.append(int(m.group(0)))
    return tuple(parts) if parts else (0,)


def _version_at_least(installed: str | None, minimum: str) -> bool:
    if not installed:
        return False
    try:
        return _parse_version(installed) >= _parse_version(minimum)
    except Exception:
        return True  # unparsable version string — don't block on it


def _conda_installed_version(manager: str, env_dir: Path, channel_pkg: str) -> str | None:
    """Returns the installed version string of a package in env_dir, or None
    if it isn't installed there at all. Uses `<manager> list` rather than
    trying to import/shell out to the tool itself, since several of these
    (gromacs, ambertools, openbabel) aren't single importable Python
    modules."""
    if not env_dir.exists():
        return None
    try:
        result = subprocess.run(
            [manager, "list", "-p", str(env_dir), channel_pkg, "--json"],
            capture_output=True, text=True, timeout=60,
        )
        if result.returncode != 0 or not result.stdout.strip():
            return None
        data = json.loads(result.stdout)
        for entry in data:
            if entry.get("name", "").lower() == channel_pkg.lower():
                return entry.get("version")
    except Exception:
        return None
    return None


def _pip_installed_version(env_dir: Path, pip_name: str) -> str | None:
    pip_bin = env_dir / "bin" / "pip"
    if not pip_bin.exists():
        return None
    try:
        result = subprocess.run([str(pip_bin), "show", pip_name],
                                 capture_output=True, text=True, timeout=30)
        if result.returncode != 0:
            return None
        for line in result.stdout.splitlines():
            if line.lower().startswith("version:"):
                return line.split(":", 1)[1].strip()
    except Exception:
        return None
    return None


def _deps_plan(env_dir: Path) -> dict:
    """Computes what needs to happen to bring env_dir fully up to date:
    which pinned packages are missing entirely, and which are installed
    but below their pinned minimum version (i.e. need an update, not a
    fresh install). This is the single source of truth used by
    /api/deps/status (to report it), /api/deps/install (to only fetch
    what's actually missing/stale, so a rerun after an interruption
    doesn't redownload packages already satisfied), and /api/deps/update
    (to run against an existing env without touching packages already
    current)."""
    manager = shutil.which("mamba") or shutil.which("conda")
    missing, outdated, current = [], [], []
    for name in CONDA_PACKAGE_ORDER:
        pin = CONDA_PACKAGE_PINS[name]
        installed = _conda_installed_version(manager, env_dir, pin["channel_pkg"]) if manager else None
        if installed is None:
            missing.append({"name": name, "reason": "not installed"})
        elif not _version_at_least(installed, pin["min_version"]):
            outdated.append({"name": name, "installed": installed, "min_version": pin["min_version"]})
        else:
            current.append({"name": name, "installed": installed})
    pip_missing, pip_outdated, pip_current = [], [], []
    for pip_name, pin in PIP_PACKAGE_PINS.items():
        installed = _pip_installed_version(env_dir, pip_name)
        if installed is None:
            pip_missing.append({"name": pip_name, "reason": "not installed"})
        elif not _version_at_least(installed, pin["min_version"]):
            pip_outdated.append({"name": pip_name, "installed": installed, "min_version": pin["min_version"]})
        else:
            pip_current.append({"name": pip_name, "installed": installed})
    return {
        "manager_found": manager is not None,
        "manager": manager,
        "conda": {"missing": missing, "outdated": outdated, "current": current},
        "pip": {"missing": pip_missing, "outdated": pip_outdated, "current": pip_current},
        "needs_action": bool(missing or outdated or pip_missing or pip_outdated),
    }


@app.route("/api/deps/status", methods=["GET"])
def deps_status():
    """What's currently importable/on PATH, plus whether deps_dir already
    has a reusable environment cached (so the UI can tell you 'nothing to
    install — click Activate' instead of walking through a fresh install),
    plus a package-by-package plan of exactly what's missing or outdated
    relative to the pinned known-good versions."""
    tool_status = {t: (shutil.which(t) is not None) for t in REQUIRED_TOOLS}
    py_status = {name: (ensure_pyimport(mod, name) is None) for mod, name in REQUIRED_PY_PACKAGES}
    optional_py_status = {name: (ensure_pyimport(mod, name) is None) for mod, name in OPTIONAL_PY_PACKAGES}
    env_bin = DEPS_DIR / "condaenv" / "bin"
    env_dir = DEPS_DIR / "condaenv"
    plan = _deps_plan(env_dir)
    return jsonify({
        "deps_dir": str(DEPS_DIR),
        "tools": tool_status,
        "python_packages": py_status,
        "optional_python_packages": optional_py_status,
        "all_tools_ready": all(tool_status.values()),
        "all_packages_ready": all(py_status.values()),
        "cached_env_found": env_bin.exists(),
        "cached_env_path": str(DEPS_DIR / "condaenv"),
        "cached_env_active": str(env_bin) in os.environ.get("PATH", "").split(os.pathsep),
        "plan": plan,
    })


def _deps_activate_env() -> dict:
    """Activates a previously-installed conda-style environment at
    deps_dir/condaenv onto this running process, without reinstalling
    anything. Safe to call any time — a no-op (activated: False) if
    deps_dir has nothing cached yet.

    Just prepending bin/ onto PATH (the old behavior) is not enough to make
    a conda environment actually work: compiled tools like gmx/vina/obabel/
    antechamber are dynamically linked against libraries that live in the
    env's own lib/ directory, not the system's default library search path,
    so they fail at run time with 'error while loading shared libraries'
    even though `which gmx` finds the binary. AmberTools (antechamber/
    parmchk2, used for GAFF2 ligand parameterization) additionally needs
    AMBERHOME set to find its own data/parameter files — without it,
    antechamber/parmchk2 can silently fail to find GAFF2 parameter data.
    So this sets, in order: PATH, LD_LIBRARY_PATH, AMBERHOME, CONDA_PREFIX,
    and PYTHONPATH/sys.path — mirroring what `conda activate` itself does
    for this one process, since we can't just shell out to `conda activate`
    from inside an already-running Python process.

    This is the single source of truth for activation: it's called from
    the manual /api/deps/activate route, and automatically after archive
    restore, after install/update finishes, from deps_ensure's no-op
    branch, and once at backend startup — so nothing landing a working
    env on disk ever leaves it un-activated on the live process."""
    env_dir = DEPS_DIR / "condaenv"
    bin_dir = env_dir / "bin"
    lib_dir = env_dir / "lib"
    if not bin_dir.exists():
        return {"activated": False,
                "error": f"No cached environment found at {bin_dir}."}

    if str(bin_dir) not in os.environ.get("PATH", "").split(os.pathsep):
        os.environ["PATH"] = f"{bin_dir}{os.pathsep}" + os.environ.get("PATH", "")

    ld_prepended = None
    if lib_dir.exists():
        existing_ld = os.environ.get("LD_LIBRARY_PATH", "")
        if str(lib_dir) not in existing_ld.split(os.pathsep):
            os.environ["LD_LIBRARY_PATH"] = f"{lib_dir}{os.pathsep}{existing_ld}" if existing_ld else str(lib_dir)
        ld_prepended = str(lib_dir)

    amberhome_set = None
    if (env_dir / "dat" / "leap").exists() or (env_dir / "AmberTools").exists():
        os.environ["AMBERHOME"] = str(env_dir)
        amberhome_set = str(env_dir)

    os.environ["CONDA_PREFIX"] = str(env_dir)

    added_site_packages = None
    for site_packages in sorted(env_dir.glob("lib/python3.*/site-packages")):
        sp = str(site_packages)
        if sp not in sys.path:
            sys.path.insert(0, sp)
        existing_pp = os.environ.get("PYTHONPATH", "")
        if sp not in existing_pp.split(os.pathsep):
            os.environ["PYTHONPATH"] = f"{sp}{os.pathsep}{existing_pp}" if existing_pp else sp
        added_site_packages = sp

    return {
        "activated": True,
        "path_prepended": str(bin_dir),
        "ld_library_path_prepended": ld_prepended,
        "amberhome_set": amberhome_set,
        "site_packages": added_site_packages,
        "note": "Activated for this running backend process. Tools spawned as subprocesses "
                "(gmx, vina, obabel, antechamber, acpype, ...) inherit this environment; "
                "Python packages (rdkit, MDAnalysis, ...) are importable immediately, "
                "no restart needed.",
    }


@app.route("/api/deps/activate", methods=["POST"])
def deps_activate():
    """HTTP wrapper around _deps_activate_env() for the manual 'Retrieve /
    Activate' button on the Dependencies page. See _deps_activate_env for
    the actual logic — this route is no longer the only way activation
    happens (see that function's docstring)."""
    result = _deps_activate_env()
    if not result.get("activated"):
        return jsonify({"error": result.get("error", "activation failed") +
                         " Install dependencies into deps_dir first (see README), "
                         "or point deps_dir at a folder that already has one."}), 404
    return jsonify(result)


# Background dependency-install log/state, separate from JOB_STATE (this
# isn't a job — it's a one-time-per-environment setup step used by the
# standalone Dependencies page). "phase" drives pause/resume:
#   idle -> installing -> (pause_requested -> paused -> installing)* -> done|error|cancelled
DEPS_STATE = {
    "log": [],
    "status": "idle",          # idle|installing|paused|done|error|cancelled
    "phase": "idle",           # mirrors status, kept separate so a pause request
                                # mid-package-download can be observed before the
                                # current package finishes
    "mode": None,               # "install" (fresh/missing packages) or "update" (outdated only)
    "current_package": None,
    "completed": [],            # package names finished this run
    "remaining": [],            # package names not yet attempted this run
    "total": 0,
    # Real download-progress fields (see _deps_download_watcher below).
    # download_bytes_total comes from a live mamba/conda dry-run solve
    # (_deps_estimate_download_size), not a guess. download_bytes_done is
    # measured from actual bytes landing in DEPS_CACHE_DIR, not parsed from
    # any tool's terminal output, so it stays accurate across mamba/conda
    # versions with different progress-bar formats.
    "download_bytes_total": None,
    "download_bytes_done": 0,
    "download_progress_pct": None,   # None until a total is known (else shows an indeterminate bar)
}
DEPS_LOCK = threading.Lock()
DEPS_PAUSE_EVENT = threading.Event()  # set = not paused, allowed to proceed to next package
DEPS_PAUSE_EVENT.set()
DEPS_CANCEL_EVENT = threading.Event()
DEPS_CURRENT_PROC = {"proc": None}  # currently running package-install subprocess, for cancel
DEPS_DOWNLOAD_WATCH_STOP = threading.Event()  # signals the byte-progress watcher thread to stop


def _deps_log(line: str):
    with DEPS_LOCK:
        DEPS_STATE["log"].append(line)


# Python is pinned explicitly at env-creation time instead of letting the
# first package that happens to need it (usually rdkit) pull in whatever's
# newest. Installing one package per `mamba` call means Python only gets
# chosen once, on that very first call — if it's left unconstrained, mamba
# grabs the latest available (currently 3.14), auto-pins it, and every
# later package inherits that pin. openbabel's conda-forge builds only go
# up to Python 3.12, and acpype depends on openbabel, so an unpinned first
# install silently paints the whole env into a corner by package 7 of 13.
# 3.11 is comfortably within every package in this stack's supported range.
PINNED_PYTHON = "3.11"


def _deps_estimate_download_size(manager: str, env_dir: Path, conda_targets: list[str]) -> dict:
    """Computes the REAL total download size for conda_targets by asking
    mamba/conda to solve the environment with --dry-run --json — this hits
    the live conda-forge/bioconda package index (the same index the real
    install would use) and returns the actual resolved package set
    (including transitive dependencies pulled in that aren't in
    CONDA_PACKAGE_PINS at all — shared libs, Qt, CUDA runtime if GPU
    packages are involved, etc.), not a guess. This is deliberately NOT a
    hardcoded/scraped number: exact sizes shift with every new package
    release, and differ by platform/already-installed-package overlap, so
    a static table would drift out of date immediately. A dry-run costs a
    few seconds (index metadata only, no package data downloaded) and is
    the same mechanism `conda install --dry-run` itself exposes.

    Returns {"total_bytes": int, "packages": [{"name","version","size_bytes"}, ...],
    "estimated": bool} — 'estimated' is False when we got a real solve, True
    if we had to fall back to a rough total-only guess because JSON parsing
    failed (different mamba/conda versions have shipped slightly different
    --json schemas over the years, so this is defensive by design)."""
    if not conda_targets:
        return {"total_bytes": 0, "packages": [], "estimated": False}

    # Dry-run against a throwaway prefix path (never actually created —
    # --dry-run never touches disk) rather than env_dir itself, so this is
    # safe to call even while an env already exists there.
    cmd = (f"{manager} create --dry-run --json -p {env_dir} -c conda-forge -c bioconda "
           f"--strict-channel-priority {' '.join(conda_targets)} \"python={PINNED_PYTHON}\"")
    try:
        result = subprocess.run(cmd, shell=True, capture_output=True, text=True,
                                 env=_deps_subprocess_env(), timeout=120)
    except subprocess.TimeoutExpired:
        return {"total_bytes": None, "packages": [], "estimated": True,
                "error": "Size check timed out (network or channel index slow) — proceeding without a size estimate."}

    # mamba/conda's --json dry-run output is a single JSON object printed to
    # stdout, but earlier lines (channel index download progress, deprecation
    # notices) sometimes leak onto stdout too depending on version — so find
    # the JSON object rather than assuming stdout is pure JSON.
    raw = result.stdout.strip()
    json_start = raw.find("{")
    if json_start == -1:
        return {"total_bytes": None, "packages": [], "estimated": True,
                "error": "Could not read a size estimate from mamba/conda — proceeding without one."}
    try:
        data = json.loads(raw[json_start:])
    except json.JSONDecodeError:
        return {"total_bytes": None, "packages": [], "estimated": True,
                "error": "Could not parse the size estimate from mamba/conda — proceeding without one."}

    # Two schemas seen in the wild: classic conda's actions.LINK (list of
    # dicts with 'size'/'dist_name'), and newer mamba/conda-libmamba-solver
    # output using actions.FETCH. Check both; skip whichever isn't present.
    packages = []
    total = 0
    actions = data.get("actions", {})
    for key in ("FETCH", "LINK"):
        for pkg in actions.get(key, []) or []:
            size = pkg.get("size") or pkg.get("size_bytes")
            name = pkg.get("name") or pkg.get("dist_name", "").rsplit("-", 2)[0]
            version = pkg.get("version", "")
            if size:
                packages.append({"name": name, "version": version, "size_bytes": size})
                total += size
        if packages:
            break  # got a usable list from the first schema that matched — don't double-count both

    if not packages:
        return {"total_bytes": None, "packages": [], "estimated": True,
                "error": "mamba/conda didn't report package sizes in its dry-run output — proceeding without a size estimate."}

    packages.sort(key=lambda p: p["size_bytes"], reverse=True)
    return {"total_bytes": total, "packages": packages, "estimated": False}


def _deps_download_watcher(total_bytes: int | None, start_time: float):
    """Background thread: measures REAL download progress by watching bytes
    actually written into DEPS_CACHE_DIR since this install run started —
    not by parsing mamba/conda's terminal progress bar, which has changed
    format across versions and is fragile to rely on. Only counts files
    modified after start_time, so pre-existing cached packages from earlier
    installs (which legitimately live in the same cache dir) don't get
    counted as part of THIS run's download.

    Runs until DEPS_DOWNLOAD_WATCH_STOP is set (by _deps_worker when the
    whole run ends — done, error, or cancelled) or the process is torn
    down. Deliberately tolerant of files disappearing mid-scan (a package's
    tarball can be renamed/moved by conda right as this thread is walking
    the directory) — a vanished file just contributes 0 for that poll."""
    while not DEPS_DOWNLOAD_WATCH_STOP.is_set():
        done = 0
        try:
            for root, _dirs, files in os.walk(DEPS_CACHE_DIR):
                for fname in files:
                    fpath = os.path.join(root, fname)
                    try:
                        st = os.stat(fpath)
                    except OSError:
                        continue
                    if st.st_mtime >= start_time:
                        done += st.st_size
        except OSError:
            pass  # cache dir briefly unreadable (e.g. being created) — skip this poll

        with DEPS_LOCK:
            DEPS_STATE["download_bytes_done"] = done
            if total_bytes:
                DEPS_STATE["download_progress_pct"] = min(99.0, (done / total_bytes) * 100.0)
            else:
                DEPS_STATE["download_progress_pct"] = None  # unknown total — UI shows an indeterminate bar

        DEPS_DOWNLOAD_WATCH_STOP.wait(timeout=1.5)


def _deps_subprocess_env() -> dict:
    """Env dict for every mamba/conda/pip call this module spawns. Reads
    DEPS_CACHE_DIR fresh (a global, editable live via Settings) rather than
    something baked in at process start — so pointing the package-download
    cache at a Drive folder from the Settings UI takes effect on the very
    next install call, no backend restart required. This is what makes a
    from-scratch package download a one-time cost: once a package tarball
    is cached here, every future `create`/`install`, in any deps_dir, on any
    future runtime, reuses it straight from disk instead of the network."""
    env = os.environ.copy()
    env["CONDA_PKGS_DIRS"] = str(DEPS_CACHE_DIR)
    return env


def _deps_run_one_package(manager: str, env_dir: Path, channel_pkg: str, is_first: bool) -> int:
    """Installs/updates a single conda-forge/bioconda package into env_dir.
    `is_first` uses `create` (env may not exist yet); every subsequent
    package uses `install` into the now-existing env — this is what makes
    the process resumable one package at a time instead of one atomic
    multi-package transaction."""
    verb = "create" if is_first and not env_dir.exists() else "install"
    py_constraint = f' "python={PINNED_PYTHON}"' if verb == "create" else ""
    cmd = (f"{manager} {verb} -y -p {env_dir} -c conda-forge -c bioconda "
           f"--strict-channel-priority {channel_pkg}{py_constraint}")
    _deps_log(f"$ CONDA_PKGS_DIRS={DEPS_CACHE_DIR} {cmd}")
    proc = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, text=True, bufsize=1,
                             env=_deps_subprocess_env())
    DEPS_CURRENT_PROC["proc"] = proc
    try:
        for line in proc.stdout:
            _deps_log(line.rstrip("\n"))
        proc.wait()
    finally:
        DEPS_CURRENT_PROC["proc"] = None

    # Lock Python at the version just created so later one-at-a-time
    # `install` calls in this same env can't have their resolver quietly
    # bump it (which is exactly how the env ended up on 3.14 before).
    if verb == "create" and proc.returncode == 0:
        conda_meta = env_dir / "conda-meta"
        conda_meta.mkdir(parents=True, exist_ok=True)
        (conda_meta / "pinned").write_text(f"python {PINNED_PYTHON}.*\n")
        _deps_log(f"Pinned python={PINNED_PYTHON} for the rest of this environment's installs.")

    return proc.returncode


def _deps_run_pip_package(env_dir: Path, pip_name: str) -> int:
    pip_bin = env_dir / "bin" / "pip"
    cmd = f"{pip_bin} install --upgrade {pip_name}"
    _deps_log(f"$ {cmd}")
    proc = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, text=True, bufsize=1,
                             env=_deps_subprocess_env())
    DEPS_CURRENT_PROC["proc"] = proc
    try:
        for line in proc.stdout:
            _deps_log(line.rstrip("\n"))
        proc.wait()
    finally:
        DEPS_CURRENT_PROC["proc"] = None
    return proc.returncode


def _deps_worker(env_dir: Path, manager: str, conda_targets: list[str], pip_targets: list[str], mode: str):
    """Runs down conda_targets (channel package names) then pip_targets
    (pip package names) one at a time, checking the pause/cancel events
    between every single package so a pause takes effect at the next
    package boundary (not mid-download of the current one — a `conda`/
    `mamba` subprocess can't be safely paused mid-transaction without
    risking a corrupt partial package install) and a cancel takes effect
    immediately by killing the in-flight subprocess."""
    all_targets = [("conda", p) for p in conda_targets] + [("pip", p) for p in pip_targets]
    with DEPS_LOCK:
        DEPS_STATE["remaining"] = [p for _, p in all_targets]
        DEPS_STATE["completed"] = []
        DEPS_STATE["total"] = len(all_targets)
        DEPS_STATE["download_bytes_done"] = 0
        DEPS_STATE["download_bytes_total"] = None
        DEPS_STATE["download_progress_pct"] = None

    # Real byte-progress: get an actual total from a live dry-run solve (see
    # _deps_estimate_download_size), then start a background watcher that
    # measures real bytes landing in DEPS_CACHE_DIR against that total for
    # the rest of this run. pip_targets (just dimorphite-dl) aren't sized —
    # negligible next to the conda stack, not worth a second estimate call.
    download_watch_thread = None
    if conda_targets:
        _deps_log("Checking real download size against conda-forge/bioconda before starting...")
        estimate = _deps_estimate_download_size(manager, env_dir, conda_targets)
        if estimate.get("total_bytes"):
            with DEPS_LOCK:
                DEPS_STATE["download_bytes_total"] = estimate["total_bytes"]
            gb = estimate["total_bytes"] / (1024 ** 3)
            _deps_log(f"Total download for this run: ~{gb:.2f} GB across "
                      f"{len(estimate['packages'])} package(s) (including dependencies).")
        else:
            _deps_log(f"NOTE: couldn't get an exact size estimate "
                      f"({estimate.get('error', 'unknown reason')}) — progress bar will be "
                      f"indeterminate instead of percentage-based.")
        DEPS_DOWNLOAD_WATCH_STOP.clear()
        download_watch_thread = threading.Thread(
            target=_deps_download_watcher,
            args=(estimate.get("total_bytes"), time.time()),
            daemon=True,
        )
        download_watch_thread.start()

    try:
        for i, (kind, pkg_name) in enumerate(all_targets):
            # Block here if paused; wake immediately on resume or cancel.
            while not DEPS_PAUSE_EVENT.is_set():
                with DEPS_LOCK:
                    DEPS_STATE["status"] = "paused"
                    DEPS_STATE["phase"] = "paused"
                if DEPS_CANCEL_EVENT.is_set():
                    break
                DEPS_PAUSE_EVENT.wait(timeout=0.5)

            if DEPS_CANCEL_EVENT.is_set():
                _deps_log(f"\nCancelled before {pkg_name} — {len(DEPS_STATE['completed'])} of "
                          f"{len(all_targets)} package(s) already installed are kept, not undone.")
                with DEPS_LOCK:
                    DEPS_STATE["status"] = "cancelled"
                    DEPS_STATE["phase"] = "cancelled"
                    DEPS_STATE["current_package"] = None
                return

            with DEPS_LOCK:
                DEPS_STATE["status"] = "installing"
                DEPS_STATE["phase"] = "installing"
                DEPS_STATE["current_package"] = pkg_name

            _deps_log(f"\n--- [{i + 1}/{len(all_targets)}] {pkg_name} "
                      f"({'update' if mode == 'update' else 'install'}) ---")
            try:
                rc = (_deps_run_one_package(manager, env_dir, pkg_name, is_first=(i == 0))
                      if kind == "conda" else _deps_run_pip_package(env_dir, pkg_name))
            except Exception as e:
                _deps_log(f"ERROR running {pkg_name}: {e}")
                rc = 1

            # A cancel request that landed while this package's subprocess
            # was in flight terminates it (see /api/deps/install/cancel),
            # which shows up here as a non-zero/negative-signal returncode.
            # That's an intentional stop, not a failure — report it as
            # cancelled rather than error so the UI doesn't say "install
            # failed" for something the user asked to stop.
            if DEPS_CANCEL_EVENT.is_set():
                _deps_log(f"\nCancelled during {pkg_name} — {len(DEPS_STATE['completed'])} of "
                          f"{len(all_targets)} package(s) already installed are kept, not undone.")
                with DEPS_LOCK:
                    DEPS_STATE["status"] = "cancelled"
                    DEPS_STATE["phase"] = "cancelled"
                    DEPS_STATE["current_package"] = None
                return

            if rc == 0:
                _deps_log(f"{pkg_name} OK.")
                with DEPS_LOCK:
                    DEPS_STATE["completed"].append(pkg_name)
                    DEPS_STATE["remaining"] = [p for _, p in all_targets[i + 1:]]
            else:
                if kind == "pip" and PIP_PACKAGE_PINS.get(pkg_name, {}).get("optional"):
                    _deps_log(f"NOTE: {pkg_name} failed but is optional — continuing "
                              f"(only gates protonation-state enumeration).")
                    with DEPS_LOCK:
                        DEPS_STATE["remaining"] = [p for _, p in all_targets[i + 1:]]
                    continue
                tail = "\n".join(DEPS_STATE["log"][-40:])
                log_error("deps", f"{pkg_name} exited {rc}\n{tail}")
                with DEPS_LOCK:
                    DEPS_STATE["status"] = "error"
                    DEPS_STATE["phase"] = "error"
                    DEPS_STATE["current_package"] = None
                _deps_log(f"\nStopped: {pkg_name} failed (exit {rc}). Already-installed packages "
                          f"are kept — fixing this package and clicking Install/Update again will "
                          f"resume from here instead of starting over.")
                return

        with DEPS_LOCK:
            DEPS_STATE["status"] = "done"
            DEPS_STATE["phase"] = "done"
            DEPS_STATE["current_package"] = None
        _deps_log(f"\nDone. {len(all_targets)} package(s) up to date in {env_dir}.")

        activation = _deps_activate_env()
        if activation.get("activated"):
            _deps_log("Activated the finished environment on this backend process — ready to run jobs now.")
        else:
            _deps_log("NOTE: install finished, but auto-activation failed — click Retrieve / Activate "
                      "on the Dependencies page before running a job.")

        # Auto-archive: pack the now-finished env to deps_archive_dir so a
        # *future* fresh runtime (deps_dir empty again) can restore it in
        # under a minute instead of running this whole install again. This
        # is the actual permanent fix for "I have to redownload every
        # session" — deps_dir itself can never survive a Colab restart
        # (local disk, required for exec permissions), but this archive,
        # sitting on Drive, does.
        try:
            _deps_save_archive(env_dir)
        except Exception as e:
            _deps_log(f"NOTE: environment finished but archiving to {DEPS_ARCHIVE_DIR} failed "
                      f"({e}) — everything still works this session, it just won't fast-restore "
                      f"next time. You can retry from the Dependencies page (Save Archive Now).")
            log_error("deps", f"auto-archive failed: {e}\n{traceback.format_exc()}")
    except Exception as e:
        with DEPS_LOCK:
            DEPS_STATE["status"] = "error"
            DEPS_STATE["phase"] = "error"
        _deps_log(f"ERROR: {e}")
        log_error("deps", f"install worker failed: {e}\n{traceback.format_exc()}")
    finally:
        # Always stop the byte-progress watcher, regardless of which exit
        # path was taken above (done, error, cancelled, or an unexpected
        # exception) — otherwise it would keep polling DEPS_CACHE_DIR
        # forever in the background after this run has already ended.
        DEPS_DOWNLOAD_WATCH_STOP.set()
        if download_watch_thread is not None:
            download_watch_thread.join(timeout=3)


# --------------------------------------------------------------------------
# Environment archive — a single tar.gz of the *whole finished* deps_dir
# environment, stored in deps_archive_dir (put that on Drive). Restoring is
# a plain extraction to the exact same path the archive was made from, so
# there's no path-rewriting step needed (unlike conda-pack) — every
# absolute path baked into binaries/shebangs/RPATHs already matches, as
# long as deps_dir hasn't changed since the archive was made. A small
# metadata file records exactly which deps_dir the archive belongs to, so
# a restore attempt after deps_dir was edited in Settings is refused with a
# clear explanation instead of silently producing a broken environment.
# --------------------------------------------------------------------------
ARCHIVE_FILENAME = "condaenv.tar.gz"
ARCHIVE_META_FILENAME = "condaenv.archive.json"


def _archive_paths() -> tuple[Path, Path]:
    return DEPS_ARCHIVE_DIR / ARCHIVE_FILENAME, DEPS_ARCHIVE_DIR / ARCHIVE_META_FILENAME


def _deps_save_archive(env_dir: Path) -> dict:
    """Tars env_dir (deps_dir/condaenv) into deps_archive_dir. Writes to a
    temp file first and renames on success, so a failed/interrupted archive
    attempt never leaves a corrupt tarball behind for a later restore to
    trust."""
    if not env_dir.exists():
        raise RuntimeError(f"{env_dir} does not exist — nothing to archive")
    DEPS_ARCHIVE_DIR.mkdir(parents=True, exist_ok=True)
    archive_path, meta_path = _archive_paths()
    # NOTE: archive_path.with_suffix(".tar.gz.tmp") is a bug — Path.with_suffix()
    # only replaces the *last* suffix, so "condaenv.tar.gz" (whose last suffix
    # is ".gz") becomes "condaenv.tar.tar.gz.tmp", not "condaenv.tar.gz.tmp".
    # tarfile then happily writes to that double-".tar" name, but the final
    # tmp_path.replace(archive_path) below can fail to find it (seen in
    # practice as a FileNotFoundError on the .replace() call, especially over
    # a synced/FUSE-mounted Drive folder where the mismatched name trips up
    # directory-listing caching). Appending ".tmp" to the *whole* filename
    # instead avoids the mangled name entirely.
    tmp_path = archive_path.with_name(archive_path.name + ".tmp")

    _deps_log(f"\nArchiving {env_dir} -> {archive_path} (so a future session can restore instantly "
              f"instead of reinstalling) ...")
    t0 = time.time()
    import tarfile
    with tarfile.open(tmp_path, "w:gz") as tar:
        tar.add(str(env_dir), arcname="condaenv")
    tmp_path.replace(archive_path)

    size_gb = round(archive_path.stat().st_size / (1024 ** 3), 2)
    meta = {
        "env_prefix": str(env_dir),
        "created": time.time(),
        "size_bytes": archive_path.stat().st_size,
        "packages": sorted(set(CONDA_PACKAGE_ORDER)),
    }
    meta_path.write_text(json.dumps(meta, indent=2))
    _deps_log(f"Archived in {human_duration(time.time() - t0)} ({size_gb} GB) -> {archive_path}. "
              f"Future sessions with an empty deps_dir will restore from this instead of reinstalling.")
    return meta


def _deps_archive_status() -> dict:
    archive_path, meta_path = _archive_paths()
    env_dir = DEPS_DIR / "condaenv"
    if not archive_path.exists() or not meta_path.exists():
        return {"exists": False, "env_dir": str(env_dir)}
    try:
        meta = json.loads(meta_path.read_text())
    except Exception:
        return {"exists": False, "env_dir": str(env_dir), "note": "archive metadata unreadable"}
    matches_current_deps_dir = meta.get("env_prefix") == str(env_dir)
    return {
        "exists": True,
        "path": str(archive_path),
        "size_gb": round(meta.get("size_bytes", archive_path.stat().st_size) / (1024 ** 3), 2),
        "created": meta.get("created"),
        "archived_env_prefix": meta.get("env_prefix"),
        "env_dir": str(env_dir),
        "matches_current_deps_dir": matches_current_deps_dir,
        "local_env_already_present": env_dir.exists(),
    }


def _deps_restore_archive() -> dict:
    """Extracts the archive straight into deps_dir. Refuses (clear error,
    not a silent bad extract) if deps_dir has been changed since the
    archive was made, or if deps_dir already has something in it — restore
    is only for the 'fresh runtime, empty deps_dir' case; use Install/
    Update for everything else."""
    status = _deps_archive_status()
    if not status["exists"]:
        raise RuntimeError(f"No archive found at {DEPS_ARCHIVE_DIR} — nothing to restore.")
    if not status["matches_current_deps_dir"]:
        raise RuntimeError(
            f"This archive was made for deps_dir={status['archived_env_prefix']}, but deps_dir is "
            f"currently {status['env_dir']}. Change deps_dir back in Settings to restore this "
            f"archive, or just run Install/Update to build a fresh environment (and a fresh "
            f"archive) at the current deps_dir instead."
        )
    env_dir = DEPS_DIR / "condaenv"
    if env_dir.exists() and any(env_dir.iterdir()):
        raise RuntimeError(f"{env_dir} already has files in it — restore only runs against an "
                            f"empty deps_dir (the normal 'fresh Colab runtime' case).")

    archive_path, _ = _archive_paths()
    DEPS_DIR.mkdir(parents=True, exist_ok=True)
    _deps_log(f"\nRestoring environment from {archive_path} -> {DEPS_DIR} ...")
    t0 = time.time()
    import tarfile
    with tarfile.open(archive_path, "r:gz") as tar:
        tar.extractall(str(DEPS_DIR))
    _deps_log(f"Restored in {human_duration(time.time() - t0)} — no download, no reinstall.")

    # Re-set exec bits explicitly; extracting to local disk should already
    # preserve them from the tarball, but this is a cheap, harmless
    # guarantee against any archiver/OS edge case silently dropping them.
    bin_dir = env_dir / "bin"
    if bin_dir.exists():
        for f in bin_dir.iterdir():
            try:
                if f.is_file():
                    f.chmod(f.stat().st_mode | 0o111)
            except Exception:
                pass

    gmx = env_dir / "bin" / "gmx"
    verified = gmx.exists()
    if verified:
        try:
            subprocess.run([str(gmx), "--version"], capture_output=True, text=True, timeout=30)
        except Exception:
            verified = False
    _deps_log("Verified gmx runs from the restored environment." if verified else
              "NOTE: restored, but couldn't verify gmx runs — check the Dependencies status page.")

    activation = _deps_activate_env()
    if activation.get("activated"):
        _deps_log("Activated the restored environment on this backend process "
                  "(PATH/LD_LIBRARY_PATH/AMBERHOME set) — ready to run jobs now.")
    else:
        _deps_log("NOTE: restored, but auto-activation failed — click Retrieve / Activate "
                  "on the Dependencies page before running a job.")
    return {"restored": True, "env_dir": str(env_dir), "verified": verified,
            "activated": activation.get("activated", False)}


@app.route("/api/deps/archive/status", methods=["GET"])
def deps_archive_status_route():
    return jsonify(_deps_archive_status())


@app.route("/api/deps/archive/save", methods=["POST"])
def deps_archive_save_route():
    """Packs the currently-installed deps_dir/condaenv into deps_archive_dir
    right now, on demand — normally this happens automatically once an
    install/update finishes, but this lets you (re)trigger it manually, e.g.
    after moving deps_archive_dir to a new Drive folder."""
    env_dir = DEPS_DIR / "condaenv"
    if not env_dir.exists():
        return jsonify({"error": f"Nothing installed at {env_dir} yet — run Install first."}), 400
    try:
        meta = _deps_save_archive(env_dir)
        return jsonify({"saved": True, **meta})
    except Exception as e:
        log_error("deps", f"manual archive save failed: {e}\n{traceback.format_exc()}")
        return jsonify({"error": str(e)}), 500


@app.route("/api/deps/archive/restore", methods=["POST"])
def deps_archive_restore_route():
    """Restores deps_dir/condaenv from the archive in deps_archive_dir.
    This is the fast path for a fresh Colab runtime: instead of the full
    13-package reinstall, this just extracts one tarball — typically well
    under a minute, no network use at all."""
    with DEPS_LOCK:
        if DEPS_STATE["status"] == "installing":
            return jsonify({"error": "an install/update is already in progress"}), 400
    try:
        result = _deps_restore_archive()
        return jsonify(result)
    except Exception as e:
        log_error("deps", f"archive restore failed: {e}\n{traceback.format_exc()}")
        return jsonify({"error": str(e)}), 400


def _deps_start(mode: str):
    """Shared entry point for both a fresh install (missing packages only)
    and an update (outdated packages only). Computes the current plan via
    _deps_plan so re-running after an interruption, or after only some
    packages were out of date, never redownloads anything already
    satisfied."""
    with DEPS_LOCK:
        if DEPS_STATE["status"] in ("installing",):
            return None, jsonify({"error": "an install/update is already in progress"}), 400
        if DEPS_STATE["status"] == "paused":
            return None, jsonify({"error": "an install/update is paused — resume or cancel it first"}), 400

    env_dir = DEPS_DIR / "condaenv"
    manager = shutil.which("mamba") or shutil.which("conda")
    if not manager:
        _deps_log("ERROR: neither 'mamba' nor 'conda' found on PATH. On Colab, run the "
                  "condacolab bootstrap cell first (see the notebook); locally, install "
                  "Miniforge/Miniconda first.")
        log_error("deps", "install requested but no mamba/conda on PATH")
        return None, jsonify({"error": "no mamba/conda found on PATH — see the log for how to fix this"}), 400

    plan = _deps_plan(env_dir)
    if mode == "install":
        conda_targets = [CONDA_PACKAGE_PINS[p["name"]]["channel_pkg"] for p in plan["conda"]["missing"]]
        pip_targets = [p["name"] for p in plan["pip"]["missing"]]
    else:  # update: only packages already present but below their pin
        conda_targets = [CONDA_PACKAGE_PINS[p["name"]]["channel_pkg"] for p in plan["conda"]["outdated"]]
        pip_targets = [p["name"] for p in plan["pip"]["outdated"]]

    if not conda_targets and not pip_targets:
        msg = ("Everything is already installed." if mode == "install"
               else "Everything is already up to date — nothing needs updating.")
        return None, jsonify({"started": False, "note": msg, "plan": plan}), 200

    with DEPS_LOCK:
        DEPS_STATE["log"] = []
        DEPS_STATE["status"] = "installing"
        DEPS_STATE["phase"] = "installing"
        DEPS_STATE["mode"] = mode
    DEPS_PAUSE_EVENT.set()
    DEPS_CANCEL_EVENT.clear()

    action = "Installing missing" if mode == "install" else "Updating outdated"
    _deps_log(f"{action} package(s): {', '.join(conda_targets + pip_targets)}")
    t = threading.Thread(target=_deps_worker, args=(env_dir, manager, conda_targets, pip_targets, mode), daemon=True)
    t.start()
    return t, jsonify({"started": True, "env_dir": str(env_dir), "mode": mode,
                        "packages": conda_targets + pip_targets}), 200


@app.route("/api/deps/estimate", methods=["GET"])
def deps_estimate():
    """Real total download size for whatever is currently missing/outdated
    (mode=install|update, default install), computed via a live mamba/conda
    dry-run solve against the actual conda-forge/bioconda index — not a
    static/cached number. Meant to be called right before showing a "this
    will download about X GB — continue?" confirmation, e.g. on first launch
    of the desktop app before kicking off setup."""
    mode = request.args.get("mode", "install")
    env_dir = DEPS_DIR / "condaenv"
    manager = shutil.which("mamba") or shutil.which("conda")
    if not manager:
        return jsonify({"error": "no mamba/conda found on PATH — see the log for how to fix this"}), 400

    plan = _deps_plan(env_dir)
    if mode == "install":
        conda_targets = [CONDA_PACKAGE_PINS[p["name"]]["channel_pkg"] for p in plan["conda"]["missing"]]
    else:
        conda_targets = [CONDA_PACKAGE_PINS[p["name"]]["channel_pkg"] for p in plan["conda"]["outdated"]]

    if not conda_targets:
        return jsonify({"total_bytes": 0, "packages": [], "estimated": False,
                         "message": "Nothing to install — already up to date."})

    result = _deps_estimate_download_size(manager, env_dir, conda_targets)
    return jsonify(result)


@app.route("/api/deps/install", methods=["POST"])
def deps_install():
    """Installs whatever from the full tool stack (GROMACS, RDKit,
    AmberTools, acpype, gmx_MMPBSA, Vina, Open Babel, PDBFixer, PDB2PQR,
    MDAnalysis, dimorphite-dl, etc.) is currently MISSING from deps_dir —
    one package at a time, so it's resumable/pausable and so re-running
    this after an interruption only fetches what didn't finish, not
    everything again. Packages already present (even if outdated — see
    /api/deps/update for that) are left untouched. Requires mamba or conda
    already on PATH (Colab: run the condacolab bootstrap cell first)."""
    _, resp, code = _deps_start("install")
    return resp, code


@app.route("/api/deps/update", methods=["POST"])
def deps_update():
    """Checks every pinned package already installed in deps_dir/condaenv
    against its known-good minimum version and updates only the ones that
    are behind, in place, one at a time — this is the 'auto-update if the
    code needs a newer dependency to run' path. Packages that are already
    current, or not installed at all (use /api/deps/install for those),
    are left alone. Same pause/resume/cancel controls as install."""
    _, resp, code = _deps_start("update")
    return resp, code


@app.route("/api/deps/ensure", methods=["POST"])
def deps_ensure():
    """One-call 'make everything ready' endpoint: computes the current plan,
    then — if anything is missing — installs it, else if anything is
    outdated — updates it, else reports nothing to do. This is what the
    Dependencies page's 'Check & Auto-Fix' button and the Colab notebook's
    dependency cell call, so the same click/cell either does nothing (env
    already fully ready), installs missing pieces, or updates stale ones,
    without the user having to know which case they're in first.

    Before doing any of that, this also checks for the fast path: if
    deps_dir is currently empty (the normal state on a fresh Colab
    runtime) and a matching archive exists in deps_archive_dir, it
    restores from that archive first — typically well under a minute,
    with zero network use — and only then re-checks the plan, so any
    packages newer than the archive still get picked up normally."""
    env_dir = DEPS_DIR / "condaenv"
    restored_from_archive = None
    env_is_empty = (not env_dir.exists()) or (not any(env_dir.iterdir()))
    if env_is_empty:
        archive_status = _deps_archive_status()
        if archive_status["exists"] and archive_status["matches_current_deps_dir"]:
            try:
                restored_from_archive = _deps_restore_archive()
            except Exception as e:
                _deps_log(f"Archive restore skipped ({e}) — falling back to normal install.")
                log_error("deps", f"ensure: archive restore attempt failed: {e}")

    plan = _deps_plan(env_dir)
    if not plan["manager_found"]:
        return jsonify({"error": "no mamba/conda found on PATH — see README/notebook for setup"}), 400
    if plan["conda"]["missing"] or plan["pip"]["missing"]:
        _, resp, code = _deps_start("install")
        if restored_from_archive:
            data = resp.get_json()
            data["restored_from_archive"] = True
            resp = jsonify(data)
        return resp, code
    if plan["conda"]["outdated"] or plan["pip"]["outdated"]:
        _, resp, code = _deps_start("update")
        if restored_from_archive:
            data = resp.get_json()
            data["restored_from_archive"] = True
            resp = jsonify(data)
        return resp, code
    # Nothing to install/update — but a prior session's activation could
    # have been lost (e.g. a plain process restart), so self-heal here too.
    # Cheap and idempotent: no-ops instantly if already activated.
    if not restored_from_archive:
        _deps_activate_env()

    note = "Already fully installed and up to date."
    if restored_from_archive:
        note = "Restored instantly from the saved environment archive — already fully up to date."
    return jsonify({"started": False, "note": note, "plan": plan, "restored_from_archive": bool(restored_from_archive)})


@app.route("/api/deps/install/pause", methods=["POST"])
def deps_install_pause():
    """Requests a pause at the next package boundary — the package currently
    downloading/installing is allowed to finish (interrupting a conda
    transaction mid-write risks a corrupted package), but the loop then
    blocks before starting the next one until /resume or /cancel is
    called. Safe to call from a page reload; state is server-side."""
    with DEPS_LOCK:
        if DEPS_STATE["status"] not in ("installing", "paused"):
            return jsonify({"error": "nothing is currently installing"}), 400
    DEPS_PAUSE_EVENT.clear()
    _deps_log(f"\nPause requested — finishing {DEPS_STATE.get('current_package') or 'the current package'}, "
              f"then pausing before the next one.")
    return jsonify({"pause_requested": True})


@app.route("/api/deps/install/resume", methods=["POST"])
def deps_install_resume():
    """Resumes a paused install/update from exactly where it left off —
    the next not-yet-completed package in the plan, without redownloading
    anything already finished this run."""
    with DEPS_LOCK:
        if DEPS_STATE["status"] != "paused":
            return jsonify({"error": "nothing is currently paused"}), 400
    DEPS_PAUSE_EVENT.set()
    _deps_log(f"\nResumed.")
    return jsonify({"resumed": True})


@app.route("/api/deps/install/cancel", methods=["POST"])
def deps_install_cancel():
    """Stops the install/update loop entirely — kills the in-flight package
    subprocess (if any) and does not proceed to further packages. Whatever
    packages already completed this run (or in a previous run) are kept as-
    is; nothing already installed is uninstalled. Calling Install/Update
    again later resumes from the plan at that time (only what's still
    missing/outdated)."""
    with DEPS_LOCK:
        if DEPS_STATE["status"] not in ("installing", "paused"):
            return jsonify({"error": "nothing is currently installing"}), 400
    DEPS_CANCEL_EVENT.set()
    DEPS_PAUSE_EVENT.set()  # wake the worker if it was blocked on pause, so it can observe cancel
    proc = DEPS_CURRENT_PROC.get("proc")
    if proc is not None and proc.poll() is None:
        try:
            proc.terminate()
        except Exception:
            pass
    _deps_log(f"\nCancel requested.")
    return jsonify({"cancel_requested": True})


@app.route("/api/deps/install/log", methods=["GET"])
def deps_install_log():
    with DEPS_LOCK:
        return jsonify({
            "log": list(DEPS_STATE["log"]),
            "status": DEPS_STATE["status"],
            "phase": DEPS_STATE["phase"],
            "mode": DEPS_STATE["mode"],
            "current_package": DEPS_STATE["current_package"],
            "completed": list(DEPS_STATE["completed"]),
            "remaining": list(DEPS_STATE["remaining"]),
            "total": DEPS_STATE["total"],
            # Real download-byte progress — see _deps_download_watcher.
            # download_bytes_total is None until the dry-run size estimate
            # finishes (a few seconds after install starts); the UI should
            # show an indeterminate bar until then, then switch to a real
            # percentage.
            "download_bytes_done": DEPS_STATE["download_bytes_done"],
            "download_bytes_total": DEPS_STATE["download_bytes_total"],
            "download_progress_pct": DEPS_STATE["download_progress_pct"],
        })




# --------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------

_SAFE_JOB_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$")


def validate_job_id(job_id: str) -> str:
    """Reject path-traversal attempts, reserved internal folders, and unsafe IDs."""
    if not isinstance(job_id, str) or not _SAFE_JOB_ID_RE.match(job_id):
        raise FileNotFoundError(f"Invalid job ID: {job_id!r}")
    if job_id in {".", "..", "_logs"} or ".." in job_id:
        raise FileNotFoundError(f"Invalid job ID: {job_id!r}")
    return job_id


def job_path(job_id: str) -> Path:
    # Jobs created/opened at a custom location (New Job's "Save location",
    # or File -> Open Project / Import Job File) are registered in
    # JOB_LOCATIONS and can live anywhere on disk; everything else lives
    # under JOBS_DIR as before.
    validate_job_id(job_id)
    custom = JOB_LOCATIONS.get(job_id)
    if custom:
        p = Path(custom).resolve()
        if not p.exists():
            raise FileNotFoundError(f"No such job: {job_id} (expected at {p}, which no longer exists)")
        return p
    jobs_root = JOBS_DIR.resolve()
    p = (jobs_root / job_id).resolve()
    if p.parent != jobs_root or not p.exists():
        raise FileNotFoundError(f"No such job: {job_id}")
    return p


@app.errorhandler(FileNotFoundError)
def handle_missing_job(e):
    """Any endpoint that calls job_path() on a bad job_id lands here as a
    clean 404 instead of a generic 500."""
    return jsonify({"error": str(e)}), 404


def _record_job_error_info(job_id: str | None, step: str, message: str, source: str = "http"):
    """Populates JOB_STATE[job_id]['error_info'] from a non-subprocess
    failure (an HTTP 4xx/5xx response, an uncaught Flask exception, or a
    browser-side JS error posted to /api/client-error) using the same
    pattern-matched reason/fix lookup as subprocess failures, so every kind
    of error shows up in the UI's structured error panel — not just ones
    from `gmx`/`vina`/etc. No-ops if job_id is unknown/missing (many
    frontend errors happen before any job is selected)."""
    if not job_id:
        return
    try:
        reason, fix = None, None
        for pattern, r, f in _ERROR_HINTS:
            if pattern.search(message or ""):
                reason, fix = r, f
                break
        if reason is None:
            reason = message[:300]
            fix = ("Check the console log or Export Error Log for full detail. "
                   "If this keeps happening, it may be worth reporting via the thumbs-down "
                   "feedback option or filing an issue.")
        with JOB_LOCK:
            JOB_STATE.setdefault(job_id, {"log": [], "status": "idle", "returncode": None})
            JOB_STATE[job_id]["error_info"] = {
                "step": step,
                "command": None,
                "input_file": None,
                "output_file": None,
                "returncode": None,
                "reason": reason,
                "suggested_fix": fix,
                "log_excerpt": message[:2000],
                "source": source,
            }
    except Exception:
        pass  # recording diagnostics must never itself break error handling


@app.errorhandler(Exception)
def handle_uncaught_exception(e):
    """Catch-all for anything a route didn't handle itself. Logs the full
    traceback to errors.log and returns a clean JSON error instead of
    Flask's default HTML error page (debug mode is off, see README)."""
    from werkzeug.exceptions import HTTPException
    if isinstance(e, HTTPException):
        return e
    job_id = (request.view_args or {}).get("job_id")
    log_error("http", f"{request.method} {request.path}\n{traceback.format_exc()}", job_id)
    _record_job_error_info(job_id, f"{request.method} {request.path}", str(e), source="http")
    return jsonify({"error": f"Unexpected server error: {e}"}), 500


@app.after_request
def log_error_responses(response):
    """Belt-and-suspenders: any route that catches its own exception and
    returns jsonify({"error": ...}) still gets captured here, without
    having to touch every individual except-block in this file."""
    try:
        if response.status_code >= 400 and response.is_json:
            data = response.get_json(silent=True)
            if isinstance(data, dict) and data.get("error"):
                job_id = (request.view_args or {}).get("job_id")
                log_error("http", f"{request.method} {request.path} -> {response.status_code}: {data['error']}",
                           job_id)
                _record_job_error_info(job_id, f"{request.method} {request.path}", data["error"], source="http")
    except Exception:
        pass  # logging must never itself break a response
    return response


@app.route("/api/client-error", methods=["POST"])
def client_error():
    """The frontend (app.js) POSTs here for anything that happens purely in
    the browser: uncaught JS exceptions, unhandled promise rejections, and
    fetch/network failures — things the backend would otherwise never see."""
    data = request.get_json(silent=True) or {}
    message = str(data.get("message", "unknown client error"))[:2000]
    url = str(data.get("url", ""))[:500]
    stack = str(data.get("stack", ""))[:4000]
    job_id = data.get("job_id")
    detail = f"{message} | page={url}" + (f"\n{stack}" if stack else "")
    log_error("frontend", detail, job_id)
    _record_job_error_info(job_id, "Browser (JavaScript)", message, source="frontend")
    return jsonify({"ok": True})


@app.route("/api/errors/export", methods=["GET"])
def export_errors():
    """Download the full accumulated error log (backend + frontend) as a
    single .log file — this is what the File > Export Error Log menu item
    calls. Equivalent CLI command, if you'd rather grab it directly from
    disk (see README for the exact path on Colab vs local):
        cat <jobs-dir>/_logs/errors.log
    """
    if not ERROR_LOG_FILE.exists() or ERROR_LOG_FILE.stat().st_size == 0:
        return jsonify({"error": "No errors have been logged yet."}), 404
    return send_file(str(ERROR_LOG_FILE), as_attachment=True,
                      download_name="md_studio_errors.log", mimetype="text/plain")


def ensure_tool(name: str) -> str | None:
    """Return None if tool is on PATH, else an error string."""
    if shutil.which(name) is None:
        return (
            f"'{name}' was not found on PATH. It must be installed on this "
            f"machine (the backend host), not in the browser. See README.md."
        )
    return None


def ensure_pyimport(module_name: str, pip_name: str | None = None) -> str | None:
    """Return None if a Python package importable, else an error string.
    Used for the docking/analysis stack (rdkit, MDAnalysis, pandas,
    matplotlib) which — like gmx/pdbfixer/pdb2pqr — must be
    installed on the backend host, not the browser."""
    try:
        importlib.import_module(module_name)
        return None
    except ImportError:
        return (
            f"Python package '{pip_name or module_name}' is not installed in this "
            f"backend's environment. Install it (see README.md) and restart app.py."
        )


def pick_protein_source(d: Path) -> str | None:
    """Best available prepared-protein structure for the docking/AMBER track,
    in order of preference. Reuses whatever the System Prep tab already
    produced instead of requiring a separate duplicate 'prepare' step.
    'protonated.pdb' (PDB2PQR + PROPKA3's titration-state assignment) is
    preferred over 'fixed.pdb' when available — without this, running
    Protonate in System Prep had no effect at all on the docking track: the
    receptor it built for Vina/the complex always came from fixed.pdb,
    silently ignoring PROPKA's residue-level pKa work."""
    for candidate in ("protonated.pdb", "fixed.pdb", "input.pdb"):
        if (d / candidate).exists():
            return candidate
    return None


def _backup_topol(d: Path):
    """Snapshots topol.top right after it's built (pdb2gmx, or pdb2gmx +
    ligand insertion for a complex) into topol.top.pristine. Restored by
    _restore_topol_if_backed_up() before every solvate run — see that
    function for why this matters."""
    src = d / "topol.top"
    if src.exists():
        shutil.copy2(str(src), str(d / "topol.top.pristine"))


def _restore_topol_if_backed_up(d: Path, job_id: str | None = None):
    """gmx solvate and gmx genion both edit topol.top's [ molecules ]
    section IN PLACE (append a SOL count, then decrement it as ions are
    added). That's fine for a single run — but System Prep's box/solvate/
    ions steps are separate routes the UI (and a Colab script driving the
    API directly) can call more than once, e.g. re-running Solvate after an
    earlier Ions run, or after tweaking the box and re-solvating. Each
    re-run appends *another* SOL entry on top of the previous one instead
    of replacing it, so topol.top's molecule count drifts further from
    solvated_ions.gro's actual atom count every time — this is the root
    cause of the 'number of coordinates in coordinate file does not match
    topology' mismatch. Restoring the pristine (post-pdb2gmx,
    pre-solvate) topol.top before every solvate run makes the step
    idempotent: however many times you re-run box->solvate->ions, you get
    exactly one SOL entry, matching whatever solvated.gro actually has."""
    backup = d / "topol.top.pristine"
    if backup.exists():
        shutil.copy2(str(backup), str(d / "topol.top"))
        if job_id:
            log_line(job_id, "Restored topol.top from its pristine (post-topology, pre-solvate) "
                              "snapshot before solvating, so re-running this step doesn't stack "
                              "duplicate SOL entries and desync the topology from the coordinates.")



# The 20 standard amino acids plus common protonation-state / terminal-cap
# variants that PDBFixer / PDB2PQR / GROMACS force fields themselves emit
# (HID/HIE/HIP histidine tautomers, CYX disulfide cysteine, ASH/GLH/LYN
# neutral acid/base forms, plus the ACE/NME/NH2 capping groups). Anything
# NOT in this set is — as far as pdb2gmx's standard protein force fields
# are concerned — not part of the protein, regardless of whether the file
# marked it ATOM or HETATM.
_STANDARD_PROTEIN_RESNAMES = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "HID", "HIE", "HIP", "CYX", "CYM", "ASH", "GLH", "LYN",
    "ACE", "NME", "NH2", "NHE",
}
_WATER_RESNAMES = {"HOH", "WAT", "SOL", "TIP", "TIP3", "TIP4", "TIP5"}


def _strip_non_water_hetatm(src_path: Path, out_path: Path) -> int:
    """Writes a copy of src_path to out_path with every non-protein,
    non-water residue removed (water is identified by residue name so a
    'keep waters' prep run isn't affected). Returns the number of atoms
    removed.

    Why this exists: gmx pdb2gmx only knows the residues its selected force
    field defines (protein + a few standard cofactors) — it cannot place a
    cocrystallized ligand like AQ4 into a topology at all, and when that
    ligand happens to share the protein's chain ID, pdb2gmx fails outright
    ('residues ... do not have a consistent type') instead of just ignoring
    it. Prep > Fix (PDBFixer --keep-heterogens none/water) already strips
    non-water heterogens, but pdb2gmx can also be reached with a raw
    input.pdb (Fix/Protonate skipped) or a protein_src that still carries a
    cocrystallized ligand for other reasons — so this is applied
    unconditionally right before every gmx pdb2gmx call, not just when Fix
    was skipped, so this failure mode can't come back through a path we
    didn't anticipate.

    IMPORTANT: this filters by residue name, not by the ATOM/HETATM record
    type. PDB2PQR (and some other prep tools) write every atom — including
    cocrystallized ligands/cofactors — as ATOM records, not HETATM, so a
    record-type-only filter silently lets them through. Filtering by
    residue name against the standard amino-acid set catches a ligand
    regardless of which record type it was written with."""
    removed = 0
    with open(src_path) as fh, open(out_path, "w") as out:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")):
                resn = line[17:20].strip()
                if resn not in _STANDARD_PROTEIN_RESNAMES and resn not in _WATER_RESNAMES:
                    removed += 1
                    continue
            out.write(line)
    return removed



# --------------------------------------------------------------------------
# Structured error diagnostics — surfaces exactly which pipeline step and
# which file were involved in a failure, plus a plain-language suggestion
# for how to fix it, so the UI doesn't just show a wall of subprocess
# stderr. Populated by run_logged()/run_mdrun_controllable()/job_finish()
# into JOB_STATE[job_id]["error_info"], and returned as-is by GET
# .../log so the frontend can render a dedicated "Step failed" panel
# instead of (or in addition to) the raw console tail.
# --------------------------------------------------------------------------

def _guess_files_from_cmd(cmd: list[str]) -> tuple[str | None, str | None]:
    """Best-effort extraction of (input_file, output_file) from an argv list,
    based on the flag conventions this codebase already uses consistently
    (gmx's -f/-c/-o/-p/..., obabel's positional-in/-O-out, pdbfixer/pdb2pqr's
    positional-in + --output/--pdb-output). Not perfect for every tool, but
    good enough to point a person at the right file — falls back to the
    first/last plausible filename-looking arguments when flags don't match.
    """
    input_file = None
    output_file = None
    tool = cmd[0] if cmd else ""

    # obabel: `obabel in.ext -O out.ext`
    if "obabel" in tool:
        positional = [a for a in cmd[1:] if not a.startswith("-")]
        if positional:
            input_file = positional[0]
        if "-O" in cmd:
            idx = cmd.index("-O")
            if idx + 1 < len(cmd):
                output_file = cmd[idx + 1]
        return input_file, output_file

    # vina: `vina --receptor r.pdbqt --ligand l.pdbqt ... --out docked.pdbqt`
    if tool == "vina":
        if "--receptor" in cmd:
            idx = cmd.index("--receptor")
            if idx + 1 < len(cmd):
                input_file = cmd[idx + 1]
        if "--out" in cmd:
            idx = cmd.index("--out")
            if idx + 1 < len(cmd):
                output_file = cmd[idx + 1]
        return input_file, output_file

    # pdb2pqr/pdb2pqr30: `pdb2pqr30 --ff AMBER ... --pdb-output out.pdb src.pdb out.pqr`
    # — its two positionals are (input, output), not a filename-lookalike
    # to fall back to, so handle it before the generic scan below would
    # otherwise misidentify --pdb-output's argument as the input.
    if "pdb2pqr" in tool:
        positional = [a for a in cmd[1:] if not a.startswith("-")]
        # positional[] excludes flag *values* too unless we walk more
        # carefully, so instead: input is the token right before the final
        # (.pqr) positional, both of which are the last two bare args.
        bare = []
        skip_next = False
        for i, tok in enumerate(cmd[1:], start=1):
            if skip_next:
                skip_next = False
                continue
            if tok.startswith("-"):
                skip_next = True  # every pdb2pqr flag used here takes a value
                continue
            bare.append(tok)
        if len(bare) >= 2:
            input_file, output_file = bare[-2], bare[-1]
        elif bare:
            input_file = bare[-1]
        return input_file, output_file

    # Generic flag scan for gmx/pdbfixer/antechamber/parmchk2/acpype/etc.
    # `-o`/`-O`/`--output`/`--pdb-output` (the primary structure/result
    # output) take priority over `-p`/`-po` (topology, a secondary output
    # in gmx pdb2gmx-style commands) if both appear — set the primary ones
    # last so they win regardless of argument order.
    for i, tok in enumerate(cmd):
        nxt = cmd[i + 1] if i + 1 < len(cmd) else None
        if nxt is None or nxt.startswith("-"):
            continue
        if tok in ("-p", "-po") and output_file is None:
            output_file = nxt
        elif tok in ("-f", "-c", "-i", "-r", "-cp", "-cs", "-cpi") and input_file is None:
            input_file = nxt
    for i, tok in enumerate(cmd):
        nxt = cmd[i + 1] if i + 1 < len(cmd) else None
        if nxt is None or nxt.startswith("-"):
            continue
        if tok in ("--output", "--pdb-output", "-o", "-O"):
            output_file = nxt

    # pdbfixer takes its input as a bare positional, not a flag.
    if input_file is None:
        positional = [a for a in cmd[1:] if not a.startswith("-") and "." in a]
        if positional:
            input_file = positional[0]
    return input_file, output_file


# Pattern -> (short reason, suggested fix). Matched against the last ~40
# lines of a failed step's combined stdout/stderr, in order (first match
# wins). Kept intentionally narrow/plain-language rather than dumping raw
# tool internals at the user.
_ERROR_HINTS: list[tuple[re.Pattern, str, str]] = [
    (re.compile(r"no such option|error: no such option", re.I),
     "The command used a flag that tool doesn't actually support.",
     "This is a bug in how MD Studio invoked the tool — please report it. If you customized advanced options for this step, double-check them against the tool's own --help."),
    (re.compile(r"command not found|No such file or directory: '?/?usr.*bin", re.I),
     "A required command-line tool isn't installed on the backend host.",
     "Install the missing tool (see README.md's dependency list) and, if running locally, restart backend/app.py. On Colab, re-run the setup cell."),
    (re.compile(r"Fatal error.*[Nn]umber of coordinates.*(does not match|doesn't match)", re.I),
     "The structure and topology files have a mismatched atom count.",
     "This usually means an earlier step (Fix Structure / Protonate / Assign Force Field) was skipped or re-run out of order. Re-run the System Prep steps in order from Fix Structure onward."),
    (re.compile(r"[Ff]atal error.*[Aa]tom.*not found in (residue|the .*database)", re.I),
     "The force field doesn't recognize an atom or residue in your structure.",
     "This is often a non-standard residue, cofactor, or ligand that needs its own topology (GAFF2/acpype for ligands) before pdb2gmx can process it. Check the Structure Hierarchy for unexpected HETATM residues."),
    (re.compile(r"[Nn]ot enough (memory|space)|out of memory", re.I),
     "The tool ran out of memory.",
     "Try a smaller/tighter water box, fewer solvent molecules, or run on a machine with more RAM."),
    (re.compile(r"Box.*too small|larger than half the box|minimum image convention", re.I),
     "The simulation box is too small for the settings requested.",
     "Go back to the Box/Solvate step and increase the box padding, or reduce the nonbonded cutoff in the .mdp settings."),
    (re.compile(r"[Pp]ermission denied"),
     "The backend process doesn't have permission to read or write a file.",
     "Check the file/folder permissions of the jobs directory (see Settings) on the backend host."),
    (re.compile(r"could not parse|invalid smiles|failed to embed|3D embedding failed", re.I),
     "RDKit couldn't build a usable 3D structure from the input.",
     "Double-check the SMILES string is valid, or try unchecking/adjusting stereochemistry; you can also upload a pre-built structure file instead of using SMILES."),
    (re.compile(r"no.*pose|no.*model.*written|vina.*0 (poses|models)", re.I),
     "AutoDock Vina didn't produce any poses.",
     "The docking grid box likely doesn't cover the intended pocket. Go back to Ligand & Pocket and re-check the box center/size against the receptor in the viewer."),
    (re.compile(r"exitcode[:=]?\s*-9|killed", re.I),
     "The process was killed, likely by the OS due to memory pressure (OOM).",
     "Reduce system size (smaller box / fewer waters) or run on a machine with more RAM/GPU memory."),
]


def _diagnose_failure(step: str, cmd: list[str], log_tail: str, returncode: int | None) -> dict:
    """Builds the structured error-info dict attached to a failed step:
    which step, which file(s), a short reason, and a suggested fix. Falls
    back to a generic-but-still-useful message when nothing matches."""
    input_file, output_file = _guess_files_from_cmd(cmd)
    reason, fix = None, None
    for pattern, r, f in _ERROR_HINTS:
        if pattern.search(log_tail or ""):
            reason, fix = r, f
            break
    if reason is None:
        reason = f"'{cmd[0] if cmd else step}' exited with code {returncode}."
        fix = ("Check the console log above for the specific error line from the tool itself "
               "(usually near the end of its output), or use Export Error Log for the full detail.")
    return {
        "step": step,
        "command": " ".join(cmd) if cmd else None,
        "input_file": input_file,
        "output_file": output_file,
        "returncode": returncode,
        "reason": reason,
        "suggested_fix": fix,
        "log_excerpt": log_tail,
    }


def run_logged(job_id: str, cmd: list[str], cwd: Path, step: str):
    """
    Run a subprocess, capture combined stdout/stderr line by line into
    JOB_STATE[job_id]['log'], update status. Blocking — call from a thread
    if you want it non-blocking relative to the HTTP request.

    Also registers the process in PROC_REGISTRY (own process group, so it's
    killable) and maintains a live progress_pct/elapsed_seconds in
    JOB_STATE for the generic progress bar + Stop button that every step
    using run_logged gets automatically — see PROC_REGISTRY's docstring.
    """
    started_at = time.time()
    expected = _STEP_EXPECTED_SECONDS.get(step, 30)
    parser = _progress_parser_for(step)
    with JOB_LOCK:
        JOB_STATE[job_id]["status"] = "running"
        JOB_STATE[job_id]["log"].append(f"\n$ [{step}] {' '.join(cmd)}\n")
        JOB_STATE[job_id]["current_step_name"] = step
        JOB_STATE[job_id]["error_info"] = None
        JOB_STATE[job_id]["progress_pct"] = 0.0
        JOB_STATE[job_id]["progress_indeterminate"] = parser is None
        JOB_STATE[job_id]["elapsed_seconds"] = 0.0
        JOB_STATE[job_id]["stoppable"] = True

    try:
        proc = subprocess.Popen(
            cmd,
            cwd=str(cwd),
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            bufsize=1,
            start_new_session=(os.name != "nt"),  # own process group -> killable as a whole
        )
    except FileNotFoundError as e:
        with JOB_LOCK:
            JOB_STATE[job_id]["log"].append(f"ERROR: {e}")
            JOB_STATE[job_id]["status"] = "error"
            error_info = _diagnose_failure(step, cmd, str(e), -1)
            error_info["reason"] = f"The '{cmd[0]}' program could not be started: {e}"
            error_info["suggested_fix"] = (
                f"'{cmd[0]}' isn't installed or isn't on PATH on the backend host. "
                f"Install it (see README.md) and restart the backend."
            )
            JOB_STATE[job_id]["error_info"] = error_info
            JOB_STATE[job_id]["returncode"] = -1
            JOB_STATE[job_id]["stoppable"] = False
        log_error("subprocess", f"[{step}] '{' '.join(cmd)}': {e}", job_id)
        return -1

    with PROC_LOCK:
        PROC_REGISTRY[job_id] = {"proc": proc, "step": step, "started_at": started_at, "phase": "running"}

    try:
        for line in proc.stdout:
            clean = line.rstrip("\n")
            with JOB_LOCK:
                JOB_STATE[job_id]["log"].append(clean)
                elapsed = time.time() - started_at
                JOB_STATE[job_id]["elapsed_seconds"] = elapsed
                if parser is not None:
                    pct = parser(clean)
                    if pct is not None:
                        prev = JOB_STATE[job_id].get("progress_pct") or 0.0
                        JOB_STATE[job_id]["progress_pct"] = max(pct, prev)  # never jump backwards
                else:
                    # No tool-specific parser: fall back to an elapsed-time
                    # estimate against the expected duration, capped at 95%
                    # until the process actually exits (so it never shows
                    # "100%" for something that's still running).
                    JOB_STATE[job_id]["progress_pct"] = min(95.0, (elapsed / expected) * 100.0)
        proc.wait()
    finally:
        with PROC_LOCK:
            entry = PROC_REGISTRY.pop(job_id, {})
    was_stopped = entry.get("phase") == "stop_requested"

    with JOB_LOCK:
        JOB_STATE[job_id]["returncode"] = proc.returncode
        JOB_STATE[job_id]["stoppable"] = False
        if was_stopped:
            JOB_STATE[job_id]["status"] = "killed"
        else:
            JOB_STATE[job_id]["status"] = "done" if proc.returncode == 0 else "error"
            JOB_STATE[job_id]["progress_pct"] = 100.0 if proc.returncode == 0 else JOB_STATE[job_id].get("progress_pct", 0.0)
        tail = "\n".join(JOB_STATE[job_id]["log"][-40:])
    if was_stopped:
        log_line(job_id, f"Stopped by user during [{step}]. Use Restart to clear partial output and run this step again.")
        return proc.returncode if proc.returncode is not None else -1
    if proc.returncode != 0:
        log_error("subprocess", f"[{step}] '{' '.join(cmd)}' exited {proc.returncode}\n{tail}", job_id)
        error_info = _diagnose_failure(step, cmd, tail, proc.returncode)
        with JOB_LOCK:
            JOB_STATE[job_id]["error_info"] = error_info
    return proc.returncode


class JobBusyError(Exception):
    """Raised by new_job_state() when a step is asked to start for a job
    that already has a previous step running in a background thread."""
    def __init__(self, job_id: str, current_step: str | None = None):
        self.job_id = job_id
        self.current_step = current_step
        super().__init__(f"job {job_id} already has a step running")


def new_job_state(job_id: str):
    """Resets a job's in-memory log/status so a new step can start.

    BUG FIX: every step route (Solvate, Ions, grompp, etc.) runs its actual
    work in a daemon thread and returns {"started": True} immediately —
    that's what makes the UI responsive instead of blocking on a whole
    pipeline. But this function used to unconditionally clobber
    JOB_STATE[job_id] with a fresh {"status": "idle"} the instant a new
    step route was hit, with nothing to stop a second step from starting
    while the first one's thread was still mid-run. That's exactly how
    'gmx grompp (pre-genion)' ended up failing with "solvated.gro does not
    exist": Ions was started (directly, or via a script/Colab notebook
    driving the API back-to-back without polling for completion) before
    Solvate's background thread had actually finished writing
    solvated.gro. Refusing to start a new step while the previous one for
    this job is still "running" turns that race into a clear, immediate
    error instead of a confusing downstream file-not-found several steps
    later.
    """
    with JOB_LOCK:
        existing = JOB_STATE.get(job_id)
        if existing is not None and existing.get("status") == "running":
            raise JobBusyError(job_id, existing.get("current_step_name"))
        JOB_STATE[job_id] = {"log": [], "status": "idle", "returncode": None}


@app.errorhandler(JobBusyError)
def handle_job_busy(e: JobBusyError):
    step = f" ({e.current_step})" if e.current_step else ""
    return jsonify({
        "error": f"This job already has a step running{step} — wait for it to finish "
                 f"(check the console/status) before starting another step. Running steps out "
                 f"of order (e.g. Ions before Solvate has finished) can make a later step fail "
                 f"because an earlier step's output file doesn't exist yet."
    }), 409


# --------------------------------------------------------------------------
# GROMACS mdrun control: GPU/CPU selection, checkpoint location, and a
# controllable (pause/kill/resume-able) runner with live ns/day + ETA
# parsed straight out of gmx's own verbose (-v) progress output.
# --------------------------------------------------------------------------

_MDRUN_STEP_RE = re.compile(r"[Ss]tep\s+(\d+),\s+remaining wall clock time:\s+([\d.]+)\s*s")
_MDRUN_PERF_RE = re.compile(r"Performance:\s+([\d.]+)\s+([\d.]+)")


def gpu_flags(use_gpu: bool) -> list[str]:
    """Explicit -nb/-pme/-bonded/-update flags so GPU vs CPU-only is a real,
    forced choice rather than left to gmx's auto-detection (which would
    silently use a GPU even when the user picked CPU mode)."""
    if use_gpu:
        return ["-nb", "gpu", "-pme", "gpu", "-bonded", "gpu", "-update", "gpu"]
    return ["-nb", "cpu", "-pme", "cpu", "-bonded", "cpu", "-update", "cpu"]


_GPU_STATUS_CACHE = {"ts": 0.0, "data": None}
_GPU_STATUS_CACHE_SECONDS = 5.0  # nvidia-smi is cheap but not free; avoid
                                  # hammering it if several endpoints check
                                  # GPU status within the same second.


def system_gpu_status(force: bool = False) -> dict:
    """Single source of truth for 'is a GPU actually usable right now',
    shared by /api/system/gpu and every run/resume/estimate endpoint that
    needs to decide whether a GPU request is safe to honor. Never raises —
    any detection failure (nvidia-smi missing, timeout, malformed output)
    resolves to gpu_available: False with an explanatory message, so a
    flaky detection can never itself crash an MD run.

    On Colab specifically, nvidia-smi only succeeds when the *runtime
    type* is set to a GPU (Runtime -> Change runtime type) and that
    runtime is actually connected — there is no way to attach a GPU to an
    already-running CPU runtime from Python, so this function can only
    report what's there, not turn one on."""
    now = time.time()
    if not force and _GPU_STATUS_CACHE["data"] is not None and (now - _GPU_STATUS_CACHE["ts"]) < _GPU_STATUS_CACHE_SECONDS:
        return _GPU_STATUS_CACHE["data"]

    if shutil.which("nvidia-smi") is None:
        result = {
            "gpu_available": False,
            "gpus": [],
            "message": "No NVIDIA GPU / nvidia-smi detected on this machine — "
                       "GROMACS will run in CPU-only mode. On Colab: Runtime -> "
                       "Change runtime type -> Hardware accelerator -> GPU, then "
                       "reconnect, if you want GPU acceleration.",
        }
    else:
        try:
            out = subprocess.run(
                ["nvidia-smi",
                 "--query-gpu=name,utilization.gpu,memory.used,memory.total,temperature.gpu",
                 "--format=csv,noheader,nounits"],
                capture_output=True, text=True, timeout=5,
            )
            gpus = []
            for line in out.stdout.strip().splitlines():
                parts = [p.strip() for p in line.split(",")]
                if len(parts) == 5:
                    try:
                        gpus.append({
                            "name": parts[0], "utilization_pct": float(parts[1]),
                            "memory_used_mb": float(parts[2]), "memory_total_mb": float(parts[3]),
                            "temperature_c": float(parts[4]),
                        })
                    except ValueError:
                        continue  # one malformed row shouldn't hide the rest
            if gpus:
                result = {"gpu_available": True, "gpus": gpus, "message": None}
            else:
                result = {"gpu_available": False, "gpus": [],
                           "message": "nvidia-smi ran but reported no GPUs — treating as CPU-only."}
        except subprocess.TimeoutExpired:
            result = {"gpu_available": False, "gpus": [],
                       "message": "nvidia-smi timed out — treating as CPU-only for safety."}
        except Exception as e:
            log_error("system", f"nvidia-smi query failed: {e}")
            result = {"gpu_available": False, "gpus": [], "message": f"nvidia-smi present but query failed: {e}"}

    _GPU_STATUS_CACHE["ts"] = now
    _GPU_STATUS_CACHE["data"] = result
    return result


def resolve_gpu_flag(requested_gpu: bool) -> tuple[bool, str | None]:
    """Turns a UI 'use GPU' request into the flag that's actually safe to
    pass to gmx, given both the software toggle (GPU_ENABLED / Settings)
    and live hardware detection. Returns (effective_use_gpu, warning).

    This is the single choke point that guarantees GROMACS is never
    launched with GPU flags unless a GPU is actually present — asking
    gmx to use a GPU that isn't there is a hard failure (mdrun exits
    immediately), not a graceful fallback, so we intercept it here
    instead of letting the subprocess crash."""
    if not requested_gpu:
        return False, None
    if not GPU_ENABLED:
        return False, ("GPU use is turned off in Settings (master switch) even though this run "
                        "asked for it — running on CPU instead. Turn on 'Enable GPU' in Settings "
                        "or the notebook toggle if you want GPU runs.")
    status = system_gpu_status()
    if not status["gpu_available"]:
        return False, ("GPU was requested but no GPU is currently available on this machine "
                        "(" + (status.get("message") or "none detected") + ") — running on CPU "
                        "instead so this doesn't crash. On Colab, make sure Runtime -> Change "
                        "runtime type is set to GPU and the runtime is connected, then try again.")
    return True, None


def checkpoint_path_for(job_dir: Path, stage: str) -> Path:
    """Where a GROMACS stage's .cpt checkpoint file lives. Defaults to
    inside the job's own folder; if Settings -> Checkpoint Directory is
    set, checkpoints go there instead (namespaced per job)."""
    if CHECKPOINT_DIR:
        sub = CHECKPOINT_DIR / job_dir.name
        sub.mkdir(parents=True, exist_ok=True)
        return sub / f"{stage}.cpt"
    return job_dir / f"{stage}.cpt"


def read_mdp_value(d: Path, stage: str, key: str) -> str | None:
    mdp = d / f"{stage}.mdp"
    if not mdp.exists():
        return None
    for line in mdp.read_text().splitlines():
        line = line.split(";")[0].strip()
        if not line or "=" not in line:
            continue
        k, _, v = line.partition("=")
        if k.strip().lower() == key.lower():
            return v.strip()
    return None


def read_mdp_nsteps(d: Path, stage: str) -> int | None:
    v = read_mdp_value(d, stage, "nsteps")
    try:
        return int(v) if v is not None else None
    except ValueError:
        return None


def read_mdp_dt(d: Path, stage: str) -> float:
    v = read_mdp_value(d, stage, "dt")
    try:
        return float(v) if v is not None else 0.002
    except ValueError:
        return 0.002


_CHECKPOINT_STEP_RE = re.compile(r"\bstep\s*[:=]?\s*(\d+)", re.IGNORECASE)


def read_checkpoint_step(cpt: Path) -> int | None:
    """Best-effort read of the step number stored in a GROMACS .cpt
    checkpoint file, via `gmx check -f <cpt>`. Used purely to seed the
    progress bar correctly on Resume (so it starts at, say, 42% instead
    of visibly resetting to 0%) — never allowed to raise or block a
    resume; any failure (gmx missing, unexpected output, timeout) just
    means the progress bar starts blank and fills in once gmx's own
    live '-v' output arrives a few seconds later, exactly like a fresh
    (non-resumed) run does today."""
    if not cpt.exists() or shutil.which("gmx") is None:
        return None
    try:
        proc = subprocess.run(
            ["gmx", "check", "-f", str(cpt)],
            capture_output=True, text=True, timeout=20,
        )
        output = (proc.stdout or "") + (proc.stderr or "")
        for line in output.splitlines():
            if "step" in line.lower():
                m = _CHECKPOINT_STEP_RE.search(line)
                if m:
                    return int(m.group(1))
        return None
    except Exception:
        return None


def run_mdrun_controllable(job_id: str, cmd: list[str], cwd: Path, step: str,
                            total_steps: int | None, initial_step: int | None = None):
    """Like run_logged, but for GROMACS mdrun specifically: runs the process
    in its own process group (so Pause/Kill can signal it), tracks it in
    MDRUN_REGISTRY, and parses gmx's own '-v' progress lines for a live
    current-step / ns-per-day / ETA that the UI can poll via GET .../log.

    `initial_step`, when known (resume from a checkpoint), seeds the
    progress bar immediately instead of starting at 0 and jumping once
    gmx's own -v output catches up — purely cosmetic, safe to omit.
    """
    with JOB_LOCK:
        JOB_STATE[job_id]["status"] = "running"
        JOB_STATE[job_id]["log"].append(f"\n$ [{step}] {' '.join(cmd)}\n")
        JOB_STATE[job_id]["current_step"] = initial_step or 0
        JOB_STATE[job_id]["current_step_name"] = step
        JOB_STATE[job_id]["error_info"] = None
        JOB_STATE[job_id]["total_steps"] = total_steps
        JOB_STATE[job_id]["ns_per_day"] = None
        JOB_STATE[job_id]["eta_seconds"] = None
        JOB_STATE[job_id]["resumed"] = initial_step is not None and initial_step > 0

    try:
        proc = subprocess.Popen(
            cmd, cwd=str(cwd), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            text=True, bufsize=1, start_new_session=True,  # own process group -> signalable
        )
    except FileNotFoundError as e:
        with JOB_LOCK:
            JOB_STATE[job_id]["log"].append(f"ERROR: {e}")
            JOB_STATE[job_id]["status"] = "error"
            JOB_STATE[job_id]["returncode"] = -1
            error_info = _diagnose_failure(step, cmd, str(e), -1)
            error_info["reason"] = f"The '{cmd[0]}' program could not be started: {e}"
            error_info["suggested_fix"] = (
                f"'{cmd[0]}' isn't installed or isn't on PATH on the backend host. "
                f"Install it (see README.md) and restart the backend."
            )
            JOB_STATE[job_id]["error_info"] = error_info
        log_error("subprocess", f"[{step}] '{' '.join(cmd)}': {e}", job_id)
        return -1

    with MDRUN_LOCK:
        MDRUN_REGISTRY[job_id] = {"proc": proc, "stage": step, "phase": "running"}

    for line in proc.stdout:
        line = line.rstrip("\n")
        with JOB_LOCK:
            JOB_STATE[job_id]["log"].append(line)
        m = _MDRUN_STEP_RE.search(line)
        if m:
            with JOB_LOCK:
                # gmx reports absolute step numbers even on a resumed
                # (-cpi/-append) run, so this should only ever move
                # forward — but if a stray/garbled line ever parsed to
                # something smaller than what we already know (e.g. the
                # checkpoint-seeded initial_step), keep the larger value
                # so the progress bar never visibly jumps backwards.
                parsed_step = int(m.group(1))
                prev_step = JOB_STATE[job_id].get("current_step") or 0
                JOB_STATE[job_id]["current_step"] = max(parsed_step, prev_step)
                JOB_STATE[job_id]["eta_seconds"] = float(m.group(2))
        m2 = _MDRUN_PERF_RE.search(line)
        if m2:
            with JOB_LOCK:
                JOB_STATE[job_id]["ns_per_day"] = float(m2.group(1))
    proc.wait()

    with MDRUN_LOCK:
        entry = MDRUN_REGISTRY.pop(job_id, {})
    was_killed = entry.get("phase") == "killed"
    was_paused = entry.get("phase") == "pause_requested"

    with JOB_LOCK:
        JOB_STATE[job_id]["returncode"] = proc.returncode
        if was_killed:
            JOB_STATE[job_id]["status"] = "killed"
        elif was_paused:
            JOB_STATE[job_id]["status"] = "paused"
        else:
            JOB_STATE[job_id]["status"] = "done" if proc.returncode == 0 else "error"
        tail = "\n".join(JOB_STATE[job_id]["log"][-40:])

    if proc.returncode != 0 and not was_killed and not was_paused:
        log_error("subprocess", f"[{step}] '{' '.join(cmd)}' exited {proc.returncode}\n{tail}", job_id)
        error_info = _diagnose_failure(step, cmd, tail, proc.returncode)
        with JOB_LOCK:
            JOB_STATE[job_id]["error_info"] = error_info
    elif was_killed:
        log_line(job_id, "Killed by user. Files/checkpoints up to the last save are kept on disk.")
    elif was_paused:
        log_line(job_id, "Paused by user — checkpoint saved. Use Resume to continue or Restart to clear and begin again.")
    return proc.returncode


# --------------------------------------------------------------------------
# Job / workspace management  (mirrors Maestro's "Entry List")
# --------------------------------------------------------------------------

@app.route("/api/jobs", methods=["GET"])
def list_jobs():
    jobs = []
    for d in sorted(JOBS_DIR.iterdir()):
        # Internal folders (currently just "_logs", where the error log
        # lives) aren't jobs — without this filter one shows up in the UI
        # as a mystery "Untitled" job with no meta.json, and is even
        # DELETE-able through the job-deletion endpoint.
        if d.is_dir() and not d.name.startswith("_"):
            meta_file = d / "meta.json"
            meta = json.loads(meta_file.read_text()) if meta_file.exists() else {}
            jobs.append({"id": d.name, **meta})
    # Jobs that live outside JOBS_DIR (custom "New Job" location, or
    # opened/imported via a Job File) — folder may have been moved/deleted
    # by the user since, so entries that no longer resolve are skipped
    # rather than crashing the whole job list.
    for job_id, loc in JOB_LOCATIONS.items():
        d = Path(loc)
        if not d.is_dir():
            continue
        meta_file = d / "meta.json"
        meta = json.loads(meta_file.read_text()) if meta_file.exists() else {}
        jobs.append({"id": job_id, "location": str(d), **meta})
    return jsonify(jobs)


@app.route("/api/jobs", methods=["POST"])
def create_job():
    body = request.json if request.is_json else {}
    title = (body or {}).get("title") or "Untitled"
    location = ((body or {}).get("location") or "").strip()

    job_id = uuid.uuid4().hex[:10]
    if location:
        # User-chosen parent folder ("Save location" box in New Job): the
        # job itself gets its own subfolder inside it, named from the title
        # + a short id suffix so re-using the same parent folder for
        # several jobs never collides.
        try:
            parent = Path(location).expanduser()
            parent.mkdir(parents=True, exist_ok=True)
        except OSError as e:
            return jsonify({"error": f"Could not create/access '{location}': {e}"}), 400
        d = parent / f"{_safe_slug(title, 'job')}_{job_id}"
        try:
            d.mkdir(parents=True, exist_ok=False)
        except FileExistsError:
            return jsonify({"error": f"'{d}' already exists — try again."}), 400
        except OSError as e:
            return jsonify({"error": f"Could not create job folder at '{d}': {e}"}), 400
        JOB_LOCATIONS[job_id] = str(d)
        _save_job_locations()
    else:
        d = JOBS_DIR / job_id
        d.mkdir()

    meta = {"title": title, "created": time.time(), "stage": "new"}
    if location:
        meta["location"] = str(d)
    (d / "meta.json").write_text(json.dumps(meta))
    new_job_state(job_id)
    return jsonify({"id": job_id, **meta})


def update_meta(job_id: str, **kv):
    d = job_path(job_id)
    meta_file = d / "meta.json"
    meta = json.loads(meta_file.read_text()) if meta_file.exists() else {}
    meta.update(kv)
    meta_file.write_text(json.dumps(meta))


def read_meta(job_id: str) -> dict:
    """Reads a job's meta.json (returns {} if it doesn't exist yet). Small
    helper so callers that only need to *read* meta (e.g. the active-site
    checks below) don't have to duplicate the load/parse boilerplate that
    was previously copy-pasted at each call site."""
    meta_file = job_path(job_id) / "meta.json"
    return json.loads(meta_file.read_text()) if meta_file.exists() else {}


def export_md_output(job_id: str, d: Path, filenames: list[str]):
    """Copies finished MD-simulation output files into MD_OUTPUT_DIR, if the
    user has configured one (Settings -> MD Output Directory / the
    md_output_dir field). This is a *second* copy alongside the job's own
    workspace under jobs_dir, not a move — the job folder stays intact and
    fully functional either way. Missing files are skipped silently (not
    every stage produces every file); a failed copy is logged to
    errors.log but never fails the run that already completed successfully."""
    if not MD_OUTPUT_DIR:
        return
    try:
        meta_file = d / "meta.json"
        meta = json.loads(meta_file.read_text()) if meta_file.exists() else {}
        title = meta.get("title") or "job"
        safe_title = re.sub(r"[^A-Za-z0-9_.-]+", "_", title).strip("_") or "job"
        dest = MD_OUTPUT_DIR / f"{safe_title}_{job_id[:8]}"
        dest.mkdir(parents=True, exist_ok=True)
        copied = []
        for fn in filenames:
            src = d / fn
            if src.exists():
                shutil.copy2(str(src), str(dest / fn))
                copied.append(fn)
        if copied:
            log_line(job_id, f"Saved to MD output directory ({dest}): {', '.join(copied)}")
    except Exception as e:
        log_error("md_output_export", f"failed to export outputs for job {job_id}: {e}", job_id)


@app.route("/api/jobs/<job_id>/log", methods=["GET"])
def get_log(job_id):
    state = JOB_STATE.get(job_id, {"log": [], "status": "idle", "returncode": None})
    return jsonify(state)


@app.route("/api/jobs/<job_id>/stop", methods=["POST"])
def stop_job(job_id):
    """Generic Stop for any step driven by run_logged() (prep, ligand prep,
    pocket detection, docking, complex build, MM/GBSA, ...). Kills the
    currently-running subprocess right now; files produced so far are left
    on disk as-is (use Restart to clear them and run the step fresh).

    For the MD Run tab specifically, prefer /md/pause (a real, resumable
    GROMACS checkpoint pause) or /md/kill — this route is a plain kill and,
    if MD_STUDIO_ALLOW_GENERIC_STOP_FOR_MDRUN below finds an mdrun instead,
    forwards to md/kill's exact behavior so 'Stop' still does something
    sane no matter which tab it's clicked from."""
    # Single lock acquisition for the check-and-act, not two separate ones.
    # The old code checked `job_id in MDRUN_REGISTRY`, released the lock,
    # then re-acquired it to fetch the entry — a window in which another
    # thread (e.g. delete_job, or mdrun's own exit cleanup in
    # run_mdrun_controllable) could remove the entry first. When that
    # happened, `entry` came back None, the kill silently no-op'd, but the
    # route still unconditionally returned {"stopped": True} — a
    # false-positive success response claiming something was stopped when
    # nothing was. Fetching the entry once, under one lock, and reporting
    # honestly based on what was actually found closes that gap.
    with MDRUN_LOCK:
        entry = MDRUN_REGISTRY.get(job_id)
        if entry:
            entry["phase"] = "killed"
            proc = entry["proc"]
        else:
            proc = None
    if proc is not None:
        # Route MD stages through the same kill path /md/kill uses, so a
        # generic "Stop" button works there too without duplicating logic.
        try:
            os.killpg(os.getpgid(proc.pid), signal.SIGTERM)
        except (ProcessLookupError, PermissionError, UnboundLocalError):
            pass
        return jsonify({"stopped": True, "kind": "mdrun"})

    stopped = _stop_proc_for_job(job_id)
    if not stopped:
        return jsonify({"stopped": False, "message": "No running step to stop for this job."}), 409
    return jsonify({"stopped": True, "kind": "generic"})


@app.route("/api/jobs/<job_id>/restart", methods=["POST"])
def restart_job(job_id):
    """Generic Restart for any step driven by run_logged(): stops it first
    if still running, deletes that step's known output file(s) so no
    partial/stale file can be mistaken for a finished one, and reports
    'cleared: true' so the frontend can immediately re-POST the exact same
    step route to actually kick off the fresh run (this endpoint only
    clears state — it doesn't know each step's specific request options,
    e.g. pH or forcefield, so re-launching is left to the frontend, which
    already has that route + those options)."""
    opts = request.get_json(force=True, silent=True) or {}
    step = opts.get("step")  # the run_logged() step name, e.g. "gmx pdb2gmx"
    d = job_path(job_id)

    with MDRUN_LOCK:
        is_mdrun = job_id in MDRUN_REGISTRY
    if is_mdrun:
        return jsonify({"error": "This is an MD run stage — use Restart in the MD Run tab "
                                   "(it already clears checkpoint/trajectory/log/energy files "
                                   "for that stage) instead of the generic Restart."}), 400

    _stop_proc_for_job(job_id)
    # Give the killed process a brief moment to actually release file
    # handles before we delete its output — best-effort, not required for
    # correctness (deletion below doesn't depend on the process being fully
    # gone, just makes the log ordering read more sensibly).
    deadline = time.time() + 3.0
    while time.time() < deadline:
        with PROC_LOCK:
            if job_id not in PROC_REGISTRY:
                break
        time.sleep(0.1)

    removed = []
    targets = _STEP_OUTPUT_FILES.get(step, [])
    if not targets:
        log_line(job_id, f"Restart requested for step '{step}' — no known output files registered "
                          f"for this step name, so nothing was deleted (this is safe: the step will "
                          f"simply overwrite its own output when it re-runs).")
    for name in targets:
        p = d / name
        try:
            if p.is_dir():
                shutil.rmtree(p)
                removed.append(name)
            elif p.exists():
                p.unlink()
                removed.append(name)
        except OSError as e:
            log_line(job_id, f"Restart: could not remove {name}: {e}")

    with JOB_LOCK:
        JOB_STATE[job_id] = {"log": [], "status": "idle", "returncode": None}
    if removed:
        log_line(job_id, f"Restart: cleared previous output for '{step}': {', '.join(removed)}.")
    return jsonify({"cleared": True, "removed_files": removed})


@app.route("/api/jobs/<job_id>/files", methods=["GET"])
def list_files(job_id):
    d = job_path(job_id)
    files = [f.name for f in sorted(d.iterdir()) if f.is_file()]
    return jsonify(files)


@app.route("/api/jobs/<job_id>/file/<path:filename>", methods=["GET"])
def get_file(job_id, filename):
    d = job_path(job_id)
    return send_from_directory(str(d), filename)


@app.route("/api/jobs/<job_id>", methods=["DELETE"])
def delete_job(job_id):
    d = job_path(job_id)
    with MDRUN_LOCK:
        entry = MDRUN_REGISTRY.pop(job_id, None)
    if entry:
        try:
            os.killpg(os.getpgid(entry["proc"].pid), signal.SIGKILL)
        except (ProcessLookupError, OSError):
            pass
    shutil.rmtree(d, ignore_errors=True)
    if CHECKPOINT_DIR:
        shutil.rmtree(CHECKPOINT_DIR / job_id, ignore_errors=True)
    with JOB_LOCK:
        JOB_STATE.pop(job_id, None)
    ANALYSIS_STATE.pop(job_id, None)
    if job_id in JOB_LOCATIONS:
        JOB_LOCATIONS.pop(job_id, None)
        _save_job_locations()
    return jsonify({"deleted": job_id})


@app.route("/api/jobs/<job_id>/forget", methods=["POST"])
def forget_job(job_id):
    """Removes a job opened via 'Open Project' or 'Import Job File' from
    MD Studio's list WITHOUT touching its files on disk — the opposite of
    Delete. Only meaningful for jobs registered in JOB_LOCATIONS; jobs
    living under JOBS_DIR are always 'owned' by MD Studio and use Delete
    instead (which does remove their files)."""
    if job_id not in JOB_LOCATIONS:
        return jsonify({"error": "This job isn't an externally-opened job — use Delete instead "
                                  "if you want to remove it (that also deletes its files)."}), 400
    JOB_LOCATIONS.pop(job_id, None)
    _save_job_locations()
    with JOB_LOCK:
        JOB_STATE.pop(job_id, None)
    ANALYSIS_STATE.pop(job_id, None)
    return jsonify({"forgotten": job_id})


@app.route("/api/jobs/<job_id>/download", methods=["GET"])
def download_job(job_id):
    """Zips the whole job workspace on the fly so the user can grab every
    file the pipeline has produced so far in one click."""
    d = job_path(job_id)
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
        for f in sorted(d.iterdir()):
            if f.is_file():
                zf.write(f, arcname=f.name)
    buf.seek(0)
    title = json.loads((d / "meta.json").read_text()).get("title", job_id) if (d / "meta.json").exists() else job_id
    safe_title = "".join(c if c.isalnum() or c in "-_ " else "_" for c in title).strip() or job_id
    return send_file(buf, mimetype="application/zip", as_attachment=True,
                      download_name=f"{safe_title}_{job_id}.zip")


# --------------------------------------------------------------------------
# Job Files — "save project" / "open project"
#
# A Job File (.mdstudiojob) is a single portable archive that captures a
# job/project exactly as it stands: every file the pipeline has produced
# (structures, topologies, trajectories, logs, docking/MM-GBSA/batch
# results — recursively, unlike the flat "Download Job" zip above) plus a
# job_manifest.json that weaves the job's metadata and known results into
# one human-readable report. Opening that file back up (Import Job File)
# restores the whole project — files and info — so a session can be picked
# up exactly where it left off, on this machine or another one.
# --------------------------------------------------------------------------

def _build_job_manifest(job_id: str, d: Path) -> dict:
    """Assembles the report written into every Job File as
    job_manifest.json: job metadata, a recursive file listing, and
    whatever per-stage result data is available (docking scores, batch
    screening results, ligand-variant picks, and the current in-memory
    console log / analysis results, which otherwise only live in RAM)."""
    meta = read_meta(job_id)

    files = []
    for f in sorted(d.rglob("*")):
        if f.is_file() and f.name != JOB_FILE_MANIFEST_NAME:
            try:
                size = f.stat().st_size
            except OSError:
                size = None
            files.append({"path": str(f.relative_to(d)), "size_bytes": size})

    results = {}
    docking_scores = d / "docking_scores.json"
    if docking_scores.exists():
        try:
            results["docking_scores"] = json.loads(docking_scores.read_text())
        except Exception:
            pass
    batch_results = d / "batch_results.json"
    if batch_results.exists():
        try:
            results["batch_results"] = json.loads(batch_results.read_text())
        except Exception:
            pass
    variants_manifest = d / "ligand_variants" / "manifest.json"
    if variants_manifest.exists():
        try:
            results["ligand_variants"] = json.loads(variants_manifest.read_text())
        except Exception:
            pass
    if job_id in ANALYSIS_STATE:
        results["analysis"] = ANALYSIS_STATE[job_id]
    with JOB_LOCK:
        if job_id in JOB_STATE:
            state = JOB_STATE[job_id]
            results["last_run"] = {
                "status": state.get("status"),
                "returncode": state.get("returncode"),
                "log_tail": state.get("log", [])[-60:],
            }

    return {
        "schema": "md-studio-job-file",
        "schema_version": 1,
        "exported_at": time.time(),
        "job_id": job_id,
        "meta": meta,
        "results": results,
        "files": files,
    }


@app.route("/api/jobs/<job_id>/export", methods=["GET"])
def export_job(job_id):
    """Saves the job as a single Job File (.mdstudiojob — a zip under the
    hood) containing every file in the job's folder tree plus
    job_manifest.json (see _build_job_manifest). This is the file to keep
    if you want to resume a project later or move it to another machine —
    use File -> Import Job File / Open Project to bring it back exactly as
    it was."""
    d = job_path(job_id)
    manifest = _build_job_manifest(job_id, d)

    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr(JOB_FILE_MANIFEST_NAME, json.dumps(manifest, indent=2))
        for f in sorted(d.rglob("*")):
            if f.is_file() and f.name != JOB_FILE_MANIFEST_NAME:
                zf.write(f, arcname=str(f.relative_to(d)))
    buf.seek(0)

    title = manifest["meta"].get("title", job_id)
    safe_title = _safe_slug(title, job_id)
    return send_file(buf, mimetype="application/zip", as_attachment=True,
                      download_name=f"{safe_title}_{job_id}{JOB_FILE_EXT}")


@app.route("/api/jobs/import", methods=["POST"])
def import_job():
    """Restores a job from a Job File (.mdstudiojob, or a plain .zip
    produced by the older 'Download Job' button) uploaded as multipart
    form-data under 'file'. Optional form field 'location' is a parent
    folder to extract the project into (mirrors New Job's 'Save location'
    box); if omitted, the job is restored under the default jobs_dir like
    any other job."""
    if "file" not in request.files:
        return jsonify({"error": "No file uploaded (expected form field 'file')."}), 400
    upload = request.files["file"]
    if not upload.filename:
        return jsonify({"error": "No file selected."}), 400
    location = (request.form.get("location") or "").strip()

    try:
        zf = zipfile.ZipFile(upload.stream)
    except zipfile.BadZipFile:
        return jsonify({"error": "That file isn't a valid Job File / zip archive."}), 400

    manifest = None
    if JOB_FILE_MANIFEST_NAME in zf.namelist():
        try:
            manifest = json.loads(zf.read(JOB_FILE_MANIFEST_NAME).decode("utf-8"))
        except Exception:
            manifest = None
    orig_title = (manifest or {}).get("meta", {}).get("title") or Path(upload.filename).stem

    job_id = uuid.uuid4().hex[:10]  # always a fresh id, so importing twice never collides

    if location:
        try:
            parent = Path(location).expanduser()
            parent.mkdir(parents=True, exist_ok=True)
        except OSError as e:
            return jsonify({"error": f"Could not create/access '{location}': {e}"}), 400
        d = parent / f"{_safe_slug(orig_title, 'job')}_{job_id}"
    else:
        d = JOBS_DIR / job_id
    try:
        d.mkdir(parents=True, exist_ok=False)
    except OSError as e:
        return jsonify({"error": f"Could not create job folder at '{d}': {e}"}), 400

    for name in zf.namelist():
        if name == JOB_FILE_MANIFEST_NAME or name.endswith("/"):
            continue
        # Guard against zip-slip (a malicious/corrupt archive entry trying
        # to write outside the target folder via '..' segments).
        dest = (d / name).resolve()
        if d.resolve() not in dest.parents and dest != d.resolve():
            continue
        dest.parent.mkdir(parents=True, exist_ok=True)
        with zf.open(name) as src, open(dest, "wb") as out:
            shutil.copyfileobj(src, out)
    zf.close()

    # Re-stamp meta.json with the new job id / import time, but keep every
    # other field (title, stage, active-site, etc.) exactly as exported so
    # the project genuinely resumes where it left off.
    meta = (manifest or {}).get("meta") or {}
    meta_file = d / "meta.json"
    if meta_file.exists():
        try:
            meta = json.loads(meta_file.read_text())
        except Exception:
            pass
    meta["title"] = meta.get("title") or orig_title
    meta["imported_at"] = time.time()
    if location:
        meta["location"] = str(d)
    meta_file.write_text(json.dumps(meta))

    if location:
        JOB_LOCATIONS[job_id] = str(d)
        _save_job_locations()
    new_job_state(job_id)

    return jsonify({"id": job_id, **meta})


@app.route("/api/jobs/open_path", methods=["POST"])
def open_job_path():
    """Opens an existing, already-unzipped job folder directly from disk by
    path — e.g. one saved via Settings' jobs_dir, one restored by unzipping
    a Job File by hand, or one shared over a network drive — without
    copying or re-importing it. The folder is registered as a job in place
    (see JOB_LOCATIONS) so its files, stage, and results show up exactly as
    they were left."""
    body = request.get_json(force=True, silent=True) or {}
    path_str = (body.get("path") or "").strip()
    if not path_str:
        return jsonify({"error": "Provide a folder path to open."}), 400
    d = Path(path_str).expanduser()
    if not d.exists():
        return jsonify({"error": f"'{d}' does not exist."}), 400
    if not d.is_dir():
        return jsonify({"error": f"'{d}' is not a folder."}), 400

    # If this exact folder is already open under some job id, just reuse it
    # instead of registering a duplicate entry.
    resolved = str(d.resolve())
    for existing_id, existing_loc in JOB_LOCATIONS.items():
        if str(Path(existing_loc).resolve()) == resolved:
            return jsonify({"id": existing_id, **read_meta(existing_id), "reopened": True})
    if (JOBS_DIR / d.name).resolve() == d.resolve():
        return jsonify({"id": d.name, **read_meta(d.name), "reopened": True})

    meta_file = d / "meta.json"
    if meta_file.exists():
        try:
            meta = json.loads(meta_file.read_text())
        except Exception:
            meta = {}
    else:
        meta = {}
    meta.setdefault("title", d.name)
    meta.setdefault("stage", "new")
    meta.setdefault("created", time.time())
    meta["location"] = resolved
    meta["opened_at"] = time.time()
    meta_file.write_text(json.dumps(meta))

    job_id = uuid.uuid4().hex[:10]
    JOB_LOCATIONS[job_id] = resolved
    _save_job_locations()
    new_job_state(job_id)
    return jsonify({"id": job_id, **meta})


@app.route("/api/readme", methods=["GET"])
def get_readme():
    """Serves the project README as plain text, used by the Help/Scripts menu."""
    readme = (BASE_DIR / ".." / "README.md").resolve()
    if readme.exists():
        return Response(readme.read_text(), mimetype="text/plain")
    return Response("README.md not found.", mimetype="text/plain")


# --------------------------------------------------------------------------
# Stage 1: System Preparation
# --------------------------------------------------------------------------

@app.route("/api/jobs/<job_id>/upload", methods=["POST"])
def upload_pdb(job_id):
    d = job_path(job_id)
    if "file" not in request.files:
        return jsonify({"error": "no file provided"}), 400
    f = request.files["file"]
    dest = d / "input.pdb"
    f.save(str(dest))
    # A new input.pdb is a different structure — any previously saved
    # active_site (from /pocket/center on a reference ligand/residues, an
    # fpocket pick, or a manual entry) was resolved from that *old*
    # structure's atom coordinates and no longer means anything against
    # this one. Clearing it here (rather than leaving it sticky) matches
    # how ligand_params_ready is cleared at every point its underlying
    # coordinates actually change. dock_center/dock_size are left as-is —
    # they're already overwritten fresh on every /dock/run and never read
    # as a standalone signal outside of that.
    update_meta(job_id, stage="uploaded", input_file="input.pdb", active_site=None)
    return jsonify({"saved": "input.pdb"})


@app.route("/api/jobs/<job_id>/prep/fix", methods=["POST"])
def prep_fix(job_id):
    """Repair structure with PDBFixer: missing atoms/residues, remove heterogens."""
    err = ensure_tool("pdbfixer")
    if err:
        return jsonify({"error": err}), 500

    d = job_path(job_id)
    opts = request.get_json(force=True, silent=True) or {}
    keep_water = opts.get("keep_water", False)
    add_hydrogens = opts.get("add_hydrogens", True)
    ph = opts.get("ph", 7.0)

    cmd = [
        "pdbfixer", "input.pdb",
        "--output", "fixed.pdb",
        "--add-atoms", "all",
        "--replace-nonstandard",
    ]
    # pdbfixer's actual CLI flag is --keep-heterogens={all,water,none} — there
    # is no --remove-heterogens / --keep-water flag (that was a bug: those
    # invalid options make pdbfixer's optparse reject the whole command with
    # "no such option", so 'fixed.pdb' was never produced and every prep run
    # with keep_water off failed silently at this very first step).
    cmd += ["--keep-heterogens", "water" if keep_water else "none"]
    if add_hydrogens:
        cmd += ["--add-residues", "--ph", str(ph)]

    def worker():
        rc = run_logged(job_id, cmd, d, "pdbfixer")
        if rc == 0:
            update_meta(job_id, stage="fixed")

    new_job_state(job_id)
    threading.Thread(target=worker, daemon=True).start()
    return jsonify({"started": True})


@app.route("/api/jobs/<job_id>/prep/protonate", methods=["POST"])
def prep_protonate(job_id):
    """Assign protonation states with PDB2PQR (PROPKA3 backend)."""
    err = ensure_tool("pdb2pqr30") or ensure_tool("pdb2pqr")
    tool = "pdb2pqr30" if shutil.which("pdb2pqr30") else "pdb2pqr"
    d = job_path(job_id)
    opts = request.get_json(force=True, silent=True) or {}
    ph = opts.get("ph", 7.0)
    ff = opts.get("forcefield", "AMBER")
    src = "fixed.pdb" if (d / "fixed.pdb").exists() else "input.pdb"

    cmd = [
        tool,
        "--ff", ff,
        "--with-ph", str(ph),
        "--titration-state-method", "propka",
        # PDB2PQR's native output (.pqr) has non-standard per-atom radius/
        # charge columns that GROMACS's pdb2gmx can't read (it only accepts
        # .gro/.g96/.pdb/.brk/.ent/.esp/.tpr) — without --pdb-output, the
        # very next step ('Assign Force Field') fails outright on any job
        # that used Protonate first. --pdb-output writes a real PDB
        # alongside the .pqr, which is what Assign Force Field now reads.
        "--pdb-output", "protonated.pdb",
        src, "protonated.pqr",
    ]

    def worker():
        rc = run_logged(job_id, cmd, d, "pdb2pqr+propka")
        if rc == 0:
            update_meta(job_id, stage="protonated")

    new_job_state(job_id)
    threading.Thread(target=worker, daemon=True).start()
    return jsonify({"started": True})


@app.route("/api/jobs/<job_id>/prep/topology", methods=["POST"])
def prep_topology(job_id):
    """gmx pdb2gmx: assign force field, generate topology."""
    err = ensure_tool("gmx")
    if err:
        return jsonify({"error": err}), 500

    d = job_path(job_id)
    opts = request.get_json(force=True, silent=True) or {}
    ff = opts.get("forcefield", "amber99sb-ildn")
    water = opts.get("water_model", "tip3p")

    src = None
    for candidate in ("protonated.pdb", "fixed.pdb", "input.pdb"):
        if (d / candidate).exists():
            src = candidate
            break
    if not src:
        return jsonify({"error": "no structure found — upload a PDB first"}), 400

    # Guarantee pdb2gmx never sees a cocrystallized ligand, even if Fix/
    # Protonate were skipped and 'src' is the raw uploaded input.pdb (see
    # _strip_non_water_hetatm for why this is unconditional).
    removed = _strip_non_water_hetatm(d / src, d / "protein_only_for_gmx.pdb")
    if removed:
        log_line(job_id, f"Stripped {removed} non-water HETATM atom(s) from {src} "
                          f"before pdb2gmx (ligand/cofactor — not part of the protein topology).")
    pdb2gmx_src = "protein_only_for_gmx.pdb"

    cmd = [
        "gmx", "pdb2gmx",
        "-f", pdb2gmx_src,
        "-o", "processed.gro",
        "-p", "topol.top",
        "-ff", ff,
        "-water", water,
        "-ignh",
    ]

    def worker():
        rc = run_logged(job_id, cmd, d, "gmx pdb2gmx")
        if rc == 0:
            _backup_topol(d)
            update_meta(job_id, stage="topology", forcefield=ff, water_model=water)

    new_job_state(job_id)
    threading.Thread(target=worker, daemon=True).start()
    return jsonify({"started": True})


@app.route("/api/jobs/<job_id>/prep/box", methods=["POST"])
def prep_box(job_id):
    """gmx editconf: define the periodic box."""
    d = job_path(job_id)
    opts = request.get_json(force=True, silent=True) or {}
    box_type = opts.get("box_type", "dodecahedron")
    distance = opts.get("distance", 1.0)

    cmd = [
        "gmx", "editconf",
        "-f", "processed.gro",
        "-o", "boxed.gro",
        "-c",
        "-d", str(distance),
        "-bt", box_type,
    ]

    def worker():
        rc = run_logged(job_id, cmd, d, "gmx editconf")
        if rc == 0:
            update_meta(job_id, stage="boxed")

    new_job_state(job_id)
    threading.Thread(target=worker, daemon=True).start()
    return jsonify({"started": True})


@app.route("/api/jobs/<job_id>/prep/solvate", methods=["POST"])
def prep_solvate(job_id):
    """gmx solvate: fill box with a pre-equilibrated water model."""
    d = job_path(job_id)
    opts = request.get_json(force=True, silent=True) or {}
    water_box = opts.get("water_box", "spc216.gro")

    cmd = [
        "gmx", "solvate",
        "-cp", "boxed.gro",
        "-cs", water_box,
        "-o", "solvated.gro",
        "-p", "topol.top",
    ]

    def worker():
        _restore_topol_if_backed_up(d, job_id)
        rc = run_logged(job_id, cmd, d, "gmx solvate")
        if rc == 0:
            # Second snapshot, taken right after solvate (protein +
            # correct SOL count, no ions yet) — restored before genion so
            # re-running Ions alone doesn't double-subtract from SOL.
            shutil.copy2(str(d / "topol.top"), str(d / "topol.top.postsolvate"))
            update_meta(job_id, stage="solvated")

    new_job_state(job_id)
    threading.Thread(target=worker, daemon=True).start()
    return jsonify({"started": True})


@app.route("/api/jobs/<job_id>/prep/ions", methods=["POST"])
def prep_ions(job_id):
    """gmx grompp (dummy ion.mdp) + gmx genion: neutralize and set molarity."""
    d = job_path(job_id)
    opts = request.get_json(force=True, silent=True) or {}
    conc = opts.get("conc", 0.15)
    pname = opts.get("pname", "NA")
    nname = opts.get("nname", "CL")
    neutral = opts.get("neutral", True)

    # minimal ions.mdp is required by grompp even though no real run happens
    ions_mdp = d / "ions.mdp"
    if not ions_mdp.exists():
        ions_mdp.write_text(
            "; minimal mdp for grompp preprocessing before genion\n"
            "integrator = steep\nemtol = 1000.0\nemstep = 0.01\nnsteps = 0\n"
            "cutoff-scheme = Verlet\ncoulombtype = PME\nrcoulomb = 1.0\n"
            "rvdw = 1.0\npbc = xyz\n"
        )

    def worker():
        postsolvate_backup = d / "topol.top.postsolvate"
        if postsolvate_backup.exists():
            shutil.copy2(str(postsolvate_backup), str(d / "topol.top"))
            log_line(job_id, "Restored topol.top from its post-solvate snapshot before "
                              "genion, so re-running Ions alone doesn't double-subtract SOL.")
        rc1 = run_logged(
            job_id,
            ["gmx", "grompp", "-f", "ions.mdp", "-c", "solvated.gro",
             "-p", "topol.top", "-o", "ions.tpr", "-maxwarn", "2"],
            d, "gmx grompp (pre-genion)",
        )
        if rc1 != 0:
            return
        genion_cmd = [
            "gmx", "genion",
            "-s", "ions.tpr",
            "-o", "solvated_ions.gro",
            "-p", "topol.top",
            "-pname", pname, "-nname", nname,
            "-conc", str(conc),
        ]
        if neutral:
            genion_cmd.append("-neutral")
        # genion prompts for a group to replace (usually SOL) — feed it via stdin
        with JOB_LOCK:
            JOB_STATE[job_id]["log"].append(f"\n$ [gmx genion] {' '.join(genion_cmd)}")
        proc = subprocess.Popen(
            genion_cmd, cwd=str(d),
            stdin=subprocess.PIPE, stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, text=True, bufsize=1,
        )
        out, _ = proc.communicate(input="SOL\n")
        with JOB_LOCK:
            for line in out.splitlines():
                JOB_STATE[job_id]["log"].append(line)
            JOB_STATE[job_id]["returncode"] = proc.returncode
            JOB_STATE[job_id]["status"] = "done" if proc.returncode == 0 else "error"
        if proc.returncode == 0:
            update_meta(job_id, stage="ionized")
        else:
            log_error("subprocess", f"[gmx genion] '{' '.join(genion_cmd)}' exited {proc.returncode}\n{out[-2000:]}", job_id)

    new_job_state(job_id)
    threading.Thread(target=worker, daemon=True).start()
    return jsonify({"started": True})


# --------------------------------------------------------------------------
# Stage 2: MD Run  (relax -> NVT -> NPT -> production, staged .mdp pipeline)
# --------------------------------------------------------------------------

MDP_TEMPLATES = {
    "em": """; Energy minimization
integrator      = steep
emtol           = 200.0
emstep          = 0.01
nsteps          = {nsteps}
cutoff-scheme   = Verlet
coulombtype     = PME
rcoulomb        = 1.0
rvdw            = 1.0
pbc             = xyz
""",
    "nvt": """; NVT equilibration
define          = -DPOSRES -DPOSRES_LIGAND
integrator      = md
nsteps          = {nsteps}
dt              = {dt}
continuation    = no
constraint-algorithm = lincs
constraints     = h-bonds
cutoff-scheme   = Verlet
coulombtype     = PME
rcoulomb        = 1.0
rvdw            = 1.0
tcoupl          = v-rescale
tc-grps         = Protein Non-Protein
tau-t           = 0.1 0.1
ref-t           = {temperature} {temperature}
pcoupl          = no
pbc             = xyz
gen-vel         = yes
gen-temp        = {temperature}
""",
    "npt": """; NPT equilibration
define          = -DPOSRES -DPOSRES_LIGAND
integrator      = md
nsteps          = {nsteps}
dt              = {dt}
continuation    = yes
constraint-algorithm = lincs
constraints     = h-bonds
cutoff-scheme   = Verlet
coulombtype     = PME
rcoulomb        = 1.0
rvdw            = 1.0
tcoupl          = v-rescale
tc-grps         = Protein Non-Protein
tau-t           = 0.1 0.1
ref-t           = {temperature} {temperature}
pcoupl          = {barostat}
pcoupltype      = isotropic
tau-p           = 2.0
ref-p           = {pressure}
compressibility = 4.5e-5
pbc             = xyz
gen-vel         = no
""",
    "md": """; Production MD
integrator      = md
nsteps          = {nsteps}
dt              = {dt}
continuation    = yes
constraint-algorithm = lincs
constraints     = h-bonds
cutoff-scheme   = Verlet
coulombtype     = PME
rcoulomb        = 1.0
rvdw            = 1.0
tcoupl          = v-rescale
tc-grps         = Protein Non-Protein
tau-t           = 0.1 0.1
ref-t           = {temperature} {temperature}
pcoupl          = {barostat}
pcoupltype      = isotropic
tau-p           = 2.0
ref-p           = {pressure}
compressibility = 4.5e-5
pbc             = xyz
gen-vel         = no
nstxout-compressed = {nstxout}
""",
}

STAGE_INPUT_GRO = {
    "em": "solvated_ions.gro",
    "nvt": "em.gro",
    "npt": "nvt.gro",
    "md": "npt.gro",
}


def _generate_mdp_sync(job_id: str, d: Path, opts: dict) -> dict:
    """Core of 'Generate .mdp Files' — pure file-writing, no subprocess.
    Shared by the interactive route and Batch Screening.

    Durations are entered the way people actually think about them —
    minimization in steps, equilibration in picoseconds, production in
    nanoseconds — and converted to GROMACS steps here using dt (default
    2 fs). Energy minimization has no physical timestep, so it stays in
    steps."""
    dt = float(opts.get("dt", 0.002))  # ps/step, i.e. 2 fs default
    em_steps = int(opts.get("em_steps", 5000))
    nvt_ps = float(opts.get("nvt_ps", 100))
    npt_ps = float(opts.get("npt_ps", 100))
    production_ns = float(opts.get("production_ns", 10))

    params = {
        "temperature": opts.get("temperature", 300),
        "pressure": opts.get("pressure", 1.0),
        "barostat": opts.get("barostat", "c-rescale"),
        "nstxout": opts.get("nstxout", 5000),
        "dt": dt,
    }
    stage_nsteps = {
        "em": em_steps,
        "nvt": max(1, round(nvt_ps / dt)),
        "npt": max(1, round(npt_ps / dt)),
        "md": max(1, round(production_ns * 1000 / dt)),
    }

    written = []
    for stage, template in MDP_TEMPLATES.items():
        p = dict(params)
        p["nsteps"] = stage_nsteps[stage]
        content = template.format(**p)
        (d / f"{stage}.mdp").write_text(content)
        written.append(f"{stage}.mdp")

    update_meta(job_id, stage="mdp_ready")
    return {"written": written, "stage_nsteps": stage_nsteps, "dt": dt, "production_ns": production_ns}


@app.route("/api/jobs/<job_id>/md/mdp", methods=["POST"])
def generate_mdp(job_id):
    """Write em/nvt/npt/md .mdp files from UI parameters."""
    d = job_path(job_id)
    opts = request.get_json(force=True, silent=True) or {}
    return jsonify(_generate_mdp_sync(job_id, d, opts))


def _run_md_stage_blocking_sync(job_id: str, d: Path, stage: str, use_gpu: bool = False) -> tuple[bool, str | None]:
    """Core of 'Run Staged MD': one gmx grompp + gmx mdrun stage (em, nvt,
    npt, or md), blocking until it finishes. Shared by the interactive
    route (backgrounded in its own thread) and Batch Screening (called
    directly inside the batch worker thread, stage by stage)."""
    input_gro = STAGE_INPUT_GRO[stage]
    if not (d / input_gro).exists():
        return False, f"missing input {input_gro} — run previous stage first"
    if not (d / f"{stage}.mdp").exists():
        return False, f"missing {stage}.mdp — generate mdp files first"

    grompp_cmd = [
        "gmx", "grompp",
        "-f", f"{stage}.mdp",
        "-c", input_gro,
        "-p", "topol.top",
        "-o", f"{stage}.tpr",
        "-maxwarn", "2",
    ]
    if stage in ("nvt", "npt"):
        grompp_cmd += ["-r", input_gro]  # restraint reference

    cpt = checkpoint_path_for(d, stage)
    mdrun_cmd = ["gmx", "mdrun", "-deffnm", stage, "-v", "-cpt", "2", "-cpo", str(cpt)]
    mdrun_cmd += gpu_flags(use_gpu)
    total_steps = read_mdp_nsteps(d, stage)

    rc1 = run_logged(job_id, grompp_cmd, d, f"gmx grompp ({stage})")
    if rc1 != 0:
        return False, f"gmx grompp failed for stage '{stage}' — see log above."
    run_mdrun_controllable(job_id, mdrun_cmd, d, f"gmx mdrun ({stage})", total_steps)

    # NOTE: don't trust the raw return code here. GROMACS' mdrun does a
    # graceful stop on SIGINT (Pause) — checkpoint written, clean exit,
    # *return code 0* — identical to a run that actually completed all its
    # steps. run_mdrun_controllable already resolved the real outcome via
    # the process registry (killed/paused/done), so check that instead.
    with JOB_LOCK:
        run_status = JOB_STATE.get(job_id, {}).get("status")
    if run_status != "done":
        return False, f"gmx mdrun did not complete stage '{stage}' (status: {run_status})."

    update_meta(job_id, stage=f"{stage}_done")
    if stage == "md":  # production run finished — export the trajectory
        export_md_output(job_id, d, [
            "md.gro", "md.xtc", "md.trr", "md.edr", "md.log", "md.cpt", "md.tpr", "topol.top",
        ])
    return True, None


@app.route("/api/jobs/<job_id>/md/run/<stage>", methods=["POST"])
def run_md_stage(job_id, stage):
    """Run one stage of grompp + mdrun (em, nvt, npt, or md)."""
    if stage not in ("em", "nvt", "npt", "md"):
        return jsonify({"error": "stage must be em, nvt, npt, or md"}), 400

    err = ensure_tool("gmx")
    if err:
        return jsonify({"error": err}), 500

    d = job_path(job_id)
    opts = request.get_json(force=True, silent=True) or {}
    requested_gpu = bool(opts.get("gpu", False))
    use_gpu, gpu_warning = resolve_gpu_flag(requested_gpu)

    if not (d / STAGE_INPUT_GRO[stage]).exists():
        return jsonify({"error": f"missing input {STAGE_INPUT_GRO[stage]} — run previous stage first"}), 400
    if not (d / f"{stage}.mdp").exists():
        return jsonify({"error": f"missing {stage}.mdp — generate mdp files first"}), 400

    def worker():
        _run_md_stage_blocking_sync(job_id, d, stage, use_gpu)

    new_job_state(job_id)
    if gpu_warning:
        log_line(job_id, f"NOTE: {gpu_warning}")
    threading.Thread(target=worker, daemon=True).start()
    return jsonify({"started": True, "stage": stage, "gpu": use_gpu,
                     "gpu_requested": requested_gpu, "gpu_warning": gpu_warning})


@app.route("/api/jobs/<job_id>/md/pause", methods=["POST"])
def md_pause(job_id):
    """Sends gmx mdrun a soft-stop signal: it finishes the current step,
    writes a checkpoint, and exits cleanly — safe to Resume later."""
    with MDRUN_LOCK:
        entry = MDRUN_REGISTRY.get(job_id)
        if not entry or entry.get("phase") != "running":
            return jsonify({"error": "no GROMACS mdrun is currently running for this job"}), 400
        entry["phase"] = "pause_requested"
        proc = entry["proc"]
    try:
        proc.send_signal(signal.SIGINT)
    except ProcessLookupError:
        pass
    log_line(job_id, "Pause requested — gmx mdrun will checkpoint and stop after the current step.")
    return jsonify({"pausing": True})


@app.route("/api/jobs/<job_id>/md/kill", methods=["POST"])
def md_kill(job_id):
    """Immediately terminates gmx mdrun (SIGKILL). Whatever was already
    written to disk (files + the last periodic checkpoint, at most ~2 min
    old) is kept — nothing more than that is lost."""
    with MDRUN_LOCK:
        entry = MDRUN_REGISTRY.get(job_id)
        if not entry:
            return jsonify({"error": "no GROMACS mdrun is currently running for this job"}), 400
        entry["phase"] = "killed"
        proc = entry["proc"]
    try:
        os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
    except (ProcessLookupError, OSError):
        try:
            proc.kill()
        except Exception:
            pass
    log_line(job_id, "Kill requested — mdrun terminated immediately. Progress since the last "
                      "checkpoint (saved every ~2 min) is lost; everything before that is kept.")
    return jsonify({"killed": True})


@app.route("/api/jobs/<job_id>/md/resume/<stage>", methods=["POST"])
def md_resume(job_id, stage):
    """Restarts gmx mdrun for this stage from its last checkpoint (-cpi),
    appending to the existing trajectory/energy/log files rather than
    overwriting them."""
    if stage not in ("em", "nvt", "npt", "md"):
        return jsonify({"error": "stage must be em, nvt, npt, or md"}), 400
    err = ensure_tool("gmx")
    if err:
        return jsonify({"error": err}), 500
    d = job_path(job_id)
    cpt = checkpoint_path_for(d, stage)
    if not cpt.exists():
        return jsonify({"error": f"no checkpoint found for stage '{stage}' at {cpt} — "
                                   f"nothing to resume from (use Start instead)"}), 400
    with MDRUN_LOCK:
        entry = MDRUN_REGISTRY.get(job_id)
        if entry and entry.get("phase") == "running":
            return jsonify({"error": "a GROMACS run is already active for this job"}), 400

    opts = request.get_json(force=True, silent=True) or {}
    requested_gpu = bool(opts.get("gpu", False))
    use_gpu, gpu_warning = resolve_gpu_flag(requested_gpu)
    mdrun_cmd = ["gmx", "mdrun", "-deffnm", stage, "-v", "-cpt", "2",
                 "-cpo", str(cpt), "-cpi", str(cpt), "-append"]
    mdrun_cmd += gpu_flags(use_gpu)
    total_steps = read_mdp_nsteps(d, stage)
    # So the progress bar picks up where the checkpoint left off instead
    # of visibly resetting to 0% and jumping once gmx's first -v line
    # arrives — best-effort only, never blocks the resume if it fails.
    resume_from_step = read_checkpoint_step(cpt)

    def worker():
        run_mdrun_controllable(job_id, mdrun_cmd, d, f"gmx mdrun ({stage}, resumed)",
                                total_steps, initial_step=resume_from_step)
        # Same rc==0-on-graceful-SIGINT trap as the non-resume path: check
        # the resolved status (paused/killed/done), not the raw exit code.
        with JOB_LOCK:
            run_status = JOB_STATE.get(job_id, {}).get("status")
        if run_status == "done":
            update_meta(job_id, stage=f"{stage}_done")

    new_job_state(job_id)
    if gpu_warning:
        log_line(job_id, f"NOTE: {gpu_warning}")
    threading.Thread(target=worker, daemon=True).start()
    return jsonify({"started": True, "resumed": True, "stage": stage, "gpu": use_gpu,
                     "gpu_requested": requested_gpu, "gpu_warning": gpu_warning,
                     "resume_from_step": resume_from_step, "total_steps": total_steps})


@app.route("/api/jobs/<job_id>/md/restart/<stage>", methods=["POST"])
def md_restart(job_id, stage):
    """'Start again from scratch': clears this stage's checkpoint, log,
    trajectory, energy, and .tpr files so the next Start begins at step 0.
    Refuses while a run for this job is actively in progress."""
    if stage not in ("em", "nvt", "npt", "md"):
        return jsonify({"error": "stage must be em, nvt, npt, or md"}), 400
    d = job_path(job_id)
    with MDRUN_LOCK:
        entry = MDRUN_REGISTRY.get(job_id)
        if entry and entry.get("phase") == "running":
            return jsonify({"error": "pause or kill the current run before restarting from scratch"}), 400

    removed = []
    for ext in (".log", ".xtc", ".trr", ".edr", ".gro", ".tpr", ".cpo"):
        f = d / f"{stage}{ext}"
        if f.exists():
            f.unlink()
            removed.append(f.name)
    cpt = checkpoint_path_for(d, stage)
    if cpt.exists():
        cpt.unlink()
        removed.append(str(cpt))
    prev_cpt = cpt.with_name(cpt.stem + "_prev.cpt")
    if prev_cpt.exists():
        prev_cpt.unlink()
        removed.append(str(prev_cpt))

    new_job_state(job_id)
    log_line(job_id, f"Cleared previous '{stage}' progress: "
                      f"{', '.join(removed) if removed else '(nothing to clear)'}. "
                      f"Click Start to run this stage again from step 0.")
    return jsonify({"cleared": removed})


@app.route("/api/jobs/<job_id>/md/estimate/<stage>", methods=["POST"])
def md_estimate(job_id, stage):
    """Runs a short real benchmark (a few hundred steps) of this stage's
    .tpr on GPU or CPU, reads GROMACS's own reported ns/day performance,
    and extrapolates a wall-clock estimate for the full run — so you can
    compare GPU vs CPU-only before committing to the whole simulation."""
    if stage not in ("em", "nvt", "npt", "md"):
        return jsonify({"error": "stage must be em, nvt, npt, or md"}), 400
    err = ensure_tool("gmx")
    if err:
        return jsonify({"error": err}), 500
    d = job_path(job_id)
    if not (d / f"{stage}.tpr").exists():
        return jsonify({"error": f"missing {stage}.tpr — run grompp for this stage first"}), 400

    opts = request.get_json(force=True, silent=True) or {}
    requested_gpu = bool(opts.get("gpu", False))
    use_gpu, gpu_warning = resolve_gpu_flag(requested_gpu)
    bench_steps = int(opts.get("bench_steps", 200))
    total_steps = read_mdp_nsteps(d, stage) or bench_steps
    dt_ps = read_mdp_dt(d, stage)

    bench_name = f"_bench_{stage}_{uuid.uuid4().hex[:6]}"
    cmd = ["gmx", "mdrun", "-s", f"{stage}.tpr", "-deffnm", bench_name,
           "-nsteps", str(bench_steps), "-v", "-noconfout"]
    cmd += gpu_flags(use_gpu)
    try:
        proc = subprocess.run(cmd, cwd=str(d), capture_output=True, text=True, timeout=600)
        output = proc.stdout + proc.stderr
    except subprocess.TimeoutExpired as e:
        output = (e.stdout or "") + (e.stderr or "")
        proc = None
    finally:
        for f in d.glob(f"{bench_name}*"):
            f.unlink(missing_ok=True)

    m = _MDRUN_PERF_RE.search(output)
    if not m:
        log_error("benchmark", f"[{stage}] estimate benchmark produced no Performance line "
                                f"(rc={proc.returncode if proc else 'timeout'})\n{output[-2000:]}", job_id)
        return jsonify({"error": "Benchmark did not complete cleanly — see Export Error Log for details.",
                         "raw_tail": output[-1000:], "gpu_warning": gpu_warning}), 500

    ns_per_day, hour_per_ns = float(m.group(1)), float(m.group(2))
    total_ns = total_steps * dt_ps / 1000.0
    eta_seconds = total_ns * hour_per_ns * 3600.0
    return jsonify({
        "stage": stage, "mode": "GPU" if use_gpu else "CPU-only",
        "gpu_requested": requested_gpu, "gpu_warning": gpu_warning,
        "bench_steps": bench_steps, "ns_per_day": ns_per_day, "hour_per_ns": hour_per_ns,
        "total_steps": total_steps, "total_ns": round(total_ns, 4),
        "estimated_seconds": round(eta_seconds, 1), "estimated_human": human_duration(eta_seconds),
    })


@app.route("/api/system/gpu", methods=["GET"])
def system_gpu():
    """Live GPU utilization/efficiency via nvidia-smi (if present), plus
    the software 'Enable GPU' switch (Settings/notebook), so the UI can
    tell apart 'no GPU hardware' from 'GPU present but turned off'."""
    force = request.args.get("force", "").lower() in ("1", "true", "yes")
    status = system_gpu_status(force=force)
    return jsonify({**status, "gpu_enabled": GPU_ENABLED})


@app.route("/api/system/gpu/toggle", methods=["POST"])
def system_gpu_toggle():
    """Dedicated on/off switch for the GPU master setting — a thin
    convenience wrapper around POST /api/settings so the frontend toggle
    doesn't have to resend every other settings field just to flip this
    one flag. Persists immediately, same as the full settings endpoint."""
    global GPU_ENABLED, SETTINGS
    opts = request.get_json(force=True, silent=True) or {}
    if "enabled" not in opts:
        return jsonify({"error": "missing 'enabled' (true/false) in request body"}), 400
    GPU_ENABLED = bool(opts["enabled"])
    SETTINGS = {**SETTINGS, "gpu_enabled": GPU_ENABLED}
    save_settings(SETTINGS)
    status = system_gpu_status(force=True)
    return jsonify({"gpu_enabled": GPU_ENABLED, **status})


# --------------------------------------------------------------------------
# Stage 3: Ligand Preparation (RDKit from SMILES, or upload + Open Babel)
# --------------------------------------------------------------------------

def log_line(job_id: str, text: str):
    """Append one line to a job's console log outside the subprocess-based
    run_logged() path — used by worker functions that call into Python
    APIs (RDKit, AmberTools helpers, acpype) directly rather than a single
    CLI tool."""
    with JOB_LOCK:
        JOB_STATE.setdefault(job_id, {"log": [], "status": "idle", "returncode": None})
        JOB_STATE[job_id]["log"].append(text)


def job_running(job_id: str):
    # setdefault (not a bare index) so this never KeyErrors on a job whose
    # JOB_STATE entry doesn't exist yet in *this* process — e.g. a batch
    # child job created before a server restart, whose in-memory state was
    # lost even though its files/meta.json are still on disk and still
    # runnable.
    with JOB_LOCK:
        JOB_STATE.setdefault(job_id, {"log": [], "status": "idle", "returncode": None})
        JOB_STATE[job_id]["status"] = "running"
        # Multi-command workers (dock_run, complex_build, ...) call this
        # once up front, then run_logged() (per sub-command) drives the
        # real progress_pct/elapsed_seconds/stoppable fields from here on —
        # these are just sane pre-first-subprocess defaults so the frontend
        # bar doesn't render blank in the brief window before that.
        JOB_STATE[job_id].setdefault("progress_pct", 0.0)
        JOB_STATE[job_id].setdefault("progress_indeterminate", True)
        JOB_STATE[job_id].setdefault("elapsed_seconds", 0.0)
        JOB_STATE[job_id]["stoppable"] = True


def job_finish(job_id: str, ok: bool, err: str | None = None, step: str | None = None):
    """Finishes a job driven by a direct Python-API worker (RDKit, acpype,
    MDAnalysis, ...) rather than run_logged()'s subprocess path. `step`
    should name the logical stage (e.g. 'Ligand from SMILES') so a failure
    here gets the same structured step/reason/fix treatment as a failed
    subprocess — these workers don't have a `cmd` list to introspect for
    filenames, so error_info.command/input_file/output_file are omitted."""
    with JOB_LOCK:
        JOB_STATE.setdefault(job_id, {"log": [], "status": "idle", "returncode": None})
        if err:
            JOB_STATE[job_id]["log"].append(f"ERROR: {err}")
        JOB_STATE[job_id]["status"] = "done" if ok else "error"
        JOB_STATE[job_id]["returncode"] = 0 if ok else -1
        JOB_STATE[job_id]["stoppable"] = False
        JOB_STATE[job_id]["progress_pct"] = 100.0 if ok else JOB_STATE[job_id].get("progress_pct", 0.0)
        if ok:
            JOB_STATE[job_id]["error_info"] = None
        elif err:
            resolved_step = step or JOB_STATE[job_id].get("current_step_name") or "this step"
            reason, fix = None, None
            for pattern, r, f in _ERROR_HINTS:
                if pattern.search(err):
                    reason, fix = r, f
                    break
            if reason is None:
                reason = err
                fix = ("Check the console log for more detail, or use Export Error Log. "
                       "If this looks like a missing package, see README.md's dependency list.")
            JOB_STATE[job_id]["error_info"] = {
                "step": resolved_step,
                "command": None,
                "input_file": None,
                "output_file": None,
                "returncode": -1,
                "reason": reason,
                "suggested_fix": fix,
                "log_excerpt": err,
            }
    if err:
        log_error("worker", err, job_id)


def _ligand_from_smiles_sync(job_id: str, d: Path, smiles: str, net_charge, seed: int) -> tuple[bool, int | None, str | None]:
    """Core of 'Ligand from SMILES': parse -> add Hs -> embed 3D (ETKDG) ->
    MMFF minimize -> ligand.pdb. Shared by the interactive route below and
    by Batch Screening (one call per ligand, sequentially in the batch
    worker thread). Returns (ok, formal_charge, error_message)."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    log_line(job_id, f"\n$ [RDKit] parsing SMILES: {smiles}")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return False, None, "RDKit could not parse this SMILES string."
    mol = Chem.AddHs(mol)
    cid = AllChem.EmbedMolecule(mol, randomSeed=seed, useRandomCoords=True)
    if cid != 0:
        return False, None, "3D embedding failed — try a different SMILES."
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    Chem.MolToPDBFile(mol, str(d / "ligand.pdb"))
    formal_charge = Chem.GetFormalCharge(mol)
    log_line(job_id, f"Wrote ligand.pdb  (RDKit formal charge: {formal_charge}, declared net charge: {net_charge})")
    if formal_charge != net_charge:
        log_line(job_id, f"NOTE: RDKit formal charge ({formal_charge}) differs from declared net_charge "
                          f"({net_charge}) — double check protonation state before docking/parameterization.")
    # A brand new ligand.pdb was just written — any previously-parameterized
    # ligand.mol2/.frcmod (and the net_charge that produced them) describe
    # a different molecule/pose now, so Build Complex must not trust them
    # until Parameterize Ligand runs again on this one.
    update_meta(job_id, stage="ligand_ready", ligand_source="smiles", ligand_smiles=smiles,
                ligand_net_charge=net_charge, ligand_params_ready=False)
    return True, formal_charge, None


@app.route("/api/jobs/<job_id>/ligand/smiles", methods=["POST"])
def ligand_from_smiles(job_id):
    """RDKit: parse SMILES -> add Hs -> embed 3D (ETKDG) -> MMFF minimize -> ligand.pdb."""
    err = ensure_pyimport("rdkit")
    if err:
        return jsonify({"error": err}), 500

    d = job_path(job_id)
    opts = request.get_json(force=True, silent=True) or {}
    smiles = (opts.get("smiles") or "").strip()
    if not smiles:
        return jsonify({"error": "smiles is required"}), 400
    net_charge = opts.get("net_charge", 0)
    seed = int(opts.get("seed", 42))

    def worker():
        job_running(job_id)
        try:
            ok, _formal_charge, err_msg = _ligand_from_smiles_sync(job_id, d, smiles, net_charge, seed)
            job_finish(job_id, ok, err_msg)
        except Exception as e:
            job_finish(job_id, False, str(e))

    new_job_state(job_id)
    threading.Thread(target=worker, daemon=True).start()
    return jsonify({"started": True})


@app.route("/api/jobs/<job_id>/ligand/upload", methods=["POST"])
def ligand_upload(job_id):
    """Accepts an uploaded ligand structure file (.pdb/.mol/.mol2/.sdf).
    Non-PDB formats are converted to ligand.pdb via Open Babel."""
    d = job_path(job_id)
    if "file" not in request.files:
        return jsonify({"error": "no file provided"}), 400
    f = request.files["file"]
    ext = Path(f.filename or "").suffix.lower().lstrip(".") or "pdb"
    raw = d / f"ligand_input.{ext}"
    f.save(str(raw))

    if ext == "pdb":
        shutil.copy(raw, d / "ligand.pdb")
        # New ligand.pdb — invalidate any parameterization done on a
        # previous ligand/pose, same reasoning as the SMILES path above.
        update_meta(job_id, stage="ligand_ready", ligand_source="upload", ligand_net_charge=0,
                    ligand_params_ready=False)
        new_job_state(job_id)
        job_running(job_id)
        log_line(job_id, f"Saved uploaded ligand as ligand.pdb (from {raw.name})")
        job_finish(job_id, True)
        return jsonify({"saved": "ligand.pdb"})

    err = ensure_tool("obabel")
    if err:
        return jsonify({"error": err}), 500

    def worker():
        rc = run_logged(job_id, ["obabel", raw.name, "-O", "ligand.pdb"], d, "obabel (ligand upload conversion)")
        if rc == 0:
            update_meta(job_id, stage="ligand_ready", ligand_source="upload", ligand_net_charge=0,
                        ligand_params_ready=False)

    new_job_state(job_id)
    threading.Thread(target=worker, daemon=True).start()
    return jsonify({"started": True})


def _ligand_prepare_pdbqt_sync(job_id: str, d: Path) -> bool:
    """Open Babel: ligand.pdb -> ligand.pdbqt with Gasteiger partial
    charges, rotatable bonds flexible for Vina. Shared by the interactive
    route and Batch Screening."""
    rc = run_logged(
        job_id,
        ["obabel", "ligand.pdb", "-O", "ligand.pdbqt", "--partialcharge", "gasteiger"],
        d, "obabel (ligand -> pdbqt)",
    )
    if rc == 0:
        update_meta(job_id, stage="ligand_pdbqt_ready")
        return True
    return False


@app.route("/api/jobs/<job_id>/ligand/prepare_pdbqt", methods=["POST"])
def ligand_prepare_pdbqt(job_id):
    """Open Babel: ligand.pdb -> ligand.pdbqt with Gasteiger partial charges,
    keeping rotatable bonds flexible for Vina."""
    err = ensure_tool("obabel")
    if err:
        return jsonify({"error": err}), 500
    d = job_path(job_id)
    if not (d / "ligand.pdb").exists():
        return jsonify({"error": "ligand.pdb not found — prepare a ligand (SMILES or upload) first"}), 400

    def worker():
        _ligand_prepare_pdbqt_sync(job_id, d)

    new_job_state(job_id)
    threading.Thread(target=worker, daemon=True).start()
    return jsonify({"started": True})


# --------------------------------------------------------------------------
# Ligand micro-state enumeration (protonation states + tautomers) — RDKit's
# MolStandardize.TautomerEnumerator for tautomers, dimorphite-dl for
# protonation states across a pH range. Runs *before* docking so the docked
# (and later GAFF2-parameterized) ligand is a deliberate choice of
# micro-state instead of whatever RDKit's bare SMILES parse happened to
# produce — a silent, high-impact bug otherwise: the wrong protonation state
# at the target pH gives the wrong net charge, which antechamber/AM1-BCC
# then silently bakes into partial charges with no error raised anywhere.
# --------------------------------------------------------------------------

def _enumerate_ligand_variants(smiles: str, ph_min: float, ph_max: float,
                                enumerate_tautomers: bool, max_variants: int,
                                log_fn=None):
    """Returns a list of variant dicts:
        {"smiles": canonical SMILES, "formal_charge": int, "tautomer_of": parent SMILES or None}
    Embeds no 3D geometry yet — that happens per-variant in the route so one
    variant failing to embed doesn't take down the whole enumeration."""
    from rdkit import Chem
    from rdkit.Chem.MolStandardize import rdMolStandardize

    def log(msg):
        if log_fn:
            log_fn(msg)

    base_mol = Chem.MolFromSmiles(smiles)
    if base_mol is None:
        raise ValueError("RDKit could not parse this SMILES string.")
    base_canonical = Chem.MolToSmiles(base_mol)

    tautomer_smiles = [base_canonical]
    if enumerate_tautomers:
        try:
            enumerator = rdMolStandardize.TautomerEnumerator()
            tauts = enumerator.Enumerate(base_mol)
            tautomer_smiles = sorted({Chem.MolToSmiles(t) for t in tauts})
            log(f"RDKit tautomer enumeration: {len(tautomer_smiles)} tautomer(s) found.")
        except Exception as e:
            log(f"NOTE: tautomer enumeration failed ({e}) — continuing with the input tautomer only.")
            tautomer_smiles = [base_canonical]

    dimorphite_err = ensure_pyimport("dimorphite_dl", "dimorphite-dl")
    if dimorphite_err is not None:
        log(f"NOTE: {dimorphite_err} Protonation-state enumeration skipped "
            f"(tautomers, if any, are still enumerated).")

    variants: dict[str, dict] = {}  # canonical smiles -> variant dict, dedup
    for taut_smi in tautomer_smiles[: max(1, max_variants)]:
        proto_smiles = [taut_smi]
        if dimorphite_err is None:
            try:
                import dimorphite_dl
                result = dimorphite_dl.protonate_smiles(
                    taut_smi, ph_min=ph_min, ph_max=ph_max, max_variants=max_variants,
                )
                proto_smiles = list(result) or [taut_smi]
            except Exception as e:
                log(f"NOTE: protonation enumeration failed for one tautomer ({e}) — kept as-is.")
                proto_smiles = [taut_smi]

        for p_smi in proto_smiles:
            mol = Chem.MolFromSmiles(p_smi)
            if mol is None:
                continue
            canon = Chem.MolToSmiles(mol)
            if canon in variants:
                continue
            variants[canon] = {
                "smiles": canon,
                "formal_charge": Chem.GetFormalCharge(mol),
                "tautomer_of": taut_smi if taut_smi != base_canonical else None,
            }
        if len(variants) >= max_variants:
            break

    if not variants:
        # Never return an empty set — fall back to the bare input structure
        # so the user always has at least one thing to pick.
        variants[base_canonical] = {"smiles": base_canonical,
                                     "formal_charge": Chem.GetFormalCharge(base_mol),
                                     "tautomer_of": None}

    out = list(variants.values())[:max_variants]
    out.sort(key=lambda v: (v["smiles"] != base_canonical, v["smiles"]))
    return out


def _auto_protonate_smiles(smiles: str, ph_min: float = 6.4, ph_max: float = 8.4,
                            canonicalize_tautomer: bool = True) -> tuple[str, int, str]:
    """No-picker, deterministic version of the enumeration above, for
    unattended use (Batch Screening's 'Auto-protonate' option): canonicalize
    to RDKit's chosen tautomer, then take dimorphite-dl's first protonation
    state in the pH window. Returns (final_smiles, formal_charge, note)."""
    from rdkit import Chem
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"RDKit could not parse SMILES: {smiles}")
    note = ""
    if canonicalize_tautomer:
        try:
            from rdkit.Chem.MolStandardize import rdMolStandardize
            mol = rdMolStandardize.TautomerEnumerator().Canonicalize(mol)
        except Exception as e:
            note += f"tautomer canonicalization skipped ({e}); "
    taut_smi = Chem.MolToSmiles(mol)

    dimorphite_err = ensure_pyimport("dimorphite_dl", "dimorphite-dl")
    if dimorphite_err is not None:
        note += "dimorphite-dl not installed, protonation state left as parsed"
        return taut_smi, Chem.GetFormalCharge(mol), note
    try:
        import dimorphite_dl
        result = dimorphite_dl.protonate_smiles(taut_smi, ph_min=ph_min, ph_max=ph_max, max_variants=1)
        final_smi = (list(result) or [taut_smi])[0]
        final_mol = Chem.MolFromSmiles(final_smi)
        if final_mol is None:
            note += "protonation output failed to reparse, kept original"
            return taut_smi, Chem.GetFormalCharge(mol), note
        return final_smi, Chem.GetFormalCharge(final_mol), note
    except Exception as e:
        note += f"protonation enumeration failed ({e}), kept original"
        return taut_smi, Chem.GetFormalCharge(mol), note


@app.route("/api/jobs/<job_id>/ligand/enumerate", methods=["POST"])
def ligand_enumerate(job_id):
    """RDKit tautomer enumeration + dimorphite-dl protonation-state
    enumeration across a pH range, from a SMILES string. Writes one 3D
    (ETKDG-embedded, MMFF-minimized) PDB per unique variant into
    ligand_variants/, plus a manifest.json the UI reads to build the picker
    ('Select a Micro-State' below, in the Ligand & Pocket tab). Nothing here
    overwrites ligand.pdb — that only happens once a variant is explicitly
    selected via /ligand/select_variant."""
    err = ensure_pyimport("rdkit")
    if err:
        return jsonify({"error": err}), 500

    d = job_path(job_id)
    opts = request.get_json(force=True, silent=True) or {}
    smiles = (opts.get("smiles") or "").strip()
    if not smiles:
        return jsonify({"error": "smiles is required"}), 400
    ph_min = float(opts.get("ph_min", 6.4))
    ph_max = float(opts.get("ph_max", 8.4))
    enumerate_tautomers = bool(opts.get("enumerate_tautomers", True))
    max_variants = max(1, min(int(opts.get("max_variants", 16)), 64))
    seed = int(opts.get("seed", 42))

    def worker():
        job_running(job_id)
        try:
            from rdkit import Chem
            from rdkit.Chem import AllChem

            with JOB_LOCK:
                JOB_STATE[job_id]["log"].append(
                    f"\n$ [RDKit + dimorphite-dl] enumerating micro-states for: {smiles} "
                    f"(pH {ph_min}-{ph_max}, tautomers={'on' if enumerate_tautomers else 'off'})")

            variants = _enumerate_ligand_variants(
                smiles, ph_min, ph_max, enumerate_tautomers, max_variants,
                log_fn=lambda m: log_line(job_id, m),
            )

            var_dir = d / "ligand_variants"
            var_dir.mkdir(exist_ok=True)
            for f in var_dir.glob("variant_*.pdb"):
                f.unlink()

            manifest = []
            for i, v in enumerate(variants):
                mol = Chem.MolFromSmiles(v["smiles"])
                mol = Chem.AddHs(mol)
                cid = AllChem.EmbedMolecule(mol, randomSeed=seed + i, useRandomCoords=True)
                if cid != 0:
                    log_line(job_id, f"  variant {i} ({v['smiles']}): 3D embedding failed — skipped.")
                    continue
                try:
                    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
                except Exception:
                    pass  # a handful of charged fragments lack MMFF params; keep the embedded geometry
                fname = f"variant_{i}.pdb"
                Chem.MolToPDBFile(mol, str(var_dir / fname))
                manifest.append({
                    "id": i, "file": fname, "smiles": v["smiles"],
                    "formal_charge": v["formal_charge"], "tautomer_of": v["tautomer_of"],
                })
                log_line(job_id, f"  variant {i}: charge {v['formal_charge']:+d}  {v['smiles']}")

            if not manifest:
                job_finish(job_id, False, "All enumerated micro-states failed 3D embedding.")
                return

            (var_dir / "manifest.json").write_text(json.dumps({
                "input_smiles": smiles, "ph_min": ph_min, "ph_max": ph_max,
                "enumerate_tautomers": enumerate_tautomers, "variants": manifest,
            }))
            update_meta(job_id, stage="ligand_variants_ready", ligand_variants_count=len(manifest))
            log_line(job_id, f"\n{len(manifest)} micro-state(s) ready — pick one below to use for docking.")
            job_finish(job_id, True)
        except Exception as e:
            job_finish(job_id, False, str(e))

    new_job_state(job_id)
    threading.Thread(target=worker, daemon=True).start()
    return jsonify({"started": True})


@app.route("/api/jobs/<job_id>/ligand/variants", methods=["GET"])
def ligand_variants(job_id):
    d = job_path(job_id)
    manifest_file = d / "ligand_variants" / "manifest.json"
    if not manifest_file.exists():
        return jsonify({"variants": []})
    return jsonify(json.loads(manifest_file.read_text()))


@app.route("/api/jobs/<job_id>/ligand/select_variant", methods=["POST"])
def ligand_select_variant(job_id):
    """Copies one enumerated micro-state (ligand_variants/variant_N.pdb) to
    ligand.pdb, which is what every downstream step (pdbqt prep, docking,
    GAFF2 parameterization) reads — same contract as a plain SMILES/upload
    ligand, just with a deliberately chosen micro-state instead of an
    implicit default."""
    d = job_path(job_id)
    opts = request.get_json(force=True, silent=True) or {}
    variant_id = opts.get("variant_id")
    manifest_file = d / "ligand_variants" / "manifest.json"
    if variant_id is None or not manifest_file.exists():
        return jsonify({"error": "no enumerated variants found — run Enumerate States first"}), 400
    manifest = json.loads(manifest_file.read_text())
    variant = next((v for v in manifest["variants"] if v["id"] == int(variant_id)), None)
    if not variant:
        return jsonify({"error": f"variant {variant_id} not found in manifest"}), 400
    src = d / "ligand_variants" / variant["file"]
    if not src.exists():
        return jsonify({"error": f"{variant['file']} missing on disk"}), 400
    shutil.copy2(str(src), str(d / "ligand.pdb"))
    update_meta(job_id, stage="ligand_ready", ligand_source="enumerated",
                ligand_smiles=variant["smiles"], ligand_net_charge=variant["formal_charge"],
                ligand_variant_id=variant["id"])
    log_line(job_id, f"Selected micro-state {variant_id} (charge {variant['formal_charge']:+d}, "
                       f"{variant['smiles']}) as ligand.pdb.")
    return jsonify({"selected": variant})


# --------------------------------------------------------------------------
# Stage 4: Binding Pocket / Docking Grid
# --------------------------------------------------------------------------

# Ions/crystallization additives that show up as HETATM but are never the
# ligand of interest — excluded from the cocrystallized-ligand picker so the
# list isn't cluttered with Na+/Cl-/SO4/glycerol etc.
_HETATM_IGNORE_RESNAMES = {
    "HOH", "WAT", "SOL", "TIP", "TIP3", "TIP4",
    "NA", "CL", "K", "MG", "CA", "ZN", "MN", "FE", "CU", "NI", "CO",
    "SO4", "PO4", "GOL", "EDO", "PEG", "ACT", "IMD", "TRS", "BME", "DMS",
}


@app.route("/api/jobs/<job_id>/pocket/candidates", methods=["GET"])
def pocket_candidates(job_id):
    """Scans the loaded/prepared PDB for distinct HETATM groups (the
    cocrystallized ligand and any other heterogens) so the frontend can list
    them for the user to click and auto-select as the reference ligand —
    instead of requiring a separately uploaded ligand file. Returns each
    group's residue name/chain/number, atom count, and centroid so the UI
    can also just draw the grid box straight from this response.

    Reads the ORIGINAL uploaded file (input.pdb) preferentially, since
    prep/fix (PDBFixer with --keep-heterogens none) strips heterogens out
    of fixed.pdb/protonated.pdb — the cocrystallized ligand only survives
    in input.pdb unless the user explicitly kept heterogens."""
    d = job_path(job_id)
    src = None
    for candidate in ("input.pdb", "fixed.pdb", "protonated.pdb"):
        if (d / candidate).exists():
            src = candidate
            break
    if not src:
        return jsonify({"error": "no PDB loaded yet — upload a structure first"}), 400

    groups = {}  # (resn, chain, resi) -> list of (x,y,z)
    order = []
    try:
        with open(d / src) as fh:
            for line in fh:
                if not line.startswith("HETATM"):
                    continue
                resn = line[17:20].strip()
                chain = line[21:22].strip() or " "
                resi = line[22:26].strip()
                if resn in _HETATM_IGNORE_RESNAMES:
                    continue
                try:
                    x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
                except ValueError:
                    continue
                key = (resn, chain, resi)
                if key not in groups:
                    groups[key] = []
                    order.append(key)
                groups[key].append((x, y, z))
    except Exception as e:
        return jsonify({"error": f"failed reading {src}: {e}"}), 500

    candidates = []
    for (resn, chain, resi) in order:
        pts = groups[(resn, chain, resi)]
        n = len(pts)
        cx = sum(p[0] for p in pts) / n
        cy = sum(p[1] for p in pts) / n
        cz = sum(p[2] for p in pts) / n
        # Single-atom groups (leftover ions not in the ignore list, etc.) are
        # not useful docking-pocket references — require a minimum heavy
        # atom count so only genuine small-molecule ligands show up.
        if n < 5:
            continue
        candidates.append({
            "resn": resn, "chain": chain, "resi": resi,
            "n_atoms": n,
            "center": [round(cx, 3), round(cy, 3), round(cz, 3)],
            "label": f"{resn} {resi} (chain {chain}, {n} atoms)",
        })

    return jsonify({"source_file": src, "candidates": candidates})


# NOTE: an earlier, superseded /pocket/select_cocrystallized handler (keyed
# on resn/chain/resi and reading from /pocket/candidates) used to live here.
# It duplicated this route+function name, which made Flask raise
# "AssertionError: View function mapping is overwriting an existing endpoint
# function: pocket_select_cocrystallized" at import time — the backend could
# not start at all. Removed; the frontend (selectCocrystallizedLigand in
# app.js) only ever calls the resn/chain/resseq version defined below, fed by
# /pdb/heteroatoms.


_POCKET_IGNORE_RESN = {
    "HOH", "WAT", "SOL", "TIP", "TIP3", "TIP4",  # water
    "NA", "CL", "K", "MG", "CA", "ZN", "MN", "FE", "CO", "CU", "NI",  # common ions
    "SO4", "PO4", "GOL", "EDO", "ACT", "PEG", "DMS", "IOD", "BR",     # crystallization additives
}


@app.route("/api/jobs/<job_id>/pdb/heteroatoms", methods=["GET"])
def pdb_heteroatoms(job_id):
    """Scans the originally uploaded input.pdb for HETATM groups and returns
    each distinct (resn, chain, resseq) as a candidate cocrystallized ligand,
    excluding water and common crystallization additives/ions. Used by the
    viewer to build a clickable 'select cocrystallized ligand' list instead
    of requiring a separate reference-ligand file upload."""
    d = job_path(job_id)
    src = d / "input.pdb"
    if not src.exists():
        return jsonify({"error": "input.pdb not found — upload a structure first"}), 400

    groups = {}
    order = []
    with open(src) as fh:
        for line in fh:
            if not (line.startswith("HETATM") or line.startswith("ATOM")):
                continue
            record = line[0:6].strip()
            resn = line[17:20].strip()
            chain = line[21:22].strip() or " "
            try:
                resseq = int(line[22:26])
            except ValueError:
                continue
            if record != "HETATM":
                continue
            if resn.upper() in _POCKET_IGNORE_RESN:
                continue
            key = (resn, chain, resseq)
            if key not in groups:
                groups[key] = 0
                order.append(key)
            groups[key] += 1

    candidates = [
        {"resn": resn, "chain": chain, "resseq": resseq, "n_atoms": groups[(resn, chain, resseq)]}
        for (resn, chain, resseq) in order
    ]
    # Heavier hetero groups (more atoms) are more likely to be the real
    # cocrystallized ligand rather than a leftover buffer molecule that
    # slipped past the ignore list, so surface those first.
    candidates.sort(key=lambda c: c["n_atoms"], reverse=True)
    return jsonify({"candidates": candidates})


@app.route("/api/jobs/<job_id>/pocket/select_cocrystallized", methods=["POST"])
def pocket_select_cocrystallized(job_id):
    """Extracts one specific HETATM group (identified by resn/chain/resseq,
    as returned by /pdb/heteroatoms) out of input.pdb and writes it as
    reference_ligand.pdb — the same file /pocket/center reads from. This is
    what lets clicking a ligand in the viewer auto-select it as the active
    site, with no separate file upload required."""
    d = job_path(job_id)
    src = d / "input.pdb"
    if not src.exists():
        return jsonify({"error": "input.pdb not found — upload a structure first"}), 400

    opts = request.get_json(force=True, silent=True) or {}
    resn = str(opts.get("resn", "")).strip()
    chain = str(opts.get("chain", "")).strip() or " "
    try:
        resseq = int(opts.get("resseq"))
    except (TypeError, ValueError):
        return jsonify({"error": "resseq (residue number) is required"}), 400
    if not resn:
        return jsonify({"error": "resn (residue name) is required"}), 400

    lines_out = []
    with open(src) as fh:
        for line in fh:
            if not line.startswith("HETATM"):
                continue
            line_resn = line[17:20].strip()
            line_chain = line[21:22].strip() or " "
            try:
                line_resseq = int(line[22:26])
            except ValueError:
                continue
            if line_resn == resn and line_chain == chain and line_resseq == resseq:
                lines_out.append(line)

    if not lines_out:
        return jsonify({"error": f"no HETATM lines matched {resn} {chain}{resseq}"}), 404

    lines_out.append("END\n")
    (d / "reference_ligand.pdb").write_text("".join(lines_out))
    update_meta(job_id, has_reference_ligand=True, reference_ligand_source=f"{resn}_{chain}{resseq}")
    log_line(job_id, f"Selected cocrystallized ligand {resn} chain {chain} resid {resseq} "
                      f"({len(lines_out) - 1} atoms) -> reference_ligand.pdb")
    return jsonify({"saved": "reference_ligand.pdb", "n_atoms": len(lines_out) - 1,
                     "resn": resn, "chain": chain, "resseq": resseq})


@app.route("/api/jobs/<job_id>/pocket/reference_upload", methods=["POST"])
def pocket_reference_upload(job_id):
    """Uploads a reference ligand (e.g. the cocrystallized ligand from the
    original PDB) used to center the docking grid on a known pocket."""
    d = job_path(job_id)
    if "file" not in request.files:
        return jsonify({"error": "no file provided"}), 400
    f = request.files["file"]
    ext = Path(f.filename or "").suffix.lower().lstrip(".") or "pdb"
    raw = d / f"reference_input.{ext}"
    f.save(str(raw))

    if ext == "pdb":
        shutil.copy(raw, d / "reference_ligand.pdb")
        update_meta(job_id, has_reference_ligand=True)
        return jsonify({"saved": "reference_ligand.pdb"})

    err = ensure_tool("obabel")
    if err:
        return jsonify({"error": err}), 500
    proc = subprocess.run(["obabel", str(raw), "-O", str(d / "reference_ligand.pdb")],
                           cwd=str(d), capture_output=True, text=True)
    if proc.returncode != 0 or not (d / "reference_ligand.pdb").exists():
        return jsonify({"error": f"obabel conversion failed: {proc.stderr[-500:]}"}), 500
    update_meta(job_id, has_reference_ligand=True)
    return jsonify({"saved": "reference_ligand.pdb"})


@app.route("/api/jobs/<job_id>/pocket/center", methods=["POST"])
def pocket_center(job_id):
    """Computes a suggested docking-box center from either a reference
    ligand's geometric center, or the centroid of given pocket residues'
    CA atoms. Fast enough to run synchronously (no subprocess)."""
    err = ensure_pyimport("MDAnalysis")
    if err:
        return jsonify({"error": err}), 500

    d = job_path(job_id)
    opts = request.get_json(force=True, silent=True) or {}
    mode = opts.get("mode", "reference_ligand")

    import MDAnalysis as mda

    try:
        if mode == "reference_ligand":
            ref = d / "reference_ligand.pdb"
            if not ref.exists():
                return jsonify({"error": "reference_ligand.pdb not uploaded yet"}), 400
            u = mda.Universe(str(ref))
            center = u.atoms.positions.mean(axis=0)
            n_atoms = len(u.atoms)
            positions_used = u.atoms.positions
        elif mode == "residues":
            residues = opts.get("residues", [])
            residues = [int(r) for r in residues if str(r).strip() != ""]
            if not residues:
                return jsonify({"error": "no residue numbers given"}), 400
            src = pick_protein_source(d)
            if not src:
                return jsonify({"error": "no prepared protein structure found — run System Prep first"}), 400
            u = mda.Universe(str(d / src))
            sel = u.select_atoms(f"resid {' '.join(str(r) for r in residues)} and name CA")
            if len(sel) == 0:
                return jsonify({"error": "no CA atoms matched those residue numbers"}), 400
            center = sel.positions.mean(axis=0)
            n_atoms = len(sel)
            positions_used = sel.positions
        elif mode == "ligand":
            lig = d / "ligand.pdb"
            if not lig.exists():
                return jsonify({"error": "ligand.pdb not found — prepare a ligand first"}), 400
            u = mda.Universe(str(lig))
            center = u.atoms.positions.mean(axis=0)
            n_atoms = len(u.atoms)
            positions_used = u.atoms.positions
        else:
            return jsonify({"error": "mode must be reference_ligand, residues, or ligand"}), 400
    except Exception as e:
        return jsonify({"error": str(e)}), 500

    # ------------------------------------------------------------------
    # Active-site persistence (feature): whatever just defined the docking
    # box center — a reference ligand, pocket residues, or an existing
    # ligand.pdb — is, by definition, also the user's stated active site.
    # Saving it here (instead of only ever living in transient UI state)
    # means every later step that places a ligand (docking, and directly
    # building a complex from an undocked ligand.pdb) has something
    # concrete to check the ligand's position against, and MD analysis has
    # a real starting radius to compare drift against. Radius is derived
    # from the actual geometry of whatever defined the center (max
    # distance from center to any of its atoms, + a padding margin) rather
    # than a made-up constant, so it scales sensibly with pocket size.
    radius = _extent_radius(positions_used, center)
    update_meta(job_id, active_site={"center": [float(c) for c in center],
                                      "radius": radius, "source": mode})

    return jsonify({"center": [float(c) for c in center], "n_atoms": n_atoms, "active_site_radius": radius})



# --------------------------------------------------------------------------
# Pocket detection: fpocket-based cavity finder, ranked + classified as
# orthosteric (near the reference/cocrystallized ligand) vs. allosteric
# (topologically distant). Runs async like the GROMACS steps (fpocket on a
# large structure is not instant); results are parsed synchronously once the
# job's status flips to "done" via the existing /jobs/<id>/status poll route.
# --------------------------------------------------------------------------

def _parse_fpocket_info(info_path: Path) -> dict:
    """Parses fpocket's <name>_info.txt into {pocket_number: {metric: value}}.
    Format is a flat list of 'Pocket N :' headers followed by indented
    'Metric name : value' lines — no existing parser for this in the repo."""
    pockets: dict[int, dict] = {}
    current = None
    for raw_line in info_path.read_text().splitlines():
        line = raw_line.strip()
        if not line:
            continue
        m = re.match(r"Pocket\s+(\d+)\s*:", line)
        if m:
            current = int(m.group(1))
            pockets[current] = {}
            continue
        if current is not None and ":" in line:
            key, _, val = line.partition(":")
            key = key.strip()
            val = val.strip()
            try:
                pockets[current][key] = float(val)
            except ValueError:
                pockets[current][key] = val
    return pockets


@app.route("/api/jobs/<job_id>/pocket/detect", methods=["POST"])
def pocket_detect(job_id):
    """Runs fpocket against the prepared protein structure to find candidate
    binding pockets. Async (subprocess via run_logged in a thread) — poll
    the existing /jobs/<id>/status route, then call /pocket/detect/results
    once status is 'done'."""
    err = ensure_tool("fpocket")
    if err:
        return jsonify({"error": err}), 500

    d = job_path(job_id)
    src = pick_protein_source(d)
    if not src:
        return jsonify({"error": "no prepared protein structure found — run System Prep first"}), 400

    # fpocket writes its output next to a *copy* of the input, named
    # <stem>_out/ — always run it against a fixed filename so the output
    # directory location is predictable regardless of which prep stage fed
    # pick_protein_source (protonated.pdb / fixed.pdb / input.pdb).
    fpocket_input = d / "pocket_detect_input.pdb"
    shutil.copy2(str(d / src), str(fpocket_input))
    out_dir = d / "pocket_detect_input_out"
    if out_dir.exists():
        shutil.rmtree(out_dir)

    def worker():
        run_logged(job_id, ["fpocket", "-f", "pocket_detect_input.pdb"], d, "fpocket (cavity detection)")

    new_job_state(job_id)
    threading.Thread(target=worker, daemon=True).start()
    return jsonify({"started": True})


@app.route("/api/jobs/<job_id>/pocket/detect/results", methods=["GET"])
def pocket_detect_results(job_id):
    """Parses the completed fpocket run into a ranked, classified JSON list.
    Classification is a heuristic, not ground truth (see docstring below) —
    labelled as such so the frontend can present it with appropriate caveats.

    Ranking: fpocket's own 'Druggability Score' (0-1, higher = more
    druggable), falling back to pocket volume if druggability is absent from
    an older fpocket build's info.txt.

    Classification: if reference_ligand.pdb exists (the cocrystallized
    ligand selected via /pocket/select_cocrystallized, or a manually
    uploaded one), the pocket whose centroid is nearest the ligand's
    centroid is labelled 'orthosteric' (active site); every other pocket is
    'allosteric (candidate)'. Without a reference ligand there is nothing to
    measure distance from, so every pocket is labelled 'unclassified' rather
    than guessing."""
    d = job_path(job_id)
    out_dir = d / "pocket_detect_input_out"
    info_path = out_dir / "pocket_detect_input_info.txt"
    if not info_path.exists():
        return jsonify({"error": "no fpocket results found — run /pocket/detect first"}), 400

    err = ensure_pyimport("MDAnalysis")
    if err:
        return jsonify({"error": err}), 500
    import MDAnalysis as mda

    raw_pockets = _parse_fpocket_info(info_path)
    if not raw_pockets:
        return jsonify({"error": "fpocket produced no pockets for this structure"}), 200

    pockets_dir = out_dir / "pockets"
    results = []
    for num, metrics in raw_pockets.items():
        pdb_file = pockets_dir / f"pocket{num}_atm.pdb"
        if not pdb_file.exists():
            continue
        u = mda.Universe(str(pdb_file))
        centroid = u.atoms.positions.mean(axis=0)
        druggability = metrics.get("Druggability Score")
        volume = metrics.get("Volume")
        score = druggability if druggability is not None else (volume or 0.0)
        results.append({
            "pocket_number": num,
            "centroid": [float(c) for c in centroid],
            # Geometric radius (farthest lining atom from centroid + a
            # padding margin) — lets "use this pocket as the active site"
            # save a real, cavity-sized sphere instead of a guessed one.
            "radius": _extent_radius(u.atoms.positions, centroid),
            "druggability_score": druggability,
            "volume": volume,
            "score": score,
            "atom_file": f"pocket_detect_input_out/pockets/pocket{num}_atm.pdb",
            "n_atoms": len(u.atoms),
        })

    results.sort(key=lambda p: p["score"], reverse=True)

    # Optional second classification signal: known catalytic-residue numbers,
    # passed as e.g. ?catalytic_residues=45,102,145&catalytic_chain=A. When
    # given, this is a stronger grounding for "orthosteric" than ligand
    # distance alone (a cocrystallized ligand can sit in a crystallization
    # pose, not necessarily the catalytic pose) — the pocket nearest the
    # actual catalytic residues wins the label. Falls back to reference-
    # ligand distance when no catalytic residues are supplied, and to
    # 'unclassified' when neither signal is available, same as before.
    catalytic_arg = (request.args.get("catalytic_residues") or "").strip()
    catalytic_chain = (request.args.get("catalytic_chain") or "").strip() or None
    catalytic_centroid = None
    catalytic_error = None
    if catalytic_arg:
        try:
            resids = [int(tok) for tok in re.split(r"[,\s]+", catalytic_arg) if tok]
        except ValueError:
            resids = []
            catalytic_error = f"could not parse catalytic_residues={catalytic_arg!r} as residue numbers"
        if resids:
            prot_src = pick_protein_source(d)
            if prot_src:
                pu = mda.Universe(str(d / prot_src))
                sel = f"resid {' '.join(str(r) for r in resids)}"
                if catalytic_chain:
                    sel += f" and chainID {catalytic_chain}"
                sel_atoms = pu.select_atoms(sel)
                if len(sel_atoms) > 0:
                    catalytic_centroid = sel_atoms.positions.mean(axis=0)
                else:
                    catalytic_error = (f"no atoms matched catalytic residues {resids} "
                                        f"(chain {catalytic_chain or 'any'}) in {prot_src}")
            else:
                catalytic_error = "no prepared protein structure available to locate catalytic residues"

    ref = d / "reference_ligand.pdb"
    ref_centroid = None
    if ref.exists() and results:
        ru = mda.Universe(str(ref))
        ref_centroid = ru.atoms.positions.mean(axis=0)
        for p in results:
            p["distance_to_reference_ligand"] = float(
                sum((a - b) ** 2 for a, b in zip(p["centroid"], ref_centroid)) ** 0.5
            )
    else:
        for p in results:
            p["distance_to_reference_ligand"] = None

    if catalytic_centroid is not None and results:
        for p in results:
            p["distance_to_catalytic_site"] = float(
                sum((a - b) ** 2 for a, b in zip(p["centroid"], catalytic_centroid)) ** 0.5
            )
        nearest = min(results, key=lambda p: p["distance_to_catalytic_site"])
        classification_basis = "catalytic_residues"
    elif ref_centroid is not None and results:
        for p in results:
            p["distance_to_catalytic_site"] = None
        nearest = min(results, key=lambda p: p["distance_to_reference_ligand"])
        classification_basis = "reference_ligand"
    else:
        nearest = None
        classification_basis = None
        for p in results:
            p["distance_to_catalytic_site"] = None

    if nearest is not None:
        for p in results:
            p["classification"] = "orthosteric" if p is nearest else "allosteric (candidate)"
    else:
        for p in results:
            p["classification"] = "unclassified"

    note = (
        "Classification is a geometric heuristic, not experimentally verified. "
        + (
            "Basis: nearest pocket to the supplied catalytic residue(s) = orthosteric — "
            "this is a stronger signal than ligand pose alone."
            if classification_basis == "catalytic_residues"
            else "Basis: nearest pocket to the reference ligand's centroid = orthosteric "
                 "(a crystallized ligand pose is a reasonable but imperfect proxy for the "
                 "true catalytic site — supply catalytic_residues for a stronger signal)."
            if classification_basis == "reference_ligand"
            else "No reference ligand or catalytic residues were available, so every pocket "
                 "is left unclassified rather than guessing."
        )
        + " Treat 'allosteric' labels as candidates worth investigating, not confirmed allosteric sites."
    )
    if catalytic_error:
        note += f" (catalytic_residues warning: {catalytic_error})"

    return jsonify({
        "pockets": results,
        "classification_basis": classification_basis,
        "classification_note": note,
    })


# --------------------------------------------------------------------------
# Active site: ligand-in-pocket verification + auto-alignment.
#
# Two related but distinct checks live here, matching the two points in the
# pipeline where "is the ligand actually in the active site?" means
# different things:
#   1. A static pose (docked, or a raw ligand.pdb going straight to
#      parameterization) either is or isn't near the active-site center —
#      this can be fixed outright with a rigid-body translation, since
#      there's no physics/trajectory to disturb yet.
#   2. A ligand's position over an MD trajectory can only be *reported* —
#      see the "active_site" analysis kind further down — since correcting
#      it would mean teleporting atoms mid-simulation.
# --------------------------------------------------------------------------

def _extent_radius(positions, center, pad: float = 4.0, floor: float = 6.0) -> float:
    """Turns a set of defining atoms (reference ligand, pocket residues, a
    detected cavity's lining atoms) into a real active-site radius: the
    farthest atom from the center, plus a padding margin, floored at a
    sane minimum. Geometry-derived rather than an arbitrary constant, so
    the sphere scales with how big the actual pocket/reference is."""
    import numpy as np
    positions = np.asarray(positions, dtype=float)
    if len(positions) == 0:
        return floor
    center = np.asarray(center, dtype=float)
    max_dist = float(np.max(np.linalg.norm(positions - center, axis=1)))
    return max(max_dist + pad, floor)


def _get_active_site(job_id: str) -> dict | None:
    """Resolves the job's active-site definition, in priority order:
    1) an explicitly saved active_site whose source is a deliberate user
       choice (/pocket/center on a reference ligand/residues, an fpocket
       pocket pick, or a manual grid-box entry) — never overridden by a
       later dock, since re-docking doesn't mean the user changed their
       mind about where the real pocket is.
    2) the docking box actually used (dock_center/dock_size, saved by
       /dock/run) — every docked job has this even if the user never
       separately defined an 'active site', so this keeps the ligand
       placement check working for the common case with zero extra steps.
       Always recomputed fresh from the *current* dock_center/dock_size —
       see the note on source == "dock_box" below for why this can't be
       read back from a previously-saved meta["active_site"].
    Returns None if neither is available (e.g. a ligand parameterized
    without ever docking or defining a pocket) — callers should skip the
    check rather than fail when this happens, since there's nothing to
    check against."""
    meta = read_meta(job_id)
    saved = meta.get("active_site")
    # A saved active_site with source == "dock_box" isn't a deliberate user
    # choice — it's just this function's own fallback below, persisted to
    # meta only so the frontend has something to render as "resolved"
    # state (e.g. right after a dock with no active site ever defined).
    # Treating it as priority-1 sticky, like a real user-set site, was the
    # bug: it silently pinned every future check to whatever box happened
    # to be used the *first* time a dock ran, even after a later dock used
    # a different box. Only a genuinely deliberate source should win over
    # a fresh dock_box computation.
    if saved and saved.get("source") != "dock_box":
        return saved
    if meta.get("dock_center") and meta.get("dock_size"):
        # Radius must be the *circumscribing* sphere (half the box's space
        # diagonal), not min(dock_size)/2 (the largest sphere that still
        # fits *inside* the box). An inscribed sphere is smaller than the
        # box in every non-cubic case, so a pose Vina legitimately placed
        # near a box corner/edge — never leaving the actual searched
        # volume — could still measure as "outside" this fallback radius
        # and get flagged/rigidly moved for no real reason. Using the
        # half-diagonal guarantees every point inside the real box also
        # measures as inside this sphere.
        half_diagonal = math.sqrt(sum((s / 2.0) ** 2 for s in meta["dock_size"]))
        return {
            "center": meta["dock_center"],
            "radius": max(half_diagonal, 6.0),
            "source": "dock_box",
        }
    return None


@app.route("/api/jobs/<job_id>/pocket/active_site", methods=["GET"])
def get_active_site(job_id):
    """Returns the resolved active-site (center + radius + where it came
    from), or {"active_site": null} if none is defined yet — used by the
    viewer to draw the active-site sphere and by the Ligand & Complex tabs
    to show the current ligand-placement status."""
    return jsonify({"active_site": _get_active_site(job_id)})


@app.route("/api/jobs/<job_id>/pocket/active_site", methods=["POST"])
def set_active_site(job_id):
    """Manually sets (or overrides) the active site — used by the 'type
    coordinates directly' manual grid-box path, and by picking a detected
    fpocket pocket as the active site."""
    opts = request.get_json(force=True, silent=True) or {}
    center = opts.get("center")
    if not (isinstance(center, list) and len(center) == 3):
        return jsonify({"error": "center must be [x, y, z]"}), 400
    radius = opts.get("radius")
    try:
        radius = max(float(radius), 1.0) if radius is not None else 8.0
    except (TypeError, ValueError):
        return jsonify({"error": "radius must be a number"}), 400
    source = str(opts.get("source", "manual"))
    active_site = {"center": [float(c) for c in center], "radius": radius, "source": source}
    update_meta(job_id, active_site=active_site)
    return jsonify({"active_site": active_site})


@app.route("/api/jobs/<job_id>/pocket/active_site/auto_align", methods=["POST"])
def set_active_site_auto_align(job_id):
    """Opt-in toggle for whether the *automatic* active-site checks
    (right after docking, right before parameterization) are allowed to
    actually rigidly translate a ligand pose that's found outside, or only
    report it. Off by default for every job. The on-demand "Check / Align"
    button is unaffected by this — it always aligns, since clicking it is
    itself the explicit go-ahead."""
    opts = request.get_json(force=True, silent=True) or {}
    enabled = bool(opts.get("enabled", False))
    update_meta(job_id, active_site_auto_align=enabled)
    return jsonify({"active_site_auto_align": enabled})


def _check_and_align_ligand_to_active_site(job_id: str, d: Path, pdb_name: str, active_site: dict | None,
                                            allow_correct: bool = False) -> dict:
    """Generic (format/ligand-agnostic — works for anything MDAnalysis can
    read as atoms: small molecule, ion, fragment, peptide) check of whether
    a ligand pose's centroid sits within the active site, with optional
    automatic correction if it doesn't.

    Correction is a pure rigid-body translation: every atom in the ligand
    is shifted by the *same* vector, so bond lengths/angles/chirality are
    mathematically untouched — only the pose's position relative to the
    protein changes, exactly like sliding the whole molecule across the
    table without picking it up. This is only ever applied to a static
    pose file (pre-parameterization/pre-complex-build), never mid-MD-
    trajectory — you can't rigidly teleport a ligand inside a running
    simulation without creating a massive steric clash and blowing up the
    physics, so the equivalent for a live trajectory is the "active_site"
    *analysis* kind (detects and reports drift/unbinding, never corrects).

    `allow_correct` defaults to False: a rigid translation moves a pose
    that Vina (or the user) actually placed for a physical reason, and the
    fallback active site derived from the docking box is only an
    approximation. Silently moving a pose that turns out fine (or, worse,
    into a steric clash the box-derived heuristic didn't account for) is
    worse than just telling the person it's outside and letting them
    decide. Automatic call sites (post-dock, pre-parameterization) pass
    the job's own 'active_site_auto_align' opt-in setting; only the
    on-demand "Check / Align" button forces allow_correct=True, since
    that's an explicit, reviewable user action."""
    import numpy as np
    pdb_path = d / pdb_name
    if not pdb_path.exists():
        return {"checked": False, "reason": f"{pdb_name} not found"}
    if active_site is None:
        log_line(job_id, f"Active-site check skipped for {pdb_name}: no active site is defined yet "
                          f"(define one on the Ligand & Pocket tab, or dock first) — nothing to check against.")
        return {"checked": False, "reason": "no active site defined"}

    err = ensure_pyimport("MDAnalysis")
    if err:
        log_line(job_id, f"Active-site check skipped for {pdb_name}: {err}")
        return {"checked": False, "reason": err}
    import MDAnalysis as mda

    try:
        u = mda.Universe(str(pdb_path))
        centroid = u.atoms.positions.mean(axis=0)
    except Exception as e:
        log_line(job_id, f"Active-site check skipped for {pdb_name}: couldn't read the pose ({e}).")
        return {"checked": False, "reason": str(e)}

    center = np.array(active_site["center"], dtype=float)
    radius = float(active_site.get("radius", 8.0))
    dist_before = float(np.linalg.norm(centroid - center))

    if dist_before <= radius:
        log_line(job_id, f"Active-site check: {pdb_name} centroid is {dist_before:.1f} \u00c5 from the "
                          f"active-site center (radius {radius:.1f} \u00c5, source: "
                          f"{active_site.get('source', 'unknown')}) — inside. No correction needed.")
        return {"checked": True, "was_outside": False, "distance_before_A": dist_before,
                 "distance_after_A": dist_before, "corrected": False, "radius_A": radius}

    if not allow_correct:
        msg = (f"Active-site check: {pdb_name} centroid is {dist_before:.1f} \u00c5 from the active-site "
               f"center (radius {radius:.1f} \u00c5, source: {active_site.get('source', 'unknown')}) — "
               f"OUTSIDE the active site. NOT auto-corrected (auto-align is off by default — enable it on "
               f"the Ligand & Pocket tab, or use the \"Check / Align Ligand to Active Site\" button to "
               f"realign this pose after reviewing it).")
        log_line(job_id, msg)
        log_error("worker", msg, job_id)  # surfaced like other actionable notices, not just buried in the log
        return {"checked": True, "was_outside": True, "distance_before_A": dist_before,
                 "distance_after_A": dist_before, "corrected": False, "radius_A": radius,
                 "auto_correct_disabled": True}

    # Outside the active site, and correction is allowed — rigidly
    # translate the whole ligand so its centroid lands exactly on the
    # active-site center. The pre-correction pose is preserved alongside
    # it (never overwritten) so the difference is inspectable in the
    # viewer.
    backup_name = re.sub(r"\.pdb$", "", pdb_name) + "_before_active_site_align.pdb"
    if not (d / backup_name).exists():
        shutil.copy2(str(pdb_path), str(d / backup_name))

    offset = center - centroid
    u.atoms.translate(offset)
    u.atoms.write(str(pdb_path))
    dist_after = float(np.linalg.norm((centroid + offset) - center))

    # These coordinates just moved, so any existing ligand.mol2/.frcmod
    # (parameterized from the pre-correction pose) no longer match what's
    # on disk here — same staleness risk as a fresh docking run. Only
    # relevant when the corrected file is one parameterization actually
    # reads from; harmless to always clear it otherwise.
    if pdb_name in ("best_pose.pdb", "ligand.pdb"):
        update_meta(job_id, ligand_params_ready=False)

    msg = (f"Active-site check: {pdb_name} centroid was {dist_before:.1f} \u00c5 from the active-site "
           f"center (radius {radius:.1f} \u00c5, source: {active_site.get('source', 'unknown')}) — "
           f"OUTSIDE the active site. Rigidly translated the whole ligand by "
           f"({offset[0]:.2f}, {offset[1]:.2f}, {offset[2]:.2f}) \u00c5 (centroid -> active-site center); "
           f"pre-correction pose saved as {backup_name}.")
    log_line(job_id, msg)
    log_error("worker", msg, job_id)  # surfaced like other actionable notices, not just buried in the log
    return {"checked": True, "was_outside": True, "distance_before_A": dist_before,
             "distance_after_A": dist_after, "corrected": True, "radius_A": radius,
             "backup_file": backup_name, "offset_A": [float(x) for x in offset]}


@app.route("/api/jobs/<job_id>/ligand/active_site_check", methods=["POST"])
def ligand_active_site_check(job_id):
    """On-demand version of the same check run automatically inside ligand
    parameterization — lets the user (re-)verify/align the current ligand
    pose against the active site at any point, and see the result/updated
    file immediately in the viewer, without having to run parameterization
    just to trigger it."""
    d = job_path(job_id)
    src = None
    for candidate in ("best_pose.pdb", "ligand.pdb"):
        if (d / candidate).exists():
            src = candidate
            break
    if not src:
        return jsonify({"error": "no ligand pose found (best_pose.pdb / ligand.pdb)"}), 400
    active_site = _get_active_site(job_id)
    # This is the on-demand button — an explicit, reviewable user action —
    # so it's the one call site allowed to actually move the pose.
    result = _check_and_align_ligand_to_active_site(job_id, d, src, active_site, allow_correct=True)
    update_meta(job_id, ligand_active_site_check=result)
    return jsonify({"file": src, **result})


# --------------------------------------------------------------------------
# Stage 5: Molecular Docking (AutoDock Vina)
# --------------------------------------------------------------------------

@app.route("/api/jobs/<job_id>/dock/prepare_receptor", methods=["POST"])
def dock_prepare_receptor(job_id):
    """Open Babel: prepared protein PDB -> rigid receptor PDBQT."""
    err = ensure_tool("obabel")
    if err:
        return jsonify({"error": err}), 500
    d = job_path(job_id)
    src = pick_protein_source(d)
    if not src:
        return jsonify({"error": "no prepared protein structure found — run System Prep's Fix Structure step first"}), 400

    def worker():
        # Defensive strip: normally pick_protein_source() already returns a
        # ligand-free structure (Fix Structure's --keep-heterogens none/water
        # already removed any cocrystallized ligand before this runs). But
        # pick_protein_source() can fall back to the raw input.pdb if Fix
        # Structure was skipped, which may still contain a cocrystallized
        # ligand/cofactor. Strip it here too (same as prep_topology and
        # _complex_build_sync) so receptor.pdbqt is never accidentally built
        # with the original bound ligand as part of the "rigid receptor."
        receptor_src = src
        removed = _strip_non_water_hetatm(d / src, d / "receptor_src_for_obabel.pdb")
        if removed:
            log_line(job_id, f"Stripped {removed} non-water HETATM atom(s) from {src} "
                              f"before building receptor.pdbqt (a cocrystallized ligand/cofactor "
                              f"would otherwise be docked against as fixed protein density).")
            receptor_src = "receptor_src_for_obabel.pdb"
        rc = run_logged(
            job_id,
            ["obabel", receptor_src, "-O", "receptor.pdbqt", "--partialcharge", "gasteiger", "-xr"],
            d, "obabel (receptor -> pdbqt)",
        )
        if rc == 0:
            update_meta(job_id, stage="receptor_ready")

    new_job_state(job_id)
    threading.Thread(target=worker, daemon=True).start()
    return jsonify({"started": True})


def parse_vina_log(log_text: str):
    """Parses AutoDock Vina's stdout table into a list of pose dicts."""
    poses = []
    for line in log_text.splitlines():
        parts = line.split()
        if len(parts) == 4 and parts[0].isdigit():
            try:
                poses.append({
                    "mode": int(parts[0]),
                    "affinity": float(parts[1]),
                    "rmsd_lb": float(parts[2]),
                    "rmsd_ub": float(parts[3]),
                })
            except ValueError:
                continue
    return poses


def _dock_run_sync(job_id: str, d: Path, center, size, exhaustiveness: int, n_poses: int, seed=None):
    """Core of 'Run AutoDock Vina': runs Vina against a receptor.pdbqt /
    ligand.pdbqt already present in the job dir, parses the pose table, and
    extracts the best (lowest-affinity) pose to best_pose.pdb. Shared by the
    interactive route and Batch Screening. Returns
    (ok, poses, best_pose_dict_or_None, error_message_or_None)."""
    cmd = [
        "vina", "--receptor", "receptor.pdbqt", "--ligand", "ligand.pdbqt",
        "--center_x", str(center[0]), "--center_y", str(center[1]), "--center_z", str(center[2]),
        "--size_x", str(size[0]), "--size_y", str(size[1]), "--size_z", str(size[2]),
        "--exhaustiveness", str(exhaustiveness), "--num_modes", str(n_poses),
        "--out", "docked_poses.pdbqt",
    ]
    if seed is not None and str(seed).strip() != "":
        cmd += ["--seed", str(int(seed))]

    rc = run_logged(job_id, cmd, d, "vina")
    if rc != 0:
        return False, [], None, "Vina exited with an error — see log above."

    with JOB_LOCK:
        full_log = "\n".join(JOB_STATE[job_id]["log"])
    poses = parse_vina_log(full_log)
    if not poses:
        return False, [], None, "Vina finished but no pose scores could be parsed from its output."
    (d / "docking_scores.json").write_text(json.dumps(poses))

    # Automatically select the best (lowest / most negative binding
    # affinity, kcal/mol) pose as the complex to carry forward into
    # parameterization + MD — chosen explicitly here (not just assumed from
    # Vina's mode ordering) so the pipeline always uses the best-scoring
    # protein-ligand complex, with no manual pose picking required.
    best = min(poses, key=lambda p: p["affinity"])
    best_mode = best["mode"]
    log_line(job_id, f"\nBest-scoring pose: mode {best_mode}, affinity {best['affinity']} kcal/mol "
                       f"— auto-selected as best_pose.pdb.")

    rc2 = run_logged(job_id, ["obabel", "docked_poses.pdbqt", "-O", "best_pose.pdb",
                               "-f", str(best_mode), "-l", str(best_mode)],
                      d, "obabel (best pose -> pdb)")
    if rc2 != 0:
        return False, poses, None, "Docking finished but converting the best pose to PDB failed."

    # A fresh best_pose.pdb just replaced whatever pose (if any) was last
    # parameterized — any ligand.mol2/.frcmod on disk, and the net_charge
    # that produced them, now describe a different set of coordinates than
    # this one. Clear the readiness flag so Build Complex can't be run
    # against them without Parameterize Ligand being re-run on this pose
    # first (see the ligand_params_ready check in complex_build()).
    update_meta(job_id, stage="docked", dock_center=list(center), dock_size=list(size),
                best_pose_mode=best_mode, best_pose_affinity=best["affinity"],
                ligand_params_ready=False)

    # Vina's search is normally confined to the given box, so best_pose.pdb
    # should already land inside it — this check exists for the cases where
    # it doesn't: a loose/blind-docking box much larger than the true
    # pocket, a box centered slightly off the real active site, or an
    # active site defined separately (fpocket/reference ligand) from the
    # box that was actually searched. Checked here, right after docking,
    # for immediate feedback — checked again at parameterization time
    # regardless. Correction (a rigid translation) only actually happens if
    # the job has opted in via active_site_auto_align — by default this
    # only reports, never silently moves a pose Vina placed for a physical
    # reason (see _check_and_align_ligand_to_active_site's docstring).
    active_site = _get_active_site(job_id)
    allow_correct = bool(read_meta(job_id).get("active_site_auto_align"))
    site_check = _check_and_align_ligand_to_active_site(job_id, d, "best_pose.pdb", active_site,
                                                          allow_correct=allow_correct)
    update_meta(job_id, ligand_active_site_check=site_check)

    return True, poses, best, None


@app.route("/api/jobs/<job_id>/dock/run", methods=["POST"])
def dock_run(job_id):
    """Runs AutoDock Vina with a user-defined box (center/size), then
    extracts the best (lowest-energy) pose to best_pose.pdb."""
    err = ensure_tool("vina")
    if err:
        return jsonify({"error": err}), 500
    d = job_path(job_id)
    if not (d / "receptor.pdbqt").exists():
        return jsonify({"error": "receptor.pdbqt not found — run 'Prepare Receptor' first"}), 400
    if not (d / "ligand.pdbqt").exists():
        return jsonify({"error": "ligand.pdbqt not found — prepare the ligand first"}), 400

    opts = request.get_json(force=True, silent=True) or {}
    center = opts.get("center", [0, 0, 0])
    size = opts.get("size", [20, 20, 20])
    exhaustiveness = int(opts.get("exhaustiveness", 8))
    n_poses = int(opts.get("n_poses", 9))
    seed = opts.get("seed")

    def worker():
        job_running(job_id)
        ok, _poses, _best, err_msg = _dock_run_sync(job_id, d, center, size, exhaustiveness, n_poses, seed)
        job_finish(job_id, ok, err_msg)

    new_job_state(job_id)
    threading.Thread(target=worker, daemon=True).start()
    return jsonify({"started": True})


@app.route("/api/jobs/<job_id>/dock/poses", methods=["GET"])
def dock_poses(job_id):
    d = job_path(job_id)
    scores_file = d / "docking_scores.json"
    if not scores_file.exists():
        return jsonify([])
    poses = json.loads(scores_file.read_text())
    if poses:
        best_mode = min(poses, key=lambda p: p["affinity"])["mode"]
        for p in poses:
            p["best"] = (p["mode"] == best_mode)
    return jsonify(poses)


# --------------------------------------------------------------------------
# Stage 6: Complex Parameterization + Build (GAFF2 via AmberTools, converted
# to a GROMACS topology via acpype, merged with the receptor's GROMACS
# topology, then solvated/ionized) — everything downstream (energy
# minimization, NVT, NPT, production) runs on GROMACS via the same
# em/nvt/npt/md pipeline used by the protein-only track below (Stage 2),
# so there is exactly one MD engine in this app: GROMACS.
# --------------------------------------------------------------------------

@app.route("/api/jobs/<job_id>/complex/ligand_params", methods=["POST"])
def complex_ligand_params(job_id):
    """AmberTools: antechamber (GAFF2 + AM1-BCC charges) + parmchk2. This
    stays AmberTools-based because it's the ligand *parameterization* step
    (assigning GAFF2 atom types and AM1-BCC partial charges) — a
    force-field-generation task with no OpenMM/AMBER-MD involved. The
    resulting ligand.mol2/ligand.frcmod are converted into a native GROMACS
    topology in 'Build Complex' below via acpype."""
    for tool in ("obabel", "antechamber", "parmchk2"):
        err = ensure_tool(tool)
        if err:
            return jsonify({"error": err}), 500

    d = job_path(job_id)
    src = None
    for candidate in ("best_pose.pdb", "ligand.pdb"):
        if (d / candidate).exists():
            src = candidate
            break
    if not src:
        return jsonify({"error": "no ligand pose found — dock the ligand (or prepare it) first"}), 400

    opts = request.get_json(force=True, silent=True) or {}
    net_charge = int(opts.get("net_charge", 0))

    def worker():
        job_running(job_id)
        ok, err_msg = _complex_ligand_params_sync(job_id, d, src, net_charge)
        job_finish(job_id, ok, err_msg)

    new_job_state(job_id)
    threading.Thread(target=worker, daemon=True).start()
    return jsonify({"started": True})



# Atomic numbers (= electron count per neutral atom) for elements that show
# up in drug-like ligands and common metal/halide substituents. Extend if a
# ligand uses something exotic — the parity check below fails closed (skips
# itself with a warning) on any symbol it doesn't recognize, rather than
# guessing.
_ATOMIC_NUMBERS = {
    "H": 1, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9, "NA": 11, "MG": 12,
    "SI": 14, "P": 15, "S": 16, "CL": 17, "K": 19, "CA": 20, "MN": 25,
    "FE": 26, "CO": 27, "NI": 28, "CU": 29, "ZN": 30, "BR": 35, "MO": 42,
    "I": 53,
}
# Element symbols that are two letters (needed to correctly parse atom names
# like "CL1" or "NA" instead of misreading them as one-letter "C"/"N").
_TWO_LETTER_ELEMENTS = {k for k in _ATOMIC_NUMBERS if len(k) == 2}


def _pdb_electron_count(pdb_path: Path) -> tuple[int | None, str | None]:
    """Sum up the electron count (= sum of atomic numbers, since these are
    neutral-atom counts, not ion counts) for every ATOM/HETATM line in a
    PDB file. Returns (total_electrons, None) on success, or (None,
    warning) if any atom's element couldn't be determined (e.g. an
    unrecognized symbol) — callers should skip the parity check rather than
    trust a partial count in that case."""
    total = 0
    for line in pdb_path.read_text(errors="replace").splitlines():
        if not (line.startswith("ATOM") or line.startswith("HETATM")):
            continue
        # Columns 77-78 are supposed to hold a plain element symbol per the
        # PDB spec, but obabel sometimes appends a formal-charge suffix
        # there for explicitly-charged atoms (e.g. a deprotonated
        # carboxylate oxygen comes out as "O1-", not "O") — strip any
        # trailing digits/sign so charge annotations don't get misread as
        # part of the element and silently disable the check on exactly
        # the atoms that carry the charge.
        raw_element = line[76:78].strip().upper() if len(line) >= 78 else ""
        element = "".join(ch for ch in raw_element if ch.isalpha())
        if not element:
            atom_name = line[12:16].strip().upper()
            stripped = "".join(ch for ch in atom_name if ch.isalpha())
            if stripped[:2] in _TWO_LETTER_ELEMENTS:
                element = stripped[:2]
            elif stripped[:1] in _ATOMIC_NUMBERS:
                element = stripped[:1]
        if element not in _ATOMIC_NUMBERS:
            return None, f"couldn't determine the element for atom line: {line.strip()!r}"
        total += _ATOMIC_NUMBERS[element]
    return total, None


def _complex_ligand_params_sync(job_id: str, d: Path, src: str, net_charge: int) -> tuple[bool, str | None]:
    """Core of 'Parameterize Ligand': antechamber (GAFF2 + AM1-BCC) +
    parmchk2, from a ligand pose PDB (best_pose.pdb from docking, or
    ligand.pdb directly). Shared by the interactive route and Batch
    Screening.

    This is also the one place every ligand source funnels through before
    it's baked into the complex — docked poses (best_pose.pdb) and
    never-docked poses (a raw ligand.pdb from SMILES/upload used directly)
    alike — so it's the natural spot to verify (and, only if the job has
    opted in via active_site_auto_align, auto-align) the ligand against the
    active site: whatever coordinates are here become the complex's ligand
    coordinates for the rest of the pipeline (mol2 -> acpype -> merged
    complex), so a correction made here propagates everywhere downstream
    for free. Off by default — see _check_and_align_ligand_to_active_site's
    docstring for why silently moving a pose isn't the safe default."""
    active_site = _get_active_site(job_id)
    allow_correct = bool(read_meta(job_id).get("active_site_auto_align"))
    site_check = _check_and_align_ligand_to_active_site(job_id, d, src, active_site,
                                                          allow_correct=allow_correct)
    update_meta(job_id, ligand_active_site_check=site_check)

    rc1 = run_logged(job_id, ["obabel", src, "-O", "best_pose_h.pdb", "-h"], d, "obabel (add hydrogens)")
    if rc1 != 0:
        return False, "Adding hydrogens to the ligand pose failed."

    # Fail fast with a clear, actionable message instead of letting sqm
    # crash deep inside antechamber. AM1-BCC (via sqm) requires a
    # closed-shell system: (total electrons - net_charge) must be even.
    # An odd result here is what produced the "Cannot properly run sqm"
    # crash → the acpype "unperturbed charge is not zero" warning → the
    # tleap "cannot add bond" fatal error, all downstream of this one bad
    # input.
    electrons, warn = _pdb_electron_count(d / "best_pose_h.pdb")
    if electrons is not None:
        implied = electrons - net_charge
        if implied % 2 != 0:
            return False, (
                f"net_charge={net_charge} is very likely wrong for this ligand: it implies an odd "
                f"number of electrons ({electrons} atomic electrons - {net_charge} charge = {implied}), "
                f"which AM1-BCC (sqm) cannot handle — organic molecules are essentially always "
                f"closed-shell. Double-check the ligand's actual formal charge at your target pH "
                f"(e.g. {net_charge - 1} or {net_charge + 1} would both give an even count) and "
                f"re-run this step before continuing to Build Complex."
            )
    else:
        log_line(job_id, f"NOTE: skipped the net-charge sanity check ({warn}); "
                          f"proceeding with antechamber directly.")

    antechamber_cmd = [
        "antechamber", "-i", "best_pose_h.pdb", "-fi", "pdb", "-o", "ligand.mol2", "-fo", "mol2",
        "-c", "bcc", "-s", "2", "-nc", str(net_charge), "-rn", "LIG",
        # '-at gaff2' was missing, so antechamber silently typed atoms as
        # GAFF (v1) — its default — while parmchk2 (-s gaff2 below) and
        # acpype (-a gaff2 in complex/build) both assume GAFF2 typing.
        # That mismatch is what produces tleap's "1-4: cannot add bond"
        # error on the acpype-renamed mol2: tleap ends up reconciling a
        # GAFF-typed bond table against GAFF2 parameters and infers a
        # conflicting duplicate bond. Forcing GAFF2 atom types here keeps
        # antechamber -> parmchk2 -> acpype consistent end to end.
        "-at", "gaff2",
    ]
    rc2 = run_logged(job_id, antechamber_cmd, d, "antechamber (GAFF2 + AM1-BCC)")
    if rc2 != 0 or not (d / "ligand.mol2").exists():
        return False, "antechamber failed to produce ligand.mol2 — check net_charge matches the ligand."
    rc3 = run_logged(job_id, ["parmchk2", "-i", "ligand.mol2", "-f", "mol2", "-o", "ligand.frcmod", "-s", "gaff2"],
                      d, "parmchk2")
    if rc3 != 0 or not (d / "ligand.frcmod").exists():
        return False, "parmchk2 failed to produce ligand.frcmod."
    # ligand_params_ready is a dedicated flag (independent of the volatile
    # 'stage' string, which every later step — e.g. "complex_ready" —
    # overwrites) so Build Complex can reliably tell, at any later point,
    # whether ligand.mol2/.frcmod on disk were actually built with this
    # net_charge, and therefore that acpype MUST reuse this exact value
    # rather than trust a separately-typed number in the UI.
    update_meta(job_id, stage="ligand_parameterized", ligand_net_charge=net_charge, ligand_params_ready=True)
    return True, None


def _find_one(d: Path, pattern: str) -> Path | None:
    hits = sorted(d.glob(pattern))
    return hits[0] if hits else None


def _merge_gro(protein_gro: Path, ligand_gro: Path, out_gro: Path, title: str = "Protein-ligand complex"):
    """Concatenates a protein .gro and a (single-residue) ligand .gro into
    one combined structure, renumbering atom indices sequentially and
    continuing the ligand's residue number on from the protein's last
    residue. The box vector line is copied from the protein .gro (whatever
    box GROMACS ends up with here is irrelevant — 'gmx editconf' redefines
    it right afterwards)."""
    p_lines = protein_gro.read_text().splitlines()
    l_lines = ligand_gro.read_text().splitlines()
    p_natoms = int(p_lines[1].strip())
    l_natoms = int(l_lines[1].strip())
    p_atoms = p_lines[2:2 + p_natoms]
    l_atoms = l_lines[2:2 + l_natoms]
    box_line = p_lines[2 + p_natoms]

    # highest residue number already used by the protein, so the ligand's
    # (single) residue continues the numbering rather than clashing with it
    last_resnum = 0
    for line in p_atoms:
        try:
            last_resnum = max(last_resnum, int(line[0:5]))
        except ValueError:
            pass
    lig_resnum = last_resnum + 1

    out_atoms = []
    idx = 1
    for line in p_atoms:
        resnum, resname, atomname = line[0:5], line[5:10], line[10:15]
        rest = line[20:]
        out_atoms.append(f"{resnum}{resname}{atomname}{idx:5d}{rest}")
        idx += 1
    for line in l_atoms:
        resname, atomname = line[5:10], line[10:15]
        rest = line[20:]
        out_atoms.append(f"{lig_resnum:5d}{resname}{atomname}{idx:5d}{rest}")
        idx += 1

    with open(out_gro, "w") as f:
        f.write(f"{title}\n")
        f.write(f"{len(out_atoms):5d}\n")
        for line in out_atoms:
            f.write(line + "\n")
        f.write(box_line + "\n")


def _insert_ligand_into_topology(topol_path: Path, ligand_itp_name: str, posre_itp_name: str | None):
    """Text-edits a gmx-pdb2gmx-generated topol.top so it also includes the
    ligand's GROMACS topology (produced by acpype) and — via -DPOSRES_LIGAND
    on the mdp 'define' line — its own position restraints during NVT/NPT.
    Follows the standard pattern used across GROMACS protein-ligand
    tutorials: the ligand #include goes right after the force-field / base
    posres block and before the water/ion topology includes, and 'LIG  1'
    is added to [ molecules ] right after the protein entry (i.e. before
    water/ions, which 'gmx solvate'/'gmx genion' append after this point)."""
    lines = topol_path.read_text().splitlines()

    include_block = ['; Include ligand topology', f'#include "{ligand_itp_name}"']
    if posre_itp_name:
        include_block += ['', '#ifdef POSRES_LIGAND', f'#include "{posre_itp_name}"', '#endif']
    include_block += ['']

    water_re = re.compile(r'^#include\s+".*\.ff/(tip3p|spc|tip4p)\.itp"', re.IGNORECASE)
    ff_re = re.compile(r'^#include\s+".*\.ff/forcefield\.itp"')

    insert_at = None
    for i, line in enumerate(lines):
        if water_re.match(line.strip()):
            insert_at = i
            break
    if insert_at is None:
        for i, line in enumerate(lines):
            if ff_re.match(line.strip()):
                insert_at = i + 1
                break
        if insert_at is None:
            raise RuntimeError(
                "Could not find a forcefield/water #include line in topol.top to anchor the "
                "ligand topology insertion — pdb2gmx may have produced an unexpected file layout."
            )
    lines[insert_at:insert_at] = include_block

    # [ molecules ] section: add "LIG  1" right after the first (protein)
    # molecule entry, before any water/ions.
    mol_idx = None
    for i, line in enumerate(lines):
        if line.strip() == "[ molecules ]":
            mol_idx = i
            break
    if mol_idx is None:
        raise RuntimeError("Could not find [ molecules ] section in topol.top.")
    protein_entry_idx = None
    for i in range(mol_idx + 1, len(lines)):
        stripped = lines[i].strip()
        if not stripped or stripped.startswith(";"):
            continue
        protein_entry_idx = i
        break
    if protein_entry_idx is None:
        raise RuntimeError("[ molecules ] section in topol.top has no entries to anchor on.")
    lines.insert(protein_entry_idx + 1, "LIG                 1")

    topol_path.write_text("\n".join(lines) + "\n")


def _run_box_solvate_ions(job_id: str, d: Path, box_type: str, distance: float, water_box: str,
                           conc: float, pname: str, nname: str, neutral: bool) -> bool:
    """Shared editconf -> solvate -> grompp -> genion sequence, used by both
    the legacy protein-only System Prep tab (via the /prep/box, /prep/solvate,
    /prep/ions routes) and the docking/complex track (Build Complex below) —
    same commands either way, since GROMACS doesn't care whether 'processed.gro'
    contains a bare protein or a protein-ligand complex."""
    rc = run_logged(job_id, ["gmx", "editconf", "-f", "processed.gro", "-o", "boxed.gro",
                              "-c", "-d", str(distance), "-bt", box_type], d, "gmx editconf")
    if rc != 0:
        return False
    _restore_topol_if_backed_up(d, job_id)
    rc = run_logged(job_id, ["gmx", "solvate", "-cp", "boxed.gro", "-cs", water_box,
                              "-o", "solvated.gro", "-p", "topol.top"], d, "gmx solvate")
    if rc != 0:
        return False
    # Snapshot right after solvate (correct SOL count, no ions) — restored
    # below before genion so re-running this whole function doesn't
    # double-subtract from SOL if solvate succeeded on a prior call.
    shutil.copy2(str(d / "topol.top"), str(d / "topol.top.postsolvate"))

    ions_mdp = d / "ions.mdp"
    if not ions_mdp.exists():
        ions_mdp.write_text(
            "; minimal mdp for grompp preprocessing before genion\n"
            "integrator = steep\nemtol = 1000.0\nemstep = 0.01\nnsteps = 0\n"
            "cutoff-scheme = Verlet\ncoulombtype = PME\nrcoulomb = 1.0\n"
            "rvdw = 1.0\npbc = xyz\n"
        )
    rc = run_logged(job_id, ["gmx", "grompp", "-f", "ions.mdp", "-c", "solvated.gro",
                              "-p", "topol.top", "-o", "ions.tpr", "-maxwarn", "2"],
                     d, "gmx grompp (pre-genion)")
    if rc != 0:
        return False

    genion_cmd = ["gmx", "genion", "-s", "ions.tpr", "-o", "solvated_ions.gro", "-p", "topol.top",
                  "-pname", pname, "-nname", nname, "-conc", str(conc)]
    if neutral:
        genion_cmd.append("-neutral")
    with JOB_LOCK:
        JOB_STATE[job_id]["log"].append(f"\n$ [gmx genion] {' '.join(genion_cmd)}")
    proc = subprocess.Popen(genion_cmd, cwd=str(d), stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, text=True, bufsize=1)
    out, _ = proc.communicate(input="SOL\n")
    with JOB_LOCK:
        for line in out.splitlines():
            JOB_STATE[job_id]["log"].append(line)
    if proc.returncode != 0:
        log_error("subprocess", f"[gmx genion] '{' '.join(genion_cmd)}' exited {proc.returncode}\n{out[-2000:]}", job_id)
        return False
    return True


@app.route("/api/jobs/<job_id>/complex/build", methods=["POST"])
def complex_build(job_id):
    """Builds a fully solvated, ionized, GROMACS-ready protein-ligand
    complex from the auto-selected best docking pose:
      1. gmx pdb2gmx on the receptor -> protein topology (topol.top) + coords
      2. acpype converts the GAFF2-parameterized ligand.mol2/frcmod (from
         'Parameterize Ligand') into a native GROMACS ligand topology (.itp)
         + coordinates (.gro) + position-restraint file
      3. merge protein + ligand coordinates and topology into one complex
      4. gmx editconf (box) -> gmx solvate -> gmx genion (neutralize/ionize)
    The result (topol.top + solvated_ions.gro) is exactly what the MD Run
    tab's energy-minimization step expects, so production MD for the
    docked complex runs through the same staged GROMACS pipeline
    (em -> nvt -> npt -> md) as the protein-only track."""
    for tool in ("gmx", "acpype"):
        err = ensure_tool(tool)
        if err:
            return jsonify({"error": err}), 500

    d = job_path(job_id)
    protein_src = pick_protein_source(d)
    if not protein_src:
        return jsonify({"error": "no prepared protein found — run System Prep (Fix) first"}), 400
    if not (d / "best_pose.pdb").exists():
        return jsonify({"error": "no docked pose found — run Docking first (the best-scoring pose "
                                   "is auto-selected as best_pose.pdb)"}), 400
    if not (d / "ligand.mol2").exists() or not (d / "ligand.frcmod").exists():
        return jsonify({"error": "ligand.mol2 / ligand.frcmod not found — run 'Parameterize Ligand' first"}), 400

    opts = request.get_json(force=True, silent=True) or {}
    forcefield = opts.get("forcefield", "amber99sb-ildn")  # amber-family FF, compatible with GAFF2
    water_model = opts.get("water_model", "tip3p")
    box_type = opts.get("box_type", "dodecahedron")
    distance = float(opts.get("distance", 1.2))
    water_box = opts.get("water_box", "spc216.gro")
    conc = float(opts.get("conc", 0.15))
    pname = opts.get("pname", "NA")
    nname = opts.get("nname", "CL")
    neutral = opts.get("neutral", True)

    # net_charge is intentionally NOT taken from the request body. It must
    # exactly match the net_charge 'Parameterize Ligand' already used to
    # produce ligand.mol2's AM1-BCC charges (checked above) — acpype's -n
    # here has to agree with what's baked into that mol2, or tleap ends up
    # reconciling inconsistent charge/bond data and dies with a "cannot add
    # bond" FATAL error. A separately-typed/stale value in the UI (or a
    # value posted without having re-run Parameterize Ligand first) is
    # exactly that failure mode, so only the value the backend itself
    # recorded when antechamber actually ran is trusted here.
    meta = read_meta(job_id)
    if not meta.get("ligand_params_ready") or "ligand_net_charge" not in meta:
        return jsonify({"error": "Ligand parameterization state is missing or stale — "
                                   "run 'Parameterize Ligand' again before Build Complex."}), 400
    net_charge = int(meta["ligand_net_charge"])
    requested_net_charge = opts.get("net_charge")
    if requested_net_charge is not None and int(requested_net_charge) != net_charge:
        log_line(job_id, f"NOTE: ignoring requested net_charge={requested_net_charge} for Build Complex — "
                          f"using net_charge={net_charge}, the value 'Parameterize Ligand' actually used "
                          f"to build ligand.mol2/frcmod, so acpype stays consistent with it.")

    def worker():
        job_running(job_id)
        ok, err_msg = _complex_build_sync(job_id, d, protein_src, forcefield, water_model, box_type,
                                           distance, water_box, conc, pname, nname, neutral, net_charge)
        job_finish(job_id, ok, err_msg)

    new_job_state(job_id)
    threading.Thread(target=worker, daemon=True).start()
    return jsonify({"started": True})


def _complex_build_sync(job_id: str, d: Path, protein_src: str, forcefield: str, water_model: str,
                         box_type: str, distance: float, water_box: str, conc: float, pname: str,
                         nname: str, neutral: bool, net_charge: int) -> tuple[bool, str | None]:
    """Core of 'Build Complex': gmx pdb2gmx (receptor) + acpype (ligand ->
    GROMACS topology) + merge + editconf/solvate/genion. Shared by the
    interactive route and Batch Screening."""
    # 1. Receptor topology (protein only — ligand is added below). Same
    #    guarantee as the protein-only track: strip any non-water HETATM
    #    (docking's protein_src can still be a Fix/Protonate output that
    #    kept heterogens, or a raw upload) so pdb2gmx never sees a ligand
    #    sharing the protein's chain ID.
    removed = _strip_non_water_hetatm(d / protein_src, d / "protein_only_for_gmx.pdb")
    if removed:
        log_line(job_id, f"Stripped {removed} non-water HETATM atom(s) from {protein_src} "
                          f"before pdb2gmx (receptor topology must be protein-only; the "
                          f"cocrystallized/docked ligand is added back via acpype below).")
    rc = run_logged(job_id, ["gmx", "pdb2gmx", "-f", "protein_only_for_gmx.pdb", "-o", "processed.gro",
                              "-p", "topol.top", "-ff", forcefield, "-water", water_model, "-ignh"],
                     d, "gmx pdb2gmx (receptor)")
    if rc != 0 or not (d / "processed.gro").exists():
        return False, "gmx pdb2gmx failed to build the receptor topology."

    # 2. Ligand: GAFF2 mol2/frcmod (from Parameterize Ligand) -> GROMACS
    #    topology via acpype. '-c user' keeps the AM1-BCC charges
    #    antechamber already assigned instead of recomputing them.
    acpype_cmd = ["acpype", "-i", "ligand.mol2", "-c", "user", "-a", "gaff2",
                  "-n", str(net_charge), "-b", "LIG"]
    rc = run_logged(job_id, acpype_cmd, d, "acpype (ligand -> GROMACS topology)")
    ligand_itp = _find_one(d, "**/LIG_GMX.itp") or _find_one(d, "**/*_GMX.itp")
    ligand_gro = _find_one(d, "**/LIG_GMX.gro") or _find_one(d, "**/*_GMX.gro")
    if rc != 0 or not ligand_itp or not ligand_gro:
        return False, ("acpype failed to produce a GROMACS ligand topology (LIG_GMX.itp/.gro) "
                        "— check the acpype output above.")
    posre_lig = _find_one(d, "**/posre_LIG.itp") or _find_one(d, "**/posre_*.itp")

    # Copy the ligand itp/posre next to topol.top with plain filenames so
    # the #include lines we write below don't need a subdirectory.
    ligand_itp_local = d / "LIG_GMX.itp"
    shutil.copy2(str(ligand_itp), str(ligand_itp_local))
    posre_local = None
    if posre_lig:
        posre_local = d / "posre_LIG.itp"
        shutil.copy2(str(posre_lig), str(posre_local))

    # 3. Merge coordinates + topology
    try:
        _merge_gro(d / "processed.gro", ligand_gro, d / "complex.gro")
        log_line(job_id, "Merged receptor + ligand coordinates -> complex.gro")
        _insert_ligand_into_topology(d / "topol.top", "LIG_GMX.itp",
                                      "posre_LIG.itp" if posre_local else None)
        log_line(job_id, "Inserted ligand topology into topol.top")
        # Snapshot the complex's topol.top (protein + ligand, no water/ions
        # yet) now, so re-running Build Complex's box/solvate/ion step
        # later is idempotent — see _restore_topol_if_backed_up.
        _backup_topol(d)
    except Exception as e:
        return False, f"Failed to merge protein + ligand into one system: {e}"

    # From here on, 'processed.gro' is the complex (protein+ligand),
    # matching what the box/solvate/ion step (and everything after it)
    # expects — same filename the protein-only track uses.
    shutil.copy2(str(d / "complex.gro"), str(d / "processed.gro"))

    # 4. Box -> solvate -> ionize (same commands as the protein-only track)
    ok = _run_box_solvate_ions(job_id, d, box_type, distance, water_box, conc, pname, nname, neutral)
    if not ok:
        return False, "Box/solvate/ionize failed for the complex — see log above."

    update_meta(job_id, stage="complex_ready", forcefield=forcefield, water_model=water_model,
                box_type=box_type, distance=distance, conc=conc)
    log_line(job_id, "\nComplex ready: topol.top + solvated_ions.gro. Continue in the MD Run tab "
                       "(generate .mdp files, then Energy Minimization -> NVT -> NPT -> Production).")
    return True, None



# --------------------------------------------------------------------------
# Stage 8: MD Trajectory Analysis (MDAnalysis + matplotlib)
# --------------------------------------------------------------------------

def analysis_set(job_id, kind, **kv):
    with ANALYSIS_LOCK:
        ANALYSIS_STATE.setdefault(job_id, {})[kind] = kv


@app.route("/api/jobs/<job_id>/analysis/status", methods=["GET"])
def analysis_status(job_id):
    with ANALYSIS_LOCK:
        return jsonify(ANALYSIS_STATE.get(job_id, {}))


def _mpl():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def _ndx_group_number(ndx_path: Path, group_name: str) -> int | None:
    """Returns the 0-based index gmx assigns a group in a .ndx file, counting
    '[ name ]' headers in file order — the same numbering gmx tools show
    when listing groups interactively (0, 1, 2, ...). Used so gmx_MMPBSA's
    '-cg <receptor#> <ligand#>' flag gets the *actual* group numbers instead
    of a guess, however many default groups gmx happened to generate."""
    idx = -1
    for line in ndx_path.read_text().splitlines():
        line = line.strip()
        if line.startswith("[") and line.endswith("]"):
            idx += 1
            if line[1:-1].strip() == group_name:
                return idx
    return None


def _parse_mmgbsa_decomp(csv_path: Path, top_n: int = 25):
    """Best-effort parse of gmx_MMPBSA's per-residue decomposition CSV
    (written via its -deo flag). The file can contain several stacked
    energy tables (Complex / Receptor / Ligand / DELTAS); we want the
    'DELTA' (binding) section if present, since that's the actual
    per-residue contribution to binding free energy, not just to the
    complex's total energy. Returns a list of
    {"residue": ..., "total_kcal_mol": ...} sorted by |contribution|,
    largest first. Returns [] (not an exception) if the format doesn't
    match what's expected, so the caller can fall back to pointing the
    user at the raw file instead of guessing."""
    lines = csv_path.read_text().splitlines()

    # If there are multiple stacked sections, prefer the last one whose
    # section title mentions DELTA (the binding-energy decomposition).
    start = 0
    for i, line in enumerate(lines):
        if "," not in line and re.search(r'\bDELTA\b', line, re.IGNORECASE):
            start = i
    section_lines = lines[start:]

    header_idx = None
    for i, line in enumerate(section_lines):
        if line.count(",") < 2:
            continue
        cols_upper = [c.strip().upper() for c in line.split(",")]
        has_label = any(("RESID" in c) or ("RESIDUE" in c) or ("LOCATION" in c) for c in cols_upper)
        has_total = any(c == "TOTAL" for c in cols_upper)
        if has_label and has_total:
            header_idx = i
            break
    if header_idx is None:
        return []

    header = [c.strip() for c in section_lines[header_idx].split(",")]
    total_col = next(i for i, c in enumerate(header) if c.strip().upper() == "TOTAL")
    label_cols = [i for i, c in enumerate(header)
                  if c.strip().upper() in ("RESID", "RESIDUE", "LOCATION")]
    label_col = label_cols[0] if label_cols else 0

    rows = []
    for line in section_lines[header_idx + 1:]:
        if line.count(",") < 2:
            break  # blank line / next section header -> end of this table
        parts = [p.strip() for p in line.split(",")]
        if len(parts) <= total_col:
            continue
        try:
            total_val = float(parts[total_col])
        except ValueError:
            break  # non-numeric row -> end of this table
        label = parts[label_col] if label_col < len(parts) and parts[label_col] else f"row{len(rows)}"
        rows.append({"residue": label, "total_kcal_mol": total_val})

    rows.sort(key=lambda r: abs(r["total_kcal_mol"]), reverse=True)
    return rows[:top_n]


def _run_mmgbsa_sync(job_id: str, d: Path, opts: dict) -> tuple[bool, dict | None, list, str | None]:
    """Core of the MM/GBSA analysis step: builds the Protein/LIG index,
    writes mmgbsa.in, runs gmx_MMPBSA, and parses both the DELTA TOTAL
    summary and the per-residue decomposition. Shared by the interactive
    Analysis tab (analysis_run -> run_analysis_kind) and Batch Screening's
    per-ligand ranking. Returns (ok, summary, files, error_message)."""
    tpr, traj, top = d / "md.tpr", d / "md.xtc", d / "topol.top"
    if not (tpr.exists() and traj.exists() and top.exists()):
        return False, None, [], "md.tpr / md.xtc / topol.top not found — run Production MD first"
    if "LIG" not in top.read_text():
        return False, None, [], ("No ligand (LIG) found in topol.top — MM/GBSA needs a docked "
                                   "protein-ligand complex (Complex Prep -> MD Run), not a protein-only job")
    for tool in ("gmx", "gmx_MMPBSA"):
        err = ensure_tool(tool)
        if err:
            return False, None, [], err

    with JOB_LOCK:
        JOB_STATE.setdefault(job_id, {"log": [], "status": "idle", "returncode": None})

    # 1. Build an index file with explicit Protein / LIG groups so
    # gmx_MMPBSA's -cg flag can reference real group numbers.
    ndx = d / "mmgbsa_index.ndx"
    proc = subprocess.run(["gmx", "make_ndx", "-f", "md.tpr", "-o", ndx.name],
                          cwd=str(d), input="r LIG\nq\n", capture_output=True, text=True, timeout=60)
    with JOB_LOCK:
        JOB_STATE[job_id]["log"].append(f"\n$ [gmx make_ndx] r LIG -> {ndx.name}")
        JOB_STATE[job_id]["log"].extend((proc.stdout or "").splitlines()[-30:])
    if proc.returncode != 0 or not ndx.exists():
        return False, None, [], f"'gmx make_ndx' failed: {(proc.stderr or proc.stdout)[-800:]}"
    recv_idx = _ndx_group_number(ndx, "Protein")
    lig_idx = _ndx_group_number(ndx, "LIG")
    if recv_idx is None or lig_idx is None:
        return False, None, [], (f"Could not find 'Protein' and 'LIG' groups in {ndx.name} — check the "
                                   "ligand's residue name is LIG.")

    # 2. mmpbsa.in — single-trajectory protocol, GB or PB, with per-residue
    # decomposition (idecomp=2) restricted to residues within decomp_cutoff
    # Angstrom of the ligand.
    method = opts.get("method", "gb")
    igb = int(opts.get("igb", 5))
    saltcon = float(opts.get("saltconc", 0.15))
    startframe = int(opts.get("startframe", 1))
    endframe = int(opts.get("endframe", -1))
    interval = int(opts.get("interval", 1))
    decomp_cutoff = float(opts.get("decomp_cutoff", 4.0))
    method_block = (f"&gb\nigb={igb}, saltcon={saltcon},\n/\n" if method != "pb"
                    else f"&pb\nistrng={saltcon}, fillratio=4.0, radiopt=0,\n/\n")
    mmpbsa_in = d / "mmgbsa.in"
    mmpbsa_in.write_text(
        "MM/GBSA input generated by MD Studio\n"
        "&general\n"
        f"sys_name=\"Complex\", startframe={startframe}, "
        f"endframe={endframe if endframe > 0 else 9999999}, interval={interval}, "
        "verbose=2, keep_files=0,\n"
        "/\n"
        f"{method_block}"
        "&decomp\n"
        f"idecomp=2, dec_verbose=3, print_res=\"within {decomp_cutoff}\",\n"
        "/\n"
    )

    # 3. gmx_MMPBSA itself — streamed into the job's main console log (this
    # can run for minutes on a long trajectory).
    cmd = ["gmx_MMPBSA", "-O", "-i", mmpbsa_in.name, "-cs", "md.tpr", "-ci", ndx.name,
           "-cg", str(recv_idx), str(lig_idx), "-ct", "md.xtc", "-cp", "topol.top",
           "-o", "FINAL_RESULTS_MMPBSA.dat", "-do", "FINAL_DECOMP_MMPBSA.dat",
           "-eo", "FINAL_RESULTS_MMPBSA.csv", "-deo", "FINAL_DECOMP_MMPBSA.csv", "-nogui"]
    rc = run_logged(job_id, cmd, d, "gmx_MMPBSA (binding free energy)")
    if rc != 0:
        return False, None, [], "gmx_MMPBSA failed — see the job console log for details."

    result_dat = d / "FINAL_RESULTS_MMPBSA.dat"
    if not result_dat.exists():
        return False, None, [], "gmx_MMPBSA finished but FINAL_RESULTS_MMPBSA.dat was not produced."

    # 4. Parse the DELTA (Complex - Receptor - Ligand) summary table — a
    # stable, well-established output format shared by MMPBSA.py/gmx_MMPBSA.
    text = result_dat.read_text()
    comp_re = re.compile(
        r'^(VDWAALS|EEL|EGB|EPB|ESURF|ENPOLAR|EDISPER|GGAS|GSOLV|DELTA G gas|DELTA G solv|DELTA TOTAL)'
        r'\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)', re.MULTILINE)
    components = {m.group(1): {"mean": float(m.group(2)), "sd": float(m.group(3)), "sem": float(m.group(4))}
                  for m in comp_re.finditer(text)}
    total = components.get("DELTA TOTAL")
    if not total:
        return False, None, ["FINAL_RESULTS_MMPBSA.dat"], (
            "Ran gmx_MMPBSA but couldn't parse a DELTA TOTAL binding free energy from "
            "FINAL_RESULTS_MMPBSA.dat — download the raw file to inspect it.")

    plt = _mpl()
    comp_order = [c for c in ("VDWAALS", "EEL", "EGB", "EPB", "ESURF", "ENPOLAR", "GGAS", "GSOLV",
                               "DELTA TOTAL") if c in components]
    fig, ax = plt.subplots(figsize=(8, 4.5))
    vals = [components[c]["mean"] for c in comp_order]
    errs = [components[c]["sd"] for c in comp_order]
    colors = ["firebrick" if c == "DELTA TOTAL" else "steelblue" for c in comp_order]
    ax.bar(comp_order, vals, yerr=errs, color=colors, capsize=4)
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_ylabel("kcal/mol")
    ax.set_title(f"MM/{method.upper()}SA binding free energy components")
    plt.setp(ax.get_xticklabels(), rotation=30, ha="right")
    fig.tight_layout()
    fig.savefig(str(d / "mmgbsa_summary.png"), dpi=150)
    plt.close(fig)

    summary = {
        "delta_g_binding_kcal_mol": total["mean"], "delta_g_sd": total["sd"], "delta_g_sem": total["sem"],
        "method": f"MM/{method.upper()}SA", "components": components,
    }
    files = ["mmgbsa_summary.png", "FINAL_RESULTS_MMPBSA.dat"]

    # 5. Per-residue decomposition — best-effort parse; total binding energy
    # above is still valid/shown even if this part fails.
    decomp_csv = d / "FINAL_DECOMP_MMPBSA.csv"
    if decomp_csv.exists():
        try:
            top_residues = _parse_mmgbsa_decomp(decomp_csv)
            if top_residues:
                fig, ax = plt.subplots(figsize=(8, max(4, 0.32 * len(top_residues))))
                labels = [r["residue"] for r in top_residues]
                totals = [r["total_kcal_mol"] for r in top_residues]
                colors2 = ["firebrick" if v < 0 else "steelblue" for v in totals]
                ax.barh(labels, totals, color=colors2)
                ax.axvline(0, color="black", linewidth=0.8)
                ax.set_xlabel("Per-residue contribution to binding (kcal/mol)")
                ax.set_title("MM/GBSA per-residue decomposition (top contributors)")
                fig.tight_layout()
                fig.savefig(str(d / "mmgbsa_decomp.png"), dpi=150)
                plt.close(fig)
                files += ["mmgbsa_decomp.png", "FINAL_DECOMP_MMPBSA.csv"]
                summary["top_residues"] = top_residues[:15]
            else:
                summary["decomp_parse_warning"] = (
                    "Total binding free energy parsed OK, but no per-residue rows were recognized in "
                    "FINAL_DECOMP_MMPBSA.csv — download it directly to inspect the raw decomposition."
                )
                files.append("FINAL_DECOMP_MMPBSA.csv")
        except Exception as e:
            summary["decomp_parse_warning"] = (
                f"Total binding free energy parsed OK, but per-residue decomposition couldn't be "
                f"parsed automatically ({e}) — download FINAL_DECOMP_MMPBSA.csv to inspect it."
            )
            files.append("FINAL_DECOMP_MMPBSA.csv")

    return True, summary, files, None


def run_analysis_kind(job_id, d: Path, kind: str, opts: dict):
    # numpy/pandas used to be imported unconditionally right here, *above*
    # the try/except below. That meant a broken/partial numpy install (the
    # classic "you should not try to import numpy from its source
    # directory" message numpy prints for almost any failed C-extension
    # import, not just a literal cwd-in-source-tree case) raised an
    # ImportError that escaped this function entirely — analysis_run()'s
    # worker thread has no try/except of its own, so the exception just
    # killed the background thread silently. The job was left stuck at
    # status="running" forever with analysis_set() never called, so the UI
    # never showed an error and just spun. Guarding the import here, inside
    # the same try/except that already handles every other failure mode,
    # means a broken numpy/pandas install now surfaces as a normal
    # analysis_set(status="error", ...) instead of a silent hang.
    try:
        err = ensure_pyimport("numpy")
        if err:
            analysis_set(job_id, kind, status="error", error=err)
            return
        err = ensure_pyimport("pandas")
        if err:
            analysis_set(job_id, kind, status="error", error=err)
            return
        import numpy as np
        import pandas as pd
    except Exception as e:
        analysis_set(job_id, kind, status="error",
                      error=f"Error importing numpy/pandas: {e} — this usually means the backend's "
                            f"Python environment is broken or only partially installed (e.g. an "
                            f"interrupted deps install/restore). Re-run Install/Update Deps, or restart "
                            f"app.py after fixing the environment. See README.md.")
        return

    try:
        if kind == "thermo":
            edr = d / "md.edr"
            if not edr.exists():
                analysis_set(job_id, kind, status="error", error="md.edr not found — run Production MD first")
                return
            err = ensure_tool("gmx")
            if err:
                analysis_set(job_id, kind, status="error", error=err)
                return
            xvg = d / "thermo_energy.xvg"
            # Ask gmx energy for Potential, Temperature, and Density by name
            # (gmx matches on unique substrings); '0' ends the selection.
            proc = subprocess.run(
                ["gmx", "energy", "-f", "md.edr", "-o", str(xvg.name)],
                cwd=str(d), input="Potential\nTemperature\nDensity\n0\n",
                capture_output=True, text=True, timeout=120,
            )
            if proc.returncode != 0 or not xvg.exists():
                analysis_set(job_id, kind, status="error",
                             error=f"'gmx energy' failed: {(proc.stderr or proc.stdout)[-1000:]}")
                return

            times, pot, temp, dens = [], [], [], []
            for line in xvg.read_text().splitlines():
                line = line.strip()
                if not line or line.startswith(("#", "@")):
                    continue
                parts = line.split()
                if len(parts) < 4:
                    continue
                times.append(float(parts[0]))
                pot.append(float(parts[1]))
                temp.append(float(parts[2]))
                dens.append(float(parts[3]))

            if not times:
                analysis_set(job_id, kind, status="error", error="gmx energy produced no data rows.")
                return

            plt = _mpl()
            fig, axes = plt.subplots(3, 1, figsize=(8, 9), sharex=True)
            axes[0].plot(times, pot, color="firebrick")
            axes[0].set_ylabel("Potential energy (kJ/mol)")
            axes[1].plot(times, temp, color="darkorange")
            axes[1].axhline(300, color="gray", linestyle="--", linewidth=1, label="300 K target")
            axes[1].set_ylabel("Temperature (K)")
            axes[1].legend()
            axes[2].plot(times, dens, color="steelblue")
            axes[2].set_ylabel("Density (kg/m^3)")
            axes[2].set_xlabel("Time (ps)")
            fig.suptitle("Production MD: energy / temperature / density (gmx energy)")
            fig.tight_layout()
            fig.savefig(str(d / "thermo_plot.png"), dpi=150)
            plt.close(fig)

            pd.DataFrame({"time_ps": times, "potential_kJ_mol": pot, "temperature_K": temp,
                          "density_kg_m3": dens}).to_csv(d / "thermo_data.csv", index=False)
            analysis_set(job_id, kind, status="done",
                         summary={"mean_temperature_K": float(np.mean(temp)),
                                  "mean_potential_energy_kJ_mol": float(np.mean(pot)),
                                  "mean_density_kg_m3": float(np.mean(dens))},
                         files=["thermo_plot.png", "thermo_data.csv"])
            return

        if kind == "mmgbsa":
            ok, summary, files, err_msg = _run_mmgbsa_sync(job_id, d, opts)
            if not ok:
                analysis_set(job_id, kind, status="error", error=err_msg, files=files or [])
                return
            analysis_set(job_id, kind, status="done", summary=summary, files=files)
            return

        err = ensure_pyimport("MDAnalysis")
        if err:
            analysis_set(job_id, kind, status="error", error=err)
            return
        import MDAnalysis as mda

        tpr = d / "md.tpr"
        traj = d / "md.xtc"
        if not (tpr.exists() and traj.exists()):
            analysis_set(job_id, kind, status="error",
                         error="md.tpr / md.xtc not found — run Production MD first")
            return
        u = mda.Universe(str(tpr), str(traj))
        protein = u.select_atoms("protein")
        ligand = u.select_atoms("resname LIG")

        if kind == "rmsd":
            from MDAnalysis.analysis import rms
            has_ligand = ligand.n_atoms > 0
            group_kwargs = {"groupselections": ["resname LIG and not name H*"]} if has_ligand else {}
            R = rms.RMSD(u, select="backbone", ref_frame=0, **group_kwargs)
            R.run()
            times = R.results.rmsd[:, 1]
            backbone_rmsd = R.results.rmsd[:, 2]
            plt = _mpl()
            fig, ax = plt.subplots(figsize=(8, 4))
            ax.plot(times, backbone_rmsd, label="Protein backbone", color="steelblue")
            csv_data = {"time_ps": times, "backbone_rmsd_A": backbone_rmsd}
            summary = {"mean_backbone_rmsd_A": float(np.mean(backbone_rmsd))}
            if has_ligand:
                # Only present (and only in the summary/plot/CSV) when there's
                # an actual ligand — with none, MDAnalysis still returns a
                # numeric RMSD column but it's all NaN (empty selection has
                # nothing to compare), and a raw NaN in the JSON response
                # breaks the browser's JSON.parse outright (NaN isn't valid
                # JSON), silently breaking the whole Analysis tab for any
                # protein-only job.
                ligand_rmsd = R.results.rmsd[:, 3]
                ax.plot(times, ligand_rmsd, label="Ligand (heavy atoms)", color="crimson")
                csv_data["ligand_rmsd_A"] = ligand_rmsd
                summary["mean_ligand_rmsd_A"] = float(np.mean(ligand_rmsd))
            ax.set_xlabel("Time (ps)"); ax.set_ylabel("RMSD (Å)"); ax.set_title("RMSD vs. first production frame")
            ax.legend(); fig.tight_layout()
            fig.savefig(str(d / "rmsd_plot.png"), dpi=150); plt.close(fig)
            pd.DataFrame(csv_data).to_csv(d / "rmsd_data.csv", index=False)
            analysis_set(job_id, kind, status="done", summary=summary,
                         files=["rmsd_plot.png", "rmsd_data.csv"])

        elif kind == "rmsf":
            from MDAnalysis.analysis import align, rms
            average = align.AverageStructure(u, u, select="protein and backbone", ref_frame=0).run()
            ref = average.results.universe
            align.AlignTraj(u, ref, select="protein and backbone", in_memory=True).run()
            ca_atoms = u.select_atoms("protein and name CA")
            rmsf_calc = rms.RMSF(ca_atoms).run()
            plt = _mpl()
            fig, ax = plt.subplots(figsize=(10, 4))
            ax.plot(ca_atoms.resids, rmsf_calc.results.rmsf, color="darkorange")
            ax.set_xlabel("Residue number"); ax.set_ylabel("RMSF (Å)"); ax.set_title("Per-residue RMSF (C-alpha)")
            fig.tight_layout(); fig.savefig(str(d / "rmsf_plot.png"), dpi=150); plt.close(fig)
            rmsf_df = pd.DataFrame({"resid": ca_atoms.resids, "resname": ca_atoms.resnames, "rmsf_A": rmsf_calc.results.rmsf})
            rmsf_df.to_csv(d / "rmsf_data.csv", index=False)
            top5 = rmsf_df.nlargest(5, "rmsf_A")[["resid", "resname", "rmsf_A"]].to_dict("records")
            analysis_set(job_id, kind, status="done", summary={"most_flexible_residues": top5}, files=["rmsf_plot.png", "rmsf_data.csv"])

        elif kind == "rg":
            rg_values, rg_times = [], []
            for ts in u.trajectory:
                rg_values.append(protein.radius_of_gyration())
                rg_times.append(ts.time)
            plt = _mpl()
            fig, ax = plt.subplots(figsize=(8, 4))
            ax.plot(rg_times, rg_values, color="seagreen")
            ax.set_xlabel("Time (ps)"); ax.set_ylabel("Radius of gyration (Å)"); ax.set_title("Protein radius of gyration vs. time")
            fig.tight_layout(); fig.savefig(str(d / "rg_plot.png"), dpi=150); plt.close(fig)
            pd.DataFrame({"time_ps": rg_times, "rg_A": rg_values}).to_csv(d / "rg_data.csv", index=False)
            analysis_set(job_id, kind, status="done",
                         summary={"mean_rg_A": float(np.mean(rg_values)), "std_rg_A": float(np.std(rg_values))},
                         files=["rg_plot.png", "rg_data.csv"])

        elif kind == "contacts":
            cutoff = float(opts.get("cutoff", 4.0))
            contact_counts = {}
            n_frames = len(u.trajectory)
            for ts in u.trajectory:
                nearby = u.select_atoms(f"protein and not name H* and around {cutoff} (resname LIG and not name H*)")
                for residue in nearby.residues:
                    key = (residue.resid, residue.resname)
                    contact_counts[key] = contact_counts.get(key, 0) + 1
            contact_df = pd.DataFrame(
                [(resid, resname, count, 100 * count / n_frames) for (resid, resname), count in contact_counts.items()],
                columns=["resid", "resname", "frames_in_contact", "pct_frames_in_contact"]
            ).sort_values("pct_frames_in_contact", ascending=False)
            contact_df.to_csv(d / "protein_ligand_contacts.csv", index=False)
            plt = _mpl()
            top_contacts = contact_df.head(15).iloc[::-1]
            fig, ax = plt.subplots(figsize=(9, max(4, len(contact_df) * 0.3 or 4)))
            ax.barh([f"{r.resname}{r.resid}" for r in top_contacts.itertuples()], top_contacts["pct_frames_in_contact"], color="mediumpurple")
            ax.set_xlabel("% of frames in contact with ligand"); ax.set_title(f"Top protein residues contacting ligand (< {cutoff} A)")
            fig.tight_layout(); fig.savefig(str(d / "contacts_plot.png"), dpi=150); plt.close(fig)
            analysis_set(job_id, kind, status="done",
                         summary={"top_contacts": contact_df.head(10).to_dict("records")},
                         files=["contacts_plot.png", "protein_ligand_contacts.csv"])

        elif kind == "hbonds":
            from MDAnalysis.analysis.hydrogenbonds import HydrogenBondAnalysis
            n_frames = len(u.trajectory)
            hbonds = HydrogenBondAnalysis(universe=u, between=["protein", "resname LIG"],
                                          d_a_cutoff=3.5, d_h_a_angle_cutoff=150, update_selections=True)
            hbonds.hydrogens_sel = hbonds.guess_hydrogens("protein or resname LIG")
            hbonds.acceptors_sel = hbonds.guess_acceptors("protein or resname LIG")
            hbonds.run()
            hbond_counts = hbonds.count_by_time()
            hbond_df = pd.DataFrame({"time_ps": [u.trajectory[i].time for i in range(n_frames)], "n_hbonds": hbond_counts})
            hbond_df.to_csv(d / "hbond_data.csv", index=False)
            plt = _mpl()
            fig, ax = plt.subplots(figsize=(8, 4))
            ax.plot(hbond_df["time_ps"], hbond_df["n_hbonds"], color="teal")
            ax.set_xlabel("Time (ps)"); ax.set_ylabel("Protein-ligand H-bond count"); ax.set_title("Hydrogen bonds between protein and ligand")
            fig.tight_layout(); fig.savefig(str(d / "hbond_plot.png"), dpi=150); plt.close(fig)
            analysis_set(job_id, kind, status="done",
                         summary={"mean_hbonds_per_frame": float(np.mean(hbond_counts))},
                         files=["hbond_plot.png", "hbond_data.csv"])

        elif kind == "sample":
            from MDAnalysis.coordinates.PDB import PDBWriter
            n_sample_frames = min(int(opts.get("n_frames", 20)), len(u.trajectory))
            sample_indices = np.linspace(0, len(u.trajectory) - 1, n_sample_frames, dtype=int)
            with PDBWriter(str(d / "trajectory_sample.pdb"), multiframe=True) as w:
                for i in sample_indices:
                    u.trajectory[int(i)]
                    w.write(u.atoms)
            analysis_set(job_id, kind, status="done", summary={"n_frames": int(n_sample_frames)}, files=["trajectory_sample.pdb"])

        elif kind == "active_site":
            # Ligand-in-active-site tracking over the trajectory. Unlike the
            # pre-MD check (_check_and_align_ligand_to_active_site), a
            # trajectory can only be *reported on*, never corrected —
            # rigidly moving a ligand mid-simulation would create a massive
            # steric clash and isn't physically meaningful.
            #
            # The active_site meta's center/radius were captured *before*
            # solvation (gmx editconf/solvate re-center and re-box the whole
            # system, so those absolute coordinates don't carry over into
            # the MD trajectory's coordinate frame). Instead, this defines
            # the reference position operationally: the ligand's own
            # centroid at frame 0 of *this* trajectory — which is exactly
            # the pose that was just verified/aligned into the active site
            # before parameterization — after fitting every frame's protein
            # backbone onto frame 0 first, so overall system drift (e.g.
            # from periodic-boundary re-wrapping) isn't mistaken for the
            # ligand actually moving relative to the protein. The radius
            # itself (how far is "still bound") is still taken from the
            # active-site definition when available, since that's a
            # meaningful physical scale regardless of coordinate frame.
            if ligand.n_atoms == 0:
                analysis_set(job_id, kind, status="error",
                             error="no ligand (resname LIG) found in the trajectory — nothing to check.")
                return
            from MDAnalysis.analysis import align as _align
            _align.AlignTraj(u, u, select="protein and backbone", ref_frame=0, in_memory=True).run()

            u.trajectory[0]
            start_center = ligand.positions.mean(axis=0).copy()

            site = _get_active_site(job_id)
            if site and site.get("radius"):
                radius = float(site["radius"])
                radius_source = f"active-site definition (source: {site.get('source', 'unknown')})"
            else:
                radius = 5.0
                radius_source = "default (no active-site radius on record for this job)"

            times, dists = [], []
            first_exit_time = None
            for ts in u.trajectory:
                c = ligand.positions.mean(axis=0)
                dist = float(np.linalg.norm(c - start_center))
                times.append(ts.time)
                dists.append(dist)
                if first_exit_time is None and dist > radius:
                    first_exit_time = float(ts.time)

            dists_arr = np.array(dists)
            pct_inside = float(100.0 * np.mean(dists_arr <= radius))

            plt = _mpl()
            fig, ax = plt.subplots(figsize=(8, 4))
            ax.plot(times, dists, color="crimson", label="Ligand displacement from starting bound pose")
            ax.axhline(radius, color="gray", linestyle="--", label=f"Active-site radius ({radius:.1f} \u00c5)")
            ax.set_xlabel("Time (ps)"); ax.set_ylabel("Distance from frame-0 ligand position (\u00c5)")
            ax.set_title("Ligand displacement from active site vs. time")
            ax.legend(); fig.tight_layout()
            fig.savefig(str(d / "active_site_plot.png"), dpi=150); plt.close(fig)
            pd.DataFrame({"time_ps": times, "distance_from_start_A": dists}).to_csv(
                d / "active_site_data.csv", index=False)

            summary = {
                "radius_A": radius,
                "radius_source": radius_source,
                "pct_frames_in_active_site": pct_inside,
                "max_displacement_A": float(np.max(dists_arr)),
                "first_exit_time_ps": first_exit_time,
                "likely_unbound": bool(first_exit_time is not None and pct_inside < 50.0),
            }
            analysis_set(job_id, kind, status="done", summary=summary,
                         files=["active_site_plot.png", "active_site_data.csv"])

        else:
            analysis_set(job_id, kind, status="error", error=f"unknown analysis kind: {kind}")
    except Exception as e:
        analysis_set(job_id, kind, status="error", error=str(e))


@app.route("/api/jobs/<job_id>/analysis/run/<kind>", methods=["POST"])
def analysis_run(job_id, kind):
    if kind not in ("rmsd", "rmsf", "rg", "contacts", "hbonds", "thermo", "sample", "mmgbsa", "active_site"):
        return jsonify({"error": "unknown analysis kind"}), 400
    d = job_path(job_id)
    opts = request.get_json(force=True, silent=True) or {}
    analysis_set(job_id, kind, status="running")

    def worker():
        run_analysis_kind(job_id, d, kind, opts)

    threading.Thread(target=worker, daemon=True).start()
    return jsonify({"started": True})


# ==========================================================================
# Batch Screening: batch docking + batch MM/GBSA ranking across many ligands
# ==========================================================================
#
# Turns the pipeline from "one compound at a time" into an actual screening
# tool. A batch always hangs off a parent job that already has a prepared
# receptor (receptor.pdbqt) and a defined docking box — that prep is done
# once and reused by every ligand. Each ligand then becomes its own ordinary
# child job (same folder layout as any manually-driven job), so every
# existing single-job tool — the console log, file browser, Pause/Kill,
# Analysis tab — works on a batch child with zero special-casing.
#
# Two modes:
#   dock_only          -> AutoDock Vina only, ranked by binding affinity.
#   dock_and_mmgbsa     -> docking, then for every ligand: GAFF2 parameterize
#                          -> build complex -> short em/nvt/npt/md -> MM/GBSA,
#                          ranked by ΔG_bind. This is the expensive, "real"
#                          ranking; dock_only is the fast pre-filter.
#
# Concurrency is bounded by max_concurrent (a ThreadPoolExecutor) instead of
# firing off every ligand's GROMACS/Vina processes at once — a lightweight
# job queue scoped to batch runs.

def _batch_results_path(parent_dir: Path) -> Path:
    return parent_dir / "batch_results.json"


def _batch_persist(job_id: str):
    """Snapshot BATCH_STATE[job_id] to disk so the ranked table survives a
    server restart and GET /batch/status has a fallback if the in-memory
    state was lost."""
    with BATCH_LOCK:
        state = BATCH_STATE.get(job_id)
        if state is None:
            return
        snapshot = json.dumps(state)
    try:
        _batch_results_path(job_path(job_id)).write_text(snapshot)
    except Exception:
        pass  # best-effort — never let a persistence hiccup break a running batch


def _parse_ligand_list_text(text: str) -> list[dict]:
    """One ligand per line: 'label,SMILES' or 'label\tSMILES' or just
    'SMILES' (auto-labelled ligand_1, ligand_2, ...). Blank lines and lines
    starting with # are skipped."""
    ligands = []
    for i, raw in enumerate(text.splitlines()):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if "," in line:
            label, smiles = line.split(",", 1)
        elif "\t" in line:
            label, smiles = line.split("\t", 1)
        else:
            label, smiles = f"ligand_{len(ligands) + 1}", line
        label, smiles = label.strip(), smiles.strip()
        if smiles:
            ligands.append({"label": label or f"ligand_{len(ligands) + 1}", "smiles": smiles})
    return ligands


def _parse_ligand_list_file(path: Path) -> list[dict]:
    """.sdf (multi-molecule, via RDKit — title field used as label if
    present), or .smi/.csv/.txt (same line format as _parse_ligand_list_text)."""
    suffix = path.suffix.lower()
    if suffix == ".sdf":
        err = ensure_pyimport("rdkit")
        if err:
            raise RuntimeError(err)
        from rdkit import Chem
        ligands = []
        supplier = Chem.SDMolSupplier(str(path))
        for i, mol in enumerate(supplier):
            if mol is None:
                continue
            smiles = Chem.MolToSmiles(mol)
            label = mol.GetProp("_Name") if mol.HasProp("_Name") and mol.GetProp("_Name") else f"ligand_{i + 1}"
            ligands.append({"label": label, "smiles": smiles})
        return ligands
    return _parse_ligand_list_text(path.read_text())


@app.route("/api/jobs/<job_id>/batch/parse_ligands", methods=["POST"])
def batch_parse_ligands(job_id):
    """Preview step: parse a pasted ligand list or an uploaded .sdf/.smi/
    .csv/.txt file into [{label, smiles}], WITHOUT creating any jobs yet, so
    the UI can show an editable table first."""
    err = ensure_pyimport("rdkit")
    if err:
        return jsonify({"error": err}), 500
    from rdkit import Chem

    try:
        if "file" in request.files and request.files["file"].filename:
            f = request.files["file"]
            tmp_path = Path(tempfile.gettempdir()) / f"batch_upload_{uuid.uuid4().hex[:8]}{Path(f.filename).suffix}"
            f.save(str(tmp_path))
            try:
                ligands = _parse_ligand_list_file(tmp_path)
            finally:
                tmp_path.unlink(missing_ok=True)
        else:
            opts = request.get_json(force=True, silent=True) or {}
            ligands = _parse_ligand_list_text(opts.get("text", ""))
    except Exception as e:
        return jsonify({"error": f"Could not parse ligand list: {e}"}), 400

    if not ligands:
        return jsonify({"error": "No ligands found — check the file/text format."}), 400

    # Validate each SMILES parses, so bad rows are flagged in the preview
    # table rather than silently failing 20 minutes into a batch run.
    for lig in ligands:
        mol = Chem.MolFromSmiles(lig["smiles"])
        lig["valid"] = mol is not None
    n_invalid = sum(1 for lig in ligands if not lig["valid"])
    return jsonify({"ligands": ligands, "n_total": len(ligands), "n_invalid": n_invalid})


@app.route("/api/jobs/<job_id>/batch/create", methods=["POST"])
def batch_create(job_id):
    """Creates one child job per ligand, cloning the parent's prepared
    receptor (fixed/input.pdb + receptor.pdbqt) into each — so batch/run can
    jump straight to ligand prep + docking per child instead of re-running
    protein prep N times."""
    d = job_path(job_id)
    protein_src = pick_protein_source(d)
    if not protein_src or not (d / "receptor.pdbqt").exists():
        return jsonify({"error": "Parent job needs a prepared receptor (System Prep -> "
                                   "Prepare Receptor for Docking) before starting a batch."}), 400

    opts = request.get_json(force=True, silent=True) or {}
    ligands = opts.get("ligands", [])
    ligands = [lig for lig in ligands if (lig.get("smiles") or "").strip()]
    if not ligands:
        return jsonify({"error": "No ligands provided"}), 400
    if len(ligands) > 200:
        return jsonify({"error": "Batch is capped at 200 ligands per run — split into multiple batches."}), 400

    parent_meta = json.loads((d / "meta.json").read_text()) if (d / "meta.json").exists() else {}
    parent_title = parent_meta.get("title", "Untitled")

    children = []
    for lig in ligands:
        label = lig.get("label") or f"ligand_{len(children) + 1}"
        smiles = lig["smiles"].strip()
        child_id = uuid.uuid4().hex[:10]
        cd = JOBS_DIR / child_id
        cd.mkdir()
        shutil.copy2(str(d / protein_src), str(cd / protein_src))
        shutil.copy2(str(d / "receptor.pdbqt"), str(cd / "receptor.pdbqt"))
        child_meta = {
            "title": f"{parent_title} · {label}", "created": time.time(), "stage": "receptor_ready",
            "batch_parent_id": job_id, "batch_label": label, "ligand_smiles": smiles,
        }
        (cd / "meta.json").write_text(json.dumps(child_meta))
        new_job_state(child_id)
        children.append({"id": child_id, "label": label, "smiles": smiles, "status": "queued",
                          "formal_charge": None, "dock_affinity": None, "mmgbsa_dg": None, "error": None})

    with BATCH_LOCK:
        BATCH_STATE[job_id] = {"status": "idle", "mode": None, "children": children,
                                "cancel_requested": False, "created": time.time()}
    update_meta(job_id, batch_child_ids=[c["id"] for c in children])
    _batch_persist(job_id)
    return jsonify({"batch_parent": job_id, "children": children})


def _run_batch_child(job_id: str, d: Path, protein_src: str, child: dict, run_opts: dict):
    """Runs one ligand all the way through docking (and, in
    dock_and_mmgbsa mode, complex build -> short MD -> MM/GBSA) inside a
    Batch Screening run. Mutates `child` in place with results; every step
    reuses the exact same _*_sync() helpers the interactive UI buttons call,
    so a batch child's console log (visible by opening it as a normal job)
    looks identical to a manually-driven run."""
    mode = run_opts["mode"]
    try:
        job_running(job_id)
        child["status"] = "protonating" if run_opts.get("protonate") else "embedding ligand"
        smiles = child["smiles"]
        formal_charge = 0
        if run_opts.get("protonate"):
            try:
                smiles, formal_charge, note = _auto_protonate_smiles(
                    smiles, run_opts.get("ph_min", 6.4), run_opts.get("ph_max", 8.4))
                if note:
                    log_line(job_id, f"Auto-protonation note: {note}")
            except Exception as e:
                log_line(job_id, f"Auto-protonation failed ({e}) — using the input SMILES as-is.")

        ok, embedded_charge, err = _ligand_from_smiles_sync(job_id, d, smiles, formal_charge, seed=42)
        if not ok:
            raise RuntimeError(err or "ligand embedding failed")
        formal_charge = embedded_charge if embedded_charge is not None else formal_charge
        child["formal_charge"] = formal_charge

        child["status"] = "preparing ligand pdbqt"
        if not _ligand_prepare_pdbqt_sync(job_id, d):
            raise RuntimeError("obabel ligand -> pdbqt failed")

        child["status"] = "docking"
        ok, poses, best, err = _dock_run_sync(
            job_id, d, run_opts["center"], run_opts["size"],
            run_opts.get("exhaustiveness", 8), run_opts.get("n_poses", 9), run_opts.get("seed"))
        if not ok:
            raise RuntimeError(err or "docking failed")
        child["dock_affinity"] = best["affinity"]

        if mode == "dock_only":
            child["status"] = "done"
            job_finish(job_id, True)
            return

        child["status"] = "parameterizing ligand (GAFF2)"
        ok, err = _complex_ligand_params_sync(job_id, d, "best_pose.pdb", formal_charge)
        if not ok:
            raise RuntimeError(err or "ligand parameterization failed")

        child["status"] = "building complex"
        ok, err = _complex_build_sync(
            job_id, d, protein_src,
            run_opts.get("forcefield", "amber99sb-ildn"), run_opts.get("water_model", "tip3p"),
            run_opts.get("box_type", "dodecahedron"), run_opts.get("distance", 1.2),
            run_opts.get("water_box", "spc216.gro"), run_opts.get("conc", 0.15),
            run_opts.get("pname", "NA"), run_opts.get("nname", "CL"),
            run_opts.get("neutral", True), formal_charge)
        if not ok:
            raise RuntimeError(err or "complex build failed")

        _generate_mdp_sync(job_id, d, run_opts.get("mdp", {}))

        for stage in ("em", "nvt", "npt", "md"):
            child["status"] = f"MD: {stage}"
            ok, err = _run_md_stage_blocking_sync(job_id, d, stage, use_gpu=run_opts.get("gpu", False))
            if not ok:
                raise RuntimeError(err or f"MD stage {stage} failed")

        child["status"] = "MM/GBSA"
        ok, summary, files, err = _run_mmgbsa_sync(job_id, d, run_opts.get("mmgbsa", {}))
        if not ok:
            raise RuntimeError(err or "MM/GBSA failed")
        child["mmgbsa_dg"] = summary["delta_g_binding_kcal_mol"]

        child["status"] = "done"
        job_finish(job_id, True)
    except Exception as e:
        # A cancel/stop while this child had a subprocess in flight makes
        # its run_logged() call return a non-zero code, which surfaces here
        # as an exception too — don't overwrite the more accurate
        # "cancelled" status batch_cancel() already set for it.
        if child.get("status") != "cancelled":
            child["status"] = "error"
            child["error"] = str(e)
            log_line(job_id, f"\nBATCH CHILD FAILED: {e}")
            job_finish(job_id, False, str(e))


def _batch_get_state(job_id: str) -> dict | None:
    """In-memory BATCH_STATE if present, else loaded from batch_results.json
    on disk (and re-cached in memory) — so a batch created in one process
    lifetime is still runnable/cancellable/visible after a server restart,
    the same recovery already used by /batch/status and /batch/export.csv."""
    with BATCH_LOCK:
        state = BATCH_STATE.get(job_id)
        if state is not None:
            return state
    rp = _batch_results_path(job_path(job_id))
    if not rp.exists():
        return None
    try:
        loaded = json.loads(rp.read_text())
    except Exception:
        return None
    with BATCH_LOCK:
        BATCH_STATE[job_id] = loaded
        return BATCH_STATE[job_id]


@app.route("/api/jobs/<job_id>/batch/run", methods=["POST"])
def batch_run(job_id):
    state = _batch_get_state(job_id)
    if not state:
        return jsonify({"error": "No batch found for this job — call /batch/create first"}), 400
    if state["status"] == "running":
        return jsonify({"error": "This batch is already running"}), 400

    d = job_path(job_id)
    protein_src = pick_protein_source(d)
    if not protein_src:
        return jsonify({"error": "Parent job's prepared protein structure is missing"}), 400

    opts = request.get_json(force=True, silent=True) or {}
    mode = opts.get("mode", "dock_only")
    if mode not in ("dock_only", "dock_and_mmgbsa"):
        return jsonify({"error": "mode must be dock_only or dock_and_mmgbsa"}), 400
    max_concurrent = max(1, min(int(opts.get("max_concurrent", 2)), 8))

    # Resolve GPU once, up front, for the whole batch — same safety gate
    # (master switch + hardware detection) as a single interactive MD run,
    # so a batch of many ligands can't crash partway through on missing
    # GPU hardware. Also avoids re-querying nvidia-smi per child job.
    requested_gpu = bool(opts.get("gpu", False))
    use_gpu, gpu_warning = resolve_gpu_flag(requested_gpu)
    if gpu_warning:
        log_line(job_id, f"NOTE (batch): {gpu_warning}")

    run_opts = {
        "mode": mode,
        "center": opts.get("center", [0, 0, 0]), "size": opts.get("size", [20, 20, 20]),
        "exhaustiveness": int(opts.get("exhaustiveness", 8)), "n_poses": int(opts.get("n_poses", 9)),
        "seed": opts.get("seed"),
        "protonate": bool(opts.get("protonate", True)),
        "ph_min": float(opts.get("ph_min", 6.4)), "ph_max": float(opts.get("ph_max", 8.4)),
        "forcefield": opts.get("forcefield", "amber99sb-ildn"), "water_model": opts.get("water_model", "tip3p"),
        "box_type": opts.get("box_type", "dodecahedron"), "distance": float(opts.get("distance", 1.2)),
        "water_box": opts.get("water_box", "spc216.gro"), "conc": float(opts.get("conc", 0.15)),
        "pname": opts.get("pname", "NA"), "nname": opts.get("nname", "CL"),
        "neutral": opts.get("neutral", True), "gpu": use_gpu,
        "mdp": opts.get("mdp", {}), "mmgbsa": opts.get("mmgbsa", {}),
    }

    with BATCH_LOCK:
        state["status"] = "running"
        state["mode"] = mode
        state["cancel_requested"] = False
        children = state["children"]
    _batch_persist(job_id)

    def orchestrate():
        def run_one(child):
            with BATCH_LOCK:
                if BATCH_STATE.get(job_id, {}).get("cancel_requested"):
                    child["status"] = "cancelled"
                    return
            cd = job_path(child["id"])
            _run_batch_child(child["id"], cd, protein_src, child, run_opts)
            _batch_persist(job_id)

        with concurrent.futures.ThreadPoolExecutor(max_workers=max_concurrent) as pool:
            list(pool.map(run_one, children))

        with BATCH_LOCK:
            any_error = any(c["status"] == "error" for c in children)
            any_cancelled = any(c["status"] == "cancelled" for c in children)
            state["status"] = ("cancelled" if state.get("cancel_requested") and any_cancelled
                                else "error" if any_error else "done")
        _batch_persist(job_id)

    threading.Thread(target=orchestrate, daemon=True).start()
    return jsonify({"started": True, "mode": mode, "n_ligands": len(children), "max_concurrent": max_concurrent,
                     "gpu": use_gpu, "gpu_requested": requested_gpu, "gpu_warning": gpu_warning})


@app.route("/api/jobs/<job_id>/batch/cancel", methods=["POST"])
def batch_cancel(job_id):
    """Cancels a Batch Screening run: stops any not-yet-started children
    from starting, AND immediately kills whichever child(ren) are actively
    mid-subprocess right now (each ligand's docking/MD/MM/GBSA step), not
    just future ones — otherwise 'Cancel' would appear to hang until
    whatever's currently running happened to finish on its own."""
    state = _batch_get_state(job_id)
    if not state:
        return jsonify({"error": "No batch found for this job"}), 400
    with BATCH_LOCK:
        state["cancel_requested"] = True
        children = list(state.get("children", []))
    stopped_children = []
    for child in children:
        if child.get("status") in ("done", "error", "cancelled"):
            continue
        if _stop_proc_for_job(child["id"]):
            stopped_children.append(child["id"])
        child["status"] = "cancelled"
    return jsonify({"cancel_requested": True, "stopped_children": stopped_children})


def _batch_ranked(children: list[dict]) -> list[dict]:
    """Ranked view: MM/GBSA ΔG when available (the more trustworthy number),
    falling back to docking affinity — always most-favorable (most negative)
    first. Ligands that errored sort last."""
    def sort_key(c):
        if c.get("mmgbsa_dg") is not None:
            return (0, c["mmgbsa_dg"])
        if c.get("dock_affinity") is not None:
            return (1, c["dock_affinity"])
        return (2, 0)
    return sorted(children, key=sort_key)


@app.route("/api/jobs/<job_id>/batch/status", methods=["GET"])
def batch_status(job_id):
    state = _batch_get_state(job_id)
    if state is None:
        return jsonify({"error": "No batch found for this job"}), 404
    out = dict(state)
    out["ranked"] = _batch_ranked(state["children"])
    return jsonify(out)


@app.route("/api/jobs/<job_id>/batch/export.csv", methods=["GET"])
def batch_export_csv(job_id):
    state = _batch_get_state(job_id)
    if state is None:
        return jsonify({"error": "No batch found for this job"}), 404

    buf = io.StringIO()
    writer = csv.writer(buf)
    writer.writerow(["rank", "label", "smiles", "formal_charge", "dock_affinity_kcal_mol",
                      "mmgbsa_dg_kcal_mol", "status", "job_id", "error"])
    for i, c in enumerate(_batch_ranked(state["children"]), start=1):
        writer.writerow([i, c["label"], c["smiles"], c.get("formal_charge"), c.get("dock_affinity"),
                          c.get("mmgbsa_dg"), c["status"], c["id"], c.get("error") or ""])
    return Response(buf.getvalue(), mimetype="text/csv",
                     headers={"Content-Disposition": f'attachment; filename="batch_{job_id}_results.csv"'})


# --------------------------------------------------------------------------
if __name__ == "__main__":
    # Pick up an already-installed env on process start, so a plain backend
    # restart with deps_dir already populated (no /api/deps/ensure call at
    # all — e.g. running the app outside the notebook flow) still has
    # gmx/vina/antechamber runnable immediately, not just "on disk".
    try:
        _deps_activate_env()
    except Exception as e:
        log_error("deps", f"startup activation attempt failed: {e}\n{traceback.format_exc()}")

    # debug=False is deliberate: this process can be tunneled to a public
    # ngrok URL (see colab/MD_Studio_Colab.ipynb). Flask's debug mode exposes
    # an interactive debugger on error pages that allows arbitrary remote
    # code execution — never enable it on anything reachable from the internet.
    default_host = "0.0.0.0" if os.environ.get("COLAB_RELEASE_TAG") else "127.0.0.1"
    host = os.environ.get("MD_STUDIO_HOST", default_host)
    port = int(os.environ.get("MD_STUDIO_PORT", "5050"))
    app.run(host=host, port=port, debug=False, threaded=True)
