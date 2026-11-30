// ============================================================================
// MD Studio frontend — talks to the Flask backend that served this very page.
// Every button here triggers a REAL backend call (subprocess or Python API)
// on the backend host (PDBFixer / PDB2PQR / GROMACS / RDKit / Open Babel /
// AutoDock Vina / AmberTools / acpype / MDAnalysis). There is no simulated
// output — if a tool/package is missing, the backend returns a clear error.
//
// Works two ways:
//  - Local: open http://localhost:5050/ — frontend and API share an origin,
//    so relative "/api/..." paths just work.
//  - Colab: the notebook tunnels this same Flask app to a public URL
//    (ngrok or Colab's own port-forward). Since the tunnel serves this same
//    page, relative "/api/..." paths still resolve correctly through it —
//    no URL to paste in, no config needed.
// ============================================================================

const API = "/api";

// ---------------------------------------------------------------------------
// Client-side error capture — anything that happens purely in the browser
// (JS exceptions, unhandled promise rejections) gets forwarded to the
// backend so it lands in the same errors.log as backend/tool errors.
// See backend/app.py's /api/client-error and /api/errors/export.
// ---------------------------------------------------------------------------
function reportClientError(message, stack) {
  try {
    fetch(`${API}/client-error`, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        message: String(message || "").slice(0, 2000),
        stack: String(stack || "").slice(0, 4000),
        url: window.location.href,
        job_id: (typeof state !== "undefined" && state.currentJobId) || null,
      }),
    }).catch(() => {}); // never let error reporting itself throw
  } catch (e) { /* swallow — this must never break the app */ }
}
window.addEventListener("error", (e) => {
  reportClientError(e.message, e.error && e.error.stack);
});
window.addEventListener("unhandledrejection", (e) => {
  const reason = e.reason;
  reportClientError(
    "Unhandled promise rejection: " + (reason && reason.message ? reason.message : reason),
    reason && reason.stack
  );
});

async function exportErrorLog() {
  try {
    const res = await fetch(`${API}/errors/export`);
    if (!res.ok) {
      const data = await res.json().catch(() => ({}));
      alert(data.error || "No error log available yet.");
      return;
    }
    const blob = await res.blob();
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = "md_studio_errors.log";
    document.body.appendChild(a);
    a.click();
    a.remove();
    URL.revokeObjectURL(url);
  } catch (e) {
    alert("Could not download error log: " + e.message);
  }
}

let state = {
  jobs: [],
  jobFiles: [],
  currentJobId: null,
  activeTab: "ligand",
  pollTimer: null,
  analysisPollTimer: null,
  gridBox: { center: [0, 0, 0], size: [20, 20, 20], visible: false, shapes: [] },
  primaryModelRef: null,
  overlayModelRef: null,
  frameCount: 0,
  currentFrame: 0,
  framePlaying: false,
  frameTimer: null,
  sampleFrameCount: 20,
  batchPollTimer: null,
  batchLigands: [], // parsed preview list, before /batch/create is called
  pocketDetectRunning: false,
  pocketSites: [], // last-loaded ranked/classified fpocket results
  pocketSiteShapes: {}, // pocket_number -> {shapes:[sphere refs, fallback only], modelRef, surfid}, for toggling
  pocketSiteVisible: {}, // pocket_number -> bool
  lastShownAnalysisErrorKey: null, // dedupe key so an analysis failure only pops the panel once
  gpuAvailable: false, // live hardware detection (nvidia-smi), refreshed by loadGpuStatus()
  gpuEnabled: false,   // software master switch (Settings / notebook toggle)
  activeSite: null,       // {center:[x,y,z], radius, source} resolved from the backend, or null
  activeSiteShapes: [],   // 3Dmol shape refs for the active-site sphere overlay
  activeSiteSaveTimer: null, // debounce handle for persisting manual grid-box edits as the active site
};

let viewer = null;

// ---------------------------------------------------------------------------
// GUIDANCE NOTES — precise "what to do" text shown when the (!) icon is clicked.
// Keys match the `gid` passed to gnote(...) at each call site below.
// ---------------------------------------------------------------------------
const GUIDANCE = {
  "prep-fix": "1. Set Target pH to the pH you plan to simulate/dock at (7.0 is standard).\n2. Check \"Keep waters\" only if you want crystallographic waters kept — leave it unchecked to strip them (recommended unless you specifically need a structural water).\n3. Click \"Run PDBFixer\".\n4. When it finishes, use the diff row below to compare the uploaded structure against fixed.pdb before moving on.",
  "prep-protonate": "1. Confirm the pH matches what you set in step 1 (Fix Structure) — a mismatch gives inconsistent protonation states.\n2. Pick the force field family PROPKA3 should assign protonation states for (AMBER unless you have a specific reason to pick CHARMM/PARSE).\n3. Click \"Run PDB2PQR / PROPKA3\".\n4. Do not skip this before Topology if you need correct His/Glu/Asp protonation — pdb2gmx will otherwise use its own defaults.",
  "prep-topology": "1. Pick the protein force field. This choice must stay consistent with the force field used later in Complex Prep if you're on the docking track.\n2. Pick a water model that matches the water box you'll solvate with.\n3. Click \"Run gmx pdb2gmx\". If this fails on a nonstandard residue, go back to step 1 (Fix Structure) and re-check hetero-atom handling.",
  "prep-box": "1. Dodecahedron is the most efficient (least wasted water) — use it unless you have a reason for cubic/octahedron/triclinic.\n2. Edge distance is the minimum protein-to-box-edge gap in nm; 1.0–1.2 nm is typical so periodic images never see each other.\n3. Click \"Run gmx editconf\".",
  "prep-solvate": "1. No parameters to set — this fills the box defined in the previous step with the water model chosen during Topology.\n2. Click \"Run gmx solvate\", then check the console log for the reported number of water molecules added.",
  "prep-ions": "1. Leave NA/CL unless your system needs a different ion pair.\n2. Set the physiological concentration (0.15 M is standard).\n3. Keep \"Neutralize system charge\" checked unless you deliberately want a net-charged system.\n4. Click \"Run gmx genion\" — this is the last System Prep step. Afterward, use \"View Prepped System\" below to inspect the solvated/ionized structure before touching MD Run.",
  "ligand-smiles": "1. Paste a valid SMILES string for your ligand.\n2. Set Net charge to the ligand's actual formal charge at your target pH — get this right, or downstream AM1-BCC charges will be wrong.\n3. Embed seed only matters if you want a reproducible conformer; leave at 42 otherwise.\n4. Click \"Generate Ligand from SMILES\".",
  "ligand-enumerate": "1. Recommended before docking anything with an amine, carboxylic acid, or heterocycle near neutral pH.\n2. Set a pH range around your simulation pH (default 6.4–8.4 covers most physiological cases).\n3. Click \"Enumerate States\", then review the resulting table and click \"Use this\" on the micro-state you want — this sets the net charge used later, so don't skip picking one if the list appears.",
  "ligand-upload": "1. Use this instead of step 1 if you already have a ligand structure file (.pdb/.mol/.mol2/.sdf) rather than a SMILES string.\n2. Click \"Upload Ligand\" — non-PDB formats are auto-converted with Open Babel.",
  "ligand-pdbqt": "1. Run this only after you have a ligand.pdb from either step 1 or step 3.\n2. Click \"Convert ligand.pdb → ligand.pdbqt\" — Vina requires the PDBQT format with Gasteiger charges, this step is mandatory before Docking.",
  "ligand-pocket": "Two ways to set the docking box center — pick ONE:\n\nAUTO — Upload the cocrystallized/reference ligand file, then click \"Center on Reference\". This reads the reference ligand's coordinates and auto-fills Center X/Y/Z for you.\n\nAUTO (alternative) — type pocket-lining residue numbers and click \"Center on Residues\" — this auto-fills the center from those residues' CA centroid.\n\nMANUAL — type Center X/Y/Z and Size X/Y/Z directly into the number fields; the yellow box updates live in the viewer as you type.\n\nEither way, finish by confirming the box looks right in the viewer before moving to the Docking tab.",
  "dock-receptor": "1. Requires a fixed/protonated receptor from System Prep — run Fix Structure (and ideally Protonate) first.\n2. Click \"Prepare Receptor\" — this converts the protein into a rigid PDBQT with Gasteiger charges.",
  "dock-run": "1. Confirm the grid box hint above is not warning you it's unset — if it is, go back to Ligand & Pocket and define it first.\n2. Exhaustiveness 8 is Vina's default (higher = more thorough, slower). Num. poses is how many binding modes Vina returns.\n3. Click \"Run Vina Docking\". The best (lowest-affinity) pose is auto-selected for you afterward — no manual picking needed.",
  "dock-results": "1. After docking finishes, review the pose table — the auto-selected best pose is the one with the most negative affinity.\n2. Click \"Load Best Pose in Viewer\" to see the docked ligand overlaid on the receptor BEFORE running any System Prep on the complex or moving to Complex Prep.\n3. If the pose looks wrong (outside the pocket, clashing), go back and re-check the grid box in Ligand & Pocket rather than proceeding.",
  "complex-params": "1. Confirm Ligand net charge matches what you set/selected in the Ligand & Pocket tab.\n2. Click \"Run antechamber + parmchk2\" — this assigns GAFF2 atom types and AM1-BCC partial charges to the auto-selected best pose. Vina's own charges are not usable for MD, so this step is mandatory before Build Complex.",
  "complex-build": "1. Keep the protein force field consistent with what you used in System Prep → Topology.\n2. Defaults (dodecahedron box, 1.2 nm padding, TIP3P/spc216.gro water, 0.15 M NaCl, neutralized) are sensible for most cases — change only if you have a specific reason.\n3. Click \"Build Complex\" — this runs pdb2gmx + acpype + merge + solvate + ionize in one step.\n4. Afterward, use \"View Prepped Complex\" below to inspect the solvated complex before moving to MD Run.",
  "md-mdp": "1. 300 K / 1.0 bar are standard physiological conditions — change only for a specific study design.\n2. Stage lengths: EM in steps, NVT/NPT equilibration in ps, production in ns — enter values the way you'd think about them; they're converted to GROMACS steps automatically.\n3. Click \"Generate .mdp Files\" before running any stage below — every stage needs its .mdp file to exist first.",
  "md-run": "Run these four buttons IN ORDER — each stage needs the previous stage's output as its starting point:\n1. Energy Minimization — removes steric clashes.\n2. NVT Equilibration — stabilizes temperature.\n3. NPT Equilibration — stabilizes pressure/density.\n4. Production MD — the actual data-generating run.\nCheck \"Use GPU\" before Production if you have a GPU available — it only takes effect if a GPU is actually detected AND the 'Enable GPU' master switch is on; otherwise it automatically runs on CPU instead of failing.",
  "md-control": "1. Select which stage you want to control from the dropdown (usually Production).\n2. Pause finishes the current step cleanly and writes a checkpoint — safe to walk away.\n3. Kill sends SIGKILL immediately — everything written before that point (incl. the last checkpoint) is kept.\n4. Resume restarts from the last checkpoint. Restart from scratch deletes all output for that stage and starts over — it asks for confirmation because it's destructive.",
  "md-estimate": "1. Run this before committing to a long Production run, especially if you're unsure about GPU vs CPU performance.\n2. Click \"Estimate Time\" — it runs a short real benchmark and extrapolates a wall-clock ETA from GROMACS's own measured ns/day.",
  "analysis-generic": "1. Requires a finished Production MD run (md.tpr + md.xtc) — check the MD Run tab first if this errors.\n2. Click the Run button for this specific analysis; results (plot + stats) render inline below the button.\n3. These are independent — run only the analyses you need, in any order.",
  "analysis-mmgbsa": "1. Only applies to the docked-complex track (needs a LIG residue in the topology) with completed Production MD.\n2. GB is faster and usually sufficient; use PB only if you specifically need Poisson-Boltzmann electrostatics.\n3. Frame range/interval controls cost vs precision — start/end/interval of 1/-1/1 uses the whole trajectory.\n4. Click \"Run MM/GBSA\" — this can take several minutes; watch the console below for live progress.",
  "batch-list": "1. Prep the receptor (System Prep) and define the docking box (Ligand & Pocket) once, before opening this tab.\n2. Paste `label,SMILES` lines (or just SMILES) or upload a .sdf/.smi/.csv/.txt file.\n3. Click \"Preview Ligand List\" to validate every SMILES before any job is created — fix typos here, not 20 minutes into a run.",
  "batch-run": "1. Pick a mode: \"Docking only\" is a fast affinity-ranked pre-filter; \"Docking + short MD + MM/GBSA\" is the real (expensive) binding-energy ranking.\n2. Set \"max concurrent ligands\" to roughly your CPU core count (or lower if using one shared GPU).\n3. Click \"Create Batch & Start\", then watch results poll live in the table below; export to CSV any time, even mid-run.",
  "newjob-modal": "1. Give the job a short, identifiable title (e.g. PDB ID + what it's for) — this is how you'll find it later in the job list.\n2. Upload the starting structure as a plain .pdb file (not .pdbqt/.cif/.mol2) — this becomes input.pdb for every later step.\n3. \"Save location\" is optional — leave it blank to use the default save directory (Settings), or paste a folder path to create this job's folder there instead (a subfolder named after the job is created inside it).\n4. Click \"Create & Upload\", then use System Prep (protein-only) or Ligand & Pocket (docking) as your next tab, depending on which track you're running.",
  "settings-modal": "1. \"Default save directory\" is where every job's files live — set this once, before creating jobs, to avoid moving folders later.\n2. Leave \"Checkpoint directory\" and \"MD output directory\" blank unless you specifically need MD results copied outside the job folder (e.g. a shared Drive path on Colab).\n3. Click \"Save\" to apply immediately — no restart needed. Use \"Reset to defaults\" if unsure.\n4. Tool installation (GROMACS, RDKit, Vina, etc.) is on the separate Dependencies page, not here.",
  "openproject-modal": "1. Option A (Open Folder) points MD Studio at a job folder that's already sitting on disk — nothing is copied, files stay exactly where they are, and you can start working immediately.\n2. Option B (Import Job File) restores a project from a .mdstudiojob file made with File \u2192 Save Job File — every file and all job info comes back exactly as it was when saved. Leave \"Extract into\" blank to restore under the default save directory, or paste a folder path to restore it there.\n3. Either way, the project appears in the job list on the left and picks up right where you stopped.",
  "split-compare": "1. Click \"\\u2b0c Split Compare\" in the viewer toolbar to switch from the single viewer to two side-by-side 3D panes.\\n2. With split mode on, every step's Before/After diff-row button loads that file into its matching pane (left = before, right = after) instead of swapping the single viewer.\\n3. Rotate/zoom/pan in either pane \\u2014 the camera is mirrored to the other pane automatically so you're always comparing the same angle.\\n4. Click \"\\u2b0c Split Compare\" again to go back to the single main viewer.",
};

function gnote(gid, title) {
  const text = GUIDANCE[gid] || "No guidance note written for this step yet.";
  byId("gnote-title").textContent = title || "Guidance";
  byId("gnote-body").textContent = text;
  openModal("modal-gnote");
}

// Renders a "!" icon that opens the guidance modal for `gid` when clicked.
function gnoteIcon(gid) {
  return `<span class="gnote-btn" title="Guidance notes" onclick="event.stopPropagation();gnote('${gid}', this.closest('.step-card')?.querySelector('h4')?.textContent?.trim() || 'Guidance')">!</span>`;
}

// ---------------------------------------------------------------------------
// NEXT-STEP GUIDANCE BANNER — tells the user exactly what to do next, and
// flags the Docking-track / Protein-only-track fork explicitly where it occurs.
// ---------------------------------------------------------------------------
const NEXT_STEP = {
  ligand: { label: "Next — choice point", body: "This tab only matters if you're docking a ligand.", fork: "<b>Docking track</b> (have a ligand): finish steps 1–5 above (ligand prepared as PDBQT, grid box defined), then go to <b>System Prep</b> to clean up the receptor before docking.<br><b>Protein-only track</b> (no ligand — e.g. plain protein MD): skip this entire tab and go directly to <b>System Prep</b> now.", goTab: "prep", goLabel: "Go to System Prep →" },
  prep: { label: "Next — choice point", body: "System Prep is shared by both tracks. Once Fix → Protonate are done:", fork: "<b>Docking track</b> (have a ligand to dock): continue to <b>Topology</b> here only if running the protein-only track directly — otherwise go straight to the <b>Docking</b> tab now that the receptor is fixed/protonated.<br><b>Protein-only track</b> (no ligand): keep going down this tab in order — Topology → Box → Solvate → Ions — then go to <b>MD Run</b>.", goTab: "dock", goLabel: "Go to Docking (docked-complex track) →" },
  dock: { label: "Next", body: "After Vina finishes and you've reviewed/loaded the best pose in the viewer, continue to <b>Complex Prep</b> to parameterize the ligand and build the solvated complex.", goTab: "complex", goLabel: "Go to Complex Prep →" },
  complex: { label: "Next", body: "Once Build Complex has produced topol.top + solvated_ions.gro (use \"View Prepped Complex\" above to confirm), continue to <b>MD Run</b>.", goTab: "md", goLabel: "Go to MD Run →" },
  md: { label: "Next", body: "After Production MD finishes (or once you have enough frames to analyze), continue to <b>Analysis</b>.", goTab: "analysis", goLabel: "Go to Analysis →" },
  analysis: { label: "Done", body: "This is the last step of the pipeline. Re-run any analysis above as needed, or use <b>Batch</b> to screen additional ligands against this same prepared receptor/box.", goTab: "batch", goLabel: "Go to Batch Screening →" },
  batch: { label: "Info", body: "Batch Screening reuses this job's already-prepared receptor and docking box — no next tab required. Open any child job from the results table to see its own full pipeline." },
};

function nextStepBannerHTML(tabKey) {
  const n = NEXT_STEP[tabKey];
  if (!n) return "";
  let html = `<div class="next-step-banner"><div class="ns-label">${n.label}</div>${n.body}`;
  if (n.fork) html += `<div class="ns-fork">${n.fork}</div>`;
  if (n.goTab) html += `<div><button class="ns-go" onclick="selectTab('${n.goTab}')">${n.goLabel}</button></div>`;
  html += `</div>`;
  return html;
}

// ---------------------------------------------------------------------------
// BEFORE / AFTER diff-compare control — swaps the viewer between the file
// that existed going into a step and the file that step produced.
// ---------------------------------------------------------------------------
function diffRowHTML(stepId, beforeFile, afterFile, label) {
  return `<div class="diff-row" id="diff-${stepId}">
    <span class="dlabel">${label || "Compare"}:</span>
    <button onclick="loadDiffSide('${stepId}','${beforeFile}','before',this)">Before</button>
    <button onclick="loadDiffSide('${stepId}','${afterFile}','after',this)">After</button>
    <span class="dstate" id="diff-state-${stepId}"></span>
  </div>`;
}

async function loadDiffSide(stepId, filename, side, btnEl) {
  if (!state.currentJobId) { alert("Select or create a job first."); return; }
  const row = byId(`diff-${stepId}`);
  if (row) row.querySelectorAll("button").forEach((b) => b.classList.remove("active"));
  if (btnEl) btnEl.classList.add("active");

  // Split-pane compare mode: send this file to its own pane (before/after)
  // instead of swapping the single main viewer, so both structures are
  // visible simultaneously with synced camera control.
  if (splitActive) {
    await loadSplitPane(side, filename);
    const st = byId(`diff-state-${stepId}`);
    if (st) st.textContent = `split view: ${side} = ${filename}`;
    return;
  }

  const primarySel = byId("viewer-file-select");
  if (primarySel && [...primarySel.options].some((o) => o.value === filename)) {
    primarySel.value = filename;
    await loadCurrentIntoViewer();
    const st = byId(`diff-state-${stepId}`);
    if (st) st.textContent = `showing: ${filename} (${side})`;
  } else {
    await refreshFiles();
    const stillThere = primarySel && [...primarySel.options].some((o) => o.value === filename);
    if (stillThere) {
      primarySel.value = filename;
      await loadCurrentIntoViewer();
      const st = byId(`diff-state-${stepId}`);
      if (st) st.textContent = `showing: ${filename} (${side})`;
    } else {
      const st = byId(`diff-state-${stepId}`);
      if (st) st.textContent = `${filename} not produced yet — run this step first.`;
    }
  }
}

// ---------------------------------------------------------------------------
// SPLIT-PANE 3D COMPARE — two independent 3Dmol.js viewer instances shown
// side-by-side, with camera movements mirrored from one to the other so
// rotate/zoom/pan on either pane moves both in lockstep. Diff-row Before/After
// buttons feed structures into these panes when split mode is active; the
// single main viewer is used otherwise (unchanged behavior).
// ---------------------------------------------------------------------------
let splitActive = false;
let splitViewerBefore = null;
let splitViewerAfter = null;
let splitSyncing = false; // re-entrancy guard so mirrored moves don't ping-pong
state.splitJobFilesCache = null;

function toggleSplitView() {
  splitActive = !splitActive;
  const wrap = byId("split-view");
  const btn = byId("split-toggle-btn");
  wrap.classList.toggle("active", splitActive);
  btn.classList.toggle("active", splitActive);
  if (splitActive) {
    if (!splitViewerBefore) initSplitViewers();
    // Seed both panes from whatever diff files are known for the most
    // recently used diff row, else leave empty until a Before/After click.
    setTimeout(() => { splitViewerBefore.resize(); splitViewerAfter.resize(); }, 120);
  }
}

function initSplitViewers() {
  splitViewerBefore = $3Dmol.createViewer(byId("split-canvas-before"), { backgroundColor: "#0e0f11" });
  splitViewerAfter = $3Dmol.createViewer(byId("split-canvas-after"), { backgroundColor: "#0e0f11" });
  wireSplitCameraSync(splitViewerBefore, splitViewerAfter);
  wireSplitCameraSync(splitViewerAfter, splitViewerBefore);
}

// Mirrors camera state (view matrix) from `source` viewer onto `target`
// viewer whenever the source's canvas is dragged/scrolled. 3Dmol exposes
// getView()/setView() as a plain array snapshot of the camera, which is the
// supported way to copy camera state between two independent instances.
function wireSplitCameraSync(source, target) {
  const canvas = source.container ? (source.container.querySelector ? source.container.querySelector("canvas") : null) : null;
  const el = canvas || source.container || null;
  const sync = () => {
    if (splitSyncing) return;
    splitSyncing = true;
    try {
      const v = source.getView();
      target.setView(v);
      target.render();
    } catch (e) { /* viewer not ready yet */ }
    splitSyncing = false;
  };
  // 3Dmol re-renders on every mouse move/wheel step during interaction, so
  // hooking each pane's own container events is sufficient and avoids
  // patching library internals.
  const container = source.container || byId(source === splitViewerBefore ? "split-canvas-before" : "split-canvas-after");
  if (container) {
    ["mousemove", "mouseup", "wheel", "touchmove", "touchend"].forEach((evt) => {
      container.addEventListener(evt, sync, { passive: true });
    });
  }
}

async function loadSplitPane(side, filename) {
  if (!state.currentJobId || !filename) return;
  if (!splitViewerBefore) initSplitViewers();
  const v = side === "before" ? splitViewerBefore : splitViewerAfter;
  const labelEl = byId(`split-label-${side}`);
  try {
    const res = await fetch(`${API}/jobs/${state.currentJobId}/file/${filename}`);
    if (!res.ok) { if (labelEl) labelEl.textContent = `${side.toUpperCase()}: ${filename} not produced yet`; return; }
    const text = await res.text();
    const format = filename.endsWith(".gro") ? "gro" : "pdb";
    v.clear();
    const model = v.addModel(text, format);
    v.setStyle({}, { cartoon: { color: "spectrum" }, stick: { colorscheme: "whiteCarbon", radius: 0.12 } });
    v.addStyle({ resn: "LIG" }, { stick: { colorscheme: "magentaCarbon", radius: 0.25 } });
    v.zoomTo();
    v.render();
    if (labelEl) labelEl.textContent = `${side.toUpperCase()}: ${filename}`;
  } catch (e) {
    if (labelEl) labelEl.textContent = `${side.toUpperCase()}: error loading ${filename}`;
  }
}

// "Zoom to Fit" toolbar/menu action. zoomTo() returns undefined (not the
// viewer), so the previous `viewer && viewer.zoomTo() && viewer.render()`
// short-circuited after zoomTo() and never actually called render() — the
// camera math ran but the canvas never redrew until some unrelated action
// forced a render. Doing it as two statements fixes that.
function zoomToFit() {
  if (!viewer) return;
  viewer.zoomTo();
  viewer.render();
}

function byId(id) { return document.getElementById(id); }
function escapeHtml(s) {
  const d = document.createElement("div");
  d.textContent = s == null ? "" : String(s);
  return d.innerHTML;
}

// ---------------------------------------------------------------------------
// Menu bar (File / Edit / Workspace / Scripts / View / Window / Help)
// ---------------------------------------------------------------------------
function toggleMenu(wrapId) {
  const wrap = byId(wrapId);
  const wasOpen = wrap.classList.contains("open");
  closeMenus();
  if (!wasOpen) wrap.classList.add("open");
}
function closeMenus() {
  document.querySelectorAll(".menu-wrap.open").forEach((w) => w.classList.remove("open"));
}
document.addEventListener("click", (e) => {
  if (!e.target.closest(".menu-wrap")) closeMenus();
});

function togglePanel(id) {
  byId(id).classList.toggle("collapsed");
  if (viewer) setTimeout(() => { viewer.resize(); viewer.render(); }, 160);
}
function resetLayout() {
  byId("left-panel").classList.remove("collapsed");
  byId("console-wrap").classList.remove("collapsed");
  if (viewer) setTimeout(() => { viewer.resize(); viewer.render(); }, 160);
}

async function showReadme() {
  byId("modal-info-title").textContent = "MD Studio — Pipeline Guide";
  byId("modal-info-body").textContent = "Loading…";
  openModal("modal-info");
  try {
    const res = await fetch(`${API}/readme`);
    byId("modal-info-body").textContent = await res.text();
  } catch (e) {
    byId("modal-info-body").textContent = "Could not load README from backend: " + e.message;
  }
}
function showAbout() {
  byId("modal-info-title").textContent = "About MD Studio";
  byId("modal-info-body").textContent =
`MD Studio — a Maestro-styled front end for GROMACS, AutoDock Vina, and AmberTools.

Every button in this UI triggers a real backend call — PDBFixer, PDB2PQR, gmx,
RDKit, Open Babel, vina, antechamber/parmchk2, acpype, or gmx_MMPBSA — running on whatever
machine backend/app.py is running on (your own Linux box or a Colab VM).
Nothing here fakes output. All MD simulation runs through GROMACS (gmx mdrun)
— there is a single MD engine in this app, used for both the docked complex
and the protein-only track.

Pipeline stages (right-hand tabs):
  1. Ligand & Pocket   — RDKit ligand embedding + docking grid/box definition
  2. System Prep       — PDBFixer -> PDB2PQR (used before docking, and by the
                          protein-only track)
  3. Docking           — Open Babel receptor prep + AutoDock Vina; the
                          best-scoring (lowest-affinity) pose is auto-selected
                          — no manual pose picking
  4. Complex Prep      — antechamber/parmchk2 (GAFF2 ligand params) + acpype
                          (AMBER -> GROMACS topology) + gmx pdb2gmx, merged into
                          one complex, then editconf/solvate/genion
  5. MD Run (GROMACS)  — staged em/nvt/npt/md via gmx grompp + mdrun, with
                          pause/resume/kill and GPU/CPU time estimates
  6. Analysis          — MDAnalysis: RMSD, RMSF, Rg, contacts, H-bonds, thermo,
                          an interactive trajectory frame scrubber, and MM/GBSA
                          binding free energy (with per-residue decomposition)
                          via gmx_MMPBSA

Use Scripts -> "View Pipeline Guide" for the full README, including install
instructions for every required tool.`;
  openModal("modal-info");
}

// ---------------------------------------------------------------------------
// Backend connectivity check
// ---------------------------------------------------------------------------
async function checkBackend() {
  const el = byId("backend-status");
  try {
    const res = await fetch(`${API}/jobs`);
    if (res.ok) {
      el.textContent = "backend: connected";
      el.style.color = "var(--ok)";
    } else {
      throw new Error("bad status");
    }
  } catch (e) {
    el.textContent = "backend: not reachable — is app.py still running (locally or in Colab)?";
    el.style.color = "var(--err)";
  }
}

// ---------------------------------------------------------------------------
// Job list (Workspace Navigator / Entry List)
// ---------------------------------------------------------------------------
async function fetchJobs() {
  try {
    const res = await fetch(`${API}/jobs`);
    state.jobs = await res.json();
  } catch (e) {
    state.jobs = [];
  }
  renderJobList();
}

function renderJobList() {
  const list = byId("job-list");
  list.innerHTML = "";
  // Batch child jobs (one per ligand, can be dozens/hundreds) are hidden
  // from this list to keep it usable — reach them via the ranked results
  // table's "open job" link in the Batch tab instead.
  const visibleJobs = state.jobs.filter((j) => !j.batch_parent_id);
  const hiddenCount = state.jobs.length - visibleJobs.length;
  if (visibleJobs.length === 0) {
    list.innerHTML = `<div style="padding:10px;color:var(--text-dim);font-size:11.5px;">
      No jobs yet. Click "＋ New Job" above.</div>`;
    return;
  }
  visibleJobs.forEach((job) => {
    const row = document.createElement("div");
    row.className = "job-row" + (job.id === state.currentJobId ? " active" : "");
    row.innerHTML = `<span class="jtitle">${escapeHtml(job.title || "Untitled")}</span>
      <span class="stage-tag">${escapeHtml(job.stage || "new")}</span>`;
    row.onclick = () => selectJob(job.id);
    list.appendChild(row);
  });
  if (hiddenCount > 0) {
    const note = document.createElement("div");
    note.style.cssText = "padding:6px 10px;color:var(--text-dim);font-size:10.5px;";
    note.textContent = `+ ${hiddenCount} batch child job(s) hidden — open them from a batch's Results table.`;
    list.appendChild(note);
  }
}

async function selectJob(jobId) {
  state.currentJobId = jobId;
  renderJobList();
  byId("console-job-name").textContent = state.jobs.find((j) => j.id === jobId)?.title || jobId;
  hideFrameSlider();
  resetViewerStateForJobSwitch();
  resetMdProgressBar();
  renderStagePanel();
  await refreshFiles();
  await refreshActiveSite();
  startPolling();
}

// ---------------------------------------------------------------------------
// New job modal
// ---------------------------------------------------------------------------
function openModal(id) { byId(id).classList.add("show"); }
function closeModal(id) { byId(id).classList.remove("show"); }

// ---------------------------------------------------------------------------
// Settings modal: jobs_dir / checkpoint_dir (dependency management lives on
// its own page — see /dependencies — since it's a different kind of task
// from running simulations)
// ---------------------------------------------------------------------------
async function openSettings() {
  openModal("modal-settings");
  byId("settings-save-msg").textContent = "";
  try {
    const res = await fetch(`${API}/settings`);
    const data = await res.json();
    byId("settings-jobs-dir").value = data.jobs_dir || "";
    byId("settings-checkpoint-dir").value = data.checkpoint_dir || "";
    byId("settings-md-output-dir").value = data.md_output_dir || "";
  } catch (e) {
    byId("settings-save-msg").textContent = "Could not load current settings: " + e.message;
  }
}

async function saveSettings() {
  const msg = byId("settings-save-msg");
  msg.textContent = "Saving…";
  try {
    const res = await fetch(`${API}/settings`, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        jobs_dir: byId("settings-jobs-dir").value.trim(),
        checkpoint_dir: byId("settings-checkpoint-dir").value.trim(),
        md_output_dir: byId("settings-md-output-dir").value.trim(),
      }),
    });
    const data = await res.json();
    if (data.error) {
      msg.textContent = "Error: " + data.error;
      return;
    }
    msg.textContent = "Saved. " + (data.note || "");
    await fetchJobs();
    renderJobList();
  } catch (e) {
    msg.textContent = "Could not reach backend: " + e.message;
  }
}

async function resetSettingsToDefaults() {
  if (!confirm("Reset jobs/checkpoint directories to their built-in defaults?")) return;
  try {
    const res = await fetch(`${API}/settings/reset`, { method: "POST" });
    const data = await res.json();
    byId("settings-jobs-dir").value = data.jobs_dir || "";
    byId("settings-checkpoint-dir").value = data.checkpoint_dir || "";
    byId("settings-md-output-dir").value = data.md_output_dir || "";
    byId("settings-save-msg").textContent = "Reset to defaults and saved.";
    await fetchJobs();
    renderJobList();
  } catch (e) {
    byId("settings-save-msg").textContent = "Could not reach backend: " + e.message;
  }
}

async function createJob() {
  const title = byId("new-job-title").value || "Untitled";
  const fileInput = byId("new-job-file");
  const file = fileInput.files[0];
  const location = byId("new-job-location").value.trim();

  const res = await fetch(`${API}/jobs`, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ title, location }),
  });
  const job = await res.json();
  if (job.error) { alert("Could not create job: " + job.error); return; }

  if (file) {
    const fd = new FormData();
    fd.append("file", file);
    await fetch(`${API}/jobs/${job.id}/upload`, { method: "POST", body: fd });
  }

  closeModal("modal-newjob");
  byId("new-job-title").value = "";
  fileInput.value = "";
  byId("new-job-location").value = "";
  await fetchJobs();
  selectJob(job.id);
}

async function downloadCurrentJob() {
  if (!state.currentJobId) { alert("Select or create a job first."); return; }
  window.open(`${API}/jobs/${state.currentJobId}/download`, "_blank");
}

// ---------------------------------------------------------------------------
// Job Files — portable save/open of a whole project (files + info) so a
// session can be picked up later exactly where it left off.
// ---------------------------------------------------------------------------
async function saveCurrentJobFile() {
  if (!state.currentJobId) { alert("Select or create a job first."); return; }
  window.open(`${API}/jobs/${state.currentJobId}/export`, "_blank");
}

async function openProjectByPath() {
  const path = byId("open-project-path").value.trim();
  const msg = byId("open-project-msg");
  if (!path) { msg.textContent = "Enter a folder path first."; return; }
  msg.textContent = "Opening…";
  try {
    const res = await fetch(`${API}/jobs/open_path`, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ path }),
    });
    const job = await res.json();
    if (job.error) { msg.textContent = "Error: " + job.error; return; }
    msg.textContent = `Opened "${job.title || job.id}".`;
    await fetchJobs();
    selectJob(job.id);
    closeModal("modal-openproject");
    byId("open-project-path").value = "";
  } catch (e) {
    msg.textContent = "Could not reach backend: " + e.message;
  }
}

async function importJobFile() {
  const fileInput = byId("import-job-file");
  const file = fileInput.files[0];
  const location = byId("import-job-location").value.trim();
  const msg = byId("open-project-msg");
  if (!file) { msg.textContent = "Choose a .mdstudiojob file first."; return; }
  msg.textContent = "Importing…";
  try {
    const fd = new FormData();
    fd.append("file", file);
    if (location) fd.append("location", location);
    const res = await fetch(`${API}/jobs/import`, { method: "POST", body: fd });
    const job = await res.json();
    if (job.error) { msg.textContent = "Error: " + job.error; return; }
    msg.textContent = `Imported "${job.title || job.id}".`;
    await fetchJobs();
    selectJob(job.id);
    closeModal("modal-openproject");
    fileInput.value = "";
    byId("import-job-location").value = "";
  } catch (e) {
    msg.textContent = "Could not reach backend: " + e.message;
  }
}

async function forgetCurrentJob() {
  if (!state.currentJobId) { alert("Select or create a job first."); return; }
  const job = state.jobs.find((j) => j.id === state.currentJobId);
  if (!confirm(`Close project "${job?.title || state.currentJobId}"? This only removes it from `
    + `MD Studio's list — its files stay on disk and you can reopen it later with Open Project.`)) return;
  const res = await fetch(`${API}/jobs/${state.currentJobId}/forget`, { method: "POST" });
  const data = await res.json();
  if (data.error) { alert(data.error); return; }
  state.currentJobId = null;
  resetViewer();
  hideFrameSlider();
  await fetchJobs();
  renderStagePanel();
  byId("console-job-name").textContent = "no job";
  byId("hierarchy").innerHTML = `<div class="hierarchy-empty">Select a job to see its structures here.</div>`;
}

async function deleteCurrentJob() {
  if (!state.currentJobId) { alert("Select or create a job first."); return; }
  const job = state.jobs.find((j) => j.id === state.currentJobId);
  if (!confirm(`Delete job "${job?.title || state.currentJobId}" and ALL its files? This cannot be undone.`)) return;
  await fetch(`${API}/jobs/${state.currentJobId}`, { method: "DELETE" });
  state.currentJobId = null;
  resetViewer();
  hideFrameSlider();
  await fetchJobs();
  renderStagePanel();
  byId("console-job-name").textContent = "no job";
  byId("hierarchy").innerHTML = `<div class="hierarchy-empty">Select a job to see its structures here.</div>`;
}

// ---------------------------------------------------------------------------
// Tabs (Ligand & Pocket / System Prep / Docking / Complex Prep / MD Run / Analysis)
// ---------------------------------------------------------------------------
function selectTab(tab) {
  state.activeTab = tab;
  document.querySelectorAll(".stage-tab").forEach((el) => {
    el.classList.toggle("active", el.dataset.tab === tab);
  });
  renderStagePanel();
  if (tab === "dock" && state.currentJobId) loadDockingPoses();
  if (tab === "analysis" && state.currentJobId) startAnalysisPolling();
  else if (state.analysisPollTimer) { clearInterval(state.analysisPollTimer); state.analysisPollTimer = null; }
  if (tab === "batch" && state.currentJobId) startBatchPolling();
  else if (state.batchPollTimer) { clearInterval(state.batchPollTimer); state.batchPollTimer = null; }
  pollLog(); // re-evaluate generic Stop/Restart/progress bar visibility immediately (don't wait for next tick)
}

function currentJobMeta() {
  return state.jobs.find((j) => j.id === state.currentJobId) || {};
}

function renderStagePanel() {
  const el = byId("stage-content");
  if (!state.currentJobId) {
    el.innerHTML = `<div style="color:var(--text-dim);font-size:12px;padding:10px;">
      Select or create a job to configure the pipeline.</div>`;
    return;
  }
  const renderers = {
    prep: prepPanelHTML,
    ligand: ligandPanelHTML,
    dock: dockPanelHTML,
    md: mdPanelHTML,
    complex: complexPanelHTML,
    analysis: analysisPanelHTML,
    batch: batchPanelHTML,
  };
  el.innerHTML = (renderers[state.activeTab] || ligandPanelHTML)() + nextStepBannerHTML(state.activeTab);
  if (state.activeTab === "dock") loadDockingPoses();
  if (state.activeTab === "md") loadGpuStatus();
  if (state.activeTab === "analysis") { fetchAnalysisStatusOnce(); }
  if (state.activeTab === "batch") { fetchBatchStatusOnce(); loadGpuStatus(); }
  if (state.activeTab === "ligand") { loadLigandVariants(); }
}

// ---------------------------------------------------------------------------
// STAGE 1: System Prep panel (GROMACS track) — unchanged functionality
// ---------------------------------------------------------------------------
function prepPanelHTML() {
  return `
  <div class="phase-banner">System Prep — shared by both tracks. Fork after Protonate: docking track jumps to the Docking tab; protein-only track continues Topology → Box → Solvate → Ions.</div>
  <div class="step-card">
    <h4><span class="htitle"><span class="num">1</span>Fix Structure (PDBFixer)${gnoteIcon("prep-fix")}</span></h4>
    <div class="hint">Adds missing heavy atoms/residues, replaces nonstandard residues, optionally strips heterogens. Equivalent to Maestro's Protein Preparation Wizard "fill in" step.</div>
    <div class="field-row">
      <div class="field-group"><label>Target pH</label><input type="number" id="fix-ph" value="7.0" step="0.1"></div>
      <div class="field-group"><label><input type="checkbox" id="fix-keepwater"> Keep waters</label></div>
    </div>
    <button class="run-btn" onclick="runFix()">Run PDBFixer</button>
    ${diffRowHTML("fix", "input.pdb", "fixed.pdb", "Uploaded vs fixed")}
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">2</span>Protonation (PDB2PQR + PROPKA3)${gnoteIcon("prep-protonate")}</span></h4>
    <div class="hint">Predicts per-residue pKa and assigns protonation states at the chosen pH. Equivalent to Maestro's ProtAssign / H-bond optimization.</div>
    <div class="field-row">
      <div class="field-group"><label>pH</label><input type="number" id="prot-ph" value="7.0" step="0.1"></div>
      <div class="field-group"><label>Force field</label>
        <select id="prot-ff"><option>AMBER</option><option>CHARMM</option><option>PARSE</option></select>
      </div>
    </div>
    <button class="run-btn" onclick="runProtonate()">Run PDB2PQR / PROPKA3</button>
    ${diffRowHTML("protonate", "fixed.pdb", "protonated.pdb", "Fixed vs protonated")}
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">3</span>Topology (gmx pdb2gmx)${gnoteIcon("prep-topology")}</span></h4>
    <div class="hint">Maps residues onto a chosen force field and generates the GROMACS topology. Protein-only track only — the docking track skips this tab and continues in Docking →.</div>
    <div class="field-row">
      <div class="field-group"><label>Force field</label>
        <select id="topo-ff">
          <option value="amber99sb-ildn">AMBER99SB-ILDN</option>
          <option value="charmm36-jul2022">CHARMM36m</option>
          <option value="oplsaa">OPLS-AA/M</option>
        </select>
      </div>
      <div class="field-group"><label>Water model</label>
        <select id="topo-water"><option value="tip3p">TIP3P</option><option value="tip4p">TIP4P</option><option value="spce">SPC/E</option></select>
      </div>
    </div>
    <button class="run-btn" onclick="runTopology()">Run gmx pdb2gmx</button>
    ${diffRowHTML("topology", "protonated.pdb", "processed.gro", "Protonated vs topology-assigned")}
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">4</span>Box (gmx editconf)${gnoteIcon("prep-box")}</span></h4>
    <div class="hint">Defines the periodic simulation box / solvation buffer around the protein.</div>
    <div class="field-row">
      <div class="field-group"><label>Box type</label>
        <select id="box-type"><option value="dodecahedron">Dodecahedron</option><option value="cubic">Cubic</option><option value="octahedron">Octahedron</option><option value="triclinic">Triclinic</option></select>
      </div>
      <div class="field-group"><label>Edge distance (nm)</label><input type="number" id="box-dist" value="1.0" step="0.1"></div>
    </div>
    <button class="run-btn" onclick="runBox()">Run gmx editconf</button>
    ${diffRowHTML("box", "processed.gro", "boxed.gro", "Before box vs boxed (watch for box edges)")}
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">5</span>Solvate (gmx solvate)${gnoteIcon("prep-solvate")}</span></h4>
    <div class="hint">Fills the box with a pre-equilibrated water model matching the topology's water choice.</div>
    <button class="run-btn" onclick="runSolvate()">Run gmx solvate</button>
    ${diffRowHTML("solvate", "boxed.gro", "solvated.gro", "Boxed vs solvated (water fill)")}
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">6</span>Ions (gmx genion)${gnoteIcon("prep-ions")}</span></h4>
    <div class="field-row">
      <div class="field-group"><label>+ ion</label><input type="text" id="ion-pname" value="NA"></div>
      <div class="field-group"><label>− ion</label><input type="text" id="ion-nname" value="CL"></div>
      <div class="field-group"><label>Conc (M)</label><input type="number" id="ion-conc" value="0.15" step="0.01"></div>
    </div>
    <div class="field-group"><label><input type="checkbox" id="ion-neutral" checked> Neutralize system charge</label></div>
    <button class="run-btn" onclick="runIons()">Run gmx genion</button>
    ${diffRowHTML("ions", "solvated.gro", "solvated_ions.gro", "Solvated vs ionized (final prepped system)")}
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">7</span>View Prepped System</span></h4>
    <div class="hint">Load the fully solvated, ionized system in the viewer to inspect it before starting MD Run — the last check before committing to a simulation.</div>
    <button class="run-btn secondary" onclick="viewPreppedSystem()">View Prepped System</button>
  </div>
  `;
}

async function viewPreppedSystem() {
  if (!state.currentJobId) { alert("Select or create a job first."); return; }
  await refreshFiles();
  const primarySel = byId("viewer-file-select");
  const candidates = ["solvated_ions.gro", "ions.gro", "solvated.gro", "boxed.gro"];
  const match = candidates.find((c) => primarySel && [...primarySel.options].some((o) => o.value === c));
  if (match) {
    primarySel.value = match;
    await loadCurrentIntoViewer();
  } else {
    appendConsoleLine("Prepped system file not found yet — run Ions (or Solvate/Box) first.", true);
  }
}

async function runFix() {
  await postJSON(`/jobs/${state.currentJobId}/prep/fix`, {
    ph: parseFloat(byId("fix-ph").value),
    keep_water: byId("fix-keepwater").checked,
    add_hydrogens: true,
  });
}
async function runProtonate() {
  await postJSON(`/jobs/${state.currentJobId}/prep/protonate`, {
    ph: parseFloat(byId("prot-ph").value),
    forcefield: byId("prot-ff").value,
  });
}
async function runTopology() {
  await postJSON(`/jobs/${state.currentJobId}/prep/topology`, {
    forcefield: byId("topo-ff").value,
    water_model: byId("topo-water").value,
  });
}
async function runBox() {
  await postJSON(`/jobs/${state.currentJobId}/prep/box`, {
    box_type: byId("box-type").value,
    distance: parseFloat(byId("box-dist").value),
  });
}
async function runSolvate() {
  await postJSON(`/jobs/${state.currentJobId}/prep/solvate`, {});
}
async function runIons() {
  await postJSON(`/jobs/${state.currentJobId}/prep/ions`, {
    pname: byId("ion-pname").value,
    nname: byId("ion-nname").value,
    conc: parseFloat(byId("ion-conc").value),
    neutral: byId("ion-neutral").checked,
  });
}

// ---------------------------------------------------------------------------
// STAGE 2: Ligand & Pocket panel (RDKit + Open Babel + docking grid box)
// ---------------------------------------------------------------------------
function ligandPanelHTML() {
  const [cx, cy, cz] = state.gridBox.center;
  const [sx, sy, sz] = state.gridBox.size;
  const meta = currentJobMeta();
  const autoAlign = !!meta.active_site_auto_align;
  return `
  <div class="phase-banner">Start here · Prepare the ligand and docking pocket, then continue to the Docking tab (Phase 1)</div>
  <div class="step-card">
    <h4><span class="htitle"><span class="num">1</span>Ligand from SMILES (RDKit)${gnoteIcon("ligand-smiles")}</span></h4>
    <div class="hint">Parses SMILES, adds explicit hydrogens, embeds a 3D conformer (ETKDG), and does a quick MMFF minimization. Double-check the protonation state / net charge at your target pH — RDKit will not do this for you.</div>
    <div class="field-group"><label>SMILES</label><textarea id="lig-smiles" rows="2" placeholder="e.g. CC1=C(C=C(C=C1)NC(=O)C2=CC=C(C=C2)CN3CCN(CC3)C)NC4=NC=CC(=N4)C5=CN=CC=C5">CC1=C(C=C(C=C1)NC(=O)C2=CC=C(C=C2)CN3CCN(CC3)C)NC4=NC=CC(=N4)C5=CN=CC=C5</textarea></div>
    <div class="field-row">
      <div class="field-group"><label>Net charge</label><input type="number" id="lig-netcharge" value="0"></div>
      <div class="field-group"><label>Embed seed</label><input type="number" id="lig-seed" value="42"></div>
    </div>
    <button class="run-btn" onclick="runLigandSmiles()">Generate Ligand from SMILES</button>
    ${diffRowHTML("ligsmiles", "", "ligand.pdb", "View generated ligand")}
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">2</span>Enumerate Protonation/Tautomer States (recommended)${gnoteIcon("ligand-enumerate")}</span></h4>
    <div class="hint">RDKit tautomer enumeration + dimorphite-dl protonation-state enumeration across a pH range. The wrong micro-state here silently gives the wrong net charge to antechamber/AM1-BCC later, with no error anywhere — worth a look before docking, especially for anything with an amine, carboxylic acid, or heterocycle near neutral pH.</div>
    <div class="field-row">
      <div class="field-group"><label>pH min</label><input type="number" id="enum-ph-min" value="6.4" step="0.1"></div>
      <div class="field-group"><label>pH max</label><input type="number" id="enum-ph-max" value="8.4" step="0.1"></div>
      <div class="field-group"><label>Max variants</label><input type="number" id="enum-max-variants" value="16" step="1"></div>
    </div>
    <div class="field-group"><label><input type="checkbox" id="enum-tautomers" checked> Also enumerate tautomers (RDKit)</label></div>
    <button class="run-btn secondary" onclick="runLigandEnumerate()">Enumerate States</button>
    <div id="ligand-variants-panel" style="margin-top:10px;"></div>
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">3</span>Or Upload a Ligand File${gnoteIcon("ligand-upload")}</span></h4>
    <div class="hint">Accepts .pdb / .mol / .mol2 / .sdf. Non-PDB formats are converted with Open Babel.</div>
    <div class="field-group"><input type="file" id="lig-upload-file" accept=".pdb,.mol,.mol2,.sdf"></div>
    <button class="run-btn secondary" onclick="runLigandUpload()">Upload Ligand</button>
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">4</span>Prepare for Docking${gnoteIcon("ligand-pdbqt")}</span></h4>
    <div class="hint">Open Babel: adds Gasteiger partial charges and writes ligand.pdbqt with rotatable bonds flexible for Vina.</div>
    <button class="run-btn" onclick="runLigandPdbqt()">Convert ligand.pdb → ligand.pdbqt</button>
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">5</span>Define the Binding Pocket / Docking Grid${gnoteIcon("ligand-pocket")}</span></h4>
    <div class="hint">Center the search box on a reference (cocrystallized) ligand, on pocket-lining residue numbers, or type coordinates directly. The box renders live in the viewer as you edit it.</div>

    <div class="field-group">
      <label>Cocrystallized ligand found in your uploaded PDB <span class="mode-pill auto">Auto</span></label>
      <button class="run-btn secondary" onclick="detectCocrystallizedLigands()">🔍 Detect cocrystallized ligand(s) in input.pdb</button>
      <div id="cocrystal-candidates" class="hint" style="margin-top:6px;"></div>
    </div>
    <div class="field-group">
      <label>Active / allosteric site finder (fpocket) <span class="mode-pill auto">Auto</span></label>
      <div class="hint">Scans the whole prepared structure for candidate binding pockets, ranks them by druggability, and labels the one nearest your selected/uploaded reference ligand as the likely active site — everything else as a candidate allosteric site. This is a geometric heuristic, not a confirmed classification.</div>
      <div class="field-group"><label>Known catalytic residue numbers (optional, comma/space separated) <span class="mode-pill manual">Manual</span></label><input type="text" id="pocket-catalytic-residues" placeholder="e.g. 45 102 145"></div>
      <div class="hint" style="margin:2px 0 8px;">If provided, this overrides the reference-ligand distance as the orthosteric signal — proximity to the actual catalytic residues is a stronger basis than a crystallized ligand's pose. Leave blank to fall back to reference-ligand distance.</div>
      <button class="run-btn secondary" onclick="runPocketDetect()">🧪 Detect binding pockets (fpocket)</button>
      <div id="pocket-detect-results" class="hint" style="margin-top:6px;"></div>
    </div>
    <div class="field-group"><label>...or upload a separate reference ligand PDB <span class="mode-pill auto">Auto</span></label><input type="file" id="ref-ligand-file" accept=".pdb,.mol,.mol2,.sdf"></div>
    <div class="btn-row" style="margin-bottom:4px;">
      <button class="run-btn secondary" onclick="uploadReferenceLigand()">Upload Reference</button>
      <button class="run-btn secondary" onclick="usePocketCenterFromReference()">Auto: Center on Reference (cocrystallized ligand)</button>
    </div>
    <div class="hint" style="margin:2px 0 10px;">Uploading the cocrystallized ligand and clicking "Center on Reference" auto-fills Center X/Y/Z below from its coordinates — no manual entry needed.</div>

    <div class="field-group"><label>Pocket residue numbers (comma/space separated) <span class="mode-pill auto">Auto</span></label><input type="text" id="pocket-residues" placeholder="e.g. 45 46 78 102 145"></div>
    <button class="run-btn secondary" style="margin-bottom:10px;" onclick="usePocketCenterFromResidues()">Auto: Center on Residues (CA centroid)</button>

    <div class="hint" style="margin:2px 0 6px;"><span class="mode-pill manual">Manual</span> Or type coordinates directly — overrides either auto option above:</div>
    <div class="field-row3">
      <div class="field-group"><label>Center X (Å)</label><input type="number" id="dock-center-x" value="${cx}" step="0.1" oninput="updateGridBoxFromInputs()"></div>
      <div class="field-group"><label>Center Y (Å)</label><input type="number" id="dock-center-y" value="${cy}" step="0.1" oninput="updateGridBoxFromInputs()"></div>
      <div class="field-group"><label>Center Z (Å)</label><input type="number" id="dock-center-z" value="${cz}" step="0.1" oninput="updateGridBoxFromInputs()"></div>
    </div>
    <div class="field-row3">
      <div class="field-group"><label>Size X (Å)</label><input type="number" id="dock-size-x" value="${sx}" step="1" oninput="updateGridBoxFromInputs()"></div>
      <div class="field-group"><label>Size Y (Å)</label><input type="number" id="dock-size-y" value="${sy}" step="1" oninput="updateGridBoxFromInputs()"></div>
      <div class="field-group"><label>Size Z (Å)</label><input type="number" id="dock-size-z" value="${sz}" step="1" oninput="updateGridBoxFromInputs()"></div>
    </div>
    <div class="field-group"><label><input type="checkbox" id="lig-gridbox-visible" ${state.gridBox.visible ? "checked" : ""} onchange="syncGridBoxToggle(this.checked)"> Show grid box in viewer (live)</label></div>
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">6</span>Active Site — Ligand Placement Check${gnoteIcon("analysis-generic")}</span></h4>
    <div class="hint">Shown as a green sphere in the viewer, set automatically whenever you center the box above (or type coordinates manually). Any ligand pose — docked or not — is automatically checked against it before parameterization and right after docking. By default this only reports whether it's outside — it does NOT move anything on its own, since a rigid translation can push an otherwise-good pose into a steric clash. Enable auto-align below if you want it corrected automatically, or use the button to check/align on demand at any time (which always aligns, since that's an explicit choice).</div>
    <div id="active-site-readout" class="hint" style="margin-bottom:8px;">${state.activeSite ? `active site (green): center (${state.activeSite.center[0].toFixed(1)}, ${state.activeSite.center[1].toFixed(1)}, ${state.activeSite.center[2].toFixed(1)}) Å · radius ${state.activeSite.radius.toFixed(1)} Å · source: ${escapeHtml(state.activeSite.source)}` : "No active site defined yet — center the box above on a reference ligand or pocket residues."}</div>
    <div class="field-group"><label><input type="checkbox" id="active-site-auto-align" ${autoAlign ? "checked" : ""} onchange="setActiveSiteAutoAlign(this.checked)"> Automatically realign poses found outside the active site (off = report only)</label></div>
    <button class="run-btn secondary" onclick="checkLigandActiveSitePosition()">Check / Align Ligand to Active Site</button>
    <div id="active-site-check-result" style="margin-top:8px;"></div>
  </div>
  `;
}

async function runLigandSmiles() {
  await postJSON(`/jobs/${state.currentJobId}/ligand/smiles`, {
    smiles: byId("lig-smiles").value.trim(),
    net_charge: parseInt(byId("lig-netcharge").value || "0", 10),
    seed: parseInt(byId("lig-seed").value || "42", 10),
  });
}

async function runLigandUpload() {
  if (!state.currentJobId) { alert("Select or create a job first."); return; }
  const f = byId("lig-upload-file").files[0];
  if (!f) { alert("Choose a ligand file first."); return; }
  const fd = new FormData();
  fd.append("file", f);
  await fetch(`${API}/jobs/${state.currentJobId}/ligand/upload`, { method: "POST", body: fd });
  startPolling();
}

async function runLigandPdbqt() {
  await postJSON(`/jobs/${state.currentJobId}/ligand/prepare_pdbqt`, {});
}

async function runLigandEnumerate() {
  await postJSON(`/jobs/${state.currentJobId}/ligand/enumerate`, {
    smiles: byId("lig-smiles").value.trim(),
    ph_min: parseFloat(byId("enum-ph-min").value || "6.4"),
    ph_max: parseFloat(byId("enum-ph-max").value || "8.4"),
    enumerate_tautomers: byId("enum-tautomers").checked,
    max_variants: parseInt(byId("enum-max-variants").value || "16", 10),
  });
}

async function loadLigandVariants() {
  const panel = byId("ligand-variants-panel");
  if (!panel || !state.currentJobId) return;
  try {
    const res = await fetch(`${API}/jobs/${state.currentJobId}/ligand/variants`);
    const data = await res.json();
    const variants = data.variants || [];
    if (variants.length === 0) { panel.innerHTML = ""; return; }
    const selectedId = currentJobMeta().ligand_variant_id;
    panel.innerHTML = `
      <div class="hint" style="margin-bottom:6px;">${variants.length} micro-state(s) at pH ${data.ph_min}–${data.ph_max}. Pick one to use as ligand.pdb:</div>
      <table class="mini-table">
        <thead><tr><th></th><th>#</th><th>Charge</th><th>SMILES</th><th></th></tr></thead>
        <tbody>
          ${variants.map((v) => `
            <tr style="${v.id === selectedId ? "background:var(--bg-2);" : ""}">
              <td>${v.id === selectedId ? "✓" : ""}</td>
              <td>${v.id}</td>
              <td>${v.formal_charge > 0 ? "+" + v.formal_charge : v.formal_charge}</td>
              <td style="font-family:monospace;font-size:10.5px;word-break:break-all;">${escapeHtml(v.smiles)}</td>
              <td><button class="run-btn secondary" style="padding:3px 8px;" onclick="selectLigandVariant(${v.id})">Use this</button></td>
            </tr>`).join("")}
        </tbody>
      </table>`;
  } catch (e) {
    panel.innerHTML = "";
  }
}

async function selectLigandVariant(variantId) {
  const data = await postJSON(`/jobs/${state.currentJobId}/ligand/select_variant`, { variant_id: variantId });
  if (data && data.selected) {
    await fetchJobs();
    renderJobList();
    await loadLigandVariants();
    await refreshFiles();
  }
}

async function detectCocrystallizedLigands() {
  if (!state.currentJobId) { alert("Select or create a job first."); return; }
  const panel = byId("cocrystal-candidates");
  panel.innerHTML = "Scanning input.pdb...";
  try {
    const res = await fetch(`${API}/jobs/${state.currentJobId}/pdb/heteroatoms`);
    const data = await res.json();
    if (data.error) { panel.innerHTML = ""; appendConsoleLine("ERROR: " + data.error, true); return; }
    if (!data.candidates || data.candidates.length === 0) {
      panel.innerHTML = "No cocrystallized ligand found (only water/ions/buffer molecules, or none at all). Upload a reference ligand file instead.";
      return;
    }
    panel.innerHTML =
      "Click one to select it as the active site — this auto-fills the grid box center:<br>" +
      data.candidates.map((c) => `
        <button class="run-btn secondary" style="margin:4px 4px 0 0;"
          onclick="selectCocrystallizedLigand('${escapeHtml(c.resn)}','${escapeHtml(c.chain)}',${c.resseq})">
          ${escapeHtml(c.resn)} ${escapeHtml(c.chain)}${c.resseq} (${c.n_atoms} atoms)
        </button>`).join("");
  } catch (e) {
    panel.innerHTML = "";
    appendConsoleLine("ERROR: " + e.message, true);
  }
}

async function selectCocrystallizedLigand(resn, chain, resseq) {
  if (!state.currentJobId) return;
  try {
    const res = await fetch(`${API}/jobs/${state.currentJobId}/pocket/select_cocrystallized`, {
      method: "POST", headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ resn, chain, resseq }),
    });
    const data = await res.json();
    if (data.error) { appendConsoleLine("ERROR: " + data.error, true); return; }
    appendConsoleLine(`Selected cocrystallized ligand ${resn} ${chain}${resseq} (${data.n_atoms} atoms) as reference_ligand.pdb`);
    await refreshFiles();
    // Same auto-fill path the manual reference-upload button uses — grid
    // box center + size are computed and drawn immediately, no extra click.
    await usePocketCenterFromReference();
  } catch (e) {
    appendConsoleLine("ERROR: " + e.message, true);
  }
}

// ---------------------------------------------------------------------------
// Pocket detection (fpocket): run, render ranked/classified list, toggle
// per-pocket overlays in the 3Dmol viewer. Mirrors the shape-tracking
// pattern used by redrawGridBoxIfVisible()/state.gridBox.shapes, but keyed
// per-pocket-number since each site is independently toggleable.
// ---------------------------------------------------------------------------

async function runPocketDetect() {
  if (!state.currentJobId) { alert("Select or create a job first."); return; }
  const panel = byId("pocket-detect-results");
  if (panel) panel.innerHTML = "Running fpocket — this can take a minute on larger structures...";
  state.pocketDetectRunning = true;
  await postJSON(`/jobs/${state.currentJobId}/pocket/detect`, {});
}

async function loadPocketDetectResults() {
  const panel = byId("pocket-detect-results");
  if (!panel || !state.currentJobId) return;
  try {
    const catResidues = (byId("pocket-catalytic-residues")?.value || "").trim();
    let url = `${API}/jobs/${state.currentJobId}/pocket/detect/results`;
    if (catResidues) url += `?catalytic_residues=${encodeURIComponent(catResidues)}`;
    const res = await fetch(url);
    const data = await res.json();
    if (data.error) { panel.innerHTML = ""; appendConsoleLine("ERROR: " + data.error, true); return; }
    clearPocketSiteOverlays();
    state.pocketSites = data.pockets || [];
    state.pocketSiteVisible = {};
    renderPocketSiteList(data);
  } catch (e) {
    appendConsoleLine("ERROR: " + e.message, true);
  }
}

function renderPocketSiteList(data) {
  const panel = byId("pocket-detect-results");
  if (!panel) return;
  if (!data.pockets || data.pockets.length === 0) {
    panel.innerHTML = "No pockets found.";
    return;
  }
  const rows = data.pockets.map((p) => {
    const cls = p.classification === "orthosteric" ? "orthosteric (active site)" : p.classification;
    const drug = p.druggability_score != null ? p.druggability_score.toFixed(2) : "n/a";
    const vol = p.volume != null ? p.volume.toFixed(0) + " \u00c5\u00b3" : "n/a";
    return `
      <div class="field-group" style="border-left:3px solid ${p.classification === "orthosteric" ? "#e6a817" : "#6aa3e6"}; padding-left:8px; margin-bottom:6px;">
        <label>
          <input type="checkbox" onchange="togglePocketSite(${p.pocket_number}, this.checked)">
          Pocket ${p.pocket_number} — ${cls} — druggability ${drug}, volume ${vol}
        </label>
        <button class="run-btn secondary" style="padding:2px 8px; margin-left:6px;" onclick="useDetectedPocketAsActiveSite(${p.pocket_number})">Use as Active Site</button>
      </div>`;
  }).join("");
  panel.innerHTML =
    `<div class="hint">${escapeHtml(data.classification_note || "")}</div>` + rows;
}

async function togglePocketSite(pocketNumber, checked) {
  state.pocketSiteVisible[pocketNumber] = checked;
  if (!viewer) return;
  if (checked) {
    await addPocketSiteOverlay(pocketNumber);
  } else {
    removePocketSiteOverlay(pocketNumber);
    viewer.render();
  }
}

// Renders a real cavity mesh for a pocket, not just a marker sphere at its
// centroid. pocket{N}_atm.pdb (from fpocket's results) contains the actual
// receptor atoms lining that cavity — not synthetic pseudo-points — so a
// VDW addSurface over just those atoms traces the true pocket wall shape,
// with correct per-element radii since they're real C/N/O/S protein atoms.
// The pocket's atoms are loaded as their own hidden 3Dmol model (separate
// from the main structure) so the surface can be scoped to only them.
async function addPocketSiteOverlay(pocketNumber) {
  const site = state.pocketSites.find((p) => p.pocket_number === pocketNumber);
  if (!site || !state.currentJobId) return;
  removePocketSiteOverlay(pocketNumber); // clear any stale overlay before re-adding
  const color = site.classification === "orthosteric" ? "orange" : "skyBlue";

  if (site.atom_file) {
    try {
      const res = await fetch(`${API}/jobs/${state.currentJobId}/file/${site.atom_file}`);
      if (!res.ok) throw new Error(`file fetch failed (${res.status})`);
      const text = await res.text();
      const modelRef = viewer.addModel(text, "pdb");
      // No visible atoms/sticks for this helper model — only the surface
      // mesh derived from it should be visible.
      viewer.setStyle({ model: modelRef }, {});
      const surfid = viewer.addSurface(
        $3Dmol.SurfaceType.VDW,
        { opacity: 0.55, color },
        { model: modelRef },
      );
      state.pocketSiteShapes[pocketNumber] = { shapes: [], modelRef, surfid };
      viewer.render();
      return;
    } catch (e) {
      appendConsoleLine(`Pocket ${pocketNumber}: couldn't build cavity mesh (${e.message}) — falling back to a marker sphere.`, true);
    }
  }

  // Fallback: no atom_file, or the mesh fetch/render failed — still show
  // something rather than nothing.
  const shape = viewer.addSphere({
    center: { x: site.centroid[0], y: site.centroid[1], z: site.centroid[2] },
    radius: 3.5,
    color,
    opacity: 0.45,
  });
  state.pocketSiteShapes[pocketNumber] = { shapes: [shape], modelRef: null, surfid: null };
  viewer.render();
}

function removePocketSiteOverlay(pocketNumber) {
  const entry = state.pocketSiteShapes[pocketNumber];
  if (!entry) return;
  if (viewer) {
    (entry.shapes || []).forEach((s) => { try { viewer.removeShape(s); } catch (e) {} });
    if (entry.surfid != null) { try { viewer.removeSurface(entry.surfid); } catch (e) {} }
    if (entry.modelRef != null) { try { viewer.removeModel(entry.modelRef); } catch (e) {} }
  }
  delete state.pocketSiteShapes[pocketNumber];
}

function clearPocketSiteOverlays() {
  Object.keys(state.pocketSiteShapes).forEach((num) => removePocketSiteOverlay(Number(num)));
  if (viewer) viewer.render();
}

// viewer.removeAllSurfaces() (called from applyViewerStyle, e.g. whenever
// the main structure is reloaded) wipes out pocket cavity meshes too, since
// they're real 3Dmol surfaces now rather than independent sphere shapes.
// Called after every applyViewerStyle() so any pockets the user had toggled
// on come back instead of silently vanishing on reload/restyle.
function redrawPocketSiteOverlaysIfVisible() {
  if (!viewer) return;
  Object.entries(state.pocketSiteVisible).forEach(([num, visible]) => {
    if (visible) addPocketSiteOverlay(Number(num));
  });
}

async function uploadReferenceLigand() {
  if (!state.currentJobId) { alert("Select or create a job first."); return; }
  const f = byId("ref-ligand-file").files[0];
  if (!f) { alert("Choose a reference ligand file first."); return; }
  const fd = new FormData();
  fd.append("file", f);
  try {
    const res = await fetch(`${API}/jobs/${state.currentJobId}/pocket/reference_upload`, { method: "POST", body: fd });
    const data = await res.json();
    if (data.error) { appendConsoleLine("ERROR: " + data.error, true); return; }
    appendConsoleLine("Uploaded reference ligand: " + data.saved);
    await refreshFiles();
    // Auto-fill the grid box center immediately from the uploaded cocrystallized
    // ligand / pocket reference — no extra click required.
    await usePocketCenterFromReference();
  } catch (e) {
    appendConsoleLine("ERROR: " + e.message, true);
  }
}

async function usePocketCenterFromReference() {
  await fetchPocketCenter({ mode: "reference_ligand" });
}
async function usePocketCenterFromResidues() {
  const raw = byId("pocket-residues").value || "";
  const residues = raw.split(/[\s,]+/).map((s) => s.trim()).filter((s) => s !== "");
  if (residues.length === 0) { alert("Enter at least one residue number."); return; }
  await fetchPocketCenter({ mode: "residues", residues });
}

async function fetchPocketCenter(body) {
  if (!state.currentJobId) { alert("Select or create a job first."); return; }
  try {
    const res = await fetch(`${API}/jobs/${state.currentJobId}/pocket/center`, {
      method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body),
    });
    const data = await res.json();
    if (data.error) { appendConsoleLine("ERROR: " + data.error, true); return; }
    const [cx, cy, cz] = data.center;
    byId("dock-center-x").value = cx.toFixed(2);
    byId("dock-center-y").value = cy.toFixed(2);
    byId("dock-center-z").value = cz.toFixed(2);
    appendConsoleLine(`Pocket center computed from ${data.n_atoms} atom(s): (${cx.toFixed(2)}, ${cy.toFixed(2)}, ${cz.toFixed(2)})`);
    // false: /pocket/center already saved a geometry-derived active site
    // server-side — don't let the debounced "manual" save below overwrite
    // it with a cruder one derived from the search-box size.
    updateGridBoxFromInputs(false);
    if (!state.gridBox.visible) syncGridBoxToggle(true);
    await refreshActiveSite();
  } catch (e) {
    appendConsoleLine("ERROR: " + e.message, true);
  }
}

// ---------------------------------------------------------------------------
// Real-time docking grid box (drawn in the 3Dmol viewer as you type)
// ---------------------------------------------------------------------------
function updateGridBoxFromInputs(persistAsActiveSite = true) {
  const cx = parseFloat(byId("dock-center-x")?.value) || 0;
  const cy = parseFloat(byId("dock-center-y")?.value) || 0;
  const cz = parseFloat(byId("dock-center-z")?.value) || 0;
  const sx = parseFloat(byId("dock-size-x")?.value) || 20;
  const sy = parseFloat(byId("dock-size-y")?.value) || 20;
  const sz = parseFloat(byId("dock-size-z")?.value) || 20;
  state.gridBox.center = [cx, cy, cz];
  state.gridBox.size = [sx, sy, sz];
  if (!state.gridBox.visible) {
    syncGridBoxToggle(true);
  } else {
    redrawGridBoxIfVisible();
  }
  // Typing coordinates directly (the "Manual" path) is also a legitimate
  // way to define the active site — persist it (debounced) so the ligand
  // placement check has something to check against even without ever
  // clicking "Center on Reference/Residues". Skipped when the caller
  // already saved a better, geometry-derived active site itself (see
  // fetchPocketCenter above).
  if (persistAsActiveSite) saveManualActiveSite();
}

function syncGridBoxToggle(checked) {
  state.gridBox.visible = checked;
  const t = byId("toolbar-gridbox-toggle"); if (t) t.checked = checked;
  const v = byId("viewer-gridbox-check"); if (v) v.checked = checked;
  const l = byId("lig-gridbox-visible"); if (l) l.checked = checked;
  redrawGridBoxIfVisible();
}
function toggleGridBox() { syncGridBoxToggle(!state.gridBox.visible); }

function redrawGridBoxIfVisible() {
  if (!viewer) return;
  (state.gridBox.shapes || []).forEach((s) => { try { viewer.removeShape(s); } catch (e) {} });
  state.gridBox.shapes = [];
  if (state.gridBox.visible) {
    const [cx, cy, cz] = state.gridBox.center;
    const [sx, sy, sz] = state.gridBox.size;
    const center = { x: cx, y: cy, z: cz };
    const dims = { w: sx, h: sy, d: sz };
    state.gridBox.shapes.push(viewer.addBox({ center, dimensions: dims, color: "yellow", wireframe: true, linewidth: 2 }));
    state.gridBox.shapes.push(viewer.addBox({ center, dimensions: dims, color: "yellow", opacity: 0.12 }));
  }
  viewer.render();
  updateGridBoxReadout();
}

function updateGridBoxReadout() {
  const el = byId("grid-box-readout");
  if (!el) return;
  if (!state.gridBox.visible) { el.textContent = ""; return; }
  const [cx, cy, cz] = state.gridBox.center;
  const [sx, sy, sz] = state.gridBox.size;
  el.textContent = `grid: center (${cx.toFixed(1)}, ${cy.toFixed(1)}, ${cz.toFixed(1)}) Å · size ${sx}×${sy}×${sz} Å`;
  const dockEl = byId("dock-grid-readout");
  if (dockEl) dockEl.textContent = el.textContent;
}

// ---------------------------------------------------------------------------
// Active site: sphere overlay in the viewer + on-demand ligand position
// check/alignment. The sphere is drawn distinctly from the (yellow) Vina
// search-box overlay above — it represents the true active site, which may
// or may not match the box currently searched.
// ---------------------------------------------------------------------------

async function refreshActiveSite() {
  if (!state.currentJobId) return;
  try {
    const res = await fetch(`${API}/jobs/${state.currentJobId}/pocket/active_site`);
    const data = await res.json();
    state.activeSite = data.active_site || null;
  } catch (e) {
    state.activeSite = null;
  }
  drawActiveSiteSphere();
  updateActiveSiteReadout();
}

function drawActiveSiteSphere() {
  if (!viewer) return;
  (state.activeSiteShapes || []).forEach((s) => { try { viewer.removeShape(s); } catch (e) {} });
  state.activeSiteShapes = [];
  if (state.activeSite) {
    const [cx, cy, cz] = state.activeSite.center;
    state.activeSiteShapes.push(viewer.addSphere({
      center: { x: cx, y: cy, z: cz }, radius: state.activeSite.radius,
      color: "limegreen", opacity: 0.18, wireframe: false,
    }));
    state.activeSiteShapes.push(viewer.addSphere({
      center: { x: cx, y: cy, z: cz }, radius: state.activeSite.radius,
      color: "limegreen", opacity: 0.9, wireframe: true, linewidth: 1.5,
    }));
  }
  viewer.render();
}

function updateActiveSiteReadout() {
  const el = byId("active-site-readout");
  if (!el) return;
  if (!state.activeSite) { el.textContent = "No active site defined yet — center the box on a reference ligand or pocket residues above."; return; }
  const [cx, cy, cz] = state.activeSite.center;
  el.textContent = `active site (green): center (${cx.toFixed(1)}, ${cy.toFixed(1)}, ${cz.toFixed(1)}) Å · radius ${state.activeSite.radius.toFixed(1)} Å · source: ${state.activeSite.source}`;
}

// Debounced so typing the manual center/size fields doesn't fire a save on
// every keystroke — only once input settles for ~600ms.
function saveManualActiveSite() {
  if (state.activeSiteSaveTimer) clearTimeout(state.activeSiteSaveTimer);
  state.activeSiteSaveTimer = setTimeout(async () => {
    if (!state.currentJobId) return;
    try {
      const res = await fetch(`${API}/jobs/${state.currentJobId}/pocket/active_site`, {
        method: "POST", headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ center: state.gridBox.center, radius: Math.max(...state.gridBox.size) / 2, source: "manual" }),
      });
      const data = await res.json();
      if (!data.error) { state.activeSite = data.active_site; drawActiveSiteSphere(); updateActiveSiteReadout(); }
    } catch (e) { /* non-critical */ }
  }, 600);
}

async function useDetectedPocketAsActiveSite(pocketNumber) {
  const site = state.pocketSites.find((p) => p.pocket_number === pocketNumber);
  if (!site || !state.currentJobId) return;
  const data = await postJSON(`/jobs/${state.currentJobId}/pocket/active_site`, {
    center: site.centroid, radius: site.radius, source: `fpocket_pocket_${pocketNumber}`,
  });
  if (data && data.active_site) {
    appendConsoleLine(`Pocket ${pocketNumber} set as the active site (radius ${data.active_site.radius.toFixed(1)} Å).`);
    state.activeSite = data.active_site;
    drawActiveSiteSphere();
    updateActiveSiteReadout();
  }
}

// Opt-in toggle: whether the *automatic* active-site checks (right after
// docking, right before parameterization) are allowed to actually move a
// pose found outside, or only report it. Off by default for every job —
// this button is the explicit opt-in. The on-demand "Check / Align" button
// below always aligns regardless of this setting, since clicking it is
// itself the explicit go-ahead for that one pose.
async function setActiveSiteAutoAlign(enabled) {
  if (!state.currentJobId) { alert("Select or create a job first."); return; }
  const data = await postJSON(`/jobs/${state.currentJobId}/pocket/active_site/auto_align`, { enabled });
  if (data && !data.error) {
    appendConsoleLine(`Active-site auto-align ${enabled ? "enabled" : "disabled"} for this job.`);
  }
}

// On-demand check: is the current ligand pose (best_pose.pdb / ligand.pdb)
// actually inside the active site? Auto-aligns (rigid translation) if not
// — same check that also runs automatically before parameterization/after
// docking (only if auto-align above is enabled), exposed here so it can be
// re-run any time and its result seen immediately in the viewer.
async function checkLigandActiveSitePosition() {
  if (!state.currentJobId) { alert("Select or create a job first."); return; }
  const panel = byId("active-site-check-result");
  if (panel) panel.innerHTML = "Checking ligand position against the active site...";
  try {
    const res = await fetch(`${API}/jobs/${state.currentJobId}/ligand/active_site_check`, { method: "POST" });
    const data = await res.json();
    if (!panel) return;
    if (data.error) { panel.innerHTML = `<div class="hint" style="color:var(--err)">${escapeHtml(data.error)}</div>`; return; }
    if (!data.checked) {
      panel.innerHTML = `<div class="hint">${escapeHtml(data.reason || "Not checked.")}</div>`;
      return;
    }
    if (data.corrected) {
      panel.innerHTML = `<div class="hint" style="color:var(--warn)">${escapeHtml(data.file)} was ${data.distance_before_A.toFixed(1)} Å outside the active site (radius ${data.radius_A.toFixed(1)} Å) — realigned so its centroid now sits on the active-site center. Original pose kept as ${escapeHtml(data.backup_file)}.</div>`;
    } else {
      panel.innerHTML = `<div class="hint" style="color:var(--ok, #4caf50)">${escapeHtml(data.file)} is ${data.distance_before_A.toFixed(1)} Å from the active-site center (radius ${data.radius_A.toFixed(1)} Å) — inside. No correction needed.</div>`;
    }
    await refreshFiles();
    await refreshActiveSite();
  } catch (e) {
    if (panel) panel.innerHTML = `<div class="hint" style="color:var(--err)">${escapeHtml(e.message)}</div>`;
  }
}

// ---------------------------------------------------------------------------
// STAGE 3: Docking panel (Open Babel receptor prep + AutoDock Vina)
// ---------------------------------------------------------------------------
function dockPanelHTML() {
  return `
  <div class="phase-banner">Phase 1 · Post-Docking Preparation — dock, then auto-select &amp; extract the top-ranked (lowest-affinity) pose</div>
  <div class="step-card">
    <h4><span class="htitle"><span class="num">1</span>Prepare Receptor${gnoteIcon("dock-receptor")}</span></h4>
    <div class="hint">Open Babel converts the prepared protein (from System Prep) into a rigid PDBQT receptor with Gasteiger charges.</div>
    <button class="run-btn" onclick="runReceptorPrep()">Prepare Receptor (obabel -xr)</button>
    ${diffRowHTML("dockreceptor", "protonated.pdb", "receptor.pdbqt", "Prepped protein vs rigid PDBQT receptor")}
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">2</span>Run AutoDock Vina${gnoteIcon("dock-run")}</span></h4>
    <div class="hint" id="dock-grid-readout">${state.gridBox.visible ? "" : "Grid box not set — define it in the Ligand & Pocket tab first."}</div>
    <div class="field-row3">
      <div class="field-group"><label>Exhaustiveness</label><input type="number" id="dock-exhaustiveness" value="8"></div>
      <div class="field-group"><label>Num. poses</label><input type="number" id="dock-nposes" value="9"></div>
      <div class="field-group"><label>Seed (optional)</label><input type="number" id="dock-seed" placeholder="random"></div>
    </div>
    <button class="run-btn" onclick="runDocking()">Run Vina Docking</button>
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">3</span>Docking Results${gnoteIcon("dock-results")}</span></h4>
    <div class="hint">Lowest-affinity (most negative) pose is best. Click "View Docked Protein + Ligand" to inspect the auto-selected pose overlaid on the receptor <b>before</b> running anything in Complex Prep (which is System Prep for the complex).</div>
    <div id="dock-poses-table"><div style="color:var(--text-dim);font-size:11.5px;">No poses yet — run docking above.</div></div>
    <button class="run-btn secondary" onclick="loadBestPoseInViewer()">View Docked Protein + Ligand (best pose)</button>
  </div>
  `;
}

async function runReceptorPrep() {
  await postJSON(`/jobs/${state.currentJobId}/dock/prepare_receptor`, {});
}

async function runDocking() {
  await postJSON(`/jobs/${state.currentJobId}/dock/run`, {
    center: state.gridBox.center,
    size: state.gridBox.size,
    exhaustiveness: parseInt(byId("dock-exhaustiveness").value || "8", 10),
    n_poses: parseInt(byId("dock-nposes").value || "9", 10),
    seed: byId("dock-seed").value ? parseInt(byId("dock-seed").value, 10) : null,
  });
}

async function loadDockingPoses() {
  if (!state.currentJobId) return;
  const el = byId("dock-poses-table");
  if (!el) return;
  try {
    const res = await fetch(`${API}/jobs/${state.currentJobId}/dock/poses`);
    const poses = await res.json();
    if (!poses.length) {
      el.innerHTML = `<div style="color:var(--text-dim);font-size:11.5px;">No poses yet — run docking above.</div>`;
      return;
    }
    let html = `<table class="mini-table"><tr><th>Mode</th><th>Affinity (kcal/mol)</th><th>RMSD l.b.</th><th>RMSD u.b.</th></tr>`;
    poses.forEach((p) => {
      html += `<tr><td>${p.mode}</td><td>${p.affinity.toFixed(2)}</td><td>${p.rmsd_lb.toFixed(2)}</td><td>${p.rmsd_ub.toFixed(2)}</td></tr>`;
    });
    html += `</table>`;
    el.innerHTML = html;
  } catch (e) {
    el.innerHTML = `<div style="color:var(--text-dim);font-size:11.5px;">Could not load poses.</div>`;
  }
}

async function loadBestPoseInViewer() {
  if (!state.currentJobId) return;
  await refreshFiles();
  const primarySel = byId("viewer-file-select");
  const overlaySel = byId("viewer-overlay-select");
  if (primarySel && [...primarySel.options].some((o) => o.value === "fixed.pdb")) {
    primarySel.value = "fixed.pdb";
  }
  if (overlaySel && [...overlaySel.options].some((o) => o.value === "best_pose.pdb")) {
    overlaySel.value = "best_pose.pdb";
  }
  await loadCurrentIntoViewer();
}

// ---------------------------------------------------------------------------
// STAGE 5: MD Run panel (GROMACS) — shared by both the docked-complex and protein-only tracks
// ---------------------------------------------------------------------------
function mdPanelHTML() {
  return `
  <div class="step-card">
    <h4><span class="htitle"><span class="num">1</span>Generate .mdp files${gnoteIcon("md-mdp")}</span></h4>
    <div class="hint">Writes em / nvt / npt / md staged .mdp files, mirroring Desmond's relax→NVT→NPT→production protocol. Each stage's length is entered the way you'd actually think about it — minimization in steps, equilibration in picoseconds, production in nanoseconds — and converted to GROMACS steps for you using the timestep below.</div>
    <div class="field-row">
      <div class="field-group"><label>Temperature (K)</label><input type="number" id="md-temp" value="300"></div>
      <div class="field-group"><label>Pressure (bar)</label><input type="number" id="md-press" value="1.0" step="0.1"></div>
    </div>
    <div class="field-row">
      <div class="field-group"><label>Barostat</label>
        <select id="md-barostat"><option value="c-rescale">C-rescale</option><option value="Parrinello-Rahman">Parrinello-Rahman</option><option value="berendsen">Berendsen</option></select>
      </div>
      <div class="field-group"><label>Timestep (fs)</label><input type="number" id="md-dt-fs" value="2.0" step="0.5"></div>
    </div>
    <div class="hint" style="margin-top:2px;margin-bottom:8px;">Stage lengths, in pipeline order:</div>
    <div class="field-row">
      <div class="field-group"><label>1. Energy minimization (steps)</label><input type="number" id="md-em-steps" value="5000"></div>
      <div class="field-group"><label>2. NVT equilibration (ps)</label><input type="number" id="md-nvt-ps" value="100"></div>
    </div>
    <div class="field-row">
      <div class="field-group"><label>3. NPT equilibration (ps)</label><input type="number" id="md-npt-ps" value="100"></div>
      <div class="field-group"><label>4. Production MD (ns)</label><input type="number" id="md-production-ns" value="10" step="0.5"></div>
    </div>
    <div id="md-mdp-summary" class="hint" style="margin-bottom:8px;"></div>
    <button class="run-btn" onclick="genMdp()">Generate .mdp Files</button>
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">2</span>Run Staged MD (in order: EM → NVT → NPT → Production)${gnoteIcon("md-run")}</span></h4>
    <div class="hint">Each stage runs <code>gmx grompp</code> then <code>gmx mdrun</code>. Run in order — each needs the previous stage's output.</div>
    <div class="gpu-toggle-row">
      <label><input type="checkbox" id="md-gpu" onchange="onMdGpuCheckboxChange()"> <span>Use GPU for this run (recommended for Production — else forced CPU-only)</span></label>
      <span id="gpu-master-pill" class="gpu-pill off">GPU: checking…</span>
    </div>
    <div class="hint" style="margin-top:-2px;">GPU is only ever used when both this box is checked <i>and</i> a GPU is actually detected on the machine running the backend (see card 4 below) — otherwise MD Studio automatically runs on CPU instead of letting GROMACS crash on a missing GPU. On Colab, a GPU only exists if the runtime type is set to one under Runtime → Change runtime type.</div>
    <div class="field-group" style="margin-top:4px;"><label><input type="checkbox" id="md-gpu-master" onchange="onGpuMasterToggle()"> Enable GPU use across MD Studio (master switch, saved in Settings)</label></div>
    <button class="run-btn" style="margin-bottom:6px;" onclick="runMdStage('em')">1. Run Energy Minimization</button>
    ${diffRowHTML("mdem", "solvated_ions.gro", "em.gro", "Pre-EM vs minimized")}
    <button class="run-btn" style="margin-bottom:6px;" onclick="runMdStage('nvt')">2. Run NVT Equilibration</button>
    ${diffRowHTML("mdnvt", "em.gro", "nvt.gro", "Minimized vs NVT-equilibrated")}
    <button class="run-btn" style="margin-bottom:6px;" onclick="runMdStage('npt')">3. Run NPT Equilibration</button>
    ${diffRowHTML("mdnpt", "nvt.gro", "npt.gro", "NVT vs NPT-equilibrated")}
    <button class="run-btn" onclick="runMdStage('md')">4. Run Production MD</button>
    <div class="hint" style="margin-top:6px;">Production MD writes a trajectory (.xtc), not a single structure — use the Analysis tab's Interactive Trajectory Viewer to inspect it, not the before/after compare above.</div>
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">3</span>Pause / Kill / Resume / Restart${gnoteIcon("md-control")}</span></h4>
    <div class="field-group"><label>Stage to control</label>
      <select id="md-stage-select">
        <option value="em">1. Energy Minimization</option>
        <option value="nvt">2. NVT Equilibration</option>
        <option value="npt">3. NPT Equilibration</option>
        <option value="md" selected>4. Production MD</option>
      </select>
    </div>
    <div class="hint" style="margin-bottom:4px;">Applies to whichever stage above is currently (or was last) running.</div>
    <div class="btn-row" style="margin-top:4px;">
      <button class="run-btn warn" onclick="mdPause()">⏸ Pause</button>
      <button class="run-btn err" onclick="mdKill()">⛔ Kill</button>
    </div>
    <div class="btn-row" style="margin-top:6px;">
      <button class="run-btn secondary" onclick="mdResume()">▶ Resume from checkpoint</button>
      <button class="run-btn secondary" onclick="mdRestart()">🗑 Restart from scratch</button>
    </div>
    <div id="md-progress-wrap" style="display:none;">
      <div class="progress-outer"><div id="md-progress-bar" class="progress-inner" style="width:0%;"></div></div>
      <div class="progress-label"><span id="md-progress-text">—</span><span id="md-progress-pct">0%</span></div>
    </div>
    <div id="md-perf" class="hint" style="margin-top:8px;">No run data yet.</div>
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">4</span>Time Estimate / GPU vs CPU${gnoteIcon("md-estimate")}</span></h4>
    <div class="hint">Runs a short real benchmark (a few hundred steps) of the selected stage's .tpr and extrapolates a wall-clock estimate from GROMACS's own measured performance — works for both GPU and CPU-only.</div>
    <div class="field-row">
      <div class="field-group"><label>Benchmark steps</label><input type="number" id="md-bench-steps" value="200"></div>
    </div>
    <button class="run-btn" onclick="mdEstimate()">Estimate Time (selected stage/mode)</button>
    <div id="md-estimate-result" class="hint" style="margin-top:8px;"></div>
    <div id="gpu-status" class="hint" style="margin-top:8px;">Checking GPU status…</div>
  </div>
  `;
}

async function genMdp() {
  const data = await postJSON(`/jobs/${state.currentJobId}/md/mdp`, {
    temperature: parseFloat(byId("md-temp").value),
    pressure: parseFloat(byId("md-press").value),
    barostat: byId("md-barostat").value,
    dt: parseFloat(byId("md-dt-fs").value) / 1000,  // fs -> ps
    em_steps: parseInt(byId("md-em-steps").value, 10),
    nvt_ps: parseFloat(byId("md-nvt-ps").value),
    npt_ps: parseFloat(byId("md-npt-ps").value),
    production_ns: parseFloat(byId("md-production-ns").value),
  });
  const summary = byId("md-mdp-summary");
  if (summary && data && data.stage_nsteps) {
    summary.textContent = `→ EM ${data.stage_nsteps.em.toLocaleString()} steps · ` +
      `NVT ${data.stage_nsteps.nvt.toLocaleString()} steps · ` +
      `NPT ${data.stage_nsteps.npt.toLocaleString()} steps · ` +
      `Production ${data.stage_nsteps.md.toLocaleString()} steps (${data.production_ns} ns)`;
  }
}
async function runMdStage(stage) {
  const data = await postJSON(`/jobs/${state.currentJobId}/md/run/${stage}`, {
    gpu: byId("md-gpu")?.checked || false,
  });
  if (data && data.gpu_warning) appendConsoleLine("NOTE: " + data.gpu_warning, false);
}

function selectedMdStage() {
  return byId("md-stage-select")?.value || "md";
}

async function mdPause() {
  if (!state.currentJobId) return;
  const res = await fetch(`${API}/jobs/${state.currentJobId}/md/pause`, { method: "POST" });
  const data = await res.json();
  if (data.error) appendConsoleLine("ERROR: " + data.error, true);
}
async function mdKill() {
  if (!state.currentJobId) return;
  if (!confirm("Kill the running GROMACS mdrun now? Progress since the last checkpoint (~2 min) will be lost; everything before that stays on disk.")) return;
  const res = await fetch(`${API}/jobs/${state.currentJobId}/md/kill`, { method: "POST" });
  const data = await res.json();
  if (data.error) appendConsoleLine("ERROR: " + data.error, true);
}
async function mdResume() {
  if (!state.currentJobId) return;
  const stage = selectedMdStage();
  const data = await postJSON(`/jobs/${state.currentJobId}/md/resume/${stage}`, { gpu: byId("md-gpu")?.checked || false });
  if (data && data.gpu_warning) appendConsoleLine("NOTE: " + data.gpu_warning, false);
  // Seed the progress bar immediately from the checkpoint-derived resume
  // point, if the backend was able to determine one, instead of waiting
  // for the first live '-v' line from gmx (which can take a few seconds
  // and would otherwise show a misleading 0% right after clicking Resume).
  if (data && data.resume_from_step != null && data.total_steps) {
    updateMdProgressBar(data.resume_from_step, data.total_steps, null, null, true);
  }
}
async function mdRestart() {
  if (!state.currentJobId) return;
  const stage = selectedMdStage();
  if (!confirm(`Clear ALL saved progress for stage '${stage}' (checkpoint, trajectory, log, energy files) and start it from step 0 next time you click Run?`)) return;
  try {
    const res = await fetch(`${API}/jobs/${state.currentJobId}/md/restart/${stage}`, { method: "POST" });
    const data = await res.json();
    if (data.error) appendConsoleLine("ERROR: " + data.error, true);
    else {
      appendConsoleLine(`Cleared: ${(data.cleared || []).join(", ") || "(nothing)"}`, false);
      resetMdProgressBar();
    }
  } catch (e) {
    appendConsoleLine("ERROR: could not reach backend — " + e.message, true);
  }
}
async function mdEstimate() {
  if (!state.currentJobId) return;
  const stage = selectedMdStage();
  const el = byId("md-estimate-result");
  el.textContent = "Running short benchmark…";
  try {
    const res = await fetch(`${API}/jobs/${state.currentJobId}/md/estimate/${stage}`, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ gpu: byId("md-gpu")?.checked || false, bench_steps: parseInt(byId("md-bench-steps").value, 10) || 200 }),
    });
    const data = await res.json();
    if (data.error) { el.textContent = "Error: " + data.error; return; }
    let html = `<b>${data.mode}</b> — ${data.ns_per_day.toFixed(2)} ns/day → est. <b>${data.estimated_human}</b> for ${data.total_steps.toLocaleString()} steps (${data.total_ns} ns)`;
    if (data.gpu_warning) html += `<br><span style="color:var(--warn);">⚠ ${escapeHtml(data.gpu_warning)}</span>`;
    el.innerHTML = html;
  } catch (e) {
    el.textContent = "Could not reach backend: " + e.message;
  }
}

// ---------------------------------------------------------------------------
// GPU status + master toggle. Two independent things are tracked here:
//   1. Hardware reality — is a GPU actually present right now (nvidia-smi)?
//   2. Software switch  — should MD Studio try to use one at all
//      (GPU_ENABLED in Settings, mirrored by the "Enable GPU" checkbox)?
// A GPU run is only ever actually attempted when both are true; the
// backend enforces this independently (resolve_gpu_flag) so this frontend
// logic is a UX convenience, not the safety boundary itself.
// ---------------------------------------------------------------------------
async function loadGpuStatus() {
  const el = byId("gpu-status");
  const pill = byId("gpu-master-pill");
  const perRunBox = byId("md-gpu");
  const masterBox = byId("md-gpu-master");
  try {
    const res = await fetch(`${API}/system/gpu`);
    const data = await res.json();
    state.gpuAvailable = !!data.gpu_available;
    state.gpuEnabled = !!data.gpu_enabled;
    if (masterBox) masterBox.checked = state.gpuEnabled;

    if (el) {
      if (!data.gpu_available) {
        el.textContent = "🖥 " + (data.message || "No GPU detected — CPU-only mode.");
      } else {
        el.innerHTML = (data.gpus || []).map(g =>
          `🎮 ${g.name}: ${g.utilization_pct}% util, ${g.memory_used_mb}/${g.memory_total_mb} MB, ${g.temperature_c}°C`
        ).join("<br>");
      }
    }

    // Keep the per-run "Use GPU" checkbox honest: don't let someone check
    // it and think a run will actually use a GPU when one of the two
    // gates (hardware / master switch) is false. Disabling it (rather
    // than silently ignoring it) makes that visible instead of surprising.
    const usable = state.gpuAvailable && state.gpuEnabled;
    if (perRunBox) {
      perRunBox.disabled = !usable;
      if (!usable) perRunBox.checked = false;
    }
    const batchBox = byId("batch-gpu");
    if (batchBox) {
      batchBox.disabled = !usable;
      if (!usable) batchBox.checked = false;
    }
    if (pill) {
      if (!state.gpuAvailable) {
        pill.textContent = "GPU: not detected";
        pill.className = "gpu-pill unavailable";
      } else if (!state.gpuEnabled) {
        pill.textContent = "GPU: detected, but disabled in Settings";
        pill.className = "gpu-pill off";
      } else {
        pill.textContent = "GPU: available";
        pill.className = "gpu-pill on";
      }
    }
  } catch (e) {
    if (el) el.textContent = "Could not check GPU status.";
    if (pill) { pill.textContent = "GPU: unknown"; pill.className = "gpu-pill off"; }
  }
}

async function onGpuMasterToggle() {
  const masterBox = byId("md-gpu-master");
  if (!masterBox) return;
  const enabled = masterBox.checked;
  try {
    const res = await fetch(`${API}/system/gpu/toggle`, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ enabled }),
    });
    const data = await res.json();
    if (data.error) {
      appendConsoleLine("ERROR: " + data.error, true);
      masterBox.checked = !enabled; // revert on failure
      return;
    }
  } catch (e) {
    appendConsoleLine("ERROR: could not reach backend to toggle GPU — " + e.message, true);
    masterBox.checked = !enabled;
    return;
  }
  await loadGpuStatus();
}

function onMdGpuCheckboxChange() {
  const box = byId("md-gpu");
  if (box && box.checked && !(state.gpuAvailable && state.gpuEnabled)) {
    // Shouldn't normally be reachable since the box is disabled in that
    // case, but guard anyway (e.g. stale DOM state) so a run is never
    // silently sent with gpu:true when it can't actually be honored.
    box.checked = false;
    appendConsoleLine("GPU is not currently usable (either not detected, or disabled in Settings) — staying on CPU.", false);
  }
}

// ---------------------------------------------------------------------------
// MD progress bar. Fed by two paths:
//   - renderMdPerf(), called every poll tick from pollLog() while a stage
//     is running/paused, using live current_step/total_steps/eta from gmx.
//   - mdResume(), which seeds the bar immediately from the checkpoint's
//     last known step so Resume doesn't visibly restart at 0%.
// Both funnel through updateMdProgressBar() so there's one place that
// decides how the bar actually renders.
// ---------------------------------------------------------------------------
function updateMdProgressBar(currentStep, totalSteps, nsPerDay, etaSeconds, resumed) {
  const wrap = byId("md-progress-wrap");
  const bar = byId("md-progress-bar");
  const text = byId("md-progress-text");
  const pctEl = byId("md-progress-pct");
  if (!wrap || !bar || !text || !pctEl) return;
  if (!totalSteps) { wrap.style.display = "none"; return; }
  wrap.style.display = "block";
  const pct = Math.max(0, Math.min(100, (100 * (currentStep || 0) / totalSteps)));
  bar.style.width = pct.toFixed(1) + "%";
  bar.classList.toggle("resumed", !!resumed);
  pctEl.textContent = pct.toFixed(1) + "%";
  let label = `Step ${(currentStep || 0).toLocaleString()} / ${totalSteps.toLocaleString()}`;
  if (nsPerDay) label += ` · ${nsPerDay.toFixed(2)} ns/day`;
  if (etaSeconds != null) label += ` · ETA ~${humanEtaClient(etaSeconds)}`;
  if (resumed) label += " · resumed from checkpoint";
  text.textContent = label;
}

function resetMdProgressBar() {
  const wrap = byId("md-progress-wrap");
  const bar = byId("md-progress-bar");
  const text = byId("md-progress-text");
  const pctEl = byId("md-progress-pct");
  if (wrap) wrap.style.display = "none";
  if (bar) { bar.style.width = "0%"; bar.classList.remove("resumed"); }
  if (text) text.textContent = "—";
  if (pctEl) pctEl.textContent = "0%";
}

function humanEtaClient(seconds) {
  seconds = Math.max(0, Math.round(seconds));
  if (seconds < 60) return `${seconds}s`;
  if (seconds < 3600) return `${Math.round(seconds / 60)}m`;
  if (seconds < 86400) return `${(seconds / 3600).toFixed(1)}h`;
  return `${(seconds / 86400).toFixed(1)}d`;
}

function renderMdPerf(data) {
  const el = byId("md-perf");
  if (!el) return;
  if (data.total_steps) {
    const pct = data.current_step ? (100 * data.current_step / data.total_steps).toFixed(1) : "0.0";
    let line = `Step ${(data.current_step || 0).toLocaleString()}/${data.total_steps.toLocaleString()} (${pct}%)`;
    if (data.ns_per_day) line += ` — ${data.ns_per_day.toFixed(2)} ns/day`;
    if (data.eta_seconds) line += `, ETA ~${Math.round(data.eta_seconds)}s`;
    if (data.resumed) line += " (resumed)";
    el.textContent = line;
    updateMdProgressBar(data.current_step, data.total_steps, data.ns_per_day, data.eta_seconds, !!data.resumed);
  } else if (["idle", "done", "error", "killed"].includes(data.status) && !data.total_steps) {
    // No stage has produced step data yet for this job (fresh job, or a
    // non-mdrun step like grompp) — keep the bar hidden rather than
    // showing a stale 0% left over from switching jobs.
  }
}

// ---------------------------------------------------------------------------
// STAGE 4: Complex Prep panel — GAFF2 ligand params (AmberTools) converted
// to a native GROMACS topology (acpype), merged with the receptor, solvated
// and ionized. Everything after this runs in the MD Run (GROMACS) tab.
// ---------------------------------------------------------------------------
// ---------------------------------------------------------------------------
// Batch Screening panel — dock (and optionally MM/GBSA-rank) a list of
// ligands against this job's already-prepared receptor + docking box.
// ---------------------------------------------------------------------------
function batchPanelHTML() {
  const meta = currentJobMeta();
  return `
  <div class="phase-banner">Screen many ligands at once against this job's receptor. Requires "Prepare Receptor for Docking" (System Prep) and a docking box (Ligand &amp; Pocket) to already be set up here.${meta.stage === "new" ? " <strong>This job has no receptor prepared yet</strong> — do that first, or run Batch Screening from a job that already has one." : ""}</div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">1</span>Ligand List${gnoteIcon("batch-list")}</span></h4>
    <div class="hint">One ligand per line: <code>label,SMILES</code> or just <code>SMILES</code> (auto-labelled). Or upload a multi-molecule .sdf, or a .smi/.csv/.txt file in the same line format. Capped at 200 ligands per batch.</div>
    <div class="field-group"><label>Paste ligand list</label><textarea id="batch-ligand-text" rows="5" placeholder="aspirin,CC(=O)Oc1ccccc1C(=O)O&#10;ibuprofen,CC(C)Cc1ccc(cc1)C(C)C(=O)O"></textarea></div>
    <div class="field-group"><label>...or upload a file (.sdf / .smi / .csv / .txt)</label><input type="file" id="batch-ligand-file" accept=".sdf,.smi,.csv,.txt"></div>
    <button class="run-btn secondary" onclick="batchParseLigands()">Preview Ligand List</button>
    <div id="batch-preview-panel" style="margin-top:10px;"></div>
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">2</span>Run Configuration${gnoteIcon("batch-run")}</span></h4>
    <div class="field-group"><label><input type="checkbox" id="batch-protonate" checked> Auto-protonate each ligand (canonical tautomer + dominant state at target pH — no per-ligand review, unattended)</label></div>
    <div class="field-row">
      <div class="field-group"><label>pH min</label><input type="number" id="batch-ph-min" value="6.4" step="0.1"></div>
      <div class="field-group"><label>pH max</label><input type="number" id="batch-ph-max" value="8.4" step="0.1"></div>
    </div>
    <div class="hint" style="margin-top:6px;">Docking box: reuses the center/size from the Ligand &amp; Pocket tab — <span id="batch-grid-readout"></span></div>
    <div class="field-row">
      <div class="field-group"><label>Exhaustiveness</label><input type="number" id="batch-exhaustiveness" value="8"></div>
      <div class="field-group"><label>Poses per ligand</label><input type="number" id="batch-nposes" value="9"></div>
    </div>
    <div class="field-group"><label>Ranking mode</label>
      <select id="batch-mode" onchange="toggleBatchMmgbsaFields()">
        <option value="dock_only">Docking only (fast pre-filter, ranked by Vina affinity)</option>
        <option value="dock_and_mmgbsa">Docking + short MD + MM/GBSA (slow, ranked by ΔG binding)</option>
      </select>
    </div>
    <div class="field-group"><label>Max concurrent ligands</label><input type="number" id="batch-max-concurrent" value="2"></div>

    <div id="batch-mmgbsa-fields" style="display:none;">
      <div class="hint" style="margin-top:6px;">Complex build + short MD protocol, applied identically to every ligand (same fields as Complex Prep / MD Run — kept short here since this runs once per ligand):</div>
      <div class="field-row">
        <div class="field-group"><label>Force field</label><input type="text" id="batch-forcefield" value="amber99sb-ildn"></div>
        <div class="field-group"><label>Water model</label><input type="text" id="batch-water-model" value="tip3p"></div>
      </div>
      <div class="field-row">
        <div class="field-group"><label>Box distance (nm)</label><input type="number" id="batch-distance" value="1.2" step="0.1"></div>
        <div class="field-group"><label>Ion conc. (M)</label><input type="number" id="batch-conc" value="0.15" step="0.01"></div>
      </div>
      <div class="field-row">
        <div class="field-group"><label>EM steps</label><input type="number" id="batch-em-steps" value="5000"></div>
        <div class="field-group"><label>NVT (ps)</label><input type="number" id="batch-nvt-ps" value="50"></div>
      </div>
      <div class="field-row">
        <div class="field-group"><label>NPT (ps)</label><input type="number" id="batch-npt-ps" value="50"></div>
        <div class="field-group"><label>Production (ns)</label><input type="number" id="batch-production-ns" value="2" step="0.5"></div>
      </div>
      <div class="hint">Short production runs (1–2 ns) are standard for batch MM/GBSA ranking — this is a relative-ranking tool, not a publication-length simulation per ligand.</div>
      <div class="field-row">
        <div class="field-group"><label>MM/GBSA method</label>
          <select id="batch-mmgbsa-method"><option value="gb">GB</option><option value="pb">PB</option></select>
        </div>
        <div class="field-group"><label><input type="checkbox" id="batch-gpu"> Use GPU for MD</label> <span id="batch-gpu-hint" class="hint" style="margin:2px 0 0;">Same GPU safety gate as the MD tab — falls back to CPU automatically if unavailable/disabled.</span></div>
      </div>
    </div>

    <button class="run-btn" style="margin-top:8px;" onclick="batchCreateAndRun()">Create Batch &amp; Start</button>
    <button class="run-btn err" style="margin-top:6px;" onclick="batchCancel()">Cancel Running Batch</button>
  </div>

  <div class="step-card">
    <h4><span class="num">3</span>Results</h4>
    <div id="batch-status-line" class="hint">No batch started yet for this job.</div>
    <div id="batch-results-panel"></div>
    <a id="batch-export-link" class="run-btn secondary" style="display:none;margin-top:8px;text-decoration:none;" download>Export Ranked Results (CSV)</a>
  </div>
  `;
}

function toggleBatchMmgbsaFields() {
  const mode = byId("batch-mode")?.value;
  const fields = byId("batch-mmgbsa-fields");
  if (fields) fields.style.display = mode === "dock_and_mmgbsa" ? "block" : "none";
}

async function batchParseLigands() {
  if (!state.currentJobId) { alert("Select or create a job first."); return; }
  const panel = byId("batch-preview-panel");
  const file = byId("batch-ligand-file").files[0];
  try {
    let res;
    if (file) {
      const fd = new FormData();
      fd.append("file", file);
      res = await fetch(`${API}/jobs/${state.currentJobId}/batch/parse_ligands`, { method: "POST", body: fd });
    } else {
      const text = byId("batch-ligand-text").value.trim();
      if (!text) { alert("Paste a ligand list or choose a file first."); return; }
      res = await fetch(`${API}/jobs/${state.currentJobId}/batch/parse_ligands`, {
        method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify({ text }),
      });
    }
    const data = await res.json();
    if (data.error) { panel.innerHTML = `<div class="hint" style="color:var(--err);">${escapeHtml(data.error)}</div>`; return; }
    state.batchLigands = data.ligands;
    panel.innerHTML = `
      <div class="hint">${data.n_total} ligand(s) parsed${data.n_invalid ? `, <span style="color:var(--err);">${data.n_invalid} invalid SMILES (won't be run)</span>` : ""}.</div>
      <table class="mini-table">
        <thead><tr><th>Label</th><th>SMILES</th><th></th></tr></thead>
        <tbody>${data.ligands.map((l) => `<tr><td>${escapeHtml(l.label)}</td><td style="font-family:monospace;font-size:10.5px;word-break:break-all;">${escapeHtml(l.smiles)}</td><td>${l.valid ? "" : "<span style=\"color:var(--err);\">invalid</span>"}</td></tr>`).join("")}</tbody>
      </table>`;
  } catch (e) {
    panel.innerHTML = `<div class="hint" style="color:var(--err);">${escapeHtml(e.message)}</div>`;
  }
}

async function batchCreateAndRun() {
  if (!state.currentJobId) { alert("Select or create a job first."); return; }
  if (!state.batchLigands || state.batchLigands.length === 0) {
    alert("Preview a ligand list first (Step 1).");
    return;
  }
  const validLigands = state.batchLigands.filter((l) => l.valid !== false);
  const createRes = await fetch(`${API}/jobs/${state.currentJobId}/batch/create`, {
    method: "POST", headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ ligands: validLigands }),
  });
  const createData = await createRes.json();
  if (createData.error) { appendConsoleLine("ERROR: " + createData.error, true); return; }

  const mode = byId("batch-mode").value;
  const runOpts = {
    mode,
    center: state.gridBox.center, size: state.gridBox.size,
    exhaustiveness: parseInt(byId("batch-exhaustiveness").value || "8", 10),
    n_poses: parseInt(byId("batch-nposes").value || "9", 10),
    protonate: byId("batch-protonate").checked,
    ph_min: parseFloat(byId("batch-ph-min").value || "6.4"),
    ph_max: parseFloat(byId("batch-ph-max").value || "8.4"),
    max_concurrent: parseInt(byId("batch-max-concurrent").value || "2", 10),
  };
  if (mode === "dock_and_mmgbsa") {
    Object.assign(runOpts, {
      forcefield: byId("batch-forcefield").value, water_model: byId("batch-water-model").value,
      distance: parseFloat(byId("batch-distance").value || "1.2"), conc: parseFloat(byId("batch-conc").value || "0.15"),
      gpu: byId("batch-gpu").checked,
      mdp: {
        em_steps: parseInt(byId("batch-em-steps").value || "5000", 10),
        nvt_ps: parseFloat(byId("batch-nvt-ps").value || "50"),
        npt_ps: parseFloat(byId("batch-npt-ps").value || "50"),
        production_ns: parseFloat(byId("batch-production-ns").value || "2"),
      },
      mmgbsa: { method: byId("batch-mmgbsa-method").value },
    });
  }

  const runRes = await fetch(`${API}/jobs/${state.currentJobId}/batch/run`, {
    method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(runOpts),
  });
  const runData = await runRes.json();
  if (runData.error) { appendConsoleLine("ERROR: " + runData.error, true); return; }
  appendConsoleLine(`Batch started: ${runData.n_ligands} ligand(s), mode=${runData.mode}, max_concurrent=${runData.max_concurrent}`);
  if (runData.gpu_warning) appendConsoleLine("NOTE: " + runData.gpu_warning, false);
  startBatchPolling();
}

async function batchCancel() {
  if (!state.currentJobId) return;
  const res = await fetch(`${API}/jobs/${state.currentJobId}/batch/cancel`, { method: "POST" });
  const data = await res.json();
  if (data.error) appendConsoleLine("ERROR: " + data.error, true);
}

function startBatchPolling() {
  if (state.batchPollTimer) clearInterval(state.batchPollTimer);
  state.batchPollTimer = setInterval(pollBatchStatus, 2000);
  pollBatchStatus();
}
async function fetchBatchStatusOnce() {
  const readout = byId("batch-grid-readout");
  if (readout) {
    const [cx, cy, cz] = state.gridBox.center;
    const [sx, sy, sz] = state.gridBox.size;
    readout.textContent = `center (${cx.toFixed(1)}, ${cy.toFixed(1)}, ${cz.toFixed(1)}) Å · size ${sx}×${sy}×${sz} Å`;
  }
  await pollBatchStatus();
}

async function pollBatchStatus() {
  if (!state.currentJobId) return;
  const statusLine = byId("batch-status-line");
  const resultsPanel = byId("batch-results-panel");
  const exportLink = byId("batch-export-link");
  if (!statusLine || !resultsPanel) return;
  try {
    const res = await fetch(`${API}/jobs/${state.currentJobId}/batch/status`);
    if (res.status === 404) { statusLine.textContent = "No batch started yet for this job."; resultsPanel.innerHTML = ""; return; }
    const data = await res.json();
    const done = data.children.filter((c) => ["done", "error", "cancelled"].includes(c.status)).length;
    statusLine.textContent = `Batch status: ${data.status} — ${done}/${data.children.length} ligand(s) finished.`;
    resultsPanel.innerHTML = `
      <table class="mini-table">
        <thead><tr><th>#</th><th>Label</th><th>Status</th><th>Dock affinity (kcal/mol)</th><th>ΔG MM/GBSA (kcal/mol)</th><th></th></tr></thead>
        <tbody>${data.ranked.map((c, i) => `
          <tr>
            <td>${i + 1}</td>
            <td>${escapeHtml(c.label)}</td>
            <td>${escapeHtml(c.status)}${c.error ? ` <span style="color:var(--err);" title="${escapeHtml(c.error)}">⚠</span>` : ""}</td>
            <td>${c.dock_affinity != null ? c.dock_affinity.toFixed(2) : "—"}</td>
            <td>${c.mmgbsa_dg != null ? c.mmgbsa_dg.toFixed(2) : "—"}</td>
            <td><a href="#" onclick="openBatchChild('${c.id}');return false;">open job</a></td>
          </tr>`).join("")}</tbody>
      </table>`;
    if (exportLink) {
      exportLink.style.display = "inline-block";
      exportLink.href = `${API}/jobs/${state.currentJobId}/batch/export.csv`;
    }
    if (!["running", "creating"].includes(data.status) && state.batchPollTimer) {
      clearInterval(state.batchPollTimer);
      state.batchPollTimer = null;
      await fetchJobs();
      renderJobList();
    }
  } catch (e) { /* backend unreachable */ }
}

async function openBatchChild(childId) {
  await selectJob(childId);
  selectTab("dock");
}

function complexPanelHTML() {
  const meta = currentJobMeta();
  const check = meta.ligand_active_site_check;
  let activeSiteStatusHtml = "";
  if (check && check.checked) {
    if (check.corrected) {
      activeSiteStatusHtml = `<div class="hint" style="color:var(--warn)">Ligand was ${check.distance_before_A.toFixed(1)} Å outside the active site (radius ${check.radius_A.toFixed(1)} Å) and was automatically realigned. Original pose kept as ${escapeHtml(check.backup_file || "")}.</div>`;
    } else if (check.was_outside && check.auto_correct_disabled) {
      activeSiteStatusHtml = `<div class="hint" style="color:var(--warn)">Ligand is ${check.distance_before_A.toFixed(1)} Å OUTSIDE the active site (radius ${check.radius_A.toFixed(1)} Å) — NOT auto-corrected (auto-align is off). Review it and use "Check / Align Ligand to Active Site Now" below if you want it realigned.</div>`;
    } else {
      activeSiteStatusHtml = `<div class="hint" style="color:var(--ok, #4caf50)">Ligand is ${check.distance_before_A.toFixed(1)} Å from the active-site center (radius ${check.radius_A.toFixed(1)} Å) — inside.</div>`;
    }
  } else if (check && !check.checked) {
    activeSiteStatusHtml = `<div class="hint">Active-site check: ${escapeHtml(check.reason || "not checked yet")}.</div>`;
  }
  return `
  <div class="phase-banner">Phase 2 · Parameterization &amp; System Setup — this is "System Prep" for the docked complex. Builds a solvated, ionized, GROMACS-ready complex from the auto-selected best docking pose.</div>
  <div class="step-card">
    <h4><span class="htitle"><span class="num">1</span>Parameterize Ligand (GAFF2)${gnoteIcon("complex-params")}</span></h4>
    <div class="hint">antechamber assigns GAFF2 atom types + AM1-BCC charges from the auto-selected best docked pose; parmchk2 fills in any missing bonded parameters. Make sure net charge matches the ligand you docked. Before parameterizing, the ligand pose is automatically checked against the active site (see Ligand &amp; Pocket tab) — it's only auto-realigned if you've enabled auto-align there; otherwise you'll see a warning below if it's outside.</div>
    ${activeSiteStatusHtml}
    <div class="field-group"><label>Ligand net charge</label><input type="number" id="complex-netcharge" value="${meta.ligand_net_charge ?? 0}"></div>
    ${meta.ligand_params_ready ? `<div class="hint" style="margin-top:-4px">Build Complex will use net charge ${meta.ligand_net_charge} — the value antechamber actually used last time this step ran. Changing the number above does nothing by itself; click "Run antechamber + parmchk2" again to re-parameterize with a new value (this also updates what Build Complex uses).</div>` : ""}
    <button class="run-btn" onclick="runComplexLigandParams()">Run antechamber + parmchk2</button>
    <button class="run-btn secondary" onclick="checkLigandActiveSitePosition()">Check / Align Ligand to Active Site Now</button>
    <div id="active-site-check-result" style="margin-top:8px;"></div>
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">2</span>Build Solvated Complex (GROMACS)${gnoteIcon("complex-build")}</span></h4>
    <div class="hint">Builds the receptor topology (gmx pdb2gmx), converts the GAFF2-parameterized ligand into a native GROMACS topology (acpype), merges the two into one complex, then boxes/solvates/ionizes it with gmx editconf/solvate/genion — all in one step. The result (topol.top + solvated_ions.gro) is ready for the MD Run tab. Ligand net charge is taken automatically from step 1 above (net charge ${meta.ligand_net_charge ?? "?"}) — it can't drift out of sync here.</div>
    <div class="field-row">
      <div class="field-group"><label>Protein force field</label><input type="text" id="complex-ff" value="amber99sb-ildn"></div>
      <div class="field-group"><label>Water model</label><input type="text" id="complex-water-model" value="tip3p"></div>
    </div>
    <div class="field-row">
      <div class="field-group"><label>Box type</label>
        <select id="complex-box-type"><option value="dodecahedron">Dodecahedron</option><option value="cubic">Cubic</option><option value="octahedron">Octahedron</option></select>
      </div>
      <div class="field-group"><label>Box padding (nm)</label><input type="number" id="complex-distance" value="1.2" step="0.1"></div>
    </div>
    <div class="field-row">
      <div class="field-group"><label>Water box</label><input type="text" id="complex-water-box" value="spc216.gro"></div>
      <div class="field-group"><label>Ion conc. (mol/L)</label><input type="number" id="complex-conc" value="0.15" step="0.01"></div>
    </div>
    <div class="field-row">
      <div class="field-group"><label>Cation</label><input type="text" id="complex-pname" value="NA"></div>
      <div class="field-group"><label>Anion</label><input type="text" id="complex-nname" value="CL"></div>
    </div>
    <div class="field-group"><label><input type="checkbox" id="complex-neutral" checked> Neutralize system charge</label></div>
    <button class="run-btn" onclick="runComplexBuild()">Build Complex (pdb2gmx + acpype + solvate + ionize)</button>
    ${diffRowHTML("complexbuild", "best_pose.pdb", "solvated_ions.gro", "Docked pose vs solvated complex")}
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">3</span>View Prepped Complex</span></h4>
    <div class="hint">Load the fully solvated, ionized protein-ligand complex in the viewer to confirm it looks right before starting MD Run — the last check before committing to a simulation.</div>
    <button class="run-btn secondary" onclick="viewPreppedSystem()">View Prepped Complex</button>
  </div>
  `;
}

async function runComplexLigandParams() {
  await postJSON(`/jobs/${state.currentJobId}/complex/ligand_params`, {
    net_charge: parseInt(byId("complex-netcharge").value || "0", 10),
  });
}
async function runComplexBuild() {
  // net_charge is deliberately NOT sent here — the backend always uses the
  // value 'Parameterize Ligand' actually stored after antechamber ran, so
  // it can't silently drift from what's baked into ligand.mol2. See the
  // hint text under step 1 for how to change it.
  await postJSON(`/jobs/${state.currentJobId}/complex/build`, {
    forcefield: byId("complex-ff").value || "amber99sb-ildn",
    water_model: byId("complex-water-model").value || "tip3p",
    box_type: byId("complex-box-type").value || "dodecahedron",
    distance: parseFloat(byId("complex-distance").value || "1.2"),
    water_box: byId("complex-water-box").value || "spc216.gro",
    conc: parseFloat(byId("complex-conc").value || "0.15"),
    pname: byId("complex-pname").value || "NA",
    nname: byId("complex-nname").value || "CL",
    neutral: byId("complex-neutral")?.checked ?? true,
  });
}

// ---------------------------------------------------------------------------
// STAGE 6: Analysis panel (MDAnalysis: RMSD/RMSF/Rg/contacts/H-bonds/thermo)
// ---------------------------------------------------------------------------
function analysisPanelHTML() {
  return `
  <div class="phase-banner">Phase 5 · Analysis — evaluate whether the docked pose stayed stable over the production trajectory</div>
  <div class="step-card">
    <h4><span class="htitle"><span class="num">1</span>RMSD (Backbone + Ligand)${gnoteIcon("analysis-generic")}</span></h4>
    <div class="hint">Drift of the protein backbone and ligand pose from the first production frame.</div>
    <button class="run-btn" onclick="runAnalysis('rmsd')">Run RMSD</button>
    <div id="analysis-result-rmsd"></div>
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">2</span>RMSF (Per-Residue Flexibility)${gnoteIcon("analysis-generic")}</span></h4>
    <div class="hint">Which residues move the most over the trajectory (aligned to the average structure).</div>
    <button class="run-btn" onclick="runAnalysis('rmsf')">Run RMSF</button>
    <div id="analysis-result-rmsf"></div>
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">3</span>Radius of Gyration${gnoteIcon("analysis-generic")}</span></h4>
    <div class="hint">Overall protein compactness over time.</div>
    <button class="run-btn" onclick="runAnalysis('rg')">Run Rg</button>
    <div id="analysis-result-rg"></div>
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">4</span>Protein–Ligand Contacts${gnoteIcon("analysis-generic")}</span></h4>
    <div class="hint">Which protein residues stay in persistent heavy-atom contact with the ligand.</div>
    <div class="field-group"><label>Contact cutoff (Å)</label><input type="number" id="analysis-contacts-cutoff" value="4.0" step="0.5"></div>
    <button class="run-btn" onclick="runAnalysis('contacts')">Run Contacts</button>
    <div id="analysis-result-contacts"></div>
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">5</span>Hydrogen Bonds${gnoteIcon("analysis-generic")}</span></h4>
    <div class="hint">Protein–ligand hydrogen bond count over the trajectory.</div>
    <button class="run-btn" onclick="runAnalysis('hbonds')">Run H-Bond Analysis</button>
    <div id="analysis-result-hbonds"></div>
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">6</span>Energy / Temperature / Density${gnoteIcon("analysis-generic")}</span></h4>
    <div class="hint">Sanity-checks production MD thermodynamic stability (potential energy, temperature, density) via <code>gmx energy</code> on md.edr.</div>
    <button class="run-btn" onclick="runAnalysis('thermo')">Run Thermo Check</button>
    <div id="analysis-result-thermo"></div>
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">7</span>Interactive Trajectory Viewer${gnoteIcon("analysis-generic")}</span></h4>
    <div class="hint">Samples evenly spaced frames from the production trajectory into a multi-frame PDB you can scrub through in the viewer below.</div>
    <div class="field-group"><label>Number of sample frames</label><input type="number" id="analysis-sample-nframes" value="20"></div>
    <button class="run-btn" onclick="runAnalysis('sample')">Sample Trajectory</button>
    <div id="analysis-result-sample"></div>
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">8</span>Ligand Active-Site Drift${gnoteIcon("analysis-generic")}</span></h4>
    <div class="hint">Tracks how far the ligand's centroid has moved from its starting bound pose over the trajectory (protein backbone re-fitted to frame 0 first, so overall system drift isn't mistaken for the ligand moving). Flags the first time it leaves the active-site radius, if it ever does — this can only be reported, not auto-corrected, since nothing can rigidly move a ligand mid-simulation without breaking the physics.</div>
    <button class="run-btn" onclick="runAnalysis('active_site')">Run Active-Site Check</button>
    <div id="analysis-result-active_site"></div>
  </div>

  <div class="step-card">
    <h4><span class="htitle"><span class="num">9</span>MM/GBSA Binding Free Energy + Per-Residue Decomposition${gnoteIcon("analysis-mmgbsa")}</span></h4>
    <div class="hint">Runs <code>gmx_MMPBSA</code> (single-trajectory protocol) on the production trajectory to estimate the protein-ligand binding free energy (&Delta;G), plus a per-residue energy decomposition showing which receptor residues contribute most. Needs a docked complex with completed production MD (not the protein-only track). This can take several minutes — progress streams in the console below.</div>
    <div class="field-row">
      <div class="field-group"><label>Method</label>
        <select id="mmgbsa-method"><option value="gb">MM/GBSA (Generalized Born)</option><option value="pb">MM/PBSA (Poisson-Boltzmann)</option></select>
      </div>
      <div class="field-group"><label>GB model (igb)</label><input type="number" id="mmgbsa-igb" value="5"></div>
    </div>
    <div class="field-row">
      <div class="field-group"><label>Salt conc. (mol/L)</label><input type="number" id="mmgbsa-saltconc" value="0.15" step="0.01"></div>
      <div class="field-group"><label>Decomp. cutoff (&Aring; from ligand)</label><input type="number" id="mmgbsa-decomp-cutoff" value="4.0" step="0.5"></div>
    </div>
    <div class="field-row">
      <div class="field-group"><label>Start frame</label><input type="number" id="mmgbsa-startframe" value="1"></div>
      <div class="field-group"><label>End frame (-1 = last)</label><input type="number" id="mmgbsa-endframe" value="-1"></div>
      <div class="field-group"><label>Frame interval</label><input type="number" id="mmgbsa-interval" value="1"></div>
    </div>
    <button class="run-btn" onclick="runAnalysis('mmgbsa')">Run MM/GBSA</button>
    <div id="analysis-result-mmgbsa"></div>
  </div>
  `;
}

async function runAnalysis(kind) {
  if (!state.currentJobId) { alert("Select or create a job first."); return; }
  const opts = {};
  if (kind === "contacts") opts.cutoff = parseFloat(byId("analysis-contacts-cutoff")?.value || "4.0");
  if (kind === "sample") opts.n_frames = parseInt(byId("analysis-sample-nframes")?.value || "20", 10);
  if (kind === "mmgbsa") {
    opts.method = byId("mmgbsa-method")?.value || "gb";
    opts.igb = parseInt(byId("mmgbsa-igb")?.value || "5", 10);
    opts.saltconc = parseFloat(byId("mmgbsa-saltconc")?.value || "0.15");
    opts.decomp_cutoff = parseFloat(byId("mmgbsa-decomp-cutoff")?.value || "4.0");
    opts.startframe = parseInt(byId("mmgbsa-startframe")?.value || "1", 10);
    opts.endframe = parseInt(byId("mmgbsa-endframe")?.value || "-1", 10);
    opts.interval = parseInt(byId("mmgbsa-interval")?.value || "1", 10);
  }
  try {
    await fetch(`${API}/jobs/${state.currentJobId}/analysis/run/${kind}`, {
      method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(opts),
    });
  } catch (e) {
    appendConsoleLine("ERROR: " + e.message, true);
  }
  startAnalysisPolling();
  if (kind === "mmgbsa") startPolling(); // also stream gmx_MMPBSA's progress in the main console
}

function startAnalysisPolling() {
  if (state.analysisPollTimer) clearInterval(state.analysisPollTimer);
  state.analysisPollTimer = setInterval(pollAnalysisStatus, 1500);
  pollAnalysisStatus();
}
async function fetchAnalysisStatusOnce() { await pollAnalysisStatus(); }

async function pollAnalysisStatus() {
  if (!state.currentJobId) return;
  try {
    const res = await fetch(`${API}/jobs/${state.currentJobId}/analysis/status`);
    const data = await res.json();
    renderAnalysisResults(data);

    // Analysis errors (RMSD/RMSF/Rg/H-bonds/contacts/thermo/MM-GBSA) run
    // through a separate per-card status system, not the pipeline's
    // error_info/console-panel path — so previously a failed analysis was
    // only visible as a small pill on its own card, invisible if you were
    // on any other tab when it failed. Surface it the same way pipeline
    // failures are surfaced: force the console open and reuse the error
    // panel, so there's exactly one place errors always show up.
    Object.entries(data).forEach(([kind, r]) => {
      if (r && r.status === "error") {
        const failureKey = `analysis:${state.currentJobId}:${kind}:${r.error || ""}`;
        if (state.lastShownAnalysisErrorKey !== failureKey) {
          state.lastShownAnalysisErrorKey = failureKey;
          byId("console-wrap").classList.remove("collapsed");
          const errInfo = {
            step: `Analysis — ${kind}`,
            reason: r.error || "This analysis failed.",
            suggested_fix: "Switch to the Analysis tab to see this card, or re-run it after checking Production MD finished successfully.",
          };
          renderErrorPanel(errInfo);
          showGlobalErrorBanner(errInfo, "error");
        }
      }
    });

    const anyRunning = Object.values(data).some((v) => v.status === "running");
    if (!anyRunning && state.analysisPollTimer) {
      clearInterval(state.analysisPollTimer);
      state.analysisPollTimer = null;
    }
  } catch (e) { /* backend unreachable */ }
}

function statGrid(pairs) {
  return `<div class="stat-grid">${pairs.map(([k, v]) =>
    `<div class="stat-card"><div class="v">${v ?? "—"}</div><div class="k">${escapeHtml(k)}</div></div>`
  ).join("")}</div>`;
}
function miniTable(cols, rows) {
  let h = `<table class="mini-table"><tr>${cols.map((c) => `<th>${escapeHtml(c)}</th>`).join("")}</tr>`;
  rows.forEach((r) => {
    h += `<tr>${cols.map((c) => {
      const v = r[c];
      return `<td>${typeof v === "number" ? v.toFixed(2) : escapeHtml(v)}</td>`;
    }).join("")}</tr>`;
  });
  h += `</table>`;
  return h;
}

function renderAnalysisResults(data) {
  const kinds = ["rmsd", "rmsf", "rg", "contacts", "hbonds", "thermo", "sample", "mmgbsa", "active_site"];
  kinds.forEach((kind) => {
    const el = byId(`analysis-result-${kind}`);
    if (!el) return;
    const r = data[kind];
    if (!r) { el.innerHTML = ""; return; }
    if (r.status === "running") { el.innerHTML = `<div class="status-pill running">running…</div>`; return; }
    if (r.status === "error") {
      el.innerHTML = `<div class="status-pill error">error</div><div class="hint" style="color:var(--err)">${escapeHtml(r.error || "")}</div>`;
      return;
    }
    let html = `<div class="status-pill done">done</div>`;
    (r.files || []).filter((f) => f.endsWith(".png")).forEach((f) => {
      html += `<img class="result-img" src="${API}/jobs/${state.currentJobId}/file/${f}?t=${Date.now()}">`;
    });
    const s = r.summary || {};
    if (kind === "rmsd") html += statGrid([
      ["Mean backbone RMSD", s.mean_backbone_rmsd_A != null ? s.mean_backbone_rmsd_A.toFixed(2) + " Å" : null],
      ["Mean ligand RMSD", s.mean_ligand_rmsd_A != null ? s.mean_ligand_rmsd_A.toFixed(2) + " Å" : "n/a (no ligand)"],
    ]);
    else if (kind === "rg") html += statGrid([
      ["Mean Rg", s.mean_rg_A?.toFixed(2) + " Å"],
      ["Std dev", s.std_rg_A?.toFixed(2) + " Å"],
    ]);
    else if (kind === "thermo") html += statGrid([
      ["Mean Temp", s.mean_temperature_K?.toFixed(1) + " K"],
      ["Mean PE", s.mean_potential_energy_kJ_mol?.toFixed(0) + " kJ/mol"],
    ]);
    else if (kind === "hbonds") html += statGrid([
      ["Mean H-bonds / frame", s.mean_hbonds_per_frame?.toFixed(2)],
    ]);
    else if (kind === "rmsf" && s.most_flexible_residues) html += miniTable(["resid", "resname", "rmsf_A"], s.most_flexible_residues);
    else if (kind === "contacts" && s.top_contacts) html += miniTable(["resid", "resname", "pct_frames_in_contact"], s.top_contacts);
    else if (kind === "mmgbsa") {
      html += statGrid([
        ["ΔG binding", `${s.delta_g_binding_kcal_mol?.toFixed(2)} kcal/mol`],
        ["Std dev", `± ${s.delta_g_sd?.toFixed(2)}`],
        ["SEM", `± ${s.delta_g_sem?.toFixed(2)}`],
        ["Method", s.method],
      ]);
      if (s.components) {
        const rows = Object.entries(s.components).map(([name, v]) => ({ component: name, mean: v.mean, sd: v.sd }));
        html += miniTable(["component", "mean", "sd"], rows);
      }
      if (s.top_residues) {
        html += `<div class="hint" style="margin-top:6px;">Top contributing residues (by |ΔG|):</div>`;
        html += miniTable(["residue", "total_kcal_mol"], s.top_residues);
      }
      if (s.decomp_parse_warning) {
        html += `<div class="hint" style="color:var(--warn)">${escapeHtml(s.decomp_parse_warning)}</div>`;
      }
    }
    else if (kind === "sample") {
      state.sampleFrameCount = s.n_frames || state.sampleFrameCount;
      html += `<button class="run-btn secondary" onclick="loadSampleTrajectory()">Load in Viewer (frame scrubber)</button>`;
    }
    else if (kind === "active_site") {
      html += statGrid([
        ["% frames in active site", s.pct_frames_in_active_site?.toFixed(1) + "%"],
        ["Max displacement", s.max_displacement_A?.toFixed(2) + " Å"],
        ["Radius used", s.radius_A?.toFixed(1) + " Å"],
        ["First exit", s.first_exit_time_ps != null ? s.first_exit_time_ps.toFixed(0) + " ps" : "never"],
      ]);
      if (s.likely_unbound) {
        html += `<div class="hint" style="color:var(--warn)">Ligand spent more than half the trajectory outside the active site after first leaving it — this looks like a possible unbinding event, not just thermal jitter. Worth a closer look (e.g. re-check the docked pose, or extend/re-run MD).</div>`;
      }
      if (s.radius_source) html += `<div class="hint" style="margin-top:4px;">Radius source: ${escapeHtml(s.radius_source)}</div>`;
    }
    el.innerHTML = html;
  });
}

// ---------------------------------------------------------------------------
// Generic POST helper + log polling
// ---------------------------------------------------------------------------
// Paths that themselves control an already-running step (stop/restart/
// pause/resume/kill/cancel) rather than launching a new one — postJSON
// should NOT remember these as "the step to replay on Restart", or
// clicking Restart would just re-invoke Restart/Stop instead of the
// actual step.
const _STEP_CONTROL_PATH_RE = /\/(stop|restart|pause|resume|kill|cancel)(\/|$)/;

async function postJSON(path, body) {
  if (!state.currentJobId) {
    alert("Select or create a job first.");
    return null;
  }
  if (!_STEP_CONTROL_PATH_RE.test(path)) {
    // Remember the last "start a step" call for this job so the generic
    // Restart button can replay the exact same route + options after
    // clearing that step's output — see genericRestartStep().
    state.lastStepCall = { jobId: state.currentJobId, path, body };
  }
  let data = null;
  try {
    const res = await fetch(`${API}${path}`, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(body),
    });
    data = await res.json();
    if (data.error) {
      appendConsoleLine("ERROR: " + data.error, true);
    }
  } catch (e) {
    appendConsoleLine("ERROR: could not reach backend — " + e.message, true);
    reportClientError("could not reach backend for " + path + " — " + e.message, e.stack);
  }
  startPolling();
  return data;
}

function appendConsoleLine(text, isErr) {
  const c = byId("console");
  const line = document.createElement("div");
  if (isErr) line.className = "err-line";
  line.textContent = text;
  c.appendChild(line);
  c.scrollTop = c.scrollHeight;
}
function clearConsole() {
  byId("console").innerHTML = "";
  lastLogLength = 0;
}

// ---------------------------------------------------------------------------
// Generic Stop / Restart — works for every non-MD step (prep, ligand prep,
// pocket detection, docking, complex build, MM/GBSA, ...) since they all
// funnel through the backend's run_logged(), which now tracks a killable
// process + step name for all of them uniformly. MD Run stages keep their
// own dedicated Pause/Resume/Kill controls (checkpoint-based — see
// mdPause/mdResume/mdKill) since those support real resume; this generic
// pair intentionally only offers Stop (kill now) and Restart (kill + clear
// + rerun from scratch), per how the tool underneath actually behaves.
async function genericStopStep() {
  if (!state.currentJobId) return;
  const res = await fetch(`${API}/jobs/${state.currentJobId}/stop`, { method: "POST" });
  const data = await res.json().catch(() => null);
  if (data && data.message) appendConsoleLine(data.message, false);
}

async function genericRestartStep() {
  if (!state.currentJobId) return;
  if (!confirm("Stop this step (if running) and clear its previous output so it runs again from scratch?")) return;
  // Ask the backend which step is actually current (authoritative — not
  // just whatever the frontend last remembers), so Restart clears the
  // right files even if the tab was switched or the page was reloaded.
  let step = null;
  try {
    const logRes = await fetch(`${API}/jobs/${state.currentJobId}/log`);
    const logData = await logRes.json();
    step = logData.current_step_name || null;
  } catch (e) { /* fall through with step=null; backend just skips file cleanup */ }

  const clearRes = await fetch(`${API}/jobs/${state.currentJobId}/restart`, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ step }),
  });
  const clearData = await clearRes.json().catch(() => null);
  if (clearData && clearData.error) {
    appendConsoleLine("ERROR: " + clearData.error, true);
    return;
  }
  clearConsole();
  hideGlobalErrorBanner();
  renderErrorPanel(null);

  // Replay the exact same "start a step" call that most recently launched
  // work for this job, so Restart doesn't require re-filling any form —
  // it just runs the same step again with the same options.
  const last = state.lastStepCall;
  if (last && last.jobId === state.currentJobId) {
    await postJSON(last.path, last.body);
  } else {
    appendConsoleLine("Cleared. Click the step's Run button again to start it fresh.", false);
    await refreshFiles();
  }
}

function updateGenericProgressUI(data) {
  const stopBtn = byId("generic-stop-btn");
  const restartBtn = byId("generic-restart-btn");
  const wrap = byId("generic-progress-wrap");
  const bar = byId("generic-progress-bar");
  const text = byId("generic-progress-text");
  const pctEl = byId("generic-progress-pct");
  if (!stopBtn || !wrap) return;

  const isMdTab = state.activeTab === "md";
  const running = data.status === "running";

  // The MD Run tab has its own Pause/Resume/Kill row + its own progress
  // bar (real ns/day + ETA from checkpoints) — don't show the generic
  // controls on top of those to avoid two bars/two Stop buttons at once.
  if (isMdTab) {
    stopBtn.style.display = "none";
    restartBtn.style.display = "none";
    wrap.style.display = "none";
    return;
  }

  stopBtn.style.display = running ? "inline-block" : "none";
  restartBtn.style.display = (state.currentJobId && data.status !== "idle") ? "inline-block" : "none";

  if (!running) {
    wrap.style.display = "none";
    return;
  }
  wrap.style.display = "block";
  const pct = typeof data.progress_pct === "number" ? data.progress_pct : 0;
  const indeterminate = !!data.progress_indeterminate;
  bar.style.width = Math.max(2, Math.min(100, pct)) + "%";
  bar.classList.toggle("indeterminate", indeterminate);
  pctEl.textContent = indeterminate ? "" : Math.round(pct) + "%";
  const elapsed = typeof data.elapsed_seconds === "number" ? data.elapsed_seconds : 0;
  const mins = Math.floor(elapsed / 60), secs = Math.floor(elapsed % 60);
  const elapsedStr = `${mins}:${String(secs).padStart(2, "0")} elapsed`;
  text.textContent = (data.current_step_name ? data.current_step_name + " — " : "") + elapsedStr;
}

// ---------------------------------------------------------------------------
// Step-failure diagnostics panel — turns the backend's structured
// error_info (see run_logged()/job_finish()/_diagnose_failure() in app.py)
// into a readable "what failed, which file, how to fix it" block instead of
// making the person scroll the raw console for the one line that matters.
// ---------------------------------------------------------------------------
let lastRenderedErrorKey = null;
let errorPanelDismissed = false;

function renderErrorPanel(errorInfo) {
  const panel = byId("error-panel");
  if (!panel) return;
  if (!errorInfo) {
    panel.classList.remove("show");
    panel.innerHTML = "";
    lastRenderedErrorKey = null;
    errorPanelDismissed = false;
    return;
  }
  // Re-show automatically whenever a *new* failure comes in, even if the
  // person dismissed a previous one for this job.
  const key = JSON.stringify([errorInfo.step, errorInfo.reason, errorInfo.returncode]);
  if (key !== lastRenderedErrorKey) {
    errorPanelDismissed = false;
    lastRenderedErrorKey = key;
  }
  if (errorPanelDismissed) return;

  const fileLine = [
    errorInfo.input_file ? `reading <b>${escapeHtml(errorInfo.input_file)}</b>` : null,
    errorInfo.output_file ? `writing <b>${escapeHtml(errorInfo.output_file)}</b>` : null,
  ].filter(Boolean).join(", ");

  panel.innerHTML = `
    <div class="ep-head"><span class="ep-icon">⚠</span> Step failed: ${escapeHtml(errorInfo.step || "unknown step")}
      <button class="ep-dismiss" onclick="dismissErrorPanel()">Dismiss</button></div>
    <div class="ep-row"><span class="ep-label">What failed:</span><span class="ep-value">${escapeHtml(errorInfo.reason || "Unknown error.")}</span></div>
    ${fileLine ? `<div class="ep-row"><span class="ep-label">File:</span><span class="ep-value mono">${fileLine}</span></div>` : ""}
    ${errorInfo.command ? `<div class="ep-row"><span class="ep-label">Command:</span><span class="ep-value mono">${escapeHtml(errorInfo.command)}</span></div>` : ""}
    <div class="ep-fix"><span class="ep-label">How to fix:</span> <span class="ep-value">${escapeHtml(errorInfo.suggested_fix || "See the console log below for detail.")}</span></div>
    <div class="ep-actions">
      <button onclick="copyErrorDetails()">Copy details</button>
      <button onclick="exportErrorLog()">Export full error log</button>
      ${errorInfo.output_file ? `<button onclick="scrollConsoleToBottom()">Jump to log</button>` : ""}
    </div>`;
  panel.classList.add("show");
  panel._lastErrorInfo = errorInfo;
}

function dismissErrorPanel() {
  errorPanelDismissed = true;
  const panel = byId("error-panel");
  if (panel) panel.classList.remove("show");
}

// ---------------------------------------------------------------------------
// GLOBAL JOB-FAILURE BANNER — shown from any tab whenever the active job's
// status flips to "error", so a fatal pipeline error can't pass by unnoticed
// just because the console pane isn't the tab currently in view. Driven from
// pollLog(); dismissal is per-failure (a new failure re-shows it even if a
// previous one was dismissed for this job), matching the error panel.
// ---------------------------------------------------------------------------
let globalErrorBannerDismissed = false;
let lastGlobalErrorKey = null;

function showGlobalErrorBanner(errorInfo, status) {
  const banner = byId("global-error-banner");
  const text = byId("global-error-text");
  if (!banner || !text) return;
  const key = JSON.stringify([errorInfo && errorInfo.step, errorInfo && errorInfo.reason, status]);
  if (key !== lastGlobalErrorKey) {
    globalErrorBannerDismissed = false;
    lastGlobalErrorKey = key;
  }
  if (globalErrorBannerDismissed) return;
  const step = (errorInfo && errorInfo.step) || "a pipeline step";
  const reason = (errorInfo && errorInfo.reason) || "Job failed.";
  text.textContent = `${step}: ${reason}`;
  banner.style.display = "flex";
}

function hideGlobalErrorBanner() {
  const banner = byId("global-error-banner");
  if (banner) banner.style.display = "none";
  lastGlobalErrorKey = null;
}

function wireGlobalErrorBanner() {
  const viewLogBtn = byId("geb-view-log");
  const dismissBtn = byId("geb-dismiss");
  if (viewLogBtn) {
    viewLogBtn.addEventListener("click", () => {
      byId("console-wrap").classList.remove("collapsed");
      scrollConsoleToBottom();
      const banner = byId("global-error-banner");
      if (banner) banner.style.display = "none";
    });
  }
  if (dismissBtn) {
    dismissBtn.addEventListener("click", () => {
      globalErrorBannerDismissed = true;
      const banner = byId("global-error-banner");
      if (banner) banner.style.display = "none";
    });
  }
}

function scrollConsoleToBottom() {
  const c = byId("console");
  if (c) c.scrollTop = c.scrollHeight;
}

function copyErrorDetails() {
  const panel = byId("error-panel");
  const info = panel && panel._lastErrorInfo;
  if (!info) return;
  const text = [
    `Step: ${info.step || "unknown"}`,
    info.input_file ? `Input file: ${info.input_file}` : null,
    info.output_file ? `Output file: ${info.output_file}` : null,
    info.command ? `Command: ${info.command}` : null,
    `Reason: ${info.reason || ""}`,
    `Suggested fix: ${info.suggested_fix || ""}`,
    info.log_excerpt ? `\nLog excerpt:\n${info.log_excerpt}` : null,
  ].filter(Boolean).join("\n");
  if (navigator.clipboard && navigator.clipboard.writeText) {
    navigator.clipboard.writeText(text).then(
      () => appendConsoleLine("Copied error details to clipboard.", false),
      () => appendConsoleLine("Could not copy to clipboard — select the error panel text manually.", true)
    );
  } else {
    appendConsoleLine("Clipboard API unavailable in this browser — select the error panel text manually.", true);
  }
}

let lastLogLength = 0;
function startPolling() {
  if (state.pollTimer) clearInterval(state.pollTimer);
  lastLogLength = 0;
  byId("console").innerHTML = "";
  renderErrorPanel(null);
  state.pollTimer = setInterval(pollLog, 1000);
  pollLog();
}

async function pollLog() {
  if (!state.currentJobId) return;
  try {
    const res = await fetch(`${API}/jobs/${state.currentJobId}/log`);
    const data = await res.json();
    const pill = byId("console-status");
    pill.textContent = data.status;
    pill.className = "status-pill " + data.status;

    if (data.log.length > lastLogLength) {
      const c = byId("console");
      for (let i = lastLogLength; i < data.log.length; i++) {
        appendConsoleLine(data.log[i], data.log[i].toLowerCase().includes("error"));
      }
      lastLogLength = data.log.length;
    }
    if (data.status === "error") {
      // The error panel lives inside #console-wrap, so if the console is
      // collapsed (there's a toggle for that) a job failure renders into a
      // height:0 container and is completely invisible — which is exactly
      // what reads as a silent freeze instead of a visible failure. Force
      // the console open whenever a fatal error comes in so this panel is
      // always seen, regardless of which tab is active or whether the
      // console was collapsed before the job failed.
      byId("console-wrap").classList.remove("collapsed");
      renderErrorPanel(data.error_info || null);
      showGlobalErrorBanner(data.error_info || null, data.status);
    } else if (["done", "killed", "idle"].includes(data.status)) {
      renderErrorPanel(null);
      hideGlobalErrorBanner();
    }
    if (state.activeTab === "md") renderMdPerf(data);
    updateGenericProgressUI(data);
    if (["done", "error", "paused", "killed"].includes(data.status)) {
      await fetchJobs(); // refresh stage tags
      renderJobList();
      await refreshFiles(); // newly produced files should show up immediately
      if (data.status === "done" && ["dock", "complex", "ligand"].includes(state.activeTab)) {
        // Docking and ligand parameterization can trigger an active-site
        // check/auto-alignment (see backend) — refresh the sphere + the
        // panel's status readout so a correction is visible without a
        // manual re-check.
        await refreshActiveSite();
        renderStagePanel();
      }
      if (state.activeTab === "dock") loadDockingPoses();
      if (state.activeTab === "ligand") loadLigandVariants();
      if (state.pocketDetectRunning && data.status === "done") {
        state.pocketDetectRunning = false;
        await loadPocketDetectResults();
      } else if (state.pocketDetectRunning && ["error", "killed"].includes(data.status)) {
        state.pocketDetectRunning = false;
      }
    }
  } catch (e) {
    // backend unreachable — leave last known state, checkBackend() handles the banner
  }
}

// ---------------------------------------------------------------------------
// File list + Structure Hierarchy + 3D viewer (3Dmol.js)
// ---------------------------------------------------------------------------
async function refreshFiles() {
  if (!state.currentJobId) return;
  const primarySel = byId("viewer-file-select");
  const overlaySel = byId("viewer-overlay-select");
  const prevPrimary = primarySel.value;
  const prevOverlay = overlaySel.value;
  primarySel.innerHTML = `<option value="">— select a structure file —</option>`;
  overlaySel.innerHTML = `<option value="">— no ligand overlay —</option>`;
  try {
    const res = await fetch(`${API}/jobs/${state.currentJobId}/files`);
    const files = await res.json();
    state.jobFiles = files;
    const structureFiles = files.filter((f) => /\.(pdb|gro)$/i.test(f));
    structureFiles.forEach((f) => {
      const opt1 = document.createElement("option");
      opt1.value = f; opt1.textContent = f;
      primarySel.appendChild(opt1);
      const opt2 = document.createElement("option");
      opt2.value = f; opt2.textContent = f;
      overlaySel.appendChild(opt2);
    });
    if (structureFiles.includes(prevPrimary)) primarySel.value = prevPrimary;
    else if (structureFiles.length) primarySel.value = structureFiles[structureFiles.length - 1];
    if (structureFiles.includes(prevOverlay)) overlaySel.value = prevOverlay;
    renderHierarchy(files);
  } catch (e) {
    /* backend unreachable */
  }
}

function categorizeFile(name) {
  const lower = name.toLowerCase();
  if (/(ligand|pose|reference_ligand)/.test(lower) && /\.(pdb|pdbqt|mol2|sdf|mol)$/.test(lower)) return "Ligand / Poses";
  if (/\.(dcd|xtc|trr)$/.test(lower) || lower === "trajectory_sample.pdb" || lower === "production.chk") return "Trajectory";
  if (/\.(pdb|gro)$/.test(lower)) return "Protein / Complex Structures";
  if (/\.(top|prmtop|inpcrd|mol2|frcmod|mdp)$/.test(lower)) return "Topology / Parameters";
  if (/\.(png|csv|json|log|txt)$/.test(lower)) return "Logs / Results";
  return "Other";
}

function renderHierarchy(files) {
  const el = byId("hierarchy");
  if (!files.length) {
    el.innerHTML = `<div class="hierarchy-empty">No files yet — upload a structure or run a pipeline step.</div>`;
    return;
  }
  const groups = {};
  files.forEach((f) => {
    const g = categorizeFile(f);
    (groups[g] = groups[g] || []).push(f);
  });
  const order = ["Protein / Complex Structures", "Ligand / Poses", "Trajectory", "Topology / Parameters", "Logs / Results", "Other"];
  const primaryVal = byId("viewer-file-select")?.value;
  const overlayVal = byId("viewer-overlay-select")?.value;

  let html = "";
  order.filter((g) => groups[g]).forEach((g) => {
    html += `<div class="tree-node folder"><span class="icon">▾</span> ${escapeHtml(g)}</div>`;
    groups[g].forEach((f) => {
      const isStructure = /\.(pdb|gro)$/i.test(f);
      const active = f === primaryVal || f === overlayVal;
      html += `<div class="tree-node${active ? " on" : ""}" onclick="hierarchyFileClick('${escapeHtml(f).replace(/'/g, "\\'")}')" title="${isStructure ? "Click to load in viewer" : "Click to open/download"}">
        <span class="chk"></span><span class="icon">${isStructure ? "◇" : "▤"}</span>
        <span class="fname">${escapeHtml(f)}</span>
      </div>`;
    });
  });
  el.innerHTML = html;
}

function hierarchyFileClick(filename) {
  if (/\.(pdb|gro)$/i.test(filename)) {
    const looksLikeLigand = /(ligand|pose)/i.test(filename) && filename.toLowerCase() !== "solvated_complex.pdb" && filename.toLowerCase() !== "final_frame.pdb";
    if (looksLikeLigand) {
      byId("viewer-overlay-select").value = filename;
      loadOverlayIntoViewer();
    } else {
      byId("viewer-file-select").value = filename;
      loadCurrentIntoViewer();
    }
  } else {
    window.open(`${API}/jobs/${state.currentJobId}/file/${filename}`, "_blank");
  }
}

function initViewer() {
  const container = byId("viewer");
  viewer = $3Dmol.createViewer(container, { backgroundColor: "#0e0f11" });
  state.primaryModelRef = null;
  state.overlayModelRef = null;
}

function removeEmptyState() {
  const emptyState = byId("viewer-empty");
  if (emptyState) emptyState.remove();
}

function resetViewer() {
  if (viewer) { viewer.clear(); viewer.render(); }
  state.primaryModelRef = null;
  state.overlayModelRef = null;
  state.gridBox.shapes = [];
  byId("viewer-title").textContent = "no job selected";
  const c = byId("center-panel");
  if (!byId("viewer-empty")) {
    const div = document.createElement("div");
    div.className = "empty-state"; div.id = "viewer-empty";
    div.innerHTML = `<div class="big">No structure loaded</div><div class="small">Select a structure file and click "Load in Viewer".</div>`;
    byId("viewer").appendChild(div);
  }
  hideFrameSlider();
}

// BUGFIX: switching between jobs previously left the 3D viewer(s) showing
// whatever structure/overlay/grid-box/pocket-mesh belonged to the
// PREVIOUS job — selectJob() never cleared any viewer state, only the
// explicit "close job" path did (via resetViewer()). That meant:
//   - the main viewer kept rendering the old job's molecule until the
//     person manually picked a new file from the dropdown;
//   - the split-compare panes kept showing the old job's before/after
//     structures even after switching jobs;
//   - the docking grid box (position/size/visibility) and any pocket-
//     detection overlays carried over into the new job, which is
//     actively misleading since those coordinates are meaningless for a
//     different receptor.
// This clears all of that so a freshly selected job always starts from a
// clean viewer, matching its own (still-unloaded) files.
function resetViewerStateForJobSwitch() {
  if (viewer) { viewer.clear(); viewer.render(); }
  state.primaryModelRef = null;
  state.overlayModelRef = null;

  // Grid box: clear shapes and hide/reset — a new job's docking box (if
  // any) is re-established from its own saved settings, not carried over.
  state.gridBox.shapes = [];
  state.gridBox.visible = false;
  state.gridBox.center = [0, 0, 0];
  state.gridBox.size = [20, 20, 20];
  const gbCheck = byId("viewer-gridbox-check"); if (gbCheck) gbCheck.checked = false;
  const readout = byId("grid-box-readout"); if (readout) readout.textContent = "";

  // Active-site sphere: same story — per-job, re-fetched via
  // refreshActiveSite() once the new job is selected (see selectJob).
  state.activeSite = null;
  state.activeSiteShapes = [];
  const asReadout = byId("active-site-readout");
  if (asReadout) asReadout.textContent = "No active site defined yet — center the box above on a reference ligand or pocket residues.";
  const asCheckResult = byId("active-site-check-result");
  if (asCheckResult) asCheckResult.innerHTML = "";

  // Pocket-detection overlays are per-job (fpocket results reference files
  // that only exist in the old job's folder), so drop all of it rather
  // than risk fetching a same-named-but-wrong file from the new job.
  state.pocketSites = [];
  state.pocketSiteVisible = {};
  state.pocketSiteShapes = {};
  const pocketPanel = byId("pocket-detect-results");
  if (pocketPanel) pocketPanel.innerHTML = "";

  // Split-compare panes: clear both so a lingering before/after pair from
  // the previous job doesn't stay on screen.
  if (splitViewerBefore) { try { splitViewerBefore.clear(); splitViewerBefore.render(); } catch (e) {} }
  if (splitViewerAfter) { try { splitViewerAfter.clear(); splitViewerAfter.render(); } catch (e) {} }
  const lb = byId("split-label-before"); if (lb) lb.textContent = "BEFORE";
  const la = byId("split-label-after"); if (la) la.textContent = "AFTER";

  removeEmptyState();
  if (!byId("viewer-empty")) {
    const div = document.createElement("div");
    div.className = "empty-state"; div.id = "viewer-empty";
    div.innerHTML = `<div class="big">No structure loaded</div><div class="small">Select a structure file and click "Load in Viewer".</div>`;
    byId("viewer").appendChild(div);
  }
  hideFrameSlider();
}

async function loadCurrentIntoViewer() {
  const filename = byId("viewer-file-select").value;
  if (!filename || !state.currentJobId) return;
  hideFrameSlider();
  byId("viewer-title").textContent = `${filename} — job ${state.currentJobId}`;
  removeEmptyState();

  const url = `${API}/jobs/${state.currentJobId}/file/${filename}`;
  try {
    const res = await fetch(url);
    const text = await res.text();
    const format = filename.endsWith(".gro") ? "gro" : "pdb";

    if (!viewer) initViewer();
    if (state.primaryModelRef) { try { viewer.removeModel(state.primaryModelRef); } catch (e) {} state.primaryModelRef = null; }
    if (state.overlayModelRef) { try { viewer.removeModel(state.overlayModelRef); } catch (e) {} state.overlayModelRef = null; }

    state.primaryModelRef = viewer.addModel(text, format);
    applyViewerStyle();

    const overlayFile = byId("viewer-overlay-select").value;
    if (overlayFile) await addOverlayModel(overlayFile);

    redrawGridBoxIfVisible();
    redrawPocketSiteOverlaysIfVisible();
    drawActiveSiteSphere();
    viewer.zoomTo();
    viewer.render();
  } catch (e) {
    appendConsoleLine("ERROR loading structure into viewer: " + e.message, true);
  }
}

async function loadOverlayIntoViewer() {
  const filename = byId("viewer-overlay-select").value;
  if (!viewer || !state.primaryModelRef) {
    // No primary structure loaded yet — load the overlay as primary instead so
    // the user still sees something rather than nothing happening.
    if (filename) {
      byId("viewer-file-select").value = "";
      const sel = byId("viewer-file-select");
      if (![...sel.options].some((o) => o.value === filename)) {
        const opt = document.createElement("option"); opt.value = filename; opt.textContent = filename; sel.appendChild(opt);
      }
      sel.value = filename;
      await loadCurrentIntoViewer();
    }
    return;
  }
  if (!filename) {
    if (state.overlayModelRef) { try { viewer.removeModel(state.overlayModelRef); } catch (e) {} state.overlayModelRef = null; viewer.render(); }
    return;
  }
  await addOverlayModel(filename);
  viewer.render();
}

async function addOverlayModel(filename) {
  if (!state.currentJobId) return;
  try {
    const res = await fetch(`${API}/jobs/${state.currentJobId}/file/${filename}`);
    const text = await res.text();
    const format = filename.endsWith(".gro") ? "gro" : "pdb";
    if (state.overlayModelRef) { try { viewer.removeModel(state.overlayModelRef); } catch (e) {} state.overlayModelRef = null; }
    state.overlayModelRef = viewer.addModel(text, format);
    state.overlayModelRef.setStyle({}, { stick: { colorscheme: "magentaCarbon", radius: 0.22 } });
    viewer.zoomTo();
  } catch (e) {
    appendConsoleLine("ERROR loading ligand overlay: " + e.message, true);
  }
}

function applyViewerStyle() {
  if (!viewer || !state.primaryModelRef) return;
  const style = byId("viewer-style").value;
  const styleMap = {
    cartoon: { cartoon: { color: "spectrum" } },
    stick: { stick: {} },
    line: { line: {} },
    sphere: { sphere: {} },
  };
  // BUGFIX: this used to call state.primaryModelRef.getID() and pass that
  // into viewer.setStyle({model: pid}, ...) — but GLModel has no getID()
  // method, so `pid` was always undefined. An undefined model selector
  // matches EVERY model in the viewer, not just the primary one, so
  // restyling the primary structure was silently restyling the ligand
  // overlay too (and the water-surface toggle could pick up the wrong
  // model). Calling .setStyle()/.addStyle() directly on the GLModel object
  // is the documented, correct way to scope styling to just that model.
  state.primaryModelRef.setStyle({}, styleMap[style]);
  // Any HETATM group that isn't water gets its own visible stick style —
  // not just resn "LIG" (a name that only literally shows up for ligands
  // WE generated). A cocrystallized ligand pulled straight out of a PDB
  // keeps its real PDB residue name (e.g. AQ4, STI, ATP...), so styling
  // only "LIG" left every real cocrystallized ligand invisible/default.
  state.primaryModelRef.setStyle(
    { hetflag: true, not: { resn: ["HOH", "WAT", "SOL", "TIP", "TIP3", "TIP4"] } },
    { stick: { colorscheme: "magentaCarbon", radius: 0.25 } },
  );
  viewer.removeAllSurfaces();
  if (byId("viewer-water-surface")?.checked) {
    // addSurface's selector is scoped through the viewer (not the model
    // object), and does accept a numeric model id — GLModel exposes this
    // as the `.id` property (distinct from the non-existent getID()).
    const pid = state.primaryModelRef.id;
    viewer.addSurface($3Dmol.SurfaceType.VDW, { opacity: 0.25, color: "skyblue" }, { model: pid, resn: ["WAT", "HOH", "SOL"] });
  }
  viewer.render();
}

// ---------------------------------------------------------------------------
// Interactive trajectory viewer (frame scrubber for trajectory_sample.pdb)
// ---------------------------------------------------------------------------
async function loadSampleTrajectory() {
  if (!state.currentJobId) return;
  try {
    const res = await fetch(`${API}/jobs/${state.currentJobId}/file/trajectory_sample.pdb`);
    if (!res.ok) { appendConsoleLine("ERROR: trajectory_sample.pdb not found — run 'Sample Trajectory' first.", true); return; }
    const text = await res.text();

    if (!viewer) initViewer();
    removeEmptyState();
    viewer.clear();
    state.primaryModelRef = null;
    state.overlayModelRef = null;

    viewer.addModelsAsFrames(text, "pdb");
    viewer.setStyle({}, { cartoon: { color: "lightgray" } });
    viewer.addStyle({ resn: "LIG" }, { stick: { colorscheme: "magentaCarbon" } });
    viewer.setFrame(0);
    redrawGridBoxIfVisible();
    viewer.zoomTo();
    viewer.render();

    state.currentFrame = 0;
    state.frameCount = state.sampleFrameCount || 20;
    const slider = byId("frame-slider");
    slider.max = Math.max(0, state.frameCount - 1);
    slider.value = 0;
    byId("frame-slider-wrap").style.display = "flex";
    byId("viewer-title").textContent = `trajectory_sample.pdb — job ${state.currentJobId}`;
    updateFrameLabel();
  } catch (e) {
    appendConsoleLine("ERROR loading trajectory: " + e.message, true);
  }
}

function setFrame(i) {
  if (!viewer) return;
  state.currentFrame = Math.max(0, Math.min(state.frameCount - 1, i));
  viewer.setFrame(state.currentFrame);
  viewer.render();
  const slider = byId("frame-slider");
  if (slider) slider.value = state.currentFrame;
  updateFrameLabel();
}
function stepFrame(delta) { setFrame(state.currentFrame + delta); }
function updateFrameLabel() {
  const label = byId("frame-label");
  if (label) label.textContent = `frame ${state.currentFrame + 1}/${state.frameCount}`;
}
function toggleFramePlay() {
  const btn = byId("frame-play-btn");
  if (state.framePlaying) {
    clearInterval(state.frameTimer);
    state.framePlaying = false;
    btn.textContent = "▶";
  } else {
    state.framePlaying = true;
    btn.textContent = "⏸";
    state.frameTimer = setInterval(() => {
      let n = state.currentFrame + 1;
      if (n >= state.frameCount) n = 0;
      setFrame(n);
    }, 400);
  }
}
function hideFrameSlider() {
  const wrap = byId("frame-slider-wrap");
  if (wrap) wrap.style.display = "none";
  if (state.framePlaying) { clearInterval(state.frameTimer); state.framePlaying = false; const btn = byId("frame-play-btn"); if (btn) btn.textContent = "▶"; }
}

// ---------------------------------------------------------------------------
// Init
// ---------------------------------------------------------------------------
window.addEventListener("DOMContentLoaded", () => {
  initViewer();
  checkBackend();
  fetchJobs();
  renderStagePanel();
  wireGlobalErrorBanner();
  setInterval(checkBackend, 8000);
});
window.addEventListener("resize", () => {
  if (viewer) { viewer.resize(); viewer.render(); }
});
