# MD Studio — Extension Guide (updated)

## Done in this pass (backend/app.py, frontend/static/js/app.js)

**Critical fix — the backend could not start at all.** Two functions were
both named `pocket_select_cocrystallized` and both registered on
`@app.route("/api/jobs/<job_id>/pocket/select_cocrystallized")` — a leftover
from an earlier (`resn`/`chain`/`resi`, fed by `/pocket/candidates`) version
that never got removed when the newer (`resn`/`chain`/`resseq`, fed by
`/pdb/heteroatoms`) version was added. Flask raises `AssertionError: View
function mapping is overwriting an existing endpoint function` on duplicate
endpoint names, at import time — so this "verified" zip's backend would
crash before serving a single request. Confirmed by reproducing the crash
in isolation, then confirmed the frontend (`selectCocrystallizedLigand` in
app.js) only ever calls the `resseq` version. Removed the dead first
definition; verified via AST parsing that no duplicate `(path, function
name)` route pairs remain, and `python3 -m py_compile app.py` passes.
**This should have been caught earlier — worth double-checking any other
merge-related duplication if you hand code back and forth across sessions.**

**Pocket overlay upgraded from marker spheres to real cavity meshes.**
`pocketN_atm.pdb` (already referenced in the API response as `atom_file`)
contains the actual receptor atoms lining that cavity — not synthetic
points — so `togglePocketSite()` now fetches that file, loads it as its own
hidden 3Dmol model, and runs `viewer.addSurface($3Dmol.SurfaceType.VDW, ...)`
scoped to just those atoms. This traces the pocket's real shape with correct
per-element VDW radii, rather than a sphere at the centroid. Falls back to
the old sphere marker if the atom file fetch or surface render fails, so a
pocket never silently disappears.
- Side effect caught and fixed: `applyViewerStyle()` calls
  `viewer.removeAllSurfaces()` on every structure reload, which would have
  silently wiped these new mesh overlays (the old sphere shapes were
  unaffected by this, since they aren't "surfaces"). Added
  `redrawPocketSiteOverlaysIfVisible()`, mirroring the existing
  `redrawGridBoxIfVisible()` pattern, called right after `applyViewerStyle()`
  in `loadStructure()` so any toggled-on pockets survive a reload.

**Catalytic-residue-aware classification.** `GET
/pocket/detect/results` now accepts optional `?catalytic_residues=45,102,145`
(+ optional `&catalytic_chain=A`) query params. When given, the pocket
nearest those residues' centroid (via MDAnalysis on the prepared protein
structure) is labeled orthosteric — a stronger signal than reference-ligand
distance, since a crystallized ligand's pose isn't always the catalytically
relevant one. Falls back to reference-ligand distance if no catalytic
residues are supplied, and to `unclassified` if neither signal is available
— same graceful degradation as before. A text field ("Known catalytic
residue numbers") was added to the fpocket panel in app.js, and its value is
passed through as the query param when fetching results. The
`classification_note` returned now says which basis was actually used.

**What I did *not* verify:** `fpocket` itself still isn't installable in
this sandbox (bioconda-only, no conda path here), so the fpocket-detection
route was checked by static analysis (`py_compile`, `node --check`, AST
route-collision scan) only, not a live run. Same caveat as the prior pass —
treat pocket-finding output as unverified until you run it once for real.

## Still open

**No results caching across page reloads.** `state.pocketSites` is
in-memory only. The underlying fpocket output on disk persists, so a "load
last results" button that re-calls `/pocket/detect/results` (cheap, no
re-run needed) would fix this — not built yet.

**GROMACS fixes are unverified against a live toolchain.** The three fixes
from the prior pass (chain-ID split before `pdb2gmx`, `-at gaff2` on
`antechamber`, `topol.top` snapshot/restore around solvate/genion) read
correctly against your error log's three failure modes, but there's no
GROMACS installed in my sandbox to actually run the pipeline end-to-end.
Worth a real run on your Colab before assuming they're fully closed.

**Runtime boot test still not done.** I verified statically (no duplicate
Flask endpoints, clean `py_compile`) but never actually started the Flask
app, since it needs `rdkit`, `MDAnalysis`, and `dimorphite_dl` installed —
heavier than fit in this pass. If you hit an import error I haven't seen,
it'll be in one of those three.
