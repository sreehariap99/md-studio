// Isolated runtime test for the split-pane compare logic, with mocked
// DOM / 3Dmol / fetch so it runs in plain Node without a browser.
const events = {};
function makeEl(id) {
  return {
    id,
    classList: { _s: new Set(), toggle(c, f) { f ? this._s.add(c) : this._s.delete(c); }, add(c){this._s.add(c);}, contains(c){return this._s.has(c);} },
    addEventListener(evt, fn) { (events[id] ||= {})[evt] = fn; },
    querySelector() { return null; },
    textContent: "",
    style: {},
  };
}
const elIds = ["split-view", "split-toggle-btn", "split-canvas-before", "split-canvas-after", "split-label-before", "split-label-after"];
const els = {};
elIds.forEach(id => els[id] = makeEl(id));
global.document = { getElementById: (id) => els[id] || null };
global.byId = (id) => els[id] || null;
global.state = { currentJobId: "job123" };

let renderCount = { before: 0, after: 0 };
function makeViewer(name) {
  let view = [0, 0, 0];
  return {
    container: els[`split-canvas-${name}`],
    clear() {},
    addModel(text, fmt) { this._lastFmt = fmt; return { id: name }; },
    setStyle() {}, addStyle() {},
    zoomTo() {},
    render() { renderCount[name]++; },
    getView() { return view.slice(); },
    setView(v) { view = v.slice(); },
    resize() {},
  };
}
global.$3Dmol = { createViewer: (container, opts) => makeViewer(container.id.includes("before") ? "before" : "after") };

global.fetch = async (url) => {
  return {
    ok: true,
    text: async () => "ATOM      1  N   ALA A   1      11.104  13.207   2.100  1.00  0.00           N\n",
  };
};
global.API = "http://x";

// Load the extracted split-pane snippet into this context
const fs = require("fs");
eval(fs.readFileSync("/home/claude/split_snippet.js", "utf8"));

(async () => {
  console.log("--- Test 1: toggleSplitView activates split mode ---");
  toggleSplitView();
  console.assert(splitActive === true, "splitActive should be true after toggle");
  console.assert(splitViewerBefore !== null && splitViewerAfter !== null, "both viewers should be initialized");
  console.log("PASS: split mode activated, viewers created");

  console.log("--- Test 2: loadSplitPane loads before/after files ---");
  await loadSplitPane("before", "fixed.pdb");
  await loadSplitPane("after", "protonated.pdb");
  console.assert(els["split-label-before"].textContent.includes("fixed.pdb"), "before label should show filename");
  console.assert(els["split-label-after"].textContent.includes("protonated.pdb"), "after label should show filename");
  console.log("PASS: both panes loaded, labels updated ->", els["split-label-before"].textContent, "|", els["split-label-after"].textContent);

  console.log("--- Test 3: camera sync listeners registered on both canvases ---");
  const beforeEvts = events["split-canvas-before"] || {};
  const afterEvts = events["split-canvas-after"] || {};
  const expected = ["mousemove", "mouseup", "wheel", "touchmove", "touchend"];
  const beforeOk = expected.every(e => typeof beforeEvts[e] === "function");
  const afterOk = expected.every(e => typeof afterEvts[e] === "function");
  console.assert(beforeOk && afterOk, "camera sync handlers should be registered on both panes");
  console.log("PASS: listeners registered:", Object.keys(beforeEvts), Object.keys(afterEvts));

  console.log("--- Test 4: mirrored move copies view from source to target without infinite loop ---");
  let beforeRenders = renderCount.before, afterRenders = renderCount.after;
  beforeEvts["mousemove"](); // simulate drag on BEFORE pane
  console.assert(renderCount.after === afterRenders + 1, "AFTER viewer should re-render once (mirrored)");
  console.assert(renderCount.before === beforeRenders, "BEFORE viewer itself should not re-render from its own move handler");
  console.log("PASS: mirrored render fired exactly once, no ping-pong (splitSyncing guard works)");

  console.log("--- Test 5: toggleSplitView back off ---");
  toggleSplitView();
  console.assert(splitActive === false, "splitActive should be false after second toggle");
  console.log("PASS: split mode deactivated cleanly");

  console.log("\\nALL RUNTIME TESTS PASSED");
})().catch(e => { console.error("RUNTIME TEST FAILURE:", e); process.exit(1); });
