// Home page live demo. One example document at a time, shown as Typst,
// Markdown and .esm JSON. The source being shown is rendered: Typst as Typst
// pages, Markdown as HTML (the .esm tab shows its Markdown form as HTML). The
// model's simulation animates the hero map.
//
// Until a reader edits, everything shown was pre-built at site build by
// tools/demo_build.mjs (static/demo/<id>/: the three sources, the Typst
// pages, the animation frames). The first edit starts EarthSciAST's wasm
// build in two Web Workers (esm-worker.js): one re-reads the edited document
// and prints the other forms, the other re-solves the model. typst.ts loads
// only when an edited document is shown on the Typst tab.
//
// Config: data/demo.toml, inlined by layouts/index.html as #demo-config.

import { FieldPlayer, cssGradient, formatValue } from './field.js';
import { renderMarkdown } from './render.js';
import { renderTypst } from './typst.js';

const cfg = JSON.parse(document.getElementById('demo-config').textContent);
const S = cfg.settings;
const EX = cfg.examples;
const root = document.getElementById('demo');
const $ = (s) => root.querySelector(s);
const $$ = (s) => Array.from(root.querySelectorAll(s));
const abs = (p) => new URL(cfg.base + p, location.href).href;
const demoUrl = (id, f) => abs(S.demo + id + '/' + f);
const EXT = { typst: 'typ', markdown: 'md', esm: 'esm' };

// ---------- workers (started on the first edit) ----------
class EsmWorker {
  constructor() { this.n = 0; this.pending = new Map(); this.start(); }
  start() {
    this.w = new Worker(new URL('./esm-worker.js', import.meta.url), { type: 'module' });
    this.w.onmessage = (e) => {
      const { id } = e.data, p = this.pending.get(id);
      if (!p) return;
      if ('progress' in e.data) { p.onProgress && p.onProgress(e.data.progress); return; }
      this.pending.delete(id);
      e.data.ok ? p.resolve(e.data.value) : p.reject(new Error(e.data.error));
    };
    this.w.onerror = (e) => { for (const p of this.pending.values()) p.reject(new Error(e.message || 'worker error')); this.pending.clear(); };
    this.ready = this.call('init', { wasm: abs(S.wasm) });
  }
  call(op, args, onProgress) {
    const id = ++this.n;
    return new Promise((resolve, reject) => { this.pending.set(id, { resolve, reject, onProgress }); this.w.postMessage({ id, op, args }); });
  }
  restart() { this.w.terminate(); for (const p of this.pending.values()) p.reject(new Error('cancelled')); this.pending.clear(); this.start(); }
}
let docW = null, simW = null;
function docWorker() {
  if (!docW) {
    docW = new EsmWorker();
    docW.ready.catch((err) => status('error', 'Could not start EarthSciAST in this browser: ' + err.message));
  }
  return docW;
}
const call = (op, args) => { const w = docWorker(); return w.ready.then(() => w.call(op, args)); };

// ---------- state ----------
// Per example: the pre-built meta.json, the domain shape shown (`variant`),
// the three sources (of that shape, until edited), whether the reader has
// edited it, and (once edited) its current canonical .esm text.
const state = EX.map(() => ({ meta: null, variant: null, src: {}, stale: {}, edited: false, json: null, error: null, loading: null }));
let cur = 0, fmt = 'typst';
let solveTimer = 0, editTimer = 0, renderSeq = 0, solveSeq = 0, simBusy = false;

// ---------- hero ----------
const player = new FieldPlayer($('[data-field]'), {
  onFrame(t, i, n) {
    const ex = EX[cur];
    const tt = t * (ex.time_scale || 1);
    $('[data-field-time]').textContent = 't = ' + (+tt.toPrecision(3)).toLocaleString('en-US') + (ex.time_unit ? ' ' + ex.time_unit : '');
    const sc = $('[data-scrub]');
    sc.max = String(n - 1); sc.value = String(i); sc.disabled = false;
  },
});
$('[data-scrub]').addEventListener('input', (e) => { player.pause(); setPP(); player.seek(+e.target.value); });
$('[data-playpause]').addEventListener('click', () => { player.playing ? player.pause() : player.play(); setPP(); });
function setPP() {
  $('[data-playpause]').setAttribute('aria-label', player.playing ? 'Pause animation' : 'Play animation');
  $('[data-pp-icon]').setAttribute('d', player.playing ? 'M3 2h2v8H3zM7 2h2v8H7z' : 'M3 2l7 4-7 4z');
}
setPP();
function runState(text, frac) {
  $('[data-run-text]').textContent = text;
  $('[data-run-progress]').style.width = frac == null ? '0' : Math.round(frac * 100) + '%';
}
function legendRange(lo, hi) {
  const ex = EX[cur];
  // Round-off around zero (e.g. -1e-35 m of ice) reads as 0.
  const tiny = 1e-9 * Math.max(Math.abs(lo), Math.abs(hi));
  if (Math.abs(lo) < tiny) lo = 0;
  if (Math.abs(hi) < tiny) hi = 0;
  $('[data-field-lo]').textContent = formatValue(lo, ex.units);
  $('[data-field-hi]').textContent = formatValue(hi, ex.units);
}

// Pre-built frames: an 8-bit grayscale PNG atlas (tools/demo_build.mjs),
// rows of each frame top = largest y. Decoded back to [time, x, y] values.
async function prebuiltFrames(id, file, fm) {
  const img = new Image();
  img.decoding = 'async';
  img.src = demoUrl(id, file);
  await img.decode();
  const c = document.createElement('canvas');
  c.width = img.naturalWidth; c.height = img.naturalHeight;
  const ctx = c.getContext('2d', { willReadFrequently: true });
  ctx.drawImage(img, 0, 0);
  const px = ctx.getImageData(0, 0, c.width, c.height).data;
  const nx = fm.shape[0], ny = fm.shape.length > 1 ? fm.shape[1] : 1, nt = fm.time.length, n = nx * ny;
  const data = new Float32Array(n * nt), sc = (fm.hi - fm.lo) / 255;
  for (let f = 0; f < nt; f++) for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
    data[f * n + i * ny + j] = fm.lo + px[((f * ny + (ny - 1 - j)) * nx + i) * 4] * sc;
  }
  return { shape: fm.shape, time: fm.time, data };
}

// ---------- status line ----------
function status(st, text) {
  $('[data-status]').dataset.state = st;
  $('[data-status-text]').textContent = text;
}
function checkText(c) {
  return 'Valid · ' + c.equations + ' equations · ' + c.variables + ' variables · ' + c.unit_warnings + ' unit warning' + (c.unit_warnings === 1 ? '' : 's');
}

// ---------- loading ----------
async function fetchText(url) {
  const r = await fetch(url);
  if (!r.ok) throw new Error('Could not load ' + url.replace(location.origin, '') + ' (HTTP ' + r.status + ')');
  return r.text();
}
async function load(i) {
  const st = state[i];
  if (!st.loading) st.loading = fetchText(demoUrl(EX[i].id, 'meta.json')).then((t) => { st.meta = JSON.parse(t); });
  try { await st.loading; } catch (err) { st.loading = null; throw err; }
}
async function source(i, f) {
  const st = state[i];
  if (st.stale[f]) { st.src[f] = await call('print', { json: st.json, format: f }); st.stale[f] = false; }
  if (st.src[f] == null) st.src[f] = await fetchText(demoUrl(EX[i].id, st.variant.name + '.' + EXT[f]));
  return st.src[f];
}

// ---------- editor ----------
const ed = $('[data-editor]');
const gutter = $('[data-gutter]');
function setEditor(text) { ed.value = text; ed.scrollTop = 0; lines(); }
function lines() {
  const n = ed.value.split('\n').length;
  let s = '';
  for (let k = 1; k <= n; k++) s += k + '\n';
  gutter.textContent = s;
}
ed.addEventListener('scroll', () => { gutter.scrollTop = ed.scrollTop; });
ed.addEventListener('input', () => {
  lines();
  const st = state[cur];
  st.src[fmt] = ed.value;
  if (!st.edited) { st.edited = true; runState('Starting EarthSciAST…', null); }
  status('busy', docW ? 'Reading your edit…' : 'Starting EarthSciAST…');
  docWorker();
  clearTimeout(editTimer);
  editTimer = setTimeout(() => applyEdit(cur, fmt, ed.value), 350);
});

async function applyEdit(i, f, text) {
  const st = state[i];
  let json;
  try {
    if (f === 'esm') {
      JSON.parse(text);
      json = text;
    } else {
      const r = await call('parse', { text, format: f });
      const errs = r.diagnostics.filter((d) => d.severity !== 'warning' && d.severity !== 'info');
      if (!r.document || errs.length) {
        const d = errs[0] || r.diagnostics[0] || { message: 'could not read the document' };
        throw new Error((d.line ? 'Line ' + d.line + (d.column ? ':' + d.column : '') + ': ' : '') + d.message);
      }
      json = r.document;
    }
  } catch (err) {
    st.error = err.message;
    if (i === cur) status('error', err.message.replace(/^SyntaxError: /, 'JSON: '));
    return;
  }
  st.error = null;
  st.json = json;
  for (const k of ['typst', 'markdown']) if (k !== f) st.stale[k] = true;
  if (f !== 'esm') { st.src.esm = JSON.stringify(JSON.parse(json), null, 2) + '\n'; st.stale.esm = false; }
  if (i !== cur) return;
  const ok = await check(i);
  render(i);
  if (ok) scheduleSolve(i, 900);
}

async function check(i) {
  const st = state[i];
  try {
    const v = await call('validate', { json: st.json });
    const doc = JSON.parse(st.json);
    const ms = Object.values(doc.models || {});
    const errs = [...(v.schema_errors || []), ...(v.structural_errors || [])];
    const c = { equations: ms.reduce((a, m) => a + (m.equations || []).length, 0), variables: ms.reduce((a, m) => a + Object.keys(m.variables || {}).length, 0), unit_warnings: (v.unit_warnings || []).length };
    if (i !== cur) return !errs.length;
    if (errs.length) status('error', (errs[0].message || String(errs[0])) + (errs.length > 1 ? ' (+' + (errs.length - 1) + ' more)' : ''));
    else status('ok', checkText(c));
    return !errs.length;
  } catch (err) {
    if (i === cur) status('error', err.message);
    return false;
  }
}

// ---------- rendering ----------
async function render(i) {
  const seq = ++renderSeq;
  const el = $('[data-doc]');
  const st = state[i], typst = fmt === 'typst';
  $('[data-doc-label]').textContent = typst ? 'Rendered with Typst' : fmt === 'markdown' ? 'Rendered as HTML' : 'Rendered as HTML (from its Markdown form)';
  el.classList.toggle('typst', typst);
  try {
    if (typst) {
      if (!st.edited && st.variant.pages && st.variant.pages.length) {
        // Pages pre-rendered at build: images, fetched as they scroll into view.
        if (seq !== renderSeq) return;
        el.innerHTML = '<div class="typst-pages">' + st.variant.pages.map((p, k) => '<img src="' + demoUrl(EX[i].id, p) + '" alt="Page ' + (k + 1) + ' of the document" loading="' + (k ? 'lazy' : 'eager') + '" decoding="async">').join('') + '</div>';
      } else {
        if (!el.querySelector('.typst-pages')) el.innerHTML = '<p class="loading">Starting Typst…</p>';
        const svg = await renderTypst(await source(i, 'typst'), S, cfg.base);
        if (seq !== renderSeq) return;
        el.innerHTML = '<div class="typst-pages">' + svg + '</div>';
      }
    } else {
      const holder = document.createElement('div');
      await renderMarkdown(holder, await source(i, 'markdown'), { markdownItUrl: S.markdown_it, base: cfg.base });
      if (seq !== renderSeq) return;
      el.replaceChildren(...holder.childNodes);
    }
  } catch (err) {
    if (seq !== renderSeq) return;
    el.innerHTML = '<p class="loading">Could not render this document: ' + String((err && err.message) || err).replace(/</g, '&lt;') + '</p>';
  }
}

// ---------- solving (after an edit) ----------
function scheduleSolve(i, delay) {
  clearTimeout(solveTimer);
  solveTimer = setTimeout(() => solve(i), delay);
}
// ---------- domain shapes ----------
// Each 2-D example is pre-built at a few domain shapes (data/demo.toml
// `shapes`): the document at that grid size, its animation and its Typst
// pages. Until the reader edits, the page shows the shape closest to the
// hero's aspect ratio.
const heroCanvas = $('[data-field]');
function bestVariant(meta) {
  const vs = meta.variants || [];
  if (vs.length < 2) return vs[0];
  const a = Math.log((heroCanvas.clientWidth || 4) / (heroCanvas.clientHeight || 3));
  const ratio = (v) => { const [p, q] = v.name.split('x').map(Number); return Math.log(p / q); };
  return vs.reduce((b, v) => (Math.abs(ratio(v) - a) < Math.abs(ratio(b) - a) ? v : b));
}
// Choose the shape for an unedited example; true when it changed.
function chooseVariant(i) {
  const st = state[i], v = bestVariant(st.meta);
  if (st.edited || v === st.variant) return false;
  st.variant = v;
  st.src = {};
  return true;
}
async function showFrames(i) {
  const st = state[i], ex = EX[i], v = st.variant;
  const f = await prebuiltFrames(ex.id, v.name + '.png', v.frames);
  if (i !== cur || st.edited || st.variant !== v) return;
  player.setData(f, ex);
  legendRange(v.frames.lo, v.frames.hi);
  runState('Pre-computed by EarthSciAST' + (v.grid ? ' on a ' + v.grid.NX + ' × ' + v.grid.NY + ' grid' : '') + '. Edit the document to re-run it here.', null);
}
// A turned phone or resized window may suit another pre-built shape.
let resizeTimer = 0;
window.addEventListener('resize', () => {
  clearTimeout(resizeTimer);
  resizeTimer = setTimeout(async () => {
    const i = cur, st = state[i];
    if (!st.meta || !chooseVariant(i)) return;
    try {
      setEditor(await source(i, fmt));
      render(i);
      await showFrames(i);
    } catch (e) {}
  }, 300);
});
// Whether a solved document's grid differs from the shape that was on screen
// (the reader changed NX/NY): then the domain is drawn whole, centred.
function ownGrid(i) {
  const st = state[i], v = st.variant;
  if (!v || !v.grid) return false;
  const mp = JSON.parse(st.json).metaparameters || {};
  return Object.keys(v.grid).some((k) => !mp[k] || mp[k].default !== v.grid[k]);
}

async function solve(i) {
  const ex = EX[i], st = state[i];
  if (!st.json) return;
  const seq = ++solveSeq;
  if (!simW) simW = new EsmWorker();
  else if (simBusy) simW.restart();
  simBusy = true;
  runState('Solving your edit in the browser…', 0);
  try {
    await simW.ready;
    const t0 = performance.now();
    const r = await simW.call('solve', { json: st.json, tEnd: ex.t_end, frames: ex.frames, field: ex.field, alg: ex.alg }, (p) => { if (seq === solveSeq) runState('Solving your edit in the browser…', p); });
    if (seq !== solveSeq || i !== cur) return;
    const { lo, hi } = player.setData(r.field, ex, ownGrid(i) ? 'auto' : 'cover');
    legendRange(lo, hi);
    runState('Your edit, solved by EarthSciAST in ' + ((performance.now() - t0) / 1000).toFixed(1) + ' s', 1);
  } catch (err) {
    if (seq === solveSeq && err.message !== 'cancelled') runState('Could not simulate: ' + err.message, null);
  } finally {
    if (seq === solveSeq) simBusy = false;
  }
}

// ---------- selection ----------
async function select(i) {
  cur = i;
  const ex = EX[i], st = state[i];
  $$('[data-ex]').forEach((b) => b.setAttribute('aria-selected', String(+b.dataset.ex === i)));
  $('[data-ex-select]').value = String(i);
  $$('[data-ex-title]').forEach((n) => (n.textContent = ex.title));
  $$('[data-ex-tagline]').forEach((n) => (n.textContent = ex.tagline));
  $$('[data-field-label]').forEach((n) => (n.textContent = ex.label));
  $('[data-field-bar]').style.background = cssGradient(ex.cmap);
  $('[data-field-lo]').textContent = $('[data-field-hi]').textContent = $('[data-field-time]').textContent = '';
  updateFilename();
  status('busy', 'Loading ' + ex.title.toLowerCase() + '…');
  try {
    await load(i);
    if (i !== cur) return;
    if (!st.edited) { chooseVariant(i); player.clear(); }
    const frames = st.edited ? null : showFrames(i);
    setEditor(await source(i, fmt));
    if (i !== cur) return;
    if (st.edited) check(i); else status('ok', checkText(st.meta.check));
    render(i);
    if (st.edited) scheduleSolve(i, 0);
    await frames;
  } catch (err) {
    if (i === cur) { status('error', /HTTP 404/.test(err.message) ? 'The demo files have not been built (tools/demo_build.mjs).' : err.message); runState('No animation available', null); }
  }
}
function updateFilename() {
  $('[data-filename]').textContent = EX[cur].id + '.' + EXT[fmt];
}

root.addEventListener('click', async (e) => {
  const b = e.target.closest('[data-ex],[data-fmt]');
  if (!b) return;
  if (b.dataset.ex !== undefined) { if (+b.dataset.ex !== cur) select(+b.dataset.ex); return; }
  fmt = b.dataset.fmt;
  $$('[data-fmt]').forEach((x) => x.setAttribute('aria-selected', String(x === b)));
  updateFilename();
  const st = state[cur];
  if (!st.meta) return;
  const regenerated = st.stale[fmt] && fmt !== 'esm';
  setEditor(await source(cur, fmt));
  render(cur);
  if (regenerated) status('ok', 'Rewritten by EarthSciAST from your edit. The narrative text stays in the form you edited.');
});
$('[data-ex-select]').addEventListener('change', (e) => select(+e.target.value));
$$('.sw[data-cmap]').forEach((s) => (s.style.background = cssGradient(s.dataset.cmap, 135)));
select(0);
