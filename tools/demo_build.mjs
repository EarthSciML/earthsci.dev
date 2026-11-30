#!/usr/bin/env node
// Pre-build the home page demo (layouts/index.html, static/js/demo/).
//
// For every example in data/demo.toml (sources in examples/), using the
// EarthSciAST wasm build from the assembled EarthSciAST docs bundle
// (static/ast/wasm/) under Node:
//   - read the example's Typst and Markdown documents (examples/<id>.typ and
//     .md, the same narrative in two markups), check that both parse to the
//     same canonical .esm JSON, and write all three forms. The narrative
//     prose is not part of the .esm, so a form EarthSciAST prints later (after
//     a reader edits the other one) has no prose; that is expected.
//   - validate it, and solve it at each domain shape in data/demo.toml
//     `shapes` (NX:NY, about the default cell count; 1-D examples only at
//     their own grid), writing the animated unknown's frames as an 8-bit
//     grayscale PNG atlas per shape
//   - render the Typst form to SVG with the `typst` CLI, using the `esm`
//     package shipped in static/ast/typst/ (skipped if `typst` is missing)
// Output: static/demo/<id>/: per shape, the document at that grid size
// (<shape>.typ/.md/.esm: the authored text with only the NX/NY defaults
// changed, checked by parsing), its frames (<shape>.png) and Typst pages
// (<shape>-page-N.svg); and meta.json.
//
// The page shows these until a reader edits a document; only then does it
// load the wasm build in the browser.
//
// Usage: node tools/demo_build.mjs [--strict]
//   Without an EarthSciAST wasm build (a docs bundle that predates it) the
//   demo is skipped with a warning and the page says so.
//   --strict      fail when the typst CLI or the Typst package is missing (CI)
//   --keep-going  report a broken example and go on to the next (local use)
//   --only <id>   build just that example (local use)

import fs from 'node:fs';
import path from 'node:path';
import zlib from 'node:zlib';
import { execFileSync } from 'node:child_process';
import { fileURLToPath, pathToFileURL } from 'node:url';

const ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const STRICT = process.argv.includes('--strict');
const KEEP_GOING = process.argv.includes('--keep-going');
const ONLY = process.argv.includes('--only') ? process.argv[process.argv.indexOf('--only') + 1] : null;
const OUT = path.join(ROOT, 'static', 'demo');

function log(...a) { console.log('demo_build:', ...a); }
class ExampleError extends Error {}
function fail(msg) { console.error('demo_build: error:', msg); process.exit(1); }
// An error in one example: fatal, unless --keep-going (local work on the examples).
function bad(msg) { if (!KEEP_GOING) fail(msg); throw new ExampleError(msg); }

// ---------- config (a small TOML reader for data/demo.toml) ----------
// A line without its comment: from the first # that is not inside a string.
function stripComment(line) {
  let q = '';
  for (let k = 0; k < line.length; k++) {
    const c = line[k];
    if (q) { if (c === '\\' && q === '"') k++; else if (c === q) q = ''; }
    else if (c === '"' || c === "'") q = c;
    else if (c === '#') return line.slice(0, k);
  }
  return line;
}
function readToml(file) {
  const out = {};
  let cur = out;
  for (const raw of fs.readFileSync(file, 'utf8').split('\n')) {
    const line = stripComment(raw).trim();
    if (!line || line.startsWith('#')) continue;
    let m;
    if ((m = /^\[\[(\w+)\]\]$/.exec(line))) { (out[m[1]] ||= []).push(cur = {}); continue; }
    if ((m = /^\[(\w+)\]$/.exec(line))) { cur = out[m[1]] ||= {}; continue; }
    if ((m = /^([\w-]+)\s*=\s*(.+)$/.exec(line))) {
      const v = m[2].trim();
      cur[m[1]] = /^["\[].*["\]]$/.test(v) ? JSON.parse(v) : v === 'true' ? true : v === 'false' ? false : Number(v);
      if (Number.isNaN(cur[m[1]])) fail(file + ': cannot read the value of ' + m[1] + ': ' + v);
    }
  }
  return out;
}

// ---------- EarthSciAST wasm under Node ----------
// The first of settings.ast_roots that holds the wasm build (release, then dev).
function astRoot(settings) {
  return (settings.ast_roots || ['ast/']).find((r) => fs.existsSync(path.join(ROOT, 'static', r, settings.wasm))) || null;
}

async function loadEsm(settings) {
  const root = astRoot(settings);
  if (!root) return null;
  const glue = path.join(ROOT, 'static', root, settings.wasm);
  const mod = await import(pathToFileURL(glue).href);
  if (typeof mod.default === 'function') {
    const wasmFile = glue.replace(/\.js$/, '_bg.wasm');
    await mod.default({ module_or_path: fs.readFileSync(wasmFile) });
  }
  return mod;
}
const toJs = (v) => (typeof v === 'string' ? JSON.parse(v) : v);

function readDocument(esm, file) {
  const text = fs.readFileSync(file, 'utf8');
  const format = path.extname(file) === '.typ' ? 'typst' : 'markdown';
  const r = toJs(esm.parse_document(text, format));
  const errs = (r.diagnostics || []).filter((d) => d.severity !== 'warning' && d.severity !== 'info');
  if (!r.document || errs.length) {
    const d = errs[0] || {};
    throw new Error(path.relative(ROOT, file) + (d.line ? ':' + d.line : '') + ': ' + (d.message || 'could not be read'));
  }
  return { text, json: r.document };
}

// Structural equality of two JSON texts (key order ignored).
function sameJson(a, b) {
  const norm = (v) => (Array.isArray(v) ? v.map(norm) : v && typeof v === 'object' ? Object.fromEntries(Object.keys(v).sort().map((k) => [k, norm(v[k])])) : v);
  return JSON.stringify(norm(JSON.parse(a))) === JSON.stringify(norm(JSON.parse(b)));
}

// ---------- PNG (8-bit grayscale), no dependencies ----------
const CRC = (() => { const t = new Uint32Array(256); for (let n = 0; n < 256; n++) { let c = n; for (let k = 0; k < 8; k++) c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1; t[n] = c >>> 0; } return t; })();
function crc32(buf) { let c = 0xffffffff; for (const b of buf) c = CRC[(c ^ b) & 0xff] ^ (c >>> 8); return (c ^ 0xffffffff) >>> 0; }
function chunk(type, data) {
  const len = Buffer.alloc(4); len.writeUInt32BE(data.length);
  const td = Buffer.concat([Buffer.from(type, 'ascii'), data]);
  const crc = Buffer.alloc(4); crc.writeUInt32BE(crc32(td));
  return Buffer.concat([len, td, crc]);
}
function grayPng(width, height, pixels) {
  const raw = Buffer.alloc((width + 1) * height);
  for (let y = 0; y < height; y++) { raw[y * (width + 1)] = 0; pixels.copy ? pixels.copy(raw, y * (width + 1) + 1, y * width, (y + 1) * width) : raw.set(pixels.subarray(y * width, (y + 1) * width), y * (width + 1) + 1); }
  const ihdr = Buffer.alloc(13);
  ihdr.writeUInt32BE(width, 0); ihdr.writeUInt32BE(height, 4); ihdr[8] = 8; ihdr[9] = 0; ihdr[10] = 0; ihdr[11] = 0; ihdr[12] = 0;
  return Buffer.concat([Buffer.from([0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a]), chunk('IHDR', ihdr), chunk('IDAT', zlib.deflateSync(raw, { level: 9 })), chunk('IEND', Buffer.alloc(0))]);
}

// Value range ignoring the extreme 1% at either end (same rule as field.js).
function robustRange(data) {
  const step = Math.max(1, Math.floor(data.length / 50000)), s = [];
  for (let i = 0; i < data.length; i += step) if (Number.isFinite(data[i])) s.push(data[i]);
  if (!s.length) return [0, 1];
  s.sort((a, b) => a - b);
  let lo = s[Math.floor(s.length * 0.01)], hi = s[Math.floor(s.length * 0.99)];
  if (!(hi > lo)) { lo = s[0]; hi = s[s.length - 1]; }
  if (!(hi > lo)) hi = lo + 1;
  return [lo, hi];
}

// Frames as rows of an atlas: 2-D [nx, ny] frames are ny rows (y up) of nx
// pixels; a 1-D [nz] field is one row per frame.
function framesPng(field, ex) {
  const { shape, time, data } = field;
  const nt = time.length;
  let [lo, hi] = robustRange(data);
  if (ex.symmetric) { const m = Math.max(Math.abs(lo), Math.abs(hi)); lo = -m; hi = m; }
  const nx = shape[0], ny = shape.length > 1 ? shape[1] : 1, n = nx * ny;
  const px = Buffer.alloc(n * nt);
  for (let f = 0; f < nt; f++) {
    for (let i = 0; i < nx; i++) {
      for (let j = 0; j < ny; j++) {
        const v = data[f * n + i * ny + j];
        const t = Math.min(1, Math.max(0, (v - lo) / (hi - lo)));
        px[f * n + (ny - 1 - j) * nx + i] = Math.round(t * 255);
      }
    }
  }
  return { png: grayPng(nx, ny * nt, px), meta: { shape, time: Array.from(time), lo, hi, layout: 'rows-y-up' } };
}

// Whether `name` is an observed (defined by an equation with it alone on the
// left), which the solver records only when asked to.
function isObserved(json, name) {
  return Object.values(JSON.parse(json).models || {}).some((m) => (m.equations || []).some((e) => e.lhs === name));
}

// Grid sizes for a domain shape "AxB" (NX:NY ≈ A:B) with about as many cells
// as the document's default grid, rounded to multiples of 8.
function shapeGrid(doc, shape) {
  const mp = doc.metaparameters || {};
  const nx0 = mp.NX && mp.NX.default, ny0 = mp.NY && mp.NY.default;
  if (!nx0 || !ny0) return null;
  const [a, b] = shape.split('x').map(Number), r = a / b, n = nx0 * ny0;
  const r8 = (v) => Math.max(8, 8 * Math.round(v / 8));
  return { NX: r8(Math.sqrt(n * r)), NY: r8(Math.sqrt(n / r)) };
}
// The authored text with the metaparameter defaults in `grid` replaced,
// touching only the metaparameters block (Typst `#esm-block("metaparameters",
// (...))` or Markdown ```esm:metaparameters).
function setGridText(text, format, grid) {
  const open = format === 'typst' ? '#esm-block("metaparameters", (' : '```esm:metaparameters';
  const a = text.indexOf(open);
  if (a < 0) throw new Error('no metaparameters block');
  const b = text.indexOf(format === 'typst' ? '\n))' : '\n```', a + open.length);
  let block = text.slice(a, b);
  for (const [k, v] of Object.entries(grid)) {
    const re = new RegExp('(\\n\\s*' + k + ':\\s*\\(?\\s*\\n(?:(?!\\n\\s*\\w+:\\s*\\(?\\s*\\n)[\\s\\S])*?default:\\s*)\\d+');
    if (!re.test(block)) throw new Error('no default for ' + k + ' in the metaparameters block');
    block = block.replace(re, '$1' + v);
  }
  return text.slice(0, a) + block + text.slice(b);
}

// The document with its NX/NY defaults replaced.
function withGrid(json, grid) {
  const doc = JSON.parse(json);
  for (const k of Object.keys(grid)) doc.metaparameters[k] = { ...doc.metaparameters[k], default: grid[k] };
  return JSON.stringify(doc);
}

function solve(esm, json, ex) {
  const prob = esm.Problem.build(json, 0, ex.t_end, '{}', '{}');
  const opts = { outputPoints: ex.frames, ...(ex.alg ? { alg: ex.alg } : {}), ...(isObserved(json, ex.field) ? { outputObserved: [ex.field] } : {}) };
  const sol = prob.solve(JSON.stringify(opts), null);
  const meta = (() => { try { return toJs(sol.metadata()); } catch (e) { return {}; } })();
  if (meta.retcode && !/success/i.test(meta.retcode)) throw new Error('solver returned ' + meta.retcode);
  const f = toJs(sol.field(ex.field));
  return { shape: Array.from(f.shape), time: Array.from(f.time), data: Float64Array.from(f.data) };
}

function summary(esm, json) {
  const v = toJs(esm.validate(json));
  const doc = JSON.parse(json);
  const ms = Object.values(doc.models || {});
  const errors = [...(v.schema_errors || []), ...(v.structural_errors || [])].map((e) => e.message || String(e));
  return {
    valid: !errors.length, errors,
    equations: ms.reduce((a, m) => a + (m.equations || []).length, 0),
    variables: ms.reduce((a, m) => a + Object.keys(m.variables || {}).length, 0),
    unit_warnings: (v.unit_warnings || []).length,
  };
}

function typstSvg(dir, settings, name) {
  const pkg = path.join(ROOT, 'static', astRoot(settings), settings.typst);
  try { execFileSync('typst', ['--version'], { stdio: 'ignore' }); } catch (e) { return 'typst CLI not found'; }
  if (!fs.existsSync(pkg)) return 'no Typst package at ' + path.relative(ROOT, pkg);
  execFileSync('typst', ['compile', '--package-path', pkg, '--root', dir, path.join(dir, name + '.typ'), path.join(dir, name + '-page-{p}.svg')], { stdio: 'inherit' });
  return null;
}

// ---------- main ----------
const cfg = readToml(path.join(ROOT, 'data', 'demo.toml'));
const esm = await loadEsm(cfg.settings);
if (!esm) {
  const msg = 'no EarthSciAST wasm build under static/{' + cfg.settings.ast_roots.join(',') + '}' + cfg.settings.wasm + ' (run tools/assemble.py first); the home page demo is not built';
  console.log((process.env.GITHUB_ACTIONS ? '::warning::' : 'demo_build: warning: ') + msg);
  process.exit(0);
}
fs.mkdirSync(OUT, { recursive: true });
const index = [];
const broken = [];
for (const ex of cfg.example) {
  if (ONLY && ex.id !== ONLY) continue;
  try { buildOne(ex); } catch (e) { if (!(e instanceof ExampleError)) throw e; broken.push(ex.id); }
}
function buildOne(ex) {
  const dir = path.join(OUT, ex.id);
  fs.mkdirSync(dir, { recursive: true });
  const t0 = Date.now();
  let typ, md;
  try {
    typ = readDocument(esm, path.join(ROOT, ex.source + '.typ'));
    md = readDocument(esm, path.join(ROOT, ex.source + '.md'));
  } catch (e) { bad(e.message); }
  if (!sameJson(typ.json, md.json)) bad(ex.source + '.typ and ' + ex.source + '.md do not describe the same model (they parse to different .esm documents)');
  const json = typ.json;
  for (const f of fs.readdirSync(dir)) fs.rmSync(path.join(dir, f), { recursive: true });
  const check = summary(esm, json);
  if (!check.valid) bad(ex.source + ' is not valid: ' + check.errors[0]);
  // Per domain shape (or just the document's grid): the document at that
  // grid size in all three forms, its solve, and its Typst pages.
  const doc = JSON.parse(json);
  const shapes = ex.shapes === false ? [] : (cfg.settings.shapes || []).filter((sh) => shapeGrid(doc, sh));
  const runs = shapes.length ? shapes.map((sh) => ({ name: sh, grid: shapeGrid(doc, sh) })) : [{ name: 'default', grid: null }];
  const variants = [];
  let bytes = 0, why = null;
  for (const run of runs) {
    const t1 = Date.now();
    let typText = typ.text, mdText = md.text, vjson = json;
    if (run.grid) {
      try {
        typText = setGridText(typ.text, 'typst', run.grid);
        mdText = setGridText(md.text, 'markdown', run.grid);
      } catch (e) { bad(ex.source + ': ' + e.message); }
      vjson = withGrid(json, run.grid);
      for (const [text, fmt] of [[typText, 'typst'], [mdText, 'markdown']]) {
        const r = toJs(esm.parse_document(text, fmt));
        if (!r.document || !sameJson(r.document, vjson)) bad(ex.source + ': the ' + run.name + ' copy (' + fmt + ') does not parse to the document at that grid size');
      }
    }
    fs.writeFileSync(path.join(dir, run.name + '.typ'), typText);
    fs.writeFileSync(path.join(dir, run.name + '.md'), mdText);
    fs.writeFileSync(path.join(dir, run.name + '.esm'), JSON.stringify(JSON.parse(vjson), null, 2) + '\n');
    let field;
    try { field = solve(esm, vjson, ex); } catch (e) { bad(ex.source + (run.grid ? ' (' + run.name + ', ' + run.grid.NX + '×' + run.grid.NY + ')' : '') + ' did not solve: ' + (e.message || e)); }
    const { png, meta } = framesPng(field, ex);
    fs.writeFileSync(path.join(dir, run.name + '.png'), png);
    bytes += png.length;
    why = typstSvg(dir, cfg.settings, run.name);
    if (why && STRICT) fail(why);
    const pages = fs.readdirSync(dir).filter((f) => f.startsWith(run.name + '-page-')).sort((p, q) => parseInt(p.split('-page-')[1]) - parseInt(q.split('-page-')[1]));
    variants.push({ name: run.name, grid: run.grid, frames: meta, pages, seconds: (Date.now() - t1) / 1000 });
  }
  fs.writeFileSync(path.join(dir, 'meta.json'), JSON.stringify({ id: ex.id, check, variants }, null, 1));
  index.push(ex.id);
  log(ex.id + ':', check.equations, 'equations,', variants.map((v) => v.name + (v.grid ? ' ' + v.grid.NX + '×' + v.grid.NY : '') + ' ' + v.seconds.toFixed(1) + ' s').join(', ') + ';', (bytes / 1024).toFixed(0), 'KiB in all,', ((Date.now() - t0) / 1000).toFixed(1) + ' s' + (why ? ' (no SVG: ' + why + ')' : ''));
}
log('wrote', index.length, 'examples to', path.relative(ROOT, OUT) + (broken.length ? '; broken: ' + broken.join(', ') : ''));
if (broken.length) process.exitCode = 1;
