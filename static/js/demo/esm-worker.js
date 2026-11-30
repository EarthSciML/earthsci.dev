// Web Worker wrapping EarthSciAST's wasm build for the home page demo.
//
// Two of these run, both started on a reader's first edit: one for document
// work (print, parse, validate) and one for simulation, which the page terminates and
// restarts to cancel a stale run. Messages: { id, op, args } in,
// { id, ok, value | error } out, plus { id, progress } during a solve.

let esm = null;

function reply(id, ok, payload, transfer) {
  self.postMessage(ok ? { id, ok: true, value: payload } : { id, ok: false, error: String(payload && payload.message || payload) }, transfer || []);
}

// The wasm exports, with a uniform shape whatever their exact spelling.
function api(name) {
  const f = esm[name];
  if (typeof f !== 'function') throw new Error('EarthSciAST wasm build has no `' + name + '` export');
  return f;
}
const toJs = (v) => (typeof v === 'string' ? JSON.parse(v) : v);

const OPS = {
  async init({ wasm }) {
    esm = await import(wasm);
    if (typeof esm.default === 'function') await esm.default();
    let version = null;
    try { version = toJs(esm.get_version_info()); } catch (e) {}
    return { version };
  },

  // json: .esm text; format: "markdown" | "typst"
  print({ json, format }) { return api('print_document')(json, format); },

  // -> { document: string|null, diagnostics: [...] }
  parse({ text, format }) {
    const r = toJs(api('parse_document')(text, format));
    return { document: r.document ?? null, diagnostics: r.diagnostics || [] };
  },

  validate({ json }) { return toJs(api('validate')(json)); },

  // LaTeX for each expression or equation (JSON values).
  math({ items }) {
    const pm = api('print_math');
    return items.map((x) => { try { return pm(JSON.stringify(x), 'markdown'); } catch (e) { return null; } });
  },

  // Build and solve, then return one unknown as animation frames.
  solve({ json, tEnd, frames, field, alg }, id) {
    const Problem = esm.Problem;
    if (!Problem) throw new Error('EarthSciAST wasm build has no Problem class');
    const prob = Problem.build(json, 0, tEnd, '{}', '{}');
    let lastSent = 0;
    const progress = (fraction) => {
      const now = Date.now();
      if (now - lastSent > 100) { lastSent = now; self.postMessage({ id, progress: fraction }); }
    };
    // An observed is recorded only when the solve is asked for it.
    const observed = Object.values(JSON.parse(json).models || {}).some((m) => (m.equations || []).some((e) => e.lhs === field));
    const sol = prob.solve(JSON.stringify({ outputPoints: frames, ...(alg ? { alg } : {}), ...(observed ? { outputObserved: [field] } : {}) }), progress);
    const meta = (() => { try { return toJs(sol.metadata()); } catch (e) { return {}; } })();
    let out;
    if (typeof sol.field === 'function') {
      const f = toJs(sol.field(field));
      out = { shape: Array.from(f.shape), time: Array.from(f.time), data: Float32Array.from(f.data) };
    } else {
      throw new Error('EarthSciAST wasm build has no Solution.field');
    }
    try { sol.free && sol.free(); prob.free && prob.free(); } catch (e) {}
    return { field: out, retcode: meta.retcode || null };
  },
};

self.onmessage = async (e) => {
  const { id, op, args } = e.data;
  try {
    if (op !== 'init' && !esm) throw new Error('EarthSciAST is not loaded');
    const value = await OPS[op](args || {}, id);
    const transfer = value && value.field && value.field.data ? [value.field.data.buffer] : [];
    reply(id, true, value, transfer);
  } catch (err) {
    reply(id, false, err);
  }
};
