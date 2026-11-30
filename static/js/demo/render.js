// HTML rendering of an ESM Markdown document (the demo's Markdown tab, and the
// .esm tab through its Markdown form). Prose goes through markdown-it; the
// format's own constructs are drawn here:
//   front matter                    -> title line
//   ```esm:description```           -> description
//   ```esm:operator_imports```      -> the discretization (grid rules) box
//   ```esm:<other>```               -> a collapsible block
//   ::model[Name], ::subsystem[..]  -> headings / notes
//   :var / :param / :species        -> a declaration table
//   :::template{...} ... :::        -> a template box
//   $$ ... $$ {#label}              -> numbered display equation
//   \( ... \), $...$                -> inline math (KaTeX)

const esc = (s) => String(s ?? '').replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');

let md = null;
async function markdownIt(url) {
  if (!md) md = import(url).then((m) => (m.default || m)({ html: false, linkify: true, typographer: true }));
  return md;
}
function katexReady() {
  if (window.katex) return Promise.resolve();
  return new Promise((res) => {
    const t = setInterval(() => { if (window.katex) { clearInterval(t); res(); } }, 50);
    setTimeout(() => { clearInterval(t); res(); }, 8000);
  });
}
function tex(s, display) {
  if (!window.katex) return '<code>' + esc(s) + '</code>';
  return window.katex.renderToString(s, { displayMode: !!display, throwOnError: false });
}

// key="value" key='value' key=value
function attrs(s) {
  const out = {};
  const re = /([\w-]+)=(?:"((?:[^"\\]|\\.)*)"|'([^']*)'|(\S+))/g;
  let m;
  while ((m = re.exec(s || ''))) out[m[1]] = m[2] != null ? m[2].replace(/\\"/g, '"') : m[3] != null ? m[3] : m[4];
  return out;
}

// Inline math -> placeholders that markdown-it leaves alone, then KaTeX.
function inline(text, mdi) {
  const math = [];
  const t = text
    .replace(/\\\((.+?)\\\)/g, (_, m) => { math.push(m); return '\u0000M' + (math.length - 1) + '\u0000'; })
    .replace(/(^|[^\\$])\$([^$\n]+?)\$/g, (_, pre, m) => { math.push(m); return pre + '\u0000M' + (math.length - 1) + '\u0000'; });
  const html = mdi ? mdi.renderInline(t) : esc(t);
  return html.replace(/\u0000M(\d+)\u0000/g, (_, i) => tex(math[+i]));
}

// Minimal YAML for the operator_imports block: a list of { ref, bindings }.
function importsYaml(body) {
  const items = [];
  let cur = null, inB = false;
  for (const raw of body.split('\n')) {
    const line = raw.replace(/\s+$/, '');
    let m;
    if ((m = /^-\s+(\w+):\s*(.*)$/.exec(line))) { cur = { bindings: {} }; items.push(cur); inB = false; set(m[1], m[2]); }
    else if (cur && (m = /^\s+(\w+):\s*(.*)$/.exec(line))) {
      if (inB && /^\s{4,}/.test(line)) cur.bindings[m[1]] = unq(m[2]);
      else set(m[1], m[2]);
    }
  }
  function set(k, v) { if (k === 'bindings') inB = true; else { inB = false; cur[k] = unq(v); } }
  return items;
}
const unq = (v) => String(v || '').trim().replace(/^"(.*)"$/, '$1').replace(/^'(.*)'$/, '$1');

function importLink(ref, base) {
  const m = /grids\/([^/]+)\/(?:rules|stencils)\/([^/.]+)/.exec(ref || '');
  if (!m) return '<code>' + esc(ref) + '</code>';
  return '<a href="' + esc(base + 'discretizations/grids/' + m[1] + '/') + '"><code>' + esc(m[2]) + '</code></a> on the <em>' + esc(m[1].replace(/_/g, ' ')) + '</em> grid';
}

const units = (u) => esc(u || '').replace(/\^(-?\d+)/g, '<sup>$1</sup>').replace(/\*/g, '·');

// eqn: the equation counter, shared with :::template blocks rendered inside
// this document so their equations continue its numbering.
export async function renderMarkdown(el, text, { markdownItUrl, base = '/', eqn = { n: 0 } } = {}) {
  const [mdi] = await Promise.all([markdownIt(markdownItUrl), katexReady()]);
  const lines = text.replace(/\r\n?/g, '\n').split('\n');
  const out = ['<article class="web-doc">'];
  let i = 0, prose = [], decls = [];

  const flushProse = () => {
    const t = prose.join('\n').trim();
    prose = [];
    if (!t) return;
    // protect inline math through block-level markdown
    const math = [];
    const guarded = t
      .replace(/\\\((.+?)\\\)/g, (_, m) => { math.push(m); return '\u0000M' + (math.length - 1) + '\u0000'; })
      .replace(/(^|[^\\$])\$([^$\n]+?)\$/g, (_, pre, m) => { math.push(m); return pre + '\u0000M' + (math.length - 1) + '\u0000'; });
    out.push(mdi.render(guarded).replace(/\u0000M(\d+)\u0000/g, (_, k) => tex(math[+k])));
  };
  const flushDecls = () => {
    if (!decls.length) return;
    out.push('<div class="table-wrap"><table class="decls"><thead><tr><th>Symbol</th><th>Role</th><th>Default</th><th>Units</th><th>Description</th></tr></thead><tbody>');
    for (const d of decls) {
      const a = d.attrs;
      const shape = a.shape ? ' <span class="muted">' + esc(a.shape.replace(/[\[\]"]/g, '').replace(/,\s*/g, ', ').replace(/^(.*)$/, '[$1]')) + '</span>' : '';
      const role = d.kind === 'param' ? 'parameter' : a.type === 'observed' ? 'observed' : d.kind === 'species' ? 'species' : 'unknown';
      out.push('<tr><td>' + inline(d.sym, null) + shape + '</td><td><span class="role role-' + role + '">' + role + '</span></td><td>' + (a.default != null ? esc(a.default) : '—') + '</td><td>' + units(a.units) + '</td><td>' + inline(a.description || '', mdi) + '</td></tr>');
    }
    out.push('</tbody></table></div>');
    decls = [];
  };
  const flush = () => { flushProse(); flushDecls(); };

  // front matter
  if (lines[0] === '---') {
    const end = lines.indexOf('---', 1);
    if (end > 0) {
      const fm = lines.slice(1, end).join('\n');
      const name = (/^name:\s*(.+)$/m.exec(fm) || [])[1];
      const ver = (/^esm:\s*(.+)$/m.exec(fm) || [])[1];
      out.push('<p class="web-eyebrow lbl">' + esc(unq(name || 'Document')) + (ver ? ' · esm ' + esc(unq(ver)) : '') + '</p>');
      i = end + 1;
    }
  }

  while (i < lines.length) {
    const line = lines[i];
    let m;
    // ```esm:<block>
    if ((m = /^```esm:([\w-]+)\s*$/.exec(line))) {
      flush();
      const kind = m[1], body = [];
      i++;
      while (i < lines.length && lines[i] !== '```') body.push(lines[i++]);
      i++;
      const b = body.join('\n');
      if (kind === 'description') out.push('<p class="web-desc">' + inline(b, mdi) + '</p>');
      else if (kind === 'operator_imports') {
        const items = importsYaml(b);
        out.push('<div class="imports"><strong>Discretization.</strong> ' + items.map((it) => importLink(it.ref, base) + (Object.keys(it.bindings).length ? ', with ' + Object.entries(it.bindings).map(([k, v]) => '<code>' + esc(k) + ' = ' + esc(v) + '</code>').join(', ') : '')).join('; ') + '</div>');
      } else out.push('<details class="esm-block"><summary>' + esc(kind.replace(/_/g, ' ')) + '</summary><pre><code>' + esc(b) + '</code></pre></details>');
      continue;
    }
    // ::model[Name] / ::reaction_system[...] / ::subsystem[Name]{ref=...}
    if ((m = /^::([\w-]+)\[([^\]]*)\](?:\{(.*)\})?\s*$/.exec(line))) {
      flush();
      const a = attrs(m[3]);
      if (m[1] === 'subsystem') out.push('<p class="subsystem">Subsystem <strong>' + esc(m[2]) + '</strong>' + (a.ref ? ' from <code>' + esc(a.ref) + '</code>' : '') + '</p>');
      else out.push('<h2><span class="kind">' + esc(m[1].replace(/_/g, ' ')) + '</span> ' + esc(m[2]) + '</h2>');
      i++;
      continue;
    }
    // :var[$x$]{...} / :param / :species
    if ((m = /^:(var|param|species)\[(.*?)\]\{(.*)\}\s*$/.exec(line))) {
      flushProse();
      decls.push({ kind: m[1], sym: m[2], attrs: attrs(m[3]) });
      i++;
      continue;
    }
    // :::template{...} ... :::
    if ((m = /^:::([\w-]+)(?:\{(.*)\})?\s*$/.exec(line))) {
      flush();
      const a = attrs(m[2]), body = [];
      i++;
      while (i < lines.length && lines[i] !== ':::') body.push(lines[i++]);
      i++;
      const inner = document.createElement('div');
      await renderMarkdown(inner, body.join('\n'), { markdownItUrl: '', base, eqn });
      out.push('<div class="template"><p class="lbl">' + esc(m[1]) + '</p>' + (a.description ? '<p class="muted">' + inline(a.description, mdi) + '</p>' : '') + inner.querySelector('.web-doc').innerHTML + '</div>');
      continue;
    }
    // $$ ... $$ {#label}
    if (/^\$\$\s*$/.test(line)) {
      flush();
      const body = [];
      i++;
      while (i < lines.length && !/^\$\$/.test(lines[i])) body.push(lines[i++]);
      const close = lines[i] || '';
      i++;
      const label = (/\{#([\w-]+)\}/.exec(close) || [])[1];
      out.push('<div class="web-eq"' + (label ? ' id="' + esc(label) + '"' : '') + '><div>' + tex(body.join('\n'), true) + '</div><span class="web-eq-num">(' + (++eqn.n) + ')</span></div>');
      continue;
    }
    if (decls.length && line.trim() === '') { i++; continue; }
    if (decls.length) flushDecls();
    prose.push(line);
    i++;
  }
  flush();
  out.push('</article>');
  el.innerHTML = out.join('');
}
