// Draws a simulated field on a canvas and animates it over the solver's output
// times. The numbers all come from EarthSciAST's wasm solver (see
// esm-worker.js); this file only maps values to colours and frames to time.

export const CMAPS = {
  terrain: [[0, 46, 92, 70], [0.22, 98, 142, 78], [0.45, 172, 168, 104], [0.65, 150, 114, 76], [0.85, 128, 106, 94], [1, 246, 244, 238]],
  ocean: [[0, 8, 29, 58], [0.3, 14, 70, 112], [0.5, 28, 128, 150], [0.7, 110, 190, 196], [1, 236, 250, 248]],
  diverge: [[0, 30, 62, 150], [0.25, 98, 144, 204], [0.5, 244, 244, 240], [0.75, 222, 120, 98], [1, 160, 24, 44]],
  thermal: [[0, 12, 10, 34], [0.3, 92, 18, 72], [0.55, 198, 56, 48], [0.8, 246, 156, 46], [1, 255, 246, 196]],
  ice: [[0, 96, 92, 88], [0.02, 120, 160, 196], [0.4, 184, 214, 232], [0.75, 226, 240, 248], [1, 255, 255, 255]],
  seismic: [[0, 28, 58, 140], [0.5, 242, 242, 236], [1, 164, 38, 30]],
  // matplotlib PuOr and managua (matplotlib 3.11), sampled at 11 stops.
  puor: [[0, 127, 59, 8], [0.1, 178, 87, 6], [0.2, 224, 130, 20], [0.3, 252, 183, 97], [0.4, 254, 224, 182], [0.5, 246, 246, 247], [0.6, 216, 218, 235], [0.7, 177, 170, 209], [0.8, 128, 115, 172], [0.9, 83, 38, 135], [1, 45, 0, 75]],
  managua: [[0, 255, 207, 103], [0.1, 224, 159, 87], [0.2, 193, 116, 73], [0.3, 160, 81, 62], [0.4, 119, 51, 57], [0.5, 87, 41, 73], [0.6, 76, 61, 115], [0.7, 81, 99, 162], [0.8, 95, 137, 195], [0.9, 111, 182, 226], [1, 129, 231, 255]],
  soil: [[0, 214, 190, 150], [0.35, 168, 140, 104], [0.7, 82, 98, 112], [1, 26, 58, 112]],
};

export function cssGradient(name, angle = 90) {
  const s = CMAPS[name] || CMAPS.terrain;
  return 'linear-gradient(' + angle + 'deg,' + s.map((c) => 'rgb(' + c[1] + ',' + c[2] + ',' + c[3] + ') ' + c[0] * 100 + '%').join(',') + ')';
}

// 256-entry lookup table for a colour map.
function lut(name) {
  const s = CMAPS[name] || CMAPS.terrain;
  const out = new Uint8ClampedArray(256 * 3);
  for (let k = 0; k < 256; k++) {
    const t = k / 255;
    let i = 1;
    while (i < s.length - 1 && t > s[i][0]) i++;
    const a = s[i - 1], b = s[i], f = Math.min(1, Math.max(0, (t - a[0]) / (b[0] - a[0] || 1)));
    for (let c = 0; c < 3; c++) out[k * 3 + c] = a[c + 1] + (b[c + 1] - a[c + 1]) * f;
  }
  return out;
}

// Value range over all frames, ignoring the extreme 1% at either end so a
// single spike does not wash out the map.
function robustRange(data) {
  const n = data.length, step = Math.max(1, Math.floor(n / 50000)), sample = [];
  for (let i = 0; i < n; i += step) if (Number.isFinite(data[i])) sample.push(data[i]);
  if (!sample.length) return [0, 1];
  sample.sort((a, b) => a - b);
  let lo = sample[Math.floor(sample.length * 0.01)], hi = sample[Math.floor(sample.length * 0.99)];
  if (!(hi > lo)) { lo = sample[0]; hi = sample[sample.length - 1]; }
  if (!(hi > lo)) hi = lo + 1;
  return [lo, hi];
}

export function formatValue(v, units) {
  const a = Math.abs(v);
  let s;
  if (a !== 0 && (a < 1e-3 || a >= 1e5)) s = v.toExponential(1).replace('e', '×10^').replace(/\^(\+)?(-?)(\d+)/, (m, p, sg, d) => sup(sg + d));
  else s = (+v.toPrecision(3)).toLocaleString('en-US');
  return units && units !== '1' ? s + ' ' + units.replace(/\^(-?\d)/g, (m, d) => sup(d)) : s;
}
function sup(s) { const m = { '-': '⁻', 0: '⁰', 1: '¹', 2: '²', 3: '³', 4: '⁴', 5: '⁵', 6: '⁶', 7: '⁷', 8: '⁸', 9: '⁹' }; return String(s).split('').map((c) => m[c] ?? c).join(''); }

export class FieldPlayer {
  constructor(canvas, { onFrame } = {}) {
    this.canvas = canvas;
    this.onFrame = onFrame || (() => {});
    this.field = null;
    this.playing = !matchMedia('(prefers-reduced-motion: reduce)').matches;
    this.pos = 0; // fractional frame index
    this.visible = true;
    this.raf = 0;
    this.last = 0;
    this.hold = 0;
    this.off = document.createElement('canvas');
    this.tick = this.tick.bind(this);
    if ('IntersectionObserver' in window) {
      new IntersectionObserver((es) => { this.visible = es[0].isIntersecting; this.kick(); }).observe(canvas);
    }
    document.addEventListener('visibilitychange', () => this.kick());
    if ('ResizeObserver' in window) new ResizeObserver(() => this.draw()).observe(canvas);
  }

  // field: { shape: number[], time: number[], data: Float32Array } (row-major
  // [time, ...shape]); ex: the example's settings from data/demo.toml.
  // fit: 'cover' fills the canvas (a pre-computed shape chosen for this
  // screen); 'auto' fills it only when the shapes nearly match, else shows the
  // whole domain centred (a grid size the reader chose). range: the [lo, hi]
  // the colour map spans; by default, from the data. Pre-built frames pass
  // the range they were quantised to, which the legend shows.
  setData(field, ex, fit = 'cover', range = null) {
    let [lo, hi] = range || robustRange(field.data);
    if (!range && ex.symmetric) { const m = Math.max(Math.abs(lo), Math.abs(hi)); lo = -m; hi = m; }
    const nt = field.time.length;
    this.field = { ...field, nt, lo, hi, ex, fit, lut: lut(ex.cmap) };
    this.pos = this.playing ? 0 : nt - 1;
    this.hold = 0;
    this.draw();
    this.kick();
    return { lo, hi };
  }

  clear() { this.field = null; const c = this.canvas.getContext('2d'); c && c.clearRect(0, 0, this.canvas.width, this.canvas.height); }
  play() { this.playing = true; if (this.field && this.pos >= this.field.nt - 1) this.pos = 0; this.kick(); }
  pause() { this.playing = false; }
  seek(i) { if (!this.field) return; this.pos = Math.max(0, Math.min(this.field.nt - 1, i)); this.hold = 0; this.draw(); }

  kick() {
    if (this.raf || !this.playing || !this.field || !this.visible || document.hidden) return;
    this.last = performance.now();
    this.raf = requestAnimationFrame(this.tick);
  }
  tick(now) {
    this.raf = 0;
    if (!this.playing || !this.field || !this.visible || document.hidden) return;
    const dt = Math.min(0.1, (now - this.last) / 1000);
    this.last = now;
    const f = this.field;
    // ~9 s per run regardless of frame count, then hold the end for 2 s.
    if (this.pos >= f.nt - 1) {
      this.hold += dt;
      if (this.hold > 2) { this.pos = 0; this.hold = 0; }
    } else {
      this.pos = Math.min(f.nt - 1, this.pos + dt * (f.nt - 1) / 9);
    }
    this.draw();
    this.raf = requestAnimationFrame(this.tick);
  }

  draw() {
    const f = this.field;
    const cv = this.canvas;
    const w = cv.clientWidth, h = cv.clientHeight;
    if (!w || !h) return;
    const dpr = Math.min(2, window.devicePixelRatio || 1);
    if (cv.width !== Math.round(w * dpr) || cv.height !== Math.round(h * dpr)) { cv.width = Math.round(w * dpr); cv.height = Math.round(h * dpr); }
    if (!f) return;
    const img = f.shape.length >= 2 ? this.image2d() : this.image1d();
    const ctx = cv.getContext('2d');
    ctx.imageSmoothingEnabled = true;
    ctx.imageSmoothingQuality = 'high';
    ctx.clearRect(0, 0, cv.width, cv.height);
    const ar = img.width / img.height, car = cv.width / cv.height;
    if (f.fit === 'cover' || f.shape.length < 2 || Math.abs(Math.log(ar / car)) < 0.15) {
      // A pre-computed shape chosen for this screen, or a near match: fill.
      const s = Math.max(cv.width / img.width, cv.height / img.height);
      const dw = img.width * s, dh = img.height * s;
      ctx.drawImage(img, (cv.width - dw) / 2, (cv.height - dh) / 2, dw, dh);
    } else {
      // Another shape (the reader changed the grid size): the whole domain,
      // centred, its edges faded into the background.
      const s = Math.min(cv.width / img.width, cv.height / img.height);
      const dw = img.width * s, dh = img.height * s, x0 = (cv.width - dw) / 2, y0 = (cv.height - dh) / 2;
      ctx.drawImage(img, x0, y0, dw, dh);
      ctx.globalCompositeOperation = 'destination-out';
      const fade = (gx0, gy0, gx1, gy1, x, y, w, h) => {
        const g = ctx.createLinearGradient(gx0, gy0, gx1, gy1);
        g.addColorStop(0, 'rgba(0,0,0,1)');
        g.addColorStop(1, 'rgba(0,0,0,0)');
        ctx.fillStyle = g;
        ctx.fillRect(x, y, w, h);
      };
      const e = Math.min(dw, dh) * 0.12;
      if (x0 > 1) { fade(x0, 0, x0 + e, 0, x0, y0, e, dh); fade(x0 + dw, 0, x0 + dw - e, 0, x0 + dw - e, y0, e, dh); }
      if (y0 > 1) { fade(0, y0, 0, y0 + e, x0, y0, dw, e); fade(0, y0 + dh, 0, y0 + dh - e, x0, y0 + dh - e, dw, e); }
      ctx.globalCompositeOperation = 'source-over';
    }
    const i = Math.round(this.pos);
    this.onFrame(f.time[i], i, f.nt);
  }

  values2d() {
    const f = this.field, [nx, ny] = f.shape, n = nx * ny;
    const i0 = Math.floor(this.pos), i1 = Math.min(f.nt - 1, i0 + 1), fr = this.pos - i0;
    const a = f.data.subarray(i0 * n, (i0 + 1) * n), b = f.data.subarray(i1 * n, (i1 + 1) * n);
    const out = this._v && this._v.length === n ? this._v : (this._v = new Float32Array(n));
    const sc = 1 / (f.hi - f.lo);
    for (let k = 0; k < n; k++) out[k] = ((a[k] + (b[k] - a[k]) * fr) - f.lo) * sc;
    return out;
  }

  // The field at the current (fractional) frame, interpolated (separable
  // Catmull-Rom cubic) to about 640 px across before shading, so hillshade
  // and contours stay smooth when a coarse grid is drawn large.
  image2d() {
    const f = this.field, [nx, ny] = f.shape, ex = f.ex;
    const v = this.values2d();
    const k = Math.max(1, Math.min(10, Math.round(640 / Math.max(nx, ny))));
    const W = nx * k, H = ny * k;
    const off = this.off;
    if (off.width !== W || off.height !== H) { off.width = W; off.height = H; this._img = null; this._u = null; this._t = null; this._w = null; }
    // Per output coordinate: the four source indices and cubic weights.
    if (!this._w) {
      const taps = (n, N) => {
        const idx = new Int32Array(N * 4), wt = new Float32Array(N * 4);
        for (let X = 0; X < N; X++) {
          const fx = (X + 0.5) / k - 0.5, i = Math.floor(fx), t = fx - i;
          const w = [((-t + 2) * t - 1) * t / 2, ((3 * t - 5) * t * t + 2) / 2, ((-3 * t + 4) * t + 1) * t / 2, (t - 1) * t * t / 2];
          for (let q = 0; q < 4; q++) { idx[X * 4 + q] = Math.min(n - 1, Math.max(0, i - 1 + q)); wt[X * 4 + q] = w[q]; }
        }
        return { idx, wt };
      };
      this._w = { x: taps(nx, W), y: taps(ny, H) };
    }
    const { x: tx, y: ty } = this._w;
    // pass 1: along y, tmp[i*H + Y]; pass 2: along x, u[X*H + Y]
    const tmp = this._t || (this._t = new Float32Array(nx * H));
    for (let i = 0; i < nx; i++) {
      const base = i * ny;
      for (let Y = 0; Y < H; Y++) {
        const o = Y * 4;
        tmp[i * H + Y] = v[base + ty.idx[o]] * ty.wt[o] + v[base + ty.idx[o + 1]] * ty.wt[o + 1] + v[base + ty.idx[o + 2]] * ty.wt[o + 2] + v[base + ty.idx[o + 3]] * ty.wt[o + 3];
      }
    }
    const u = this._u || (this._u = new Float32Array(W * H));
    for (let X = 0; X < W; X++) {
      const o = X * 4, i0 = tx.idx[o] * H, i1 = tx.idx[o + 1] * H, i2 = tx.idx[o + 2] * H, i3 = tx.idx[o + 3] * H;
      const w0 = tx.wt[o], w1 = tx.wt[o + 1], w2 = tx.wt[o + 2], w3 = tx.wt[o + 3];
      for (let Y = 0; Y < H; Y++) u[X * H + Y] = tmp[i0 + Y] * w0 + tmp[i1 + Y] * w1 + tmp[i2 + Y] * w2 + tmp[i3 + Y] * w3;
    }
    const octx = off.getContext('2d');
    const img = this._img || (this._img = octx.createImageData(W, H));
    const dd = img.data, L = f.lut, levels = ex.contours || 0;
    const relief = ex.shade ? 14 * Math.max(nx, ny) / 220 * k : 0;
    for (let Y = 0; Y < H; Y++) {
      for (let X = 0; X < W; X++) {
        const q = X * H + Y;
        const t = Math.min(1, Math.max(0, u[q]));
        const ci = (t * 255) | 0;
        let m = 1;
        if (relief) {
          const qx = X < W - 1 ? q + H : q, qy = Y < H - 1 ? q + 1 : q;
          m = 1 + (-(u[qx] - u[q]) * 0.7 + (u[qy] - u[q]) * 0.7) * relief;
          m = m < 0.55 ? 0.55 : m > 1.35 ? 1.35 : m;
        }
        if (levels && X < W - 1 && Y < H - 1) {
          const b0 = Math.floor(t * levels);
          if (b0 !== Math.floor(Math.min(1, Math.max(0, u[q + H])) * levels) || b0 !== Math.floor(Math.min(1, Math.max(0, u[q + 1])) * levels)) m *= 0.84;
        }
        const p = ((H - 1 - Y) * W + X) * 4;
        dd[p] = L[ci * 3] * m; dd[p + 1] = L[ci * 3 + 1] * m; dd[p + 2] = L[ci * 3 + 2] * m; dd[p + 3] = 255;
      }
    }
    octx.putImageData(img, 0, 0);
    return off;
  }

  // 1-D fields are drawn as a time × space section, revealed up to the
  // current time. Index 0 is drawn at the top when ex.flip is set (depth).
  image1d() {
    const f = this.field, nz = f.shape[0], nt = f.nt, ex = f.ex;
    const off = this.off;
    if (off.width !== nt || off.height !== nz) { off.width = nt; off.height = nz; this._img = null; }
    const octx = off.getContext('2d');
    const img = this._img || (this._img = octx.createImageData(nt, nz));
    const d = img.data, L = f.lut, upto = Math.round(this.pos), sc = 1 / (f.hi - f.lo);
    for (let t = 0; t < nt; t++) {
      for (let z = 0; z < nz; z++) {
        const p = ((ex.flip ? z : nz - 1 - z) * nt + t) * 4;
        if (t > upto) { d[p + 3] = 0; continue; }
        const val = Math.min(1, Math.max(0, (f.data[t * nz + z] - f.lo) * sc));
        const ci = (val * 255) | 0;
        d[p] = L[ci * 3]; d[p + 1] = L[ci * 3 + 1]; d[p + 2] = L[ci * 3 + 2]; d[p + 3] = 255;
      }
    }
    octx.putImageData(img, 0, 0);
    return off;
  }
}
