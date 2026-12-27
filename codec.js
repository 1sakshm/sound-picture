// Progressive picture codec: any beginning of the data decodes to the whole picture, and more data makes it sharper.
//
// YCbCr 4:2:0 -> 9/7 wavelet -> bit planes, most important first -> adaptive binary range coder.
// Header: width (2), height (2), then 4 bits per subband giving its number of bit planes.
(function (root) {
  'use strict';

  const LEVELS = 5, BANDS = 3 * LEVELS + 1, HEAD = 4 + Math.ceil(BANDS * 3 / 2);
  const MAX_SIDE = 2048;

  // ---------- wavelet (CDF 9/7 lifting, near-orthonormal) ----------
  const STEPS = [-1.586134342, -0.052980118, 0.882911076, 0.443506852], NORM = 1.149604398;
  function lift(a, n, first, k) {
    for (let i = first; i < n; i += 2) {
      const l = i > 0 ? a[i - 1] : a[i + 1], r = i + 1 < n ? a[i + 1] : a[i - 1];
      a[i] += k * (l + r);
    }
  }
  function line(a, t, n, inverse) {
    if (n < 2) return;
    const low = (n + 1) >> 1;
    if (!inverse) {
      for (let s = 0; s < 4; s++) lift(a, n, s % 2 ? 0 : 1, STEPS[s]);
      for (let i = 0; i < n; i++) t[i & 1 ? low + (i >> 1) : i >> 1] = i & 1 ? a[i] / NORM : a[i] * NORM;
      for (let i = 0; i < n; i++) a[i] = t[i];
    } else {
      for (let i = 0; i < n; i++) t[i] = i & 1 ? a[low + (i >> 1)] * NORM : a[i >> 1] / NORM;
      for (let i = 0; i < n; i++) a[i] = t[i];
      for (let s = 3; s >= 0; s--) lift(a, n, s % 2 ? 0 : 1, -STEPS[s]);
    }
  }
  function wavelet(d, w, h, inverse) {
    const a = new Float64Array(Math.max(w, h)), t = new Float64Array(Math.max(w, h));
    const rows = (cw, ch) => {
      for (let y = 0; y < ch; y++) {
        for (let x = 0; x < cw; x++) a[x] = d[y * w + x];
        line(a, t, cw, inverse);
        for (let x = 0; x < cw; x++) d[y * w + x] = a[x];
      }
    };
    const cols = (cw, ch) => {
      for (let x = 0; x < cw; x++) {
        for (let y = 0; y < ch; y++) a[y] = d[y * w + x];
        line(a, t, ch, inverse);
        for (let y = 0; y < ch; y++) d[y * w + x] = a[y];
      }
    };
    for (let i = 0; i < LEVELS; i++) {
      const l = inverse ? LEVELS - 1 - i : i, cw = half(w, l), ch = half(h, l);
      if (inverse) { cols(cw, ch); rows(cw, ch); } else { rows(cw, ch); cols(cw, ch); }
    }
  }
  const half = (n, times) => { while (times--) n = (n + 1) >> 1; return n; };

  // Subbands from coarse to fine. `kind` 0 = average, 1..3 = detail directions.
  function subbands(w, h) {
    const list = [{ x: 0, y: 0, w: half(w, LEVELS), h: half(h, LEVELS), kind: 0, parent: null }];
    for (let l = LEVELS; l >= 1; l--) {
      const lw = half(w, l), lh = half(h, l), W = half(w, l - 1), H = half(h, l - 1);
      const add = b => {                       // the parent is the same direction, one level coarser
        const parent = l === LEVELS ? null : list[list.length - 3];
        list.push({ ...b, parent: parent && parent.w && parent.h ? parent : null });
      };
      add({ x: lw, y: 0, w: W - lw, h: lh, kind: 1 });
      add({ x: 0, y: lh, w: lw, h: H - lh, kind: 2 });
      add({ x: lw, y: lh, w: W - lw, h: H - lh, kind: 3 });
    }
    return list;
  }

  // ---------- adaptive binary range coder ----------
  const TOP = 1 << 24;
  class Model {
    constructor(n) { this.a = new Float64Array(n).fill(32768); this.b = new Float64Array(n).fill(32768); }
    p(c) { return Math.max(32, Math.min(32736, (this.a[c] + this.b[c]) >> 2)); }   // chance of 0, out of 32768
    learn(c, bit) {
      const target = bit ? 0 : 65535;
      this.a[c] += (target - this.a[c]) / 16; this.b[c] += (target - this.b[c]) / 128;
    }
  }
  class Encoder {
    constructor(contexts, limit) {
      this.m = new Model(contexts); this.limit = limit;
      this.out = []; this.low = 0; this.range = 0xFFFFFFFF; this.cache = 0; this.pending = 1;
    }
    bit(c, bit) {
      if (this.out.length > this.limit) return -1;
      const bound = (this.range >>> 15) * (c < 0 ? 16384 : this.m.p(c));
      if (bit) { this.low += bound; this.range -= bound; } else this.range = bound;
      if (c >= 0) this.m.learn(c, bit);
      while (this.range < TOP) { this.range = (this.range * 256) >>> 0; this.shift(); }
      return bit;
    }
    shift() {
      if (this.low < 0xFF000000 || this.low > 0xFFFFFFFF) {
        const carry = this.low > 0xFFFFFFFF ? 1 : 0;
        let v = this.cache;
        do { this.out.push((v + carry) & 255); v = 255; } while (--this.pending);
        this.cache = Math.floor(this.low / TOP) & 255;
      }
      this.pending++;
      this.low = (this.low % TOP) * 256;
    }
    finish() { for (let i = 0; i < 5; i++) this.shift(); return this.out.slice(1); }  // byte 0 is always 0
  }
  class Decoder {
    constructor(contexts, bytes, pos) {
      this.m = new Model(contexts); this.b = bytes; this.pos = pos; this.range = 0xFFFFFFFF; this.code = 0;
      for (let i = 0; i < 4; i++) this.code = ((this.code << 8) | (bytes[this.pos++] ?? 0)) >>> 0;
      this.ended = this.pos > bytes.length;
    }
    // Returns -1 once a byte that has not arrived yet would be needed. Everything before that is exact.
    bit(c) {
      while (this.range < TOP) {
        if (this.pos >= this.b.length) this.ended = true;
        if (this.ended) return -1;
        this.range = (this.range * 256) >>> 0;
        this.code = ((this.code << 8) | this.b[this.pos++]) >>> 0;
      }
      if (this.ended) return -1;
      const bound = (this.range >>> 15) * (c < 0 ? 16384 : this.m.p(c));
      let bit = 0;
      if (this.code < bound) this.range = bound;
      else { this.code = (this.code - bound) >>> 0; this.range -= bound; bit = 1; }
      if (c >= 0) this.m.learn(c, bit);
      return bit;
    }
  }

  // ---------- bit-plane pass, identical for both directions ----------
  const NEAR = Uint8Array.from({ length: 64 }, (_, v) => (v === 0 ? 0 : v <= 2 ? 1 : v <= 4 ? 2 : v <= 7 ? 3 : v <= 12 ? 4 : v <= 20 ? 5 : v <= 36 ? 6 : 7));
  const CONTEXTS = 2 * 4 * 8 * 4 + 2 * 4;
  function walk(coder, comps) {
    let top = 0;
    for (const c of comps) for (const b of c.bands) top = Math.max(top, b.planes);
    for (let p = top - 1; p >= 0; p--) {
      const one = 1 << p;
      for (let n = 0; n < BANDS; n++) {
        for (let ci = 0; ci < 3; ci++) {
          const { w, mag, neg, prec, value, sign, bands } = comps[ci], b = bands[n];
          if (p >= b.planes) continue;
          const par = b.parent, colour = ci ? 1 : 0;
          for (let y = 0; y < b.h; y++) {
            const up = y > 0, down = y + 1 < b.h;
            for (let x = 0; x < b.w; x++) {
              const i = (b.y + y) * w + b.x + x, left = x > 0, right = x + 1 < b.w;
              let near = 0;
              if (left) near += 2 * mag[i - 1];
              if (right) near += 2 * mag[i + 1];
              if (up) near += 2 * mag[i - w] + (left ? mag[i - w - 1] : 0) + (right ? mag[i - w + 1] : 0);
              if (down) near += 2 * mag[i + w] + (left ? mag[i + w - 1] : 0) + (right ? mag[i + w + 1] : 0);
              near = NEAR[Math.min(63, near >> p)];
              if (mag[i]) {
                const bit = coder.bit(256 + colour * 4 + (near < 3 ? 0 : near < 6 ? 1 : 2), value ? (value[i] >> p) & 1 : 0);
                if (bit < 0) return;
                if (bit) mag[i] |= one;
              } else {
                let above = 0;
                if (par) {
                  const v = mag[(par.y + Math.min(y >> 1, par.h - 1)) * w + par.x + Math.min(x >> 1, par.w - 1)] >> p;
                  above = v === 0 ? 1 : v < 4 ? 2 : 3;
                }
                const bit = coder.bit(((colour * 4 + b.kind) * 8 + near) * 4 + above, value ? (value[i] >> p) & 1 : 0);
                if (bit < 0) return;
                if (bit) {
                  const s = coder.bit(-1, sign ? sign[i] : 0);
                  if (s < 0) return;
                  mag[i] = one; neg[i] = s;
                }
              }
              prec[i] = p;
            }
          }
        }
      }
    }
  }

  function component(w, h) {
    return { w, h, bands: subbands(w, h), mag: new Int32Array(w * h), neg: new Uint8Array(w * h), prec: new Uint8Array(w * h) };
  }

  // rgba: 4 bytes per pixel. Returns at most maxBytes bytes.
  function encode({ width: w, height: h, data }, maxBytes) {
    if (w < 1 || h < 1 || w > MAX_SIDE || h > MAX_SIDE) throw new Error('Picture size not supported');
    const cw = (w + 1) >> 1, ch = (h + 1) >> 1;
    const Y = new Float64Array(w * h), U = new Float64Array(cw * ch), V = new Float64Array(cw * ch), count = new Float64Array(cw * ch);
    for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) {
      const i = y * w + x, r = data[4 * i], g = data[4 * i + 1], b = data[4 * i + 2];
      const l = 0.299 * r + 0.587 * g + 0.114 * b, c = (y >> 1) * cw + (x >> 1);
      Y[i] = l - 128; U[c] += (b - l) * 0.564; V[c] += (r - l) * 0.713; count[c]++;
    }
    for (let i = 0; i < count.length; i++) { U[i] /= count[i]; V[i] /= count[i]; }

    const out = new Uint8Array(HEAD), view = new DataView(out.buffer);
    view.setUint16(0, w); view.setUint16(2, h);
    let nib = 0;
    const comps = [[Y, w, h], [U, cw, ch], [V, cw, ch]].map(([d, W, H]) => {
      wavelet(d, W, H, false);
      const c = component(W, H);
      c.value = Int32Array.from(d, v => Math.min(32767, Math.floor(Math.abs(v))));
      c.sign = Uint8Array.from(d, v => (v < 0 ? 1 : 0));
      for (const b of c.bands) {
        let max = 0;
        for (let y = 0; y < b.h; y++) for (let x = 0; x < b.w; x++) max = Math.max(max, c.value[(b.y + y) * W + b.x + x]);
        b.planes = max ? 32 - Math.clz32(max) : 0;
        out[4 + (nib >> 1)] |= b.planes << (nib & 1 ? 0 : 4);
        nib++;
      }
      return c;
    });
    const coder = new Encoder(CONTEXTS, maxBytes - HEAD + 8);
    walk(coder, comps);
    const body = coder.finish(), all = new Uint8Array(Math.min(maxBytes, HEAD + body.length));
    all.set(out); all.set(body.slice(0, all.length - HEAD), HEAD);
    return all;
  }

  // Decodes whatever has arrived. Returns null until the header is there.
  function decode(bytes) {
    if (bytes.length < HEAD + 4) return null;
    const w = (bytes[0] << 8) | bytes[1], h = (bytes[2] << 8) | bytes[3];
    if (!w || !h || w > MAX_SIDE || h > MAX_SIDE) return null;
    const cw = (w + 1) >> 1, ch = (h + 1) >> 1;
    let nib = 0;
    const comps = [[w, h], [cw, ch], [cw, ch]].map(([W, H]) => {
      const c = component(W, H);
      for (const b of c.bands) { b.planes = (bytes[4 + (nib >> 1)] >> (nib & 1 ? 0 : 4)) & 15; nib++; }
      return c;
    });
    walk(new Decoder(CONTEXTS, bytes, HEAD), comps);
    const [Y, U, V] = comps.map(c => {
      const d = new Float64Array(c.w * c.h);
      for (let i = 0; i < d.length; i++) if (c.mag[i]) {
        const v = c.mag[i] + 0.42 * (1 << c.prec[i]);
        d[i] = c.neg[i] ? -v : v;
      }
      wavelet(d, c.w, c.h, true);
      return d;
    });
    const data = new Uint8ClampedArray(w * h * 4);
    for (let y = 0; y < h; y++) {
      const fy = Math.max(0, Math.min(ch - 1, (y - 0.5) / 2)), y0 = Math.floor(fy), y1 = Math.min(ch - 1, y0 + 1), ty = fy - y0;
      for (let x = 0; x < w; x++) {
        const fx = Math.max(0, Math.min(cw - 1, (x - 0.5) / 2)), x0 = Math.floor(fx), x1 = Math.min(cw - 1, x0 + 1), tx = fx - x0;
        const mix = d => (d[y0 * cw + x0] * (1 - tx) + d[y0 * cw + x1] * tx) * (1 - ty) + (d[y1 * cw + x0] * (1 - tx) + d[y1 * cw + x1] * tx) * ty;
        const l = Y[y * w + x] + 128, u = mix(U) / 0.564, v = mix(V) / 0.713, i = 4 * (y * w + x);
        data[i] = l + v; data[i + 2] = l + u; data[i + 1] = l - (0.299 * v + 0.114 * u) / 0.587; data[i + 3] = 255;
      }
    }
    return { width: w, height: h, data };
  }

  const api = { encode, decode, HEAD };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.Codec = api;
})(typeof self !== 'undefined' ? self : this);
