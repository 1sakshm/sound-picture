// Data-over-sound modem: bytes -> audio samples -> bytes. No DOM, runs in browsers and Node.
//
// The sound is one continuous, noise-like stream of OFDM symbols, so it is heard as a steady rush.
// Packet = known reference symbol (also used to find the packet) + 10 data symbols.
// Data is differential PSK between consecutive symbols, so no channel estimate is needed.
// Inside a packet: convolutional code + interleaver + CRC32.
// Across packets: parity packets, some sent early so that the start of the data is repaired quickly.
(function (root) {
  'use strict';

  const RATE = 48000;
  const NFFT = 2048, CP = 512, SYM = NFFT + CP;
  const BLEND = 96;                           // samples of cross-fade between symbols, avoids clicks
  const DATA_SYMS = 10;
  const PACKET = (DATA_SYMS + 1) * SYM;
  const LEAD = 6 * SYM, TRAIL = 2 * SYM;      // filler that fades in and out
  const EARLY = 160;                          // FFT window margin for paths ahead of the strongest
  const HEADER = 8, CRC = 4;
  const MAX_PACKETS = 28;                     // about 17 s in total

  // `tilt` lowers the high notes by that many dB per octave, which makes the sound less harsh.
  const BANDS = [
    { lo: 34, carriers: 312, tilt: 3, sync: 0.22, maxDrift: 1.5 },            // 0.8 to 8.1 kHz
    { lo: 708, carriers: 128, tilt: 0, sync: 0.28, maxDrift: 1, highpass: 16200 },  // 16.6 to 19.6 kHz
  ];
  const MODES = [
    { id: 0, name: 'fast', bits: 2, band: BANDS[0] },
    { id: 1, name: 'reliable', bits: 1, band: BANDS[0] },
    { id: 2, name: 'silent', bits: 2, band: BANDS[1] },
  ];
  for (const m of MODES) {
    m.coded = m.band.carriers * DATA_SYMS * m.bits;
    m.info = m.coded / 2;
    m.bytes = Math.floor((m.info - 6) / 8);
    m.payload = m.bytes - HEADER - CRC;
  }

  // ---------- helpers ----------
  function rng(seed) {
    let s = seed >>> 0;
    return () => {
      s = (s + 0x6D2B79F5) | 0;
      let t = Math.imul(s ^ (s >>> 15), 1 | s);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }

  const twiddles = new Map();
  function fft(re, im, inverse) {
    const n = re.length;
    let tw = twiddles.get(n);
    if (!tw) {
      tw = { c: new Float64Array(n / 2), s: new Float64Array(n / 2) };
      for (let i = 0; i < n / 2; i++) {
        tw.c[i] = Math.cos(2 * Math.PI * i / n);
        tw.s[i] = Math.sin(2 * Math.PI * i / n);
      }
      twiddles.set(n, tw);
    }
    for (let i = 1, j = 0; i < n; i++) {
      let bit = n >> 1;
      for (; j & bit; bit >>= 1) j ^= bit;
      j ^= bit;
      if (i < j) {
        let t = re[i]; re[i] = re[j]; re[j] = t;
        t = im[i]; im[i] = im[j]; im[j] = t;
      }
    }
    const sign = inverse ? 1 : -1;
    for (let len = 2; len <= n; len <<= 1) {
      const half = len >> 1, step = n / len;
      for (let i = 0; i < n; i += len) {
        for (let k = 0; k < half; k++) {
          const wr = tw.c[k * step], wi = sign * tw.s[k * step];
          const a = i + k, b = a + half;
          const xr = re[b] * wr - im[b] * wi, xi = re[b] * wi + im[b] * wr;
          re[b] = re[a] - xr; im[b] = im[a] - xi;
          re[a] += xr; im[a] += xi;
        }
      }
    }
    if (inverse) for (let i = 0; i < n; i++) { re[i] /= n; im[i] /= n; }
  }

  const crcTable = new Uint32Array(256).map((_, n) => {
    for (let k = 0; k < 8; k++) n = n & 1 ? 0xEDB88320 ^ (n >>> 1) : n >>> 1;
    return n;
  });
  function crc32(bytes, len = bytes.length) {
    let c = 0xFFFFFFFF;
    for (let i = 0; i < len; i++) c = crcTable[(c ^ bytes[i]) & 255] ^ (c >>> 8);
    return (c ^ 0xFFFFFFFF) >>> 0;
  }

  // ---------- packet erasure code, GF(256) ----------
  const EXP = new Uint8Array(512), LOG = new Uint8Array(256);
  for (let i = 0, x = 1; i < 255; i++) {
    EXP[i] = EXP[i + 255] = x; LOG[x] = i;
    x <<= 1; if (x & 256) x ^= 0x11D;
  }
  const mul = (a, b) => (a && b ? EXP[LOG[a] + LOG[b]] : 0);
  const inv = a => EXP[255 - LOG[a]];
  function addScaled(dst, src, f) {
    if (f) for (let i = 0; i < dst.length; i++) dst[i] ^= mul(src[i], f);
  }
  const parityCount = K => Math.max(2, Math.floor(K / 4));

  // What each packet on the wire holds, as coefficients of the K data packets.
  // Two parity packets go out early and cover only the data sent before them.
  const layouts = new Map();
  function layout(K) {
    if (layouts.has(K)) return layouts.get(K);
    const rows = [], P = parityCount(K);
    let p = 0;
    const parity = upTo => {
      const row = new Uint8Array(K);
      for (let i = 0; i < upTo; i++) row[i] = inv((K + p) ^ i);
      p++; rows.push(row);
    };
    const early = P >= 4 ? [Math.floor(K / 4), Math.floor(K / 2)] : [];
    for (let i = 0; i < K; i++) {
      const row = new Uint8Array(K);
      row[i] = 1; rows.push(row);
      if (early.includes(i + 1)) parity(i + 1);
    }
    while (p < P) parity(K);
    layouts.set(K, rows);
    return rows;
  }

  // Solves for data packets as packets arrive, in any order.
  class Solver {
    constructor(K, size) { this.K = K; this.size = size; this.rows = new Array(K).fill(null); this.rank = 0; }
    add(coef, body) {
      const c = coef.slice(), d = body.slice();
      for (let i = 0; i < this.K; i++) if (c[i] && this.rows[i]) {
        const f = c[i];
        addScaled(d, this.rows[i].d, f); addScaled(c, this.rows[i].c, f);
      }
      const pivot = c.findIndex(v => v);
      if (pivot < 0) return false;
      const f = inv(c[pivot]);
      for (const a of [c, d]) for (let i = 0; i < a.length; i++) a[i] = mul(a[i], f);
      for (const r of this.rows) if (r && r.c[pivot]) {
        const g = r.c[pivot];
        addScaled(r.c, c, g); addScaled(r.d, d, g);
      }
      this.rows[pivot] = { c, d };
      this.rank++;
      return true;
    }
    // Number of data packets known from the very start without a gap.
    prefix() {
      let n = 0;
      while (n < this.K && this.rows[n] && this.rows[n].c.every((v, i) => !v || i === n)) n++;
      return n;
    }
    bytes(length) {
      const n = this.prefix(), out = new Uint8Array(n * this.size);
      for (let i = 0; i < n; i++) out.set(this.rows[i].d, i * this.size);
      return out.slice(0, length);
    }
  }

  // ---------- convolutional code, K=7, rate 1/2 ----------
  const parity7 = x => { x ^= x >> 4; x ^= x >> 2; x ^= x >> 1; return x & 1; };
  const OUT_A = new Uint8Array(128), OUT_B = new Uint8Array(128);
  for (let i = 0; i < 128; i++) { OUT_A[i] = parity7(i & 0o171); OUT_B[i] = parity7(i & 0o133); }

  function convEncode(bits) {
    const out = new Uint8Array(bits.length * 2);
    let reg = 0;
    for (let i = 0; i < bits.length; i++) {
      reg = ((reg << 1) | bits[i]) & 127;
      out[2 * i] = OUT_A[reg]; out[2 * i + 1] = OUT_B[reg];
    }
    return out;
  }
  // Soft input: positive means bit 0. The encoder always ends in state 0.
  function viterbi(soft) {
    const n = soft.length / 2, back = new Uint8Array(n * 64);
    let cost = new Float64Array(64).fill(-1e18), next = new Float64Array(64);
    cost[0] = 0;
    for (let t = 0; t < n; t++) {
      const a = soft[2 * t], b = soft[2 * t + 1];
      for (let s = 0; s < 64; s++) {
        const p0 = s >> 1, p1 = p0 | 32;
        const r0 = s, r1 = s | 64;
        const m0 = cost[p0] + (OUT_A[r0] ? -a : a) + (OUT_B[r0] ? -b : b);
        const m1 = cost[p1] + (OUT_A[r1] ? -a : a) + (OUT_B[r1] ? -b : b);
        if (m1 > m0) { next[s] = m1; back[t * 64 + s] = 1; } else next[s] = m0;
      }
      [cost, next] = [next, cost];
    }
    const bits = new Uint8Array(n);
    let s = 0;
    for (let t = n - 1; t >= 0; t--) {
      bits[t] = s & 1;
      s = (s >> 1) | (back[t * 64 + s] ? 32 : 0);
    }
    return bits;
  }

  // ---------- sequences shared by both ends ----------
  for (const m of MODES) {
    const r = rng(1000 + m.id);
    m.perm = Uint16Array.from({ length: m.coded }, (_, i) => i);
    for (let i = m.coded - 1; i > 0; i--) {
      const j = Math.floor(r() * (i + 1));
      [m.perm[i], m.perm[j]] = [m.perm[j], m.perm[i]];
    }
    m.scramble = Uint8Array.from({ length: m.info }, () => (r() < 0.5 ? 0 : 1));
    m.scramble.fill(0, m.info - 6);           // keep the tail zero so the decoder ends in state 0
  }
  const randomPhases = (n, r) => Float64Array.from({ length: n }, () => 2 * Math.PI * r());

  // One symbol as NFFT samples with rms 0.25.
  function waveform(band, phase) {
    const re = new Float64Array(NFFT), im = new Float64Array(NFFT);
    for (let k = 0; k < band.carriers; k++) {
      const b = band.lo + k;
      re[b] = band.gain[k] * Math.cos(phase[k]); im[b] = band.gain[k] * Math.sin(phase[k]);
      re[NFFT - b] = re[b]; im[NFFT - b] = -im[b];
    }
    fft(re, im, true);
    return re;
  }

  const SEARCH = 8192, HOP = SEARCH - SYM;
  BANDS.forEach((band, n) => {
    band.gain = Float64Array.from({ length: band.carriers }, (_, k) => 10 ** (-band.tilt * Math.log2((band.lo + k) / band.lo) / 20));
    const power = band.gain.reduce((a, g) => a + g * g, 0);
    band.gain = band.gain.map(g => 0.25 * NFFT * g / Math.sqrt(2 * power));
    band.ref = randomPhases(band.carriers, rng(7 + n));
    const x = waveform(band, band.ref), re = new Float64Array(SEARCH), im = new Float64Array(SEARCH);
    for (let i = 0; i < SYM; i++) re[i] = x[(i + NFFT - CP) % NFFT];
    band.refEnergy = re.reduce((a, v) => a + v * v, 0);
    fft(re, im, false);
    band.spec = { re, im };
    band.binLo = Math.floor((band.lo - 3) * SEARCH / NFFT);
    band.binHi = Math.ceil((band.lo + band.carriers + 3) * SEARCH / NFFT);
  });

  // ---------- transmitter ----------
  function writeSymbol(out, at, band, phase) {
    const x = waveform(band, phase);
    for (let i = 0; i < SYM + BLEND; i++) {
      const w = Math.min(1, (i + 0.5) / BLEND, (SYM + BLEND - i - 0.5) / BLEND);
      if (at + i < out.length) out[at + i] += x[(i + NFFT - CP) % NFFT] * Math.sin(w * Math.PI / 2) ** 2;
    }
  }

  function writePacket(out, at, bytes, mode) {
    const { band } = mode, bits = new Uint8Array(mode.info);
    for (let i = 0; i < mode.bytes * 8; i++) bits[i] = (bytes[i >> 3] >> (7 - (i & 7))) & 1;
    for (let i = 0; i < mode.info; i++) bits[i] ^= mode.scramble[i];
    const coded = convEncode(bits), sent = new Uint8Array(mode.coded);
    for (let i = 0; i < mode.coded; i++) sent[mode.perm[i]] = coded[i];
    const phase = band.ref.slice();
    let n = 0;
    writeSymbol(out, at, band, phase);
    for (let s = 1; s <= DATA_SYMS; s++) {
      for (let k = 0; k < band.carriers; k++) {
        if (mode.bits === 2) {
          const x = sent[n++] ? -1 : 1, y = sent[n++] ? -1 : 1;
          phase[k] += Math.atan2(y, x);
        } else phase[k] += sent[n++] ? Math.PI : 0;
      }
      writeSymbol(out, at + s * SYM, band, phase);
    }
  }

  // Removes the faint audible part that symbol changes and clipping add to near-silent sound.
  function highpass(x, cutoff) {
    const H = 127, taps = new Float64Array(H + 1), fc = cutoff / RATE;
    for (let i = 0; i <= H; i++) {
      const w = 0.42 + 0.5 * Math.cos(Math.PI * i / H) + 0.08 * Math.cos(2 * Math.PI * i / H);
      taps[i] = (i ? -Math.sin(2 * Math.PI * fc * i) / (Math.PI * i) : 1 - 2 * fc) * w;
    }
    const pad = new Float32Array(x.length + 2 * H), out = new Float32Array(x.length);
    pad.set(x, H);
    for (let n = 0; n < x.length; n++) {
      const c = n + H;
      let v = taps[0] * pad[c];
      for (let i = 1; i <= H; i++) v += taps[i] * (pad[c - i] + pad[c + i]);
      out[n] = v;
    }
    return out;
  }

  function maxDataPackets() {
    let K = 1;
    while (K + 1 + parityCount(K + 1) <= MAX_PACKETS) K++;
    return K;
  }
  const capacity = modeId => maxDataPackets() * MODES[modeId].payload;

  function plan(length, modeId) {
    const K = Math.max(1, Math.ceil(length / MODES[modeId].payload)), N = K + parityCount(K);
    return { K, N, seconds: (LEAD + N * PACKET + TRAIL) / RATE };
  }

  function encode(data, modeId) {
    if (!data.length || data.length > capacity(modeId)) throw new Error('Data size does not fit this mode');
    const mode = MODES[modeId], { K, N } = plan(data.length, modeId), id = crc32(data), filler = rng(99);
    const out = new Float32Array(LEAD + N * PACKET + TRAIL);
    const fill = (from, to) => { for (let at = from; at < to; at += SYM) writeSymbol(out, at, mode.band, randomPhases(mode.band.carriers, filler)); };
    fill(0, LEAD);
    layout(K).forEach((row, i) => {
      const body = new Uint8Array(mode.payload);
      row.forEach((f, j) => addScaled(body, data.subarray(j * mode.payload, (j + 1) * mode.payload), f));
      const p = new Uint8Array(mode.bytes), v = new DataView(p.buffer);
      v.setUint16(0, id & 0xFFFF); p[2] = i; p[3] = K; p[4] = N; p[5] = 16 | mode.id;   // 16 = format version
      v.setUint16(6, data.length);
      p.set(body, HEADER);
      v.setUint32(mode.bytes - CRC, crc32(p, mode.bytes - CRC));
      writePacket(out, LEAD + i * PACKET, p, mode);
    });
    fill(LEAD + N * PACKET, out.length);
    for (let i = 0; i < LEAD; i++) out[i] *= Math.sin(i / LEAD * Math.PI / 2) ** 2;
    for (let i = 0; i < TRAIL; i++) out[out.length - 1 - i] *= Math.sin(i / TRAIL * Math.PI / 2) ** 2;
    for (let i = 0; i < out.length; i++) out[i] = Math.max(-0.85, Math.min(0.85, out[i]));
    return mode.band.highpass ? highpass(out, mode.band.highpass) : out;
  }

  // ---------- receiver ----------
  function demodulate(buf, at, band) {
    const C = band.carriers, spectra = [];
    for (let s = 0; s <= DATA_SYMS; s++) {
      const start = at + s * SYM + CP - EARLY;
      const re = Float64Array.from(buf.subarray(start, start + NFFT)), im = new Float64Array(NFFT);
      fft(re, im, false);
      spectra.push({ re, im });
    }
    const zr = new Float64Array(C * DATA_SYMS), zi = new Float64Array(C * DATA_SYMS);
    for (let s = 0; s < DATA_SYMS; s++) {
      const p = spectra[s], q = spectra[s + 1];
      for (let k = 0; k < C; k++) {
        const b = band.lo + k, n = s * C + k;
        zr[n] = q.re[b] * p.re[b] + q.im[b] * p.im[b];
        zi[n] = q.im[b] * p.re[b] - q.re[b] * p.im[b];
      }
    }
    return { zr, zi };
  }

  // Clock mismatch or a moving hand turns each carrier in proportion to its frequency.
  // Raising to a power strips the data and leaves that rotation, which is then searched for.
  function findDrift(z, power, band) {
    const C = band.carriers, sumR = new Float64Array(C), sumI = new Float64Array(C);
    for (let n = 0; n < z.zr.length; n++) {
      const a = Math.atan2(z.zi[n], z.zr[n]) * power + (power === 4 ? Math.PI : 0);
      sumR[n % C] += Math.cos(a); sumI[n % C] += Math.sin(a);
    }
    let best = 0, bestScore = -Infinity;
    for (let d = -band.maxDrift; d <= band.maxDrift; d += 0.01) {
      let score = 0;
      for (let k = 0; k < C; k++) {
        const a = power * 2 * Math.PI * (band.lo + k) * d / NFFT;
        score += sumR[k] * Math.cos(a) + sumI[k] * Math.sin(a);
      }
      if (score > bestScore) { bestScore = score; best = d; }
    }
    return best;
  }

  function decodePacket(z, mode) {
    const { band } = mode, C = band.carriers, drift = findDrift(z, mode.bits === 2 ? 4 : 2, band);
    const soft = new Float64Array(mode.coded), sent = new Float64Array(mode.coded);
    for (let k = 0; k < C; k++) {
      const a = 2 * Math.PI * (band.lo + k) * drift / NFFT, c = Math.cos(a), s = Math.sin(a);
      const values = [];
      for (let t = 0; t < DATA_SYMS; t++) {
        const n = t * C + k;
        const x = z.zr[n] * c + z.zi[n] * s, y = z.zi[n] * c - z.zr[n] * s;
        values.push(x); if (mode.bits === 2) values.push(y);
      }
      // Weight each carrier by how consistent it is, so faded or noisy ones count less.
      let mean = 0, sq = 0;
      for (const v of values) { mean += Math.abs(v); sq += v * v; }
      mean /= values.length; sq /= values.length;
      const w = mean / (sq - mean * mean + 0.02 * sq + 1e-30);
      for (let i = 0; i < values.length; i++) {
        const n = mode.bits === 2 ? ((i >> 1) * C + k) * 2 + (i & 1) : i * C + k;
        sent[n] = Math.max(-20, Math.min(20, values[i] * w));
      }
    }
    for (let i = 0; i < mode.coded; i++) soft[i] = sent[mode.perm[i]];
    const bits = viterbi(soft), p = new Uint8Array(mode.bytes);
    for (let i = 0; i < mode.bytes * 8; i++) p[i >> 3] |= (bits[i] ^ mode.scramble[i]) << (7 - (i & 7));
    const v = new DataView(p.buffer);
    if (v.getUint32(mode.bytes - CRC) !== crc32(p, mode.bytes - CRC)) return null;
    const h = { id: v.getUint16(0), index: p[2], K: p[3], N: p[4], mode: mode.id, length: v.getUint16(6) };
    if (p[5] !== (16 | mode.id) || !h.K || h.N !== h.K + parityCount(h.K) || h.N > MAX_PACKETS || h.index >= h.N) return null;
    if (!h.length || h.length > h.K * mode.payload) return null;
    h.body = p.slice(HEADER, HEADER + mode.payload);
    return h;
  }

  // Position of the best reference-symbol match at or after `at`, or -1.
  function findPacket(buf, at, band) {
    const re = Float64Array.from(buf.subarray(at, at + SEARCH)), im = new Float64Array(SEARCH);
    fft(re, im, false);
    // One inverse FFT yields both the band-limited signal (real) and the correlation (imaginary).
    const yr = new Float64Array(SEARCH), yi = new Float64Array(SEARCH);
    for (let b = band.binLo; b <= band.binHi; b++) {
      const xr = re[b], xi = im[b], cr = band.spec.re[b], ci = band.spec.im[b];
      const mr = xr * cr + xi * ci, mi = xi * cr - xr * ci;
      yr[b] = xr - mi; yi[b] = xi + mr;
      const m = SEARCH - b;
      yr[m] = xr + mi; yi[m] = -xi + mr;
    }
    fft(yr, yi, true);
    let energy = 0, best = -1, bestScore = band.sync;
    for (let i = 0; i < SYM; i++) energy += yr[i] * yr[i];
    for (let i = 0; i < HOP; i++) {
      const score = Math.abs(yi[i]) / Math.sqrt(Math.max(energy, 1e-9) * band.refEnergy);
      if (score > bestScore) { bestScore = score; best = i; }
      else if (best >= 0 && i - best > 1024) break;
      energy += yr[i + SYM] ** 2 - yr[i] ** 2;
    }
    return best < 0 ? -1 : at + best;
  }

  class Receiver {
    // onPacket({ key, have, K, N, missing, done, data }): `data` is the unbroken start of the file so far.
    constructor({ onPacket = () => {} } = {}) {
      this.onPacket = onPacket;
      this.buf = new Float32Array(RATE * 4); this.len = 0;
      this.scan = BANDS.map(() => 0);
      this.files = new Map();
    }
    push(samples) {
      for (let i = 0; i < samples.length; i += RATE) this._push(samples.subarray(i, i + RATE));
    }
    _push(samples) {
      if (this.len + samples.length > this.buf.length) {
        const drop = Math.max(0, Math.min(...this.scan) - 1024);
        this.buf.copyWithin(0, drop, this.len);
        this.len -= drop; this.scan = this.scan.map(s => s - drop);
      }
      this.buf.set(samples, this.len);
      this.len += samples.length;
      BANDS.forEach((band, b) => this._search(band, b));
    }
    _search(band, b) {
      while (this.len - this.scan[b] >= SEARCH) {
        const at = findPacket(this.buf, this.scan[b], band);
        if (at < 0) { this.scan[b] += HOP; continue; }
        if (at + PACKET > this.len) {
          if (at > this.scan[b] + 1024) this.scan[b] = at - 1024;
          break;                               // wait for the rest of the packet
        }
        const z = demodulate(this.buf, at, band);
        let packet = null;
        for (const m of MODES) if (m.band === band && (packet = decodePacket(z, m))) break;
        this.scan[b] = packet ? at + PACKET - 1024 : at + 1025;
        if (packet) this._accept(packet);
      }
    }
    _accept(p) {
      const key = [p.id, p.K, p.mode, p.length].join();
      let f = this.files.get(key);
      if (!f) this.files.set(key, f = { have: new Set(), solver: new Solver(p.K, p.body.length), done: false });
      f.have.add(p.index);
      f.solver.add(layout(p.K)[p.index], p.body);
      const data = f.solver.bytes(p.length);
      if (!f.done && f.solver.rank === p.K) {
        if ((crc32(data) & 0xFFFF) === p.id) f.done = true;
        else { this.files.delete(key); return; }
      }
      this.onPacket({ key, have: [...f.have], K: p.K, N: p.N, missing: p.K - f.solver.rank, done: f.done, data });
    }
  }

  // Streaming windowed-sinc resampler, for devices whose microphone does not run at 48 kHz.
  class Resampler {
    constructor(from, to) {
      this.step = from / to; this.cut = Math.min(1, to / from) * 0.95;
      this.hist = new Float32Array(32); this.pos = 16;
    }
    process(input) {
      const x = new Float32Array(this.hist.length + input.length);
      x.set(this.hist); x.set(input, this.hist.length);
      const out = [];
      while (this.pos + 16 < x.length) {
        const c = Math.floor(this.pos);
        let v = 0;
        for (let i = c - 15; i <= c + 16; i++) {
          const d = i - this.pos, a = Math.PI * d * this.cut;
          v += x[i] * (Math.abs(a) < 1e-9 ? 1 : Math.sin(a) / a) * (0.5 + 0.5 * Math.cos(Math.PI * d / 17)) * this.cut;
        }
        out.push(v);
        this.pos += this.step;
      }
      const drop = Math.max(0, Math.floor(this.pos) - 16);
      this.hist = x.slice(drop); this.pos -= drop;
      return Float32Array.from(out);
    }
  }

  const api = { RATE, PACKET, LEAD, MODES, capacity, plan, encode, Receiver, Resampler };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.Modem = api;
})(typeof self !== 'undefined' ? self : this);
