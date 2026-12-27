// Data-over-sound modem: bytes -> audio samples -> bytes. No DOM, runs in browsers and Node.
//
// Packet = chirp (sync) | gap | reference symbol | 10 OFDM data symbols | gap
// Data is differential PSK between consecutive symbols, so no channel estimate is needed.
// Inside a packet: convolutional code + interleaver + CRC32.
// Across packets: Cauchy Reed-Solomon, so any K of the N packets rebuild the file.
(function (root) {
  'use strict';

  const RATE = 48000;
  const NFFT = 2048, CP = 512, SYM = NFFT + CP;
  const K_LO = 52, CARRIERS = 312;            // about 1.2 kHz to 8.5 kHz
  const DATA_SYMS = 10;
  const CHIRP = 2048, GAP = 512, TAIL = 256;
  const PACKET = CHIRP + GAP + (DATA_SYMS + 1) * SYM + TAIL;
  const LEAD = 14400;                         // 0.3 s warm-up so speakers wake before packet 1
  const EARLY = 160;                          // FFT window margin for paths ahead of the strongest
  const SYNC_THRESHOLD = 0.2;
  const HEADER = 8, CRC = 4;
  const MAX_PACKETS = 26;                     // 26 packets + warm-up = 17.1 s

  const MODES = [
    { id: 0, name: 'fast', bits: 2 },
    { id: 1, name: 'reliable', bits: 1 },
  ];
  for (const m of MODES) {
    m.coded = CARRIERS * DATA_SYMS * m.bits;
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
  // Coefficients of packet `index` in terms of the K data packets.
  function codeRow(index, K) {
    const row = new Uint8Array(K);
    if (index < K) row[index] = 1;
    else for (let i = 0; i < K; i++) row[i] = inv(index ^ i);
    return row;
  }
  function parityCount(K) { return Math.max(2, Math.floor(K / 4)); }

  function rebuild(packets, K, length) {
    const rows = [...packets].slice(0, K).map(([i, d]) => ({ c: codeRow(i, K), d: d.slice() }));
    for (let col = 0; col < K; col++) {
      const p = rows.findIndex((r, i) => i >= col && r.c[col]);
      [rows[col], rows[p]] = [rows[p], rows[col]];
      const f = inv(rows[col].c[col]);
      for (const a of [rows[col].c, rows[col].d]) for (let i = 0; i < a.length; i++) a[i] = mul(a[i], f);
      for (let r = 0; r < K; r++) {
        if (r === col) continue;
        const g = rows[r].c[col];
        addScaled(rows[r].c, rows[col].c, g);
        addScaled(rows[r].d, rows[col].d, g);
      }
    }
    const size = rows[0].d.length, out = new Uint8Array(K * size);
    rows.forEach((r, i) => out.set(r.d, i * size));
    return out.slice(0, length);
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

  // ---------- fixed sequences shared by both ends ----------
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
  const refPhase = (() => { const r = rng(7); return Float64Array.from({ length: CARRIERS }, () => 2 * Math.PI * r()); })();
  const chirp = (() => {
    const c = new Float32Array(CHIRP), f0 = 1200 / RATE, f1 = 8500 / RATE, edge = 128;
    for (let i = 0; i < CHIRP; i++) {
      const w = Math.min(1, i / edge, (CHIRP - 1 - i) / edge);
      c[i] = Math.sin(2 * Math.PI * (f0 * i + (f1 - f0) * i * i / (2 * CHIRP))) * Math.sin(w * Math.PI / 2) ** 2;
    }
    return c;
  })();

  // ---------- transmitter ----------
  function writeSymbol(out, at, phase) {
    const re = new Float64Array(NFFT), im = new Float64Array(NFFT);
    for (let k = 0; k < CARRIERS; k++) {
      const b = K_LO + k;
      re[b] = Math.cos(phase[k]); im[b] = Math.sin(phase[k]);
      re[NFFT - b] = re[b]; im[NFFT - b] = -im[b];
    }
    fft(re, im, true);
    const gain = 0.3 * NFFT / Math.sqrt(2 * CARRIERS);   // rms 0.3, peaks clipped below
    for (let i = 0; i < SYM; i++) {
      out[at + i] = Math.max(-0.9, Math.min(0.9, re[(i + NFFT - CP) % NFFT] * gain));
    }
  }

  function writePacket(out, at, bytes, mode) {
    for (let i = 0; i < CHIRP; i++) out[at + i] = chirp[i] * 0.85;
    const bits = new Uint8Array(mode.info);
    for (let i = 0; i < mode.bytes * 8; i++) bits[i] = (bytes[i >> 3] >> (7 - (i & 7))) & 1;
    for (let i = 0; i < mode.info; i++) bits[i] ^= mode.scramble[i];
    const coded = convEncode(bits), sent = new Uint8Array(mode.coded);
    for (let i = 0; i < mode.coded; i++) sent[mode.perm[i]] = coded[i];
    const phase = refPhase.slice();
    let pos = at + CHIRP + GAP, n = 0;
    writeSymbol(out, pos, phase);
    for (let s = 0; s < DATA_SYMS; s++) {
      for (let k = 0; k < CARRIERS; k++) {
        if (mode.bits === 2) {
          const x = sent[n++] ? -1 : 1, y = sent[n++] ? -1 : 1;
          phase[k] += Math.atan2(y, x);
        } else phase[k] += sent[n++] ? Math.PI : 0;
      }
      pos += SYM;
      writeSymbol(out, pos, phase);
    }
  }

  function maxDataPackets() {
    let K = 1;
    while (K + 1 + parityCount(K + 1) <= MAX_PACKETS) K++;
    return K;
  }
  const capacity = modeId => maxDataPackets() * MODES[modeId].payload;

  function plan(length, modeId) {
    const K = Math.max(1, Math.ceil(length / MODES[modeId].payload)), N = K + parityCount(K);
    return { K, N, seconds: (LEAD + N * PACKET) / RATE };
  }

  function encode(data, modeId) {
    if (!data.length || data.length > capacity(modeId)) throw new Error('Data size does not fit this mode');
    const mode = MODES[modeId], { K, N } = plan(data.length, modeId), id = crc32(data);
    const out = new Float32Array(LEAD + N * PACKET);
    for (let i = 0; i < LEAD; i++) out[i] = 0.05 * Math.sin(2 * Math.PI * 1500 * i / RATE) * Math.min(1, i / 2000, (LEAD - i) / 2000);
    const chunks = [];
    for (let i = 0; i < K; i++) {
      const c = new Uint8Array(mode.payload);
      c.set(data.subarray(i * mode.payload, (i + 1) * mode.payload));
      chunks.push(c);
    }
    for (let i = 0; i < N; i++) {
      const body = new Uint8Array(mode.payload);
      codeRow(i, K).forEach((f, j) => addScaled(body, chunks[j], f));
      const p = new Uint8Array(mode.bytes), v = new DataView(p.buffer);
      v.setUint16(0, id & 0xFFFF); p[2] = i; p[3] = K; p[4] = N; p[5] = mode.id;
      v.setUint16(6, data.length);
      p.set(body, HEADER);
      v.setUint32(mode.bytes - CRC, crc32(p, mode.bytes - CRC));
      writePacket(out, LEAD + i * PACKET, p, mode);
    }
    return out;
  }

  // ---------- receiver ----------
  function demodulate(buf, at) {
    const spectra = [];
    for (let s = 0; s <= DATA_SYMS; s++) {
      const start = at + CHIRP + GAP + s * SYM + CP - EARLY;
      const re = Float64Array.from(buf.subarray(start, start + NFFT)), im = new Float64Array(NFFT);
      fft(re, im, false);
      spectra.push({ re, im });
    }
    const zr = new Float64Array(CARRIERS * DATA_SYMS), zi = new Float64Array(CARRIERS * DATA_SYMS);
    for (let s = 0; s < DATA_SYMS; s++) {
      const p = spectra[s], q = spectra[s + 1];
      for (let k = 0; k < CARRIERS; k++) {
        const b = K_LO + k, n = s * CARRIERS + k;
        zr[n] = q.re[b] * p.re[b] + q.im[b] * p.im[b];
        zi[n] = q.im[b] * p.re[b] - q.re[b] * p.im[b];
      }
    }
    return { zr, zi };
  }

  // Clock mismatch or a moving hand turns each carrier in proportion to its frequency.
  // Raising to a power strips the data and leaves that rotation, which is then searched for.
  function findDrift(z, power) {
    const sumR = new Float64Array(CARRIERS), sumI = new Float64Array(CARRIERS);
    for (let n = 0; n < z.zr.length; n++) {
      const a = Math.atan2(z.zi[n], z.zr[n]) * power + (power === 4 ? Math.PI : 0);
      sumR[n % CARRIERS] += Math.cos(a); sumI[n % CARRIERS] += Math.sin(a);
    }
    let best = 0, bestScore = -Infinity;
    for (let d = -1.5; d <= 1.5; d += 0.02) {
      let score = 0;
      for (let k = 0; k < CARRIERS; k++) {
        const a = power * 2 * Math.PI * (K_LO + k) * d / NFFT;
        score += sumR[k] * Math.cos(a) + sumI[k] * Math.sin(a);
      }
      if (score > bestScore) { bestScore = score; best = d; }
    }
    return best;
  }

  function decodePacket(z, mode) {
    const drift = findDrift(z, mode.bits === 2 ? 4 : 2);
    const soft = new Float64Array(mode.coded), sent = new Float64Array(mode.coded);
    for (let k = 0; k < CARRIERS; k++) {
      const a = 2 * Math.PI * (K_LO + k) * drift / NFFT, c = Math.cos(a), s = Math.sin(a);
      const values = [];
      for (let t = 0; t < DATA_SYMS; t++) {
        const n = t * CARRIERS + k;
        const x = z.zr[n] * c + z.zi[n] * s, y = z.zi[n] * c - z.zr[n] * s;
        values.push(x); if (mode.bits === 2) values.push(y);
      }
      // Weight each carrier by how consistent it is, so faded or noisy ones count less.
      let mean = 0, sq = 0;
      for (const v of values) { mean += Math.abs(v); sq += v * v; }
      mean /= values.length; sq /= values.length;
      const w = mean / (sq - mean * mean + 0.02 * sq + 1e-30);
      for (let i = 0; i < values.length; i++) {
        const n = mode.bits === 2 ? ((i >> 1) * CARRIERS + k) * 2 + (i & 1) : i * CARRIERS + k;
        sent[n] = Math.max(-20, Math.min(20, values[i] * w));
      }
    }
    for (let i = 0; i < mode.coded; i++) soft[i] = sent[mode.perm[i]];
    const bits = viterbi(soft), p = new Uint8Array(mode.bytes);
    for (let i = 0; i < mode.bytes * 8; i++) p[i >> 3] |= (bits[i] ^ mode.scramble[i]) << (7 - (i & 7));
    const v = new DataView(p.buffer);
    if (v.getUint32(mode.bytes - CRC) !== crc32(p, mode.bytes - CRC)) return null;
    const h = { id: v.getUint16(0), index: p[2], K: p[3], N: p[4], mode: p[5], length: v.getUint16(6) };
    if (h.mode !== mode.id || !h.K || h.index >= h.N || h.N > MAX_PACKETS || !h.length || h.length > h.K * mode.payload) return null;
    h.body = p.slice(HEADER, HEADER + mode.payload);
    return h;
  }

  const SEARCH = 8192, HOP = SEARCH - CHIRP;
  const chirpSpec = (() => {
    const re = new Float64Array(SEARCH), im = new Float64Array(SEARCH);
    re.set(chirp); fft(re, im, false);
    return { re, im };
  })();
  const chirpEnergy = chirp.reduce((a, v) => a + v * v, 0);
  const BIN_LO = Math.floor(1100 * SEARCH / RATE), BIN_HI = Math.ceil(8600 * SEARCH / RATE);

  // Position of the best chirp match at or after `at`, or -1.
  function findChirp(buf, at) {
    const re = Float64Array.from(buf.subarray(at, at + SEARCH)), im = new Float64Array(SEARCH);
    fft(re, im, false);
    // One inverse FFT yields both the band-limited signal (real) and the correlation (imaginary).
    const yr = new Float64Array(SEARCH), yi = new Float64Array(SEARCH);
    for (let b = BIN_LO; b <= BIN_HI; b++) {
      const xr = re[b], xi = im[b], cr = chirpSpec.re[b], ci = chirpSpec.im[b];
      const mr = xr * cr + xi * ci, mi = xi * cr - xr * ci;
      yr[b] = xr - mi; yi[b] = xi + mr;
      const m = SEARCH - b;
      yr[m] = xr + mi; yi[m] = -xi + mr;
    }
    fft(yr, yi, true);
    let energy = 0, best = -1, bestScore = SYNC_THRESHOLD;
    for (let i = 0; i < CHIRP; i++) energy += yr[i] * yr[i];
    for (let i = 0; i < HOP; i++) {
      const score = Math.abs(yi[i]) / Math.sqrt(Math.max(energy, 1e-9) * chirpEnergy);
      if (score > bestScore) { bestScore = score; best = i; }
      else if (best >= 0 && i - best > 1024) break;
      energy += yr[i + CHIRP] ** 2 - yr[i] ** 2;
    }
    return best < 0 ? -1 : at + best;
  }

  class Receiver {
    // onPacket({ index, K, N, have, missing, done }), onFile(Uint8Array)
    constructor({ onPacket = () => {}, onFile = () => {} } = {}) {
      this.onPacket = onPacket; this.onFile = onFile;
      this.buf = new Float32Array(RATE * 4); this.len = 0; this.scan = 0;
      this.files = new Map();
    }
    push(samples) {
      for (let i = 0; i < samples.length; i += RATE) this._push(samples.subarray(i, i + RATE));
    }
    _push(samples) {
      if (this.len + samples.length > this.buf.length) {
        const drop = Math.max(0, this.scan - 1024);
        this.buf.copyWithin(0, drop, this.len);
        this.len -= drop; this.scan -= drop;
      }
      this.buf.set(samples, this.len);
      this.len += samples.length;
      while (this.len - this.scan >= SEARCH) {
        const at = findChirp(this.buf, this.scan);
        if (at < 0) { this.scan += HOP; continue; }
        if (at + PACKET > this.len) {
          if (at > this.scan + 1024) this.scan = at - 1024;
          break;                               // wait for the rest of the packet
        }
        const z = demodulate(this.buf, at);
        let packet = null;
        for (const m of MODES) if ((packet = decodePacket(z, m))) break;
        this.scan = packet ? at + PACKET - 1024 : at + 1025;
        if (packet) this._accept(packet);
      }
    }
    _accept(p) {
      const key = [p.id, p.K, p.N, p.mode, p.length].join();
      let f = this.files.get(key);
      if (!f) this.files.set(key, f = { packets: new Map(), done: false });
      f.packets.set(p.index, p.body);
      const have = [...f.packets.keys()];
      const finishing = !f.done && have.length >= p.K;
      let data = null;
      if (finishing) {
        data = rebuild(f.packets, p.K, p.length);
        if ((crc32(data) & 0xFFFF) === p.id) f.done = true;
        else { this.files.delete(key); data = null; }
      }
      this.onPacket({ key, index: p.index, K: p.K, N: p.N, have, missing: Math.max(0, p.K - have.length), done: f.done });
      if (data) this.onFile(data);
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
