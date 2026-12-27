// Run with: node modem.test.js [fast|reliable|silent|other]   (no name runs everything)
// Sends full-size random files through simulated rooms and checks the bytes come back identical.
const assert = require('assert');
const M = require('./modem.js');

let seed = 1;
const rand = () => { seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0; return seed / 4294967296; };
const gauss = () => Math.sqrt(-2 * Math.log(rand() + 1e-12)) * Math.cos(2 * Math.PI * rand());

function room(x, { snr = 60, echo = 0, decayMs = 0, ppm = 0, clip = 0, cut = [] }) {
  let y = Float32Array.from(x);
  if (clip) y = y.map(v => Math.max(-clip, Math.min(clip, v)));
  if (echo) {
    const taps = [];
    for (let i = 0; i < 60; i++) {
      const ms = rand() * decayMs * 2;
      taps.push([Math.floor(ms * 48) + 1, echo * gauss() * Math.exp(-3 * ms / decayMs) / 4]);
    }
    const src = y; y = Float32Array.from(src);
    for (const [d, g] of taps) for (let i = d; i < y.length; i++) y[i] += g * src[i - d];
  }
  if (ppm) y = new M.Resampler(48000 * (1 + ppm / 1e6), 48000).process(y);
  let p = 0; for (const v of y) p += v * v;
  const sd = Math.sqrt(p / y.length / 10 ** (snr / 10));
  const pad = 9000 + Math.floor(rand() * 5000), out = new Float32Array(y.length + pad * 2);
  out.set(y, pad);
  for (const [a, b] of cut) out.fill(0, pad + a * 48000, pad + b * 48000);
  return out.map(v => 0.1 * (v + sd * gauss()));
}

function receive(audio) {
  let file = null, first = 0, N = 0, got = 0, best = 0;
  const rx = new M.Receiver({ onPacket: p => {
    assert(p.data.length >= best, 'the picture must never go backwards'); best = p.data.length;
    if (p.data.length && !first) first = p.have.length;
    N = p.N; got = p.have.length; if (p.done) file = p.data;
  } });
  for (let i = 0; i < audio.length; i += 4096) rx.push(audio.subarray(i, i + 4096));
  rx.push(new Float32Array(9000));
  return { file, got, N, first, best };
}

const cases = [
  ['clean', {}],
  ['noise, 15 dB SNR', { snr: 15 }],
  ['noise, 10 dB SNR', { snr: 10 }],
  ['room echo + noise', { snr: 20, echo: 1, decayMs: 15 }],
  ['clock off by 150 ppm', { snr: 20, ppm: 150 }],
  ['first chunk lost', { snr: 20, cut: [[0, 0.7]] }],
  ['hand moving (400 ppm)', { snr: 20, ppm: -400 }, 'fast,reliable'],
  ['hand moving (100 ppm)', { snr: 20, ppm: -100 }, 'silent'],
  ['overdriven speaker', { snr: 20, clip: 0.35 }],
  ['2 s of sound lost', { snr: 20, cut: [[5, 7]] }],
  ['echo + drift + noise', { snr: 15, echo: 1, decayMs: 12, ppm: 80 }],
  ['very noisy, 4 dB SNR', { snr: 4 }, 'reliable'],
];

let failed = 0;
const part = process.argv[2];
assert(!part || ['fast', 'reliable', 'silent', 'other'].includes(part), 'unknown part: ' + part);
for (const mode of M.MODES) {
  if (part && part !== mode.name) continue;
  const size = M.capacity(mode.id), secs = M.plan(size, mode.id).seconds;
  console.log(`\n${mode.name}: ${size} bytes in ${secs.toFixed(1)} s`);
  assert(secs < 20);
  for (const [name, opt, only] of cases) {
    if (only && !only.split(',').includes(mode.name)) continue;
    const data = Uint8Array.from({ length: size }, () => rand() * 256);
    const t = Date.now(), r = receive(room(M.encode(data, mode.id), opt));
    const ok = !!r.file && Buffer.compare(Buffer.from(r.file), Buffer.from(data)) === 0;
    if (!ok) failed++;
    console.log(`  ${ok ? 'PASS' : 'FAIL'}  ${name.padEnd(24)} ${r.got}/${r.N} packets, ${Date.now() - t} ms`);
  }
}

function check(name, ok) { if (!ok) failed++; console.log(`  ${ok ? 'PASS' : 'FAIL'}  ${name}`); }
if (!part || part === 'other') {
  console.log('\nother');
  const data = Uint8Array.from({ length: 5000 }, () => rand() * 256);
  const audio = M.encode(data, 0);
  const at44 = new M.Resampler(48000, 44100).process(room(audio, { snr: 20 }));
  const back = new M.Resampler(44100, 48000), rx = [];
  for (let i = 0; i < at44.length; i += 1024) rx.push(...back.process(at44.subarray(i, i + 1024)));
  check('44.1 kHz microphone', !!receive(Float32Array.from(rx)).file);
  check('late start, finished by a replay', !receive(audio.subarray(audio.length / 2)).file &&
    !!receive(Float32Array.from([...audio.subarray(audio.length / 2), ...audio])).file);
  check('1-byte file', receive(M.encode(Uint8Array.of(42), 0)).file?.[0] === 42);
  const cutEnd = receive(audio.subarray(0, audio.length * 0.6));
  check('sound stopped at 60%: first ' + cutEnd.best + ' of 5000 bytes usable', !cutEnd.file && cutEnd.best > 2200 && cutEnd.first === 1);
  const noise = Float32Array.from({ length: 48000 * 30 }, () => 0.1 * gauss());
  check('30 s of pure noise gives nothing', receive(noise).got === 0);
}
console.log(failed ? `\n${failed} FAILED` : '\nall passed');
process.exit(failed ? 1 : 0);
