// Run with: node codec.test.js
const assert = require('assert');
const C = require('./codec.js');

function scene(w, h) {                       // sky, hills, a hard-edged sign and some texture
  const data = new Uint8ClampedArray(w * h * 4);
  for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) {
    const u = x / w, v = y / h, i = 4 * (y * w + x);
    let c = [90 + 120 * v, 150 + 60 * v, 230 - 60 * v];
    if (v > 0.6 + 0.08 * Math.sin(u * 9)) { const t = 18 * Math.sin(x * 0.7) * Math.cos(y * 0.9); c = [50 + t, 110 + t, 50 + t]; }
    if (u > 0.35 && u < 0.6 && v > 0.4 && v < 0.7) c = (x >> 3) + (y >> 3) & 1 ? [185, 57, 44] : [240, 240, 235];
    data.set([...c, 255], i);
  }
  return { width: w, height: h, data };
}
function psnr(a, b) {
  let e = 0, n = 0;
  for (let i = 0; i < a.data.length; i++) if (i % 4 !== 3) { e += (a.data[i] - b.data[i]) ** 2; n++; }
  return 10 * Math.log10(255 * 255 / (e / n + 1e-9));
}

const img = scene(480, 360);
let t = Date.now();
const all = C.encode(img, 8671);
console.log(`encode ${Date.now() - t} ms, ${all.length} bytes`);
let last = 0;
for (const n of [377, 1131, 2639, 4524, 8671]) {
  t = Date.now();
  const q = psnr(img, C.decode(all.subarray(0, n)));
  console.log(`  first ${String(n).padStart(4)} bytes: ${q.toFixed(1)} dB, decode ${Date.now() - t} ms`);
  assert(q > last - 0.05, 'more data must not make the picture worse');
  last = q;
}
assert(last > 26);

for (const [w, h] of [[1, 1], [1, 9], [2, 3], [17, 5], [33, 64], [101, 77]]) {
  const im = scene(w, h), d = C.encode(im, 60000), back = C.decode(d);
  assert(back.width === w && back.height === h);
  assert(psnr(im, back) > 15, `${w}x${h}`);
  for (let n = 0; n < d.length; n += 1 + (d.length >> 5)) C.decode(d.subarray(0, n));
}
const grey = { width: 64, height: 48, data: Uint8ClampedArray.from({ length: 64 * 48 * 4 }, (_, i) => (i % 4 === 3 ? 255 : (i >> 2) % 64 * 4)) };
const lossless = psnr(grey, C.decode(C.encode(grey, 60000)));
console.log(`grey ramp with room to spare: ${lossless.toFixed(1)} dB`);
assert(lossless > 45);
let s = 9;
for (let k = 0; k < 40; k++) {               // damaged data must never crash or hang
  const junk = Uint8Array.from({ length: 300 }, () => (s = (s * 1103515245 + 12345) & 0x7fffffff) >> 16);
  junk[0] = 0; junk[2] = 0;
  C.decode(junk);
}
console.log('all passed');
