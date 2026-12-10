// Usage: node src/meshfile.ts x.mesh  (a runner's display mesh: closed, manifold, oriented?)
import { readFileSync } from 'node:fs';
import { analyseMesh } from './mesh.ts';
const b = readFileSync(process.argv[2]);
const np = b.readUInt32LE(0), ni = b.readUInt32LE(4);
const buf = b.buffer.slice(b.byteOffset + 8, b.byteOffset + 8 + 4 * (np + ni));
const r = analyseMesh({ positions: new Float32Array(buf, 0, np), indices: new Uint32Array(buf, 4 * np, ni) }, true);
console.log(JSON.stringify(r));
// The edges not shared by exactly two opposite triangles (welded by float32 position).
const P = new Float32Array(buf, 0, np), I = new Uint32Array(buf, 4 * np, ni);
const ids = new Map<string, number>(); const W: number[] = [];
for (let i = 0; i < np / 3; i++) { const key = `${P[3 * i]},${P[3 * i + 1]},${P[3 * i + 2]}`; if (!ids.has(key)) ids.set(key, i); W.push(ids.get(key)!); }
const es = new Map<string, number[]>();
for (let t = 0; t < ni / 3; t++) {
  const v = [0, 1, 2].map((j) => W[I[3 * t + j]]);
  if (v[0] === v[1] || v[1] === v[2] || v[0] === v[2]) continue;
  for (let j = 0; j < 3; j++) { const a = v[j], c = v[(j + 1) % 3]; const key = `${Math.min(a, c)},${Math.max(a, c)}`; (es.get(key) ?? es.set(key, []).get(key)!).push(a < c ? 1 : -1); }
}
let bad = 0;
for (const [key, u] of es) {
  if (u.length === 2 && u[0] !== u[1]) continue;
  if (bad++ < Number(process.argv[3] ?? 10)) { const [a, c] = key.split(',').map(Number); console.log('edge', [...P.slice(3 * a, 3 * a + 3)].map((x) => x.toFixed(4)).join(' '), '->', [...P.slice(3 * c, 3 * c + 3)].map((x) => x.toFixed(4)).join(' '), 'uses', u.join(' ')); }
}
console.log(bad, 'bad edges');
