// Usage: node src/meshedges.ts x.brep
// Bad mesh edges of a BREP as occt-wasm meshes it (per face, welded by float32 position).
import { OcctKernel } from 'occt-wasm';
import { readFileSync } from 'node:fs';
const k = await OcctKernel.init();
const shape = k.fromBREP(readFileSync(process.argv[2], 'utf8'));
const bb = k.getBoundingBox(shape);
const diag = Math.hypot(bb.xmax - bb.xmin, bb.ymax - bb.ymin, bb.zmax - bb.zmin);
const defl = Math.max(1e-4, 5e-4 * diag) / Number(process.argv[3] ?? 1);
// Mesh the whole shape once (shared edge discretisation), then read each face's triangles.
k.tessellate(shape, { linearDeflection: defl, angularDeflection: 0.2 });
const faces = k.getSubShapes(shape, 'face');
const ids = new Map<string, number>(); const P: number[][] = [];
const id = (x: number, y: number, z: number) => { const key = [Math.fround(x), Math.fround(y), Math.fround(z)].join(','); let i = ids.get(key); if (i === undefined) { i = P.length; ids.set(key, i); P.push([x, y, z]); } return i; };
const es = new Map<string, [number, number][]>();
faces.forEach((f, fi) => {
  const m = k.tessellate(f, { linearDeflection: defl, angularDeflection: 0.2 });
  const p = m.positions, ix = m.indices;
  for (let t = 0; t < ix.length / 3; t++) {
    const v = [0, 1, 2].map((j) => id(p[3 * ix[3 * t + j]], p[3 * ix[3 * t + j] + 1], p[3 * ix[3 * t + j] + 2]));
    if (v[0] === v[1] || v[1] === v[2] || v[0] === v[2]) continue;
    for (let j = 0; j < 3; j++) { const a = v[j], b = v[(j + 1) % 3]; const key = Math.min(a, b) + ',' + Math.max(a, b); (es.get(key) ?? es.set(key, []).get(key)!).push([fi, a < b ? 1 : -1]); }
  }
});
let bad = 0;
for (const [key, u] of es) {
  if (u.length === 2 && u[0][1] !== u[1][1]) continue;
  if (bad++ < 20) { const [a, b] = key.split(',').map(Number); console.log('edge', P[a].map((x) => x.toFixed(4)).join(' '), '->', P[b].map((x) => x.toFixed(4)).join(' '), 'uses', u.map(([f, d]) => 'f' + f + (d > 0 ? '+' : '-')).join(' ')); }
}
console.log(bad, 'bad edges of', es.size, 'in', faces.length, 'faces');
