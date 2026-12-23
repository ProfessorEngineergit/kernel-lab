/**
 * Generates the corpus cases (bench/cases/corpus.json) from the fetched models: for every model the
 * same fixed set of operations, with the edges and faces they act on chosen by fixed geometric
 * rules, and the reference values they are checked against.
 *
 * OCCT is used here only to read the inputs (their volume, a fine mesh, edge and face geometry).
 * Reference volumes of booleans come from ray casting those input meshes, not from any kernel's
 * boolean. Run once after corpus/fetch.py; the output is committed so every run uses the same cases.
 *
 *   node src/gen-corpus.ts [--limit n] [--only id-regex]
 *   node src/gen-corpus.ts --contact   (add the feature-on-face cases to the existing parts)
 *   node src/gen-corpus.ts --edits     (add the face edits: offset, remove, draft)
 *   node src/gen-corpus.ts --inner     (add blends of concave edges: fillet-in, chamfer-in)
 *   node src/gen-corpus.ts --blend-ranges   (expected volumes of fillet and chamfer with the tangent edges they go on over)
 *   BENCH_SET=holdout node src/gen-corpus.ts   (held-out models: corpus/holdout-manifest.json -> cases/holdout.json)
 */
import { readFileSync, writeFileSync, mkdirSync, existsSync } from 'node:fs';
import { resolve } from 'node:path';
import { parseArgs } from 'node:util';
import { OcctKernel } from 'occt-wasm';
import type { Case, Step, V3 } from './program.ts';
import { raycastVolume, type MeshInput } from './mesh.ts';
import { Checker } from './check.ts';

const { values: args } = parseArgs({ options: { limit: { type: 'string' }, only: { type: 'string' }, 'max-new': { type: 'string' }, blends: { type: 'boolean' }, 'shell-picks': { type: 'boolean' }, contact: { type: 'boolean' }, edits: { type: 'boolean' }, inner: { type: 'boolean' }, 'blend-ranges': { type: 'boolean' } } });
// Each model's cases are kept in cases/corpus-parts/, so a run can stop (memory) and resume;
// --max-new N stops after N models not yet done. The final files are written when all are done.
const SET = process.env.BENCH_SET ?? 'corpus';
const PARTS = resolve(import.meta.dirname, `../cases/${SET}-parts`);
mkdirSync(PARTS, { recursive: true });
const partFile = (id: string) => resolve(PARTS, id.replace(/[^A-Za-z0-9_-]/g, '_') + '.json');
let fresh = 0;
const CORPUS = resolve(import.meta.dirname, '../../corpus');
const manifest = JSON.parse(readFileSync(resolve(CORPUS, SET === 'corpus' ? 'manifest.json' : `${SET}-manifest.json`), 'utf8')).models as { id: string; file: string }[];
type H = number & { __brand: 'ShapeHandle' };

const k = await OcctKernel.init();
const checker = new Checker();
await checker.init();
const cases: Case[] = [];
const skipped: { id: string; why: string }[] = [];
let models = manifest;
if (args.only) models = models.filter((m) => new RegExp(args.only!).test(m.id));
if (args.limit) models = models.slice(0, Number(args.limit));

const v = (x: number, y: number, z: number): V3 => ({ x, y, z });
/** Rays per axis side: thin parts need many for the estimate to settle (see results.md). */
const RAYS = 768;
const len = (a: V3) => Math.hypot(a.x, a.y, a.z);
const unit = (a: V3): V3 => { const l = len(a); return v(a.x / l, a.y / l, a.z / l); };
const minus = (a: V3, b: V3) => v(a.x - b.x, a.y - b.y, a.z - b.z);
const dot = (a: V3, b: V3) => a.x * b.x + a.y * b.y + a.z * b.z;

/** Rodrigues rotation of point p about axis through o along unit a by angle t. */
function rot(p: V3, o: V3, a: V3, t: number): V3 {
  const x = v(p.x - o.x, p.y - o.y, p.z - o.z);
  const c = Math.cos(t), s = Math.sin(t), d = dot(a, x);
  const cr = v(a.y * x.z - a.z * x.y, a.z * x.x - a.x * x.z, a.x * x.y - a.y * x.x);
  return v(o.x + x.x * c + cr.x * s + a.x * d * (1 - c), o.y + x.y * c + cr.y * s + a.y * d * (1 - c), o.z + x.z * c + cr.z * s + a.z * d * (1 - c));
}
function moved(m: MeshInput, f: (p: V3) => V3): MeshInput {
  const P = new Float64Array(m.positions.length);
  for (let i = 0; i < P.length; i += 3) {
    const q = f(v(m.positions[i]!, m.positions[i + 1]!, m.positions[i + 2]!));
    P[i] = q.x; P[i + 1] = q.y; P[i + 2] = q.z;
  }
  return { positions: P, indices: m.indices };
}

/**
 * A point picking the face to open: on the face, clear of every other face (1e-3 of the
 * diagonal). The face's centre of mass projected onto it can land on a hole's edge, which no
 * kernel can resolve ("ambiguous pick"): centroids of the face's own mesh triangles, largest
 * first, are tried before that point.
 */
function shellPick(shape: H, best: H, diag: number): V3 {
  const faces = k.getSubShapes(shape, 'face') as H[];
  const clear = (p: V3) => {
    const vx = k.makeVertex(p.x, p.y, p.z);
    let own = Infinity, other = Infinity;
    for (const f of faces) {
      const d = k.distanceBetween(f, vx);
      if (k.isSame(f, best)) own = Math.min(own, d); else other = Math.min(other, d);
    }
    return own < 1e-7 && other > 1e-3 * diag;
  };
  const m = k.tessellate(best, { linearDeflection: Math.max(1e-4, 2e-4 * diag), angularDeflection: 0.1 });
  const tris: { a: number; c: V3 }[] = [];
  for (let i = 0; i < m.indices.length; i += 3) {
    const P = [0, 1, 2].map((j) => v(m.positions[3 * m.indices[i + j]!]!, m.positions[3 * m.indices[i + j]! + 1]!, m.positions[3 * m.indices[i + j]! + 2]!));
    const e1 = v(P[1]!.x - P[0]!.x, P[1]!.y - P[0]!.y, P[1]!.z - P[0]!.z), e2 = v(P[2]!.x - P[0]!.x, P[2]!.y - P[0]!.y, P[2]!.z - P[0]!.z);
    const a = len(v(e1.y * e2.z - e1.z * e2.y, e1.z * e2.x - e1.x * e2.z, e1.x * e2.y - e1.y * e2.x));
    tris.push({ a, c: v((P[0]!.x + P[1]!.x + P[2]!.x) / 3, (P[0]!.y + P[1]!.y + P[2]!.y) / 3, (P[0]!.z + P[1]!.z + P[2]!.z) / 3) });
  }
  tris.sort((x, y) => y.a - x.a);
  const onto = (p: V3): V3 | null => { try { return k.projectPointOnFace(best, p); } catch { return null; } };
  const centre = onto(k.getSurfaceCenterOfMass(best));
  if (centre && clear(centre)) return centre;
  for (const t of tris.slice(0, 40)) {
    const p = onto(t.c);
    if (p && clear(p)) return p;
  }
  if (!centre) throw new Error('no point on the face');
  return centre;
}

const EDITS = ['offset', 'remove', 'draft'];
const INNER = ['fillet-in', 'chamfer-in'];

for (const model of models) {
  if (existsSync(partFile(model.id)) && args.contact) {
    // Add the feature-on-face cases to a model's cases, keeping the others as they are.
    const part = JSON.parse(readFileSync(partFile(model.id), 'utf8'));
    const old = (part.cases as Case[]).filter((c) => !/\/(boss-on-face|pocket-in-face)$/.test(c.id));
    const at = old.findIndex((c) => c.category === 'cut12');
    let add: Case[] = [];
    if (old.some((c) => c.category === 'boolean')) {
      const mark = k.checkpoint();
      try {
        const shape = k.importStep(readFileSync(resolve(CORPUS, model.file), 'utf8')) as H;
        const V = k.getVolume(shape);
        const bb = k.getBoundingBox(shape);
        const diag = len(v(bb.xmax - bb.xmin, bb.ymax - bb.ymin, bb.zmax - bb.zmin));
        const fine = k.tessellate(shape, { linearDeflection: Math.max(1e-4, 2e-4 * diag), angularDeflection: 0.1 });
        const meshA: MeshInput = { positions: fine.positions, indices: fine.indices };
        const self = raycastVolume([meshA], (i) => i[0]!, RAYS);
        const err = Math.abs(self.volume - V) + self.spread;
        add = contactCases(shape, V, diag, meshA, err, { source: model.id.split('/')[0]!, note: model.id }, { op: 'import', file: model.file }, (op: string) => `${model.id}/${op}`);
      } catch (e) {
        console.error(`${model.id}: ${e instanceof Error ? e.message : String(e)}`);
      } finally {
        k.releaseSince(mark);
      }
    }
    part.cases = at < 0 ? [...old, ...add] : [...old.slice(0, at), ...add, ...old.slice(at)];
    writeFileSync(partFile(model.id), JSON.stringify(part));
    cases.push(...part.cases);
    skipped.push(...part.skipped);
    continue;
  }
  if (existsSync(partFile(model.id)) && (args.edits || args.inner)) {
    const part = JSON.parse(readFileSync(partFile(model.id), 'utf8'));
    const old = (part.cases as Case[]).filter((c) => !(args.inner ? INNER : EDITS).includes(c.category));
    let add: Case[] = [];
    if (old.length > 1) {
      const mark = k.checkpoint();
      try {
        const shape = k.importStep(readFileSync(resolve(CORPUS, model.file), 'utf8')) as H;
        const bb = k.getBoundingBox(shape);
        const diag = len(v(bb.xmax - bb.xmin, bb.ymax - bb.ymin, bb.zmax - bb.zmin));
        add = (args.inner ? innerCases : editCases)(shape, k.getVolume(shape), diag, { source: model.id.split('/')[0]!, note: model.id }, { op: 'import', file: model.file }, (op: string) => `${model.id}/${op}`);
      } catch (e) {
        console.error(`${model.id}: ${e instanceof Error ? e.message : String(e)}`);
      } finally {
        k.releaseSince(mark);
      }
    }
    part.cases = [...old, ...add];
    writeFileSync(partFile(model.id), JSON.stringify(part));
    cases.push(...part.cases);
    skipped.push(...part.skipped);
    console.error(`${model.id}: ${add.map((c) => c.id.split('/').pop()).join(' ')}`);
    continue;
  }
  if (existsSync(partFile(model.id)) && args['shell-picks']) {
    // Recompute only the face pick of the shell case (results.md, 2026-12-11).
    const part = JSON.parse(readFileSync(partFile(model.id), 'utf8'));
    const sc = (part.cases as Case[]).find((c) => c.category === 'shell');
    if (sc) {
      const mark = k.checkpoint();
      try {
        const shape = k.importStep(readFileSync(resolve(CORPUS, model.file), 'utf8')) as H;
        const bb = k.getBoundingBox(shape);
        const diag = len(v(bb.xmax - bb.xmin, bb.ymax - bb.ymin, bb.zmax - bb.zmin));
        const faces = k.getSubShapes(shape, 'face') as H[];
        let best: H | null = null, bestA = 0;
        for (const f of faces) {
          if (k.surfaceType(f) !== 'plane') continue;
          const a = k.getSurfaceArea(f);
          if (a > bestA) { bestA = a; best = f; }
        }
        const st = sc.steps[1] as Step & { faces: { near: V3[] } };
        if (best !== null) st.faces = { near: [shellPick(shape, best, diag)] };
      } finally {
        k.releaseSince(mark);
      }
      writeFileSync(partFile(model.id), JSON.stringify(part));
    }
    cases.push(...part.cases);
    skipped.push(...part.skipped);
    continue;
  }
  if (existsSync(partFile(model.id)) && args['blend-ranges']) {
    // Recompute only what is expected of a model's fillets and chamfers.
    const part = JSON.parse(readFileSync(partFile(model.id), 'utf8'));
    const own = (part.cases as Case[]).filter((c) => c.category === 'fillet' || c.category === 'chamfer');
    if (own.length) {
      const mark = k.checkpoint();
      try {
        const shape = k.importStep(readFileSync(resolve(CORPUS, model.file), 'utf8')) as H;
        const V = k.getVolume(shape);
        for (const c of own) {
          const st = c.steps[1] as { op: string; edges: { near: V3[] }; radius?: number; distance?: number };
          const e = runVolume(shape, st.edges.near, (st.radius ?? st.distance)!, st.op === 'fillet');
          const was = c.expect.volumeRange!;
          c.expect.volumeRange = [V - e.removed - e.slack, V - e.removed + e.slack];
          if (e.more) console.error(`${c.id}: ${e.more} more edges, removed ${(V - (was[0] + was[1]) / 2).toPrecision(6)} -> ${e.removed.toPrecision(6)}, slack ${((was[1] - was[0]) / 2).toPrecision(4)} -> ${e.slack.toPrecision(4)}`);
        }
      } finally {
        k.releaseSince(mark);
      }
      writeFileSync(partFile(model.id), JSON.stringify(part));
    }
    cases.push(...part.cases);
    skipped.push(...part.skipped);
    continue;
  }
  if (existsSync(partFile(model.id)) && args.blends) {
    // Rebuild only the fillet and chamfer cases of a model, keeping its other cases as they are.
    const part = JSON.parse(readFileSync(partFile(model.id), 'utf8'));
    const old = part.cases as Case[];
    const at = old.findIndex((c) => c.category === 'fillet' || c.category === 'chamfer');
    const rest = old.filter((c) => c.category !== 'fillet' && c.category !== 'chamfer');
    const ins = at < 0 ? rest.findIndex((c) => c.category === 'shell') : at;
    let blends: Case[] = [];
    if (rest.length > 1) {
      const mark = k.checkpoint();
      try {
        const shape = k.importStep(readFileSync(resolve(CORPUS, model.file), 'utf8')) as H;
        const V = k.getVolume(shape);
        const bb = k.getBoundingBox(shape);
        const diag = len(v(bb.xmax - bb.xmin, bb.ymax - bb.ymin, bb.zmax - bb.zmin));
        blends = blendCases(shape, V, diag, { source: model.id.split('/')[0]!, note: model.id }, { op: 'import', file: model.file }, (op: string) => `${model.id}/${op}`);
      } finally {
        k.releaseSince(mark);
      }
    }
    const next = ins < 0 ? [...rest, ...blends] : [...rest.slice(0, ins), ...blends, ...rest.slice(ins)];
    part.cases = next;
    writeFileSync(partFile(model.id), JSON.stringify(part));
    cases.push(...next);
    skipped.push(...part.skipped);
    continue;
  }
  if (existsSync(partFile(model.id))) {
    const part = JSON.parse(readFileSync(partFile(model.id), 'utf8'));
    cases.push(...part.cases);
    skipped.push(...part.skipped);
    continue;
  }
  if (args['max-new'] && fresh >= Number(args['max-new'])) {
    console.error('stopping: more models to do');
    process.exit(3);
  }
  fresh++;
  const nCases = cases.length, nSkipped = skipped.length;
  const mark = k.checkpoint();
  const t0 = performance.now();
  try {
    const text = readFileSync(resolve(CORPUS, model.file), 'utf8');
    const nSolidsText = (text.match(/MANIFOLD_SOLID_BREP/g) ?? []).length;
    const shape = k.importStep(text) as H;
    const solids = k.getSubShapes(shape, 'solid') as H[];
    if (solids.length !== 1 || nSolidsText !== 1) {
      skipped.push({ id: model.id, why: `${nSolidsText} solids in the file, ${solids.length} read` });
      continue;
    }
    const V = k.getVolume(shape);
    const A = k.getSurfaceArea(shape);
    const bb = k.getBoundingBox(shape);
    const size = v(bb.xmax - bb.xmin, bb.ymax - bb.ymin, bb.zmax - bb.zmin);
    const diag = len(size);
    const ctr = v((bb.xmin + bb.xmax) / 2, (bb.ymin + bb.ymax) / 2, (bb.zmin + bb.zmax) / 2);
    if (!(V > 0)) {
      skipped.push({ id: model.id, why: `input volume ${V}` });
      continue;
    }
    const base = { source: model.id.split('/')[0]!, note: model.id };
    const imp: Step = { op: 'import', file: model.file };
    const id = (op: string) => `${model.id}/${op}`;

    cases.push({ ...base, id: id('import'), category: 'import', steps: [imp], timed: 0, expect: { solids: 1 } });
    // Later operations need a valid solid to start from. The file as OCCT reads it must pass the
    // same checks a result must pass; otherwise only the import case is kept.
    const gate = checker.check({ id: '', category: '', source: '', steps: [], timed: 0, expect: { solids: 1 } }, { status: 'ok', brep: k.toBREP(shape) });
    if (!gate.pass) {
      skipped.push({ id: model.id, why: `input fails checks (only the import case kept): ${gate.reasons.join('; ')}` });
      continue;
    }
    cases.push({ ...base, id: id('step-roundtrip'), category: 'step', steps: [imp, { op: 'stepRoundtrip', shape: 0 }], timed: 1, expect: { solids: 1, volume: V, volumeTol: 1e-6 } });
    cases.push({ ...base, id: id('tessellate'), category: 'mesh', steps: [imp, { op: 'tessellate', shape: 0, linearDeflection: 0.05, angularDeflection: 0.3 }], timed: 1, expect: { solids: 1, volume: V, volumeTol: 1e-9 } });
    cases.push({ ...base, id: id('split-mid-z'), category: 'split', steps: [imp, { op: 'split', shape: 0, origin: ctr, normal: v(0, 0, 1) }], timed: 1, expect: { solidsAtLeast: 2, volume: V, volumeTol: 1e-6 } });
    cases.push({ ...base, id: id('split-oblique'), category: 'split', steps: [imp, { op: 'split', shape: 0, origin: ctr, normal: unit(v(0.31, -0.42, 0.85)) }], timed: 1, expect: { solidsAtLeast: 2, volume: V, volumeTol: 1e-6 } });

    // Booleans with a turned and shifted copy, and with a copy only shifted (parallel faces).
    const fine = k.tessellate(shape, { linearDeflection: Math.max(1e-4, 2e-4 * diag), angularDeflection: 0.1 });
    const meshA: MeshInput = { positions: fine.positions, indices: fine.indices };
    const axis = unit(v(0.2, 0.5, 1));
    const angle = (7 * Math.PI) / 180;
    const shift = v(0.11 * size.x + 0.013 * diag, 0.17 * size.y + 0.011 * diag, 0.07 * size.z + 0.017 * diag);
    const meshB = moved(meshA, (q) => { const r = rot(q, ctr, axis, angle); return v(r.x + shift.x, r.y + shift.y, r.z + shift.z); });
    const self = raycastVolume([meshA], (i) => i[0]!, RAYS);
    // Error of the estimate on the input itself; the tolerance below is several times it.
    const err = Math.abs(self.volume - V) + self.spread;
    const tolOf = (ref: { volume: number; spread: number }, scale: number) => (4 * err * scale + 2 * ref.spread + 2e-4 * V) / Math.max(ref.volume, 1e-12);
    const turnSteps: Step[] = [imp, imp, { op: 'rotate', shape: 1, axisOrigin: ctr, axisDirection: axis, angle }, { op: 'translate', shape: 2, by: shift }];
    for (const op of ['fuse', 'cut', 'intersect'] as const) {
      const ref = raycastVolume([meshA, meshB], op === 'fuse' ? (i) => i[0]! || i[1]! : op === 'cut' ? (i) => i[0]! && !i[1]! : (i) => i[0]! && i[1]!, RAYS);
      if (ref.volume < 1e-3 * V) continue;
      cases.push({ ...base, id: id(`${op}-turned-copy`), category: 'boolean', steps: [...turnSteps, { op, a: 0, b: 3 }], timed: 4,
        expect: { solidsAtLeast: 1, volume: ref.volume, volumeTol: tolOf(ref, 2) } });
    }
    {
      const sh = v(0.23 * size.x, 0.19 * size.y, 0.29 * size.z);
      const meshC = moved(meshA, (q) => v(q.x + sh.x, q.y + sh.y, q.z + sh.z));
      const ref = raycastVolume([meshA, meshC], (i) => i[0]! && !i[1]!, RAYS);
      if (ref.volume >= 1e-3 * V) {
        cases.push({ ...base, id: id('cut-shifted-copy'), category: 'boolean', steps: [imp, imp, { op: 'translate', shape: 1, by: sh }, { op: 'cut', a: 0, b: 2 }], timed: 3,
          expect: { solidsAtLeast: 1, volume: ref.volume, volumeTol: tolOf(ref, 2) } });
      }
    }
    // Twelve through holes on a 4 x 3 grid, cut at once.
    {
      const r = 0.035 * Math.min(size.x, size.y) + 1e-3;
      const steps: Step[] = [imp];
      const tools: MeshInput[] = [];
      for (let i = 0; i < 4; i++) for (let j = 0; j < 3; j++) {
        const cx = bb.xmin + size.x * (0.2 + 0.2 * i) + 0.0123 * size.x, cy = bb.ymin + size.y * (0.25 + 0.25 * j) + 0.0117 * size.y;
        const z0 = bb.zmin - 0.05 * diag - 1e-3, h = size.z + 0.1 * diag + 2e-3;
        steps.push({ op: 'cylinder', base: v(cx, cy, z0), axis: v(0, 0, 1), radius: r, height: h });
        const c = k.translate(k.makeCylinder(r, h), cx, cy, z0) as H;
        const m = k.tessellate(c, { linearDeflection: Math.max(1e-4, 2e-4 * diag), angularDeflection: 0.1 });
        tools.push({ positions: m.positions, indices: m.indices });
      }
      steps.push({ op: 'cutMany', target: 0, tools: steps.map((_, i) => i).filter((i) => i > 0) });
      const ref = raycastVolume([meshA, ...tools], (i) => i[0]! && !i.slice(1).some(Boolean), RAYS);
      if (ref.volume >= 1e-3 * V) {
        cases.push({ ...base, id: id('cut-12-holes'), category: 'cut12', steps, timed: steps.length - 1,
          expect: { solidsAtLeast: 1, volume: ref.volume, volumeTol: tolOf(ref, 1.5) } });
      }
    }
    cases.push(...contactCases(shape, V, diag, meshA, err, base, imp, id));
    cases.push(...blendCases(shape, V, diag, base, imp, id));
    const edits = [...editCases(shape, V, diag, base, imp, id), ...innerCases(shape, V, diag, base, imp, id)];
    // Shell: open the largest planar face, walls 1/40 of the smallest box side. Weak check.
    {
      const faces = k.getSubShapes(shape, 'face') as H[];
      let best: H | null = null, bestA = 0;
      for (const f of faces) {
        if (k.surfaceType(f) !== 'plane') continue;
        const a = k.getSurfaceArea(f);
        if (a > bestA) { bestA = a; best = f; }
      }
      if (best !== null) {
        const t = Math.min(size.x, size.y, size.z) / 40;
        const pt = shellPick(shape, best, diag);
        // No exact reference: the hollowed part must keep less than the solid's volume.
        cases.push({ ...base, id: id('shell'), category: 'shell', steps: [imp, { op: 'shell', shape: 0, faces: { near: [pt] }, thickness: t }], timed: 1,
          expect: { solids: 1, volumeRange: [0, V] } });
      }
    }
    cases.push(...edits);
    console.error(`${model.id}: ${(performance.now() - t0).toFixed(0)} ms, raycast error ${(err / V).toExponential(1)}`);
  } catch (e) {
    skipped.push({ id: model.id, why: e instanceof Error ? e.message : String(e) });
  } finally {
    k.releaseSince(mark);
    writeFileSync(partFile(model.id), JSON.stringify({ cases: cases.slice(nCases), skipped: skipped.slice(nSkipped) }));
  }
}


/** A face with its edges, and at each edge the face beyond it with the angle between the normals. */
interface Around { edges: { e: H; length: number; mid: V3; other: H | null; turn: number }[]; perimeter: number }

function around(shape: H, f: H): Around {
  const edges = (k.getSubShapes(f, 'edge') as H[]).map((e) => {
    const { first, last } = k.curveParameters(e);
    const mid = k.curvePointAtParam(e, 0.5 * (first + last));
    const other = (k.adjacentFaces(shape, e) as H[]).find((g) => !k.isSame(f, g)) ?? null;
    // Unknown (an edge off its face): no angle to rely on.
    let turn = 0;
    if (other !== null) {
      try {
        const n = [f, other].map((g) => { const { u, v: w } = k.uvFromPoint(g, mid)!; return unit(k.surfaceNormal(g, u, w)); });
        turn = Math.acos(Math.min(1, Math.abs(dot(n[0]!, n[1]!))));
      } catch { /* stays 0 */ }
    }
    return { e, length: k.getLength(e), mid, other, turn };
  });
  return { edges, perimeter: edges.reduce((s, x) => s + x.length, 0) };
}

/**
 * Face edits: a planar face moved out and in, a round hole or boss widened, a hole or boss taken
 * away, a round taken away, a wall given a draft. The faces are the largest that qualify. The
 * volume is known to first order from the face's own area; the range allows for what the
 * neighbours' slopes add, which is of second order, and leaves out the unchanged solid.
 */
function editCases(shape: H, V: number, diag: number, base: { source: string; note: string }, imp: Step, id: (op: string) => string): Case[] {
  const out: Case[] = [];
  const range = (dV: number, slack: number): [number, number] => [V + dV - slack - 1e-6 * V, V + dV + slack + 1e-6 * V];
  const add = (name: string, category: string, step: Step, dV: number, slack: number) => {
    if (Math.abs(dV) > 1.5 * slack + 1e-5 * V) out.push({ ...base, id: id(name), category, steps: [imp, step], timed: 1, expect: { solids: 1, volumeRange: range(dV, slack) } });
  };
  const faces = (k.getSubShapes(shape, 'face') as H[]).map((f) => ({ f, type: k.surfaceType(f) as string, area: k.getSurfaceArea(f) })).sort((a, b) => b.area - a.area);
  const steep = (a: Around) => a.edges.every((x) => x.turn > (15 * Math.PI) / 180);
  for (const { f, area } of faces.filter((x) => x.type === 'plane').slice(0, 12)) {
    const a = around(shape, f);
    if (!steep(a)) continue;
    const near = shellPick(shape, f, diag);
    const n = outward(shape, f, near, diag);
    if (n === null) continue;
    const d = Math.min(0.01 * diag, (0.1 * area) / a.perimeter, (0.1 * V) / area);
    const slack = 2 * a.perimeter * d * d;
    add('offset-out', 'offset', { op: 'offsetFaces', shape: 0, faces: { near: [near] }, distance: d }, area * d, slack);
    add('offset-in', 'offset', { op: 'offsetFaces', shape: 0, faces: { near: [near] }, distance: -d }, -area * d, slack);
    break;
  }
  for (const { f, area } of faces.filter((x) => x.type === 'plane').slice(0, 12)) {
    const a = around(shape, f);
    if (!steep(a)) continue;
    const near = shellPick(shape, f, diag);
    const n = outward(shape, f, near, diag);
    if (n === null) continue;
    // Pulled along the normal of a face square to it, which stays in place.
    const base2 = a.edges.filter((x) => x.other !== null && k.surfaceType(x.other) === 'plane')
      .map((x) => ({ n: outward(shape, x.other!, x.mid, diag), p: x.mid, area: k.getSurfaceArea(x.other!) }))
      .filter((x) => x.n !== null && Math.abs(dot(x.n, n)) < 1e-9).sort((p, q) => q.area - p.area)[0];
    if (!base2) continue;
    const pull = base2.n!, angle = (3 * Math.PI) / 180;
    const h = (p: V3) => dot(v(p.x - base2.p.x, p.y - base2.p.y, p.z - base2.p.z), pull);
    const c = k.getSurfaceCenterOfMass(f);
    const fb = k.getBoundingBox(f);
    const E = Math.max(...[0, 1, 2, 3, 4, 5, 6, 7].map((i) => Math.abs(h(v(i & 1 ? fb.xmax : fb.xmin, i & 2 ? fb.ymax : fb.ymin, i & 4 ? fb.zmax : fb.zmin)))));
    const t = Math.tan(angle);
    add('draft-face', 'draft', { op: 'draft', shape: 0, faces: { near: [near] }, angle, pull, neutral: base2.p }, -t * area * h(c), t * t * E * E * a.perimeter);
    break;
  }
  let holeDone = false, sizeDone = false, roundDone = false;
  for (const { f, area } of faces.filter((x) => x.type === 'cylinder').slice(0, 40)) {
    const data = k.getFaceCylinderData(f);
    if (!data) continue;
    const r = data.radius, uv = k.uvBounds(f);
    const span = uv.uMax - uv.uMin;
    const a = around(shape, f);
    const near = () => shellPick(shape, f, diag);
    if (span > 2 * Math.PI - 1e-6) {
      const rims = a.edges.filter((x) => x.other !== null);
      if (rims.length !== 2 || rims.some((x) => k.surfaceType(x.other!) !== 'plane') || !rims.every((x) => x.turn > (15 * Math.PI) / 180)) continue;
      const p = near();
      const { u, v: w } = k.uvFromPoint(f, p)!;
      const m = unit(k.surfaceNormal(f, u, w)), h = 1e-4 * diag;
      const q = k.pointOnSurface(f, u + Math.PI, w);
      // Towards the axis: from p to the point opposite.
      const inw = unit(v(q.x - p.x, q.y - p.y, q.z - p.z));
      if (Math.abs(dot(m, inw)) < 0.9) continue;
      const boss = k.containsPoint(shape, v(p.x + h * inw.x, p.y + h * inw.y, p.z + h * inw.z));
      if (!sizeDone) {
        sizeDone = true;
        const d = 0.05 * r;
        add('offset-round', 'offset', { op: 'offsetFaces', shape: 0, faces: { near: [p] }, distance: d }, area * d, (area * d * d) / r + 2 * a.perimeter * d * d);
      }
      // The disc that closes it, if one does.
      const discs = rims.filter((x) => (k.getSubShapes(x.other!, 'edge') as H[]).length === 1);
      if (!holeDone && (boss ? discs.length === 1 : discs.length <= 1)) {
        holeDone = true;
        add(boss ? 'remove-boss' : 'remove-hole', 'remove', { op: 'removeFaces', shape: 0, faces: { near: [p, ...discs.map((x) => shellPick(shape, x.other!, diag))] } }, ((boss ? -1 : 1) * area * r) / 2, 1e-4 * area * r);
      }
    } else if (!roundDone && span < 0.95 * Math.PI) {
      const lines = a.edges.filter((x) => k.curveType(x.e) === 'line');
      if (a.edges.length !== 4 || lines.length !== 2 || lines.some((x) => x.other === null || k.surfaceType(x.other) !== 'plane' || x.turn > 1e-4)) continue;
      if (a.edges.some((x) => !lines.includes(x) && (x.other === null || x.turn < (15 * Math.PI) / 180))) continue;
      const p = near();
      const { u, v: w } = k.uvFromPoint(f, p)!;
      const m = unit(k.surfaceNormal(f, u, w)), h = 1e-4 * diag;
      const s = k.containsPoint(shape, v(p.x + h * m.x, p.y + h * m.y, p.z + h * m.z)) ? -1 : 1;
      const o = v(s * m.x, s * m.y, s * m.z);
      // Convex when the two flat neighbours fall away from the outward normal in the middle.
      const mu = 0.5 * (uv.uMin + uv.uMax), wm = 0.5 * (uv.vMin + uv.vMax);
      const mid = k.pointOnSurface(f, mu, wm), e0 = k.pointOnSurface(f, uv.uMin, wm);
      const nm = unit(k.surfaceNormal(f, mu, wm)), side = dot(nm, unit(k.surfaceNormal(f, u, w))) > 0 ? s : -s;
      if (Math.abs(dot(o, m)) < 0.5) continue;
      const convex = side * dot(nm, v(e0.x - mid.x, e0.y - mid.y, e0.z - mid.z)) < 0;
      roundDone = true;
      const L = area / (r * span), g = Math.tan(span / 2);
      add('remove-round', 'remove', { op: 'removeFaces', shape: 0, faces: { near: [p] } }, (convex ? 1 : -1) * r * r * (g - span / 2) * L, 2 * r * r * r * (1 + g * g) * g);
    }
  }
  return out;
}


/** Area a blend of radius (or legs) r takes off a corner of angle th, and how far from the edge its centroid lies. */
function section(th: number, r: number, round: boolean): { area: number; reach: number } {
  if (!round) return { area: (r * r * Math.sin(th)) / 2, reach: (2 / 3) * r * Math.cos(th / 2) };
  // The kite of edge, contacts and centre without the sector of the round.
  const leg = r / Math.tan(th / 2), D = r / Math.sin(th / 2), half = (Math.PI - th) / 2;
  const kite = r * leg, sector = r * r * half, area = kite - sector;
  if (!(area > 1e-9 * r * r)) return { area: Math.max(0, area), reach: 0 };
  return { area, reach: (kite * ((D + leg * Math.cos(th / 2)) / 3) - sector * (D - (2 * r * Math.sin(half)) / (3 * half))) / area };
}

/**
 * What blending the picked convex edges takes off, and how sure that is. A blend goes on over
 * every edge that continues a picked one smoothly between faces that continue its two faces (OCCT
 * does so by definition; there is no solid with a round that ends where its edge just goes on).
 * The section is integrated along the edges, curved ones by Pappus. The uncertainty is that of the two
 * ends of a run and of faces curved across the edge.
 */
function runVolume(shape: H, near: V3[], r: number, round: boolean): { removed: number; slack: number; more: number } {
  const edges = (k.getSubShapes(shape, 'edge') as H[]).map((e) => {
    const { first, last } = k.curveParameters(e);
    const at = (t: number) => k.curvePointAtParam(e, t);
    // Unit tangents leaving the start and the end into the edge.
    const h = 1e-5 * (last - first);
    return { e, first, last, at, p: [at(first), at(last)] as [V3, V3],
      out: [minus(at(first + h), at(first)), minus(at(last - h), at(last))].map((d) => (len(d) > 0 ? unit(d) : v(0, 0, 0))) as [V3, V3] };
  });
  type E = (typeof edges)[number];
  const bb = k.getBoundingBox(shape);
  const diag = len(v(bb.xmax - bb.xmin, bb.ymax - bb.ymin, bb.zmax - bb.zmin));
  const sides = (e: H) => {
    const fs = k.adjacentFaces(shape, e) as H[];
    return fs.filter((f, i) => fs.findIndex((g) => k.isSame(f, g)) === i);
  };
  const normal = (f: H, p: V3) => { const { u, v: w } = k.uvFromPoint(f, p); return unit(k.surfaceNormal(f, u, w)); };
  const done: E[] = [];
  let removed = 0, slack = 0, more = 0;
  /** One edge of a run with its outward normals at the given end; the normals at its other end, or null if it is not convex there. */
  const walk = (x: E, fs: [H, H], from: 0 | 1, n: [V3, V3]): { n: [V3, V3]; th: number } => {
    const N = 64, sign = fs.map((f, i) => (dot(normal(f, x.p[from]), n[i]!) < 0 ? -1 : 1));
    const par = (i: number) => (from ? x.last - ((x.last - x.first) * i) / N : x.first + ((x.last - x.first) * i) / N);
    const P = Array.from({ length: N + 1 }, (_, i) => x.at(par(i)));
    let last: [V3, V3] = n, th = 0;
    for (let i = 0; i <= N; i++) {
      const p = P[i]!;
      const m = fs.map((f, j) => { const a = normal(f, p); return v(a.x * sign[j]!, a.y * sign[j]!, a.z * sign[j]!); }) as [V3, V3];
      th = Math.PI - Math.acos(Math.max(-1, Math.min(1, dot(m[0], m[1]))));
      last = m;
      if (i === N) break;
      // Midpoint of the step: the section there times the way its centroid goes.
      const q = x.at((par(i) + par(i + 1)) / 2), a = P[i]!, b = P[i + 1]!;
      const c1 = minus(q, a), c2 = minus(b, q), ds = len(c1) + len(c2);
      if (!(ds > 0)) continue;
      const bend = minus(unit(c2), unit(c1)), kn = v((bend.x * 2) / ds, (bend.y * 2) / ds, (bend.z * 2) / ds);
      const mq = fs.map((f, j) => { const w = normal(f, q); return v(w.x * sign[j]!, w.y * sign[j]!, w.z * sign[j]!); }) as [V3, V3];
      const tq = Math.PI - Math.acos(Math.max(-1, Math.min(1, dot(mq[0], mq[1]))));
      if (Math.PI - tq < 1e-3) continue;
      const s = section(tq, r, round), bis = unit(v(mq[0].x + mq[1].x, mq[0].y + mq[1].y, mq[0].z + mq[1].z));
      removed += s.area * ds * (1 + s.reach * dot(kn, bis));
      // How the faces curve across the edge: the trace of their curvature without the part along it.
      for (let j = 0; j < 2; j++) {
        const w = k.uvFromPoint(fs[j]!, q), cv = k.surfaceCurvature(fs[j]!, w.u, w.v);
        slack += s.area * ds * Math.min(1, r * Math.abs(Math.abs(cv.min + cv.max) - Math.abs(dot(kn, mq[j]!))));
      }
    }
    return { n: last, th };
  };
  const end = (th: number) => 2 * r * r * r * (1 + 1 / Math.tan(th / 2) ** 2);
  for (const m of near) {
    const x = edges.find((e) => k.curveType(e.e) === 'line' && len(minus(m, v((e.p[0].x + e.p[1].x) / 2, (e.p[0].y + e.p[1].y) / 2, (e.p[0].z + e.p[1].z) / 2))) < 1e-7 * diag + 1e-9);
    if (!x) throw new Error('a picked edge is gone');
    if (done.includes(x)) continue;
    const fs = sides(x.e) as [H, H];
    const n0 = fs.map((f) => outward(shape, f, m, diag)!) as [V3, V3];
    done.push(x);
    const w = walk(x, fs, 0, n0);
    let closed = false;
    for (const start of [0, 1] as const) {
      let cur = x, side = start, cf = fs, n = n0, th = w.th;
      for (;;) {
        const p = cur.p[side], t = cur.out[side];
        const next: { e: E; from: 0 | 1; fs: [H, H] }[] = [];
        for (const y of edges) for (const from of [0, 1] as const) {
          if ((y === cur && from === side) || len(minus(y.p[from], p)) > 1e-6 * diag || dot(y.out[from], t) > -1 + 1e-6) continue;
          const g = sides(y.e);
          if (g.length !== 2) continue;
          const fits = (a: H, b: H) => Math.abs(dot(normal(a, p), n[0])) > 1 - 1e-4 && Math.abs(dot(normal(b, p), n[1])) > 1 - 1e-4;
          const same = (a: H, b: H) => Number(k.isSame(a, cf[0])) + Number(k.isSame(b, cf[1]));
          const o = [[g[0]!, g[1]!], [g[1]!, g[0]!]] as [H, H][];
          const ok = o.filter(([a, b]) => fits(a, b)).sort((a, b) => same(...b) - same(...a));
          if (ok.length && Math.PI - th > 1e-2) next.push({ e: y, from, fs: ok[0]! });
        }
        // Where another sharp edge joins, the edge does not just go on: a run ends there.
        if (next.length !== 1 || edges.some((o) => {
          if (o === cur || o === next[0]!.e || !o.p.some((q) => len(minus(q, p)) < 1e-6 * diag)) return false;
          const g = sides(o.e);
          return g.length === 2 && Math.abs(dot(normal(g[0]!, p), normal(g[1]!, p))) < 1 - 5e-5;
        })) break;
        const y = next[0]!;
        if (done.includes(y.e)) { closed = y.e === x; break; }
        done.push(y.e);
        more++;
        const z = walk(y.e, y.fs, y.from, n);
        cur = y.e; side = (1 - y.from) as 0 | 1; cf = y.fs; n = z.n; th = z.th;
      }
      if (closed) break;
      if (Math.PI - th > 1e-3) slack += end(th);
    }
  }
  return { removed, slack: slack + 1e-6 * removed, more };
}

/** Fillet and chamfer cases of a model. */
function blendCases(shape: H, V: number, diag: number, base: { source: string; note: string }, imp: Step, id: (op: string) => string): Case[] {
  const out: Case[] = [];
    // Fillet and chamfer: up to 4 convex straight edges between planar faces, no two sharing a
    // corner, longest first; radius 1/10 of the shortest of those edges and of the faces' widths.
    const picked = pickEdges(shape, diag);
    if (picked.edges.length) {
      const r = picked.radius;
      let removedF = 0, removedC = 0, slack = 0;
      for (const e of picked.edges) {
        const th = e.interior;
        removedF += r * r * (1 / Math.tan(th / 2) - (Math.PI - th) / 2) * e.length;
        removedC += (r * r * Math.sin(th) / 2) * e.length;
        slack += 4 * r * r * r * (1 + 1 / Math.tan(th / 2) ** 2);
      }
      const near = picked.edges.map((e) => e.mid);
      out.push({ ...base, id: id('fillet'), category: 'fillet', steps: [imp, { op: 'fillet', shape: 0, edges: { near }, radius: r }], timed: 1,
        expect: { solids: 1, volumeRange: [V - removedF - slack, V - removedF + slack] } });
      out.push({ ...base, id: id('chamfer'), category: 'chamfer', steps: [imp, { op: 'chamfer', shape: 0, edges: { near }, distance: r }], timed: 1,
        expect: { solids: 1, volumeRange: [V - removedC - slack, V - removedC + slack] } });
    }
  return out;
}

/**
 * Blends of concave edges, which add material: up to 4 straight ones between flat faces, picked as for the
 * convex ones but only where no other edge goes on smoothly from an end (whether a blend follows
 * it is a matter of taste, and changes the volume), and up to 2 whole circles where a round wall
 * stands on a flat face (the root of a boss, the floor of a counterbore; ring volume by Pappus).
 */
function innerCases(shape: H, V: number, diag: number, base: { source: string; note: string }, imp: Step, id: (op: string) => string): Case[] {
  const out: Case[] = [];
  const add = (name: string, near: V3[], r: number, dF: number, dC: number, sF: number, sC: number) => {
    out.push({ ...base, id: id(`fillet-${name}`), category: 'fillet-in', steps: [imp, { op: 'fillet', shape: 0, edges: { near }, radius: r }], timed: 1,
      expect: { solids: 1, volumeRange: [V + dF - sF - 1e-6 * V, V + dF + sF + 1e-6 * V] } });
    out.push({ ...base, id: id(`chamfer-${name}`), category: 'chamfer-in', steps: [imp, { op: 'chamfer', shape: 0, edges: { near }, distance: r }], timed: 1,
      expect: { solids: 1, volumeRange: [V + dC - sC - 1e-6 * V, V + dC + sC + 1e-6 * V] } });
  };
  const picked = pickEdges(shape, diag, true);
  if (picked.edges.length) {
    const r = picked.radius;
    let dF = 0, dC = 0, slack = 0;
    for (const e of picked.edges) {
      const th = e.interior;
      dF += r * r * (1 / Math.tan(th / 2) - (Math.PI - th) / 2) * e.length;
      dC += (r * r * Math.sin(th) / 2) * e.length;
      slack += 4 * r * r * r * (1 + 1 / Math.tan(th / 2) ** 2);
    }
    if (dF > 1e-5 * V) add('in', picked.edges.map((e) => e.mid), r, dF, dC, slack, slack);
  }
  const rings: { p: V3; R: number; out: number; room: number }[] = [];
  for (const e of k.getSubShapes(shape, 'edge') as H[]) {
    if (k.curveType(e) !== 'circle') continue;
    const { first, last } = k.curveParameters(e);
    if (Math.abs(last - first) < 2 * Math.PI - 1e-6) continue;
    const faces = k.adjacentFaces(shape, e) as H[];
    const uniq = faces.filter((f, i) => faces.findIndex((g) => k.isSame(f, g)) === i);
    const flat = uniq.find((f) => k.surfaceType(f) === 'plane'), wall = uniq.find((f) => k.surfaceType(f) === 'cylinder');
    if (uniq.length !== 2 || flat === undefined || wall === undefined) continue;
    // Off the start, where the seam of the wall ends.
    const p = k.curvePointAtParam(e, first + 1), q = k.curvePointAtParam(e, first + 1 + Math.PI);
    const R = len(v(p.x - q.x, p.y - q.y, p.z - q.z)) / 2, rho = unit(v(p.x - q.x, p.y - q.y, p.z - q.z));
    const sd = k.surfaceData(flat);
    if (sd.kind !== 'plane') continue;
    const n = unit(sd.normal), d = 1e-4 * diag;
    if (R < 20 * d || Math.abs(dot(n, rho)) > 1e-6) continue;
    const at = (a: number, b: number) => k.containsPoint(shape, v(p.x + d * (a * rho.x + b * n.x), p.y + d * (a * rho.y + b * n.y), p.z + d * (a * rho.z + b * n.z)));
    const quad = [[1, 1], [1, -1], [-1, 1], [-1, -1]].filter(([a, b]) => !at(a!, b!));
    // Concave: material in three of the four quarters round the edge.
    if (quad.length !== 1) continue;
    const s = quad[0]![0]!;
    const per = (k.getSubShapes(flat, 'edge') as H[]).reduce((t, x) => t + k.getLength(x), 0);
    rings.push({ p, R, out: s, room: Math.min(R, (4 * k.getSurfaceArea(flat)) / per, k.getSurfaceArea(wall) / (2 * Math.PI * R)) });
  }
  rings.sort((a, b) => b.R * b.room ** 2 - a.R * a.room ** 2 || a.p.x - b.p.x || a.p.y - b.p.y || a.p.z - b.p.z);
  const two = rings.slice(0, 1).concat(rings.slice(1).filter((x) => len(v(x.p.x - rings[0]!.p.x, x.p.y - rings[0]!.p.y, x.p.z - rings[0]!.p.z)) > 0.1 * diag).slice(0, 1));
  if (two.length) {
    const r = Math.min(...two.map((x) => x.room)) / 10;
    let dF = 0, dC = 0;
    const aF = (1 - Math.PI / 4) * r * r, cF = r * (1 - 1 / (6 * (1 - Math.PI / 4)) ) ;
    for (const x of two) {
      dF += aF * 2 * Math.PI * (x.R + x.out * cF);
      dC += (r * r / 2) * 2 * Math.PI * (x.R + (x.out * r) / 3);
    }
    if (dF > 1e-5 * V) add('root', two.map((x) => x.p), r, dF, dC, 1e-3 * dF, 1e-3 * dC);
  }
  return out;
}

interface PickedEdge { mid: V3; length: number; interior: number }

function pickEdges(shape: H, diag: number, inner = false): { edges: PickedEdge[]; radius: number } {
  const edges = k.getSubShapes(shape, 'edge') as H[];
  const cands: (PickedEdge & { ends: string[]; width: number })[] = [];
  const key = (p: V3) => `${p.x.toFixed(6)},${p.y.toFixed(6)},${p.z.toFixed(6)}`;
  // Which way every edge leaves its ends.
  const ends: { e: H; at: string; t: V3 }[] = !inner ? [] : edges.flatMap((e) => {
    const { first, last } = k.curveParameters(e);
    return [first, last].map((t, i) => {
      const p = k.curvePointAtParam(e, t), q = k.curvePointAtParam(e, t + (i ? -1e-4 : 1e-4) * (last - first));
      return { e, at: key(p), t: unit(v(q.x - p.x, q.y - p.y, q.z - p.z)) };
    });
  });
  for (const e of edges) {
    if (k.curveType(e) !== 'line') continue;
    const faces = k.adjacentFaces(shape, e) as H[];
    const uniq = faces.filter((f, i) => faces.findIndex((g) => k.isSame(f, g)) === i);
    if (uniq.length !== 2 || uniq.some((f) => k.surfaceType(f) !== 'plane')) continue;
    const { first, last } = k.curveParameters(e);
    const a = k.curvePointAtParam(e, first), b = k.curvePointAtParam(e, last);
    const mid = v((a.x + b.x) / 2, (a.y + b.y) / 2, (a.z + b.z) / 2);
    const length = Math.hypot(b.x - a.x, b.y - a.y, b.z - a.z);
    if (length < 0.05 * diag) continue;
    const n = uniq.map((f) => outward(shape, f, mid, diag));
    if (!n[0] || !n[1]) continue;
    const cosN = Math.max(-1, Math.min(1, dot(n[0], n[1])));
    const interior = Math.PI - Math.acos(cosN);
    if (interior < (30 * Math.PI) / 180 || interior > (150 * Math.PI) / 180) continue;
    // Convex: just inside along the bisector of the outward normals is material, and the two
    // points beyond each face's plane but behind the other's are not (at a concave edge they are:
    // the bisector test alone holds for both).
    const bis = unit(v(n[0].x + n[1].x, n[0].y + n[1].y, n[0].z + n[1].z));
    const d = 1e-4 * diag;
    const along = (s: number) => v(mid.x + s * d * bis.x, mid.y + s * d * bis.y, mid.z + s * d * bis.z);
    if (!k.containsPoint(shape, along(-1))) continue;
    const across = (s: number) => v(mid.x + s * d * (n[0].x - n[1].x), mid.y + s * d * (n[0].y - n[1].y), mid.z + s * d * (n[0].z - n[1].z));
    if (inner) {
      if (k.containsPoint(shape, along(1)) || !k.containsPoint(shape, across(1)) || !k.containsPoint(shape, across(-1))) continue;
      const t = unit(v(b.x - a.x, b.y - a.y, b.z - a.z));
      if (ends.some((o) => !k.isSame(o.e, e) && ((o.at === key(a) || o.at === key(b)) && Math.abs(dot(o.t, t)) > 0.999))) continue;
    } else if (k.containsPoint(shape, across(1)) || k.containsPoint(shape, across(-1))) continue;
    // How far each face reaches away from the edge, roughly: its area over the edge's length.
    const width = Math.min(...uniq.map((f) => k.getSurfaceArea(f) / length));
    cands.push({ mid, length, interior, ends: [key(a), key(b)], width });
  }
  cands.sort((p, q) => q.length - p.length || p.mid.x - q.mid.x || p.mid.y - q.mid.y || p.mid.z - q.mid.z);
  const used = new Set<string>();
  const chosen: typeof cands = [];
  for (const c of cands) {
    if (chosen.length >= 4) break;
    if (c.ends.some((e) => used.has(e))) continue;
    // Keep picks apart so the fillets do not meet.
    if (chosen.some((o) => len(v(o.mid.x - c.mid.x, o.mid.y - c.mid.y, o.mid.z - c.mid.z)) < 0.1 * diag)) continue;
    chosen.push(c);
    c.ends.forEach((e) => used.add(e));
  }
  if (!chosen.length) return { edges: [], radius: 0 };
  const radius = Math.min(...chosen.map((c) => Math.min(c.length, c.width))) / 10;
  return { edges: chosen.map(({ mid, length, interior }) => ({ mid, length, interior })), radius };
}

/** Outward unit normal of planar face f, oriented by probing which side is material. */
/** Triangle mesh of an axis-aligned box, outward oriented. */
function boxMesh(a: V3, b: V3): MeshInput {
  const P = [v(a.x, a.y, a.z), v(b.x, a.y, a.z), v(b.x, b.y, a.z), v(a.x, b.y, a.z), v(a.x, a.y, b.z), v(b.x, a.y, b.z), v(b.x, b.y, b.z), v(a.x, b.y, b.z)];
  const q = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [2, 3, 7, 6], [1, 2, 6, 5], [0, 4, 7, 3]];
  const positions: number[] = [];
  for (const p of P) positions.push(p.x, p.y, p.z);
  const indices: number[] = [];
  for (const [i, j, l, m] of q) indices.push(i!, j!, l!, i!, l!, m!);
  return { positions: new Float64Array(positions) as unknown as MeshInput['positions'], indices: new Uint32Array(indices) as unknown as MeshInput['indices'] };
}

/**
 * Features placed on a face, as a modeller makes them: a box standing on the largest planar face
 * whose normal is a coordinate axis (fused: the faces touch in a common plane), and a pocket whose
 * opening lies in that face (cut). The footprint is centred on a clear point of the face and may
 * reach over its edges. Reference volumes by ray casting, as for the other booleans.
 */
function contactCases(shape: H, V: number, diag: number, meshA: MeshInput, err: number, base: { source: string; note: string }, imp: Step, id: (op: string) => string): Case[] {
  const out: Case[] = [];
  const bb = k.getBoundingBox(shape);
  const lo = [bb.xmin, bb.ymin, bb.zmin], hi = [bb.xmax, bb.ymax, bb.zmax];
  const faces = k.getSubShapes(shape, 'face') as H[];
  let best: H | null = null, bestA = 0, axis = -1;
  for (const f of faces) {
    if (k.surfaceType(f) !== 'plane') continue;
    const n = unit(k.surfaceData(f).normal as V3);
    const ax = [n.x, n.y, n.z].findIndex((c) => Math.abs(Math.abs(c) - 1) < 1e-12);
    if (ax < 0) continue;
    const a = k.getSurfaceArea(f);
    if (a > bestA) { bestA = a; best = f; axis = ax; }
  }
  if (best === null) return out;
  const p = shellPick(shape, best, diag);
  const n = outward(shape, best, p, diag);
  if (n === null) return out;
  const sgn = [n.x, n.y, n.z][axis]! > 0 ? 1 : -1;
  const pc = [p.x, p.y, p.z];
  // The face's plane, read from the face itself, so the tool touches it exactly.
  const level = dot((k.surfaceData(best) as { location: V3 }).location, [v(1, 0, 0), v(0, 1, 0), v(0, 0, 1)][axis]!);
  const others = [0, 1, 2].filter((i) => i !== axis);
  const side = 0.12 * Math.min(...others.map((i) => hi[i]! - lo[i]!));
  const ext = hi[axis]! - lo[axis]!;
  if (!(side > 1e-6 * diag) || !(ext > 1e-6 * diag)) return out;
  const make = (from: number, to: number): [V3, V3] => {
    const a = [0, 0, 0], b = [0, 0, 0];
    for (const i of others) { a[i] = pc[i]! - side / 2; b[i] = pc[i]! + side / 2; }
    a[axis] = Math.min(from, to); b[axis] = Math.max(from, to);
    return [v(a[0]!, a[1]!, a[2]!), v(b[0]!, b[1]!, b[2]!)];
  };
  const tolOf = (ref: { volume: number; spread: number }) => (8 * err + 2 * ref.spread + 2e-4 * V) / Math.max(ref.volume, 1e-12);
  {
    const [a, b] = make(level, level + sgn * 0.1 * diag);
    const ref = raycastVolume([meshA, boxMesh(a, b)], (i) => i[0]! || i[1]!, RAYS);
    out.push({ ...base, id: id('boss-on-face'), category: 'boolean', steps: [imp, { op: 'box', min: a, max: b }, { op: 'fuse', a: 0, b: 1 }], timed: 2,
      expect: { solidsAtLeast: 1, volume: ref.volume, volumeTol: tolOf(ref) } });
  }
  {
    const [a, b] = make(level, level - sgn * 0.3 * ext);
    const ref = raycastVolume([meshA, boxMesh(a, b)], (i) => i[0]! && !i[1]!, RAYS);
    if (ref.volume >= 1e-3 * V) {
      out.push({ ...base, id: id('pocket-in-face'), category: 'boolean', steps: [imp, { op: 'box', min: a, max: b }, { op: 'cut', a: 0, b: 1 }], timed: 2,
        expect: { solidsAtLeast: 1, volume: ref.volume, volumeTol: tolOf(ref) } });
    }
  }
  return out;
}

function outward(shape: H, f: H, near: V3, diag: number): V3 | null {
  const sd = k.surfaceData(f);
  if (sd.kind !== 'plane') return null;
  let n = unit(sd.normal);
  const p = k.projectPointOnFace(f, near);
  const d = 1e-4 * diag;
  // Step a little into the face (towards its centre) to stay off the edge.
  const c = k.getSurfaceCenterOfMass(f);
  const toC = unit(v(c.x - p.x, c.y - p.y, c.z - p.z));
  const q = len(toC) > 0 ? v(p.x + 10 * d * toC.x, p.y + 10 * d * toC.y, p.z + 10 * d * toC.z) : p;
  const outside = !k.containsPoint(shape, v(q.x + d * n.x, q.y + d * n.y, q.z + d * n.z));
  const inside = k.containsPoint(shape, v(q.x - d * n.x, q.y - d * n.y, q.z - d * n.z));
  if (outside && inside) return n;
  const outside2 = !k.containsPoint(shape, v(q.x - d * n.x, q.y - d * n.y, q.z - d * n.z));
  const inside2 = k.containsPoint(shape, v(q.x + d * n.x, q.y + d * n.y, q.z + d * n.z));
  if (outside2 && inside2) return v(-n.x, -n.y, -n.z);
  return null;
}

mkdirSync(resolve(import.meta.dirname, '../cases'), { recursive: true });
writeFileSync(resolve(import.meta.dirname, `../cases/${SET}.json`), JSON.stringify(cases, null, 0).replace(/\},\{"source"/g, '},\n{"source"'));
writeFileSync(resolve(import.meta.dirname, `../cases/${SET}-skipped.json`), JSON.stringify(skipped, null, 1));
console.error(`${cases.length} cases from ${models.length - skipped.length} models; ${skipped.length} skipped`);
