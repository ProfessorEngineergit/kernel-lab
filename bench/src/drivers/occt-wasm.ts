/**
 * Baseline driver: OCCT compiled to WebAssembly (npm `occt-wasm`, LGPL-2.1 with the OCCT
 * exception; wrapper MIT/Apache-2.0). Runs each program the way a Bezier-like kernel layer would:
 * operations that return history in Bezier's interface use the `...WithHistory` calls.
 */
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { OcctKernel, BooleanOp, SweepMode } from 'occt-wasm';
import type { Case, P2, Profile, Segment, Step, V3 } from '../program.ts';
import type { Driver, RunOptions, RunOutcome } from '../driver.ts';

type H = number & { __brand: 'ShapeHandle' };
const HASH_BOUND = 2147483647;
const CORPUS = resolve(import.meta.dirname, '../../../corpus');

export class OcctWasmDriver implements Driver {
  readonly name = 'occt-wasm';
  k!: OcctKernel;

  async init(): Promise<void> {
    this.k = await OcctKernel.init();
  }

  async run(c: Case, opts: RunOptions): Promise<RunOutcome> {
    const k = this.k;
    const mark = k.checkpoint();
    try {
      const timedAll = c.timed === 'all';
      const last = timedAll ? c.steps.length - 1 : (c.timed as number);
      const shapes: (H | null)[] = [];
      let extra: RunOutcome['mesh'];
      const exec = (i: number): H => {
        const r = this.step(c.steps[i]!, shapes, (m) => (extra = m));
        return r;
      };
      // Setup: everything before the timed step.
      if (!timedAll) for (let i = 0; i < last; i++) shapes[i] = exec(i);
      const times: number[] = [];
      let result: H | null = null;
      let spent = 0;
      // A tessellation is stored on the shape and later calls return it at once: every
      // repetition meshes a copy without one (made outside the timing).
      const meshStep = !timedAll && c.steps[last]!.op === 'tessellate' ? (c.steps[last] as { shape: number }).shape : -1;
      const meshInput = meshStep >= 0 ? shapes[meshStep]! : null;
      for (let rep = 0; rep < opts.maxReps; rep++) {
        const inner = k.checkpoint();
        if (meshInput !== null) shapes[meshStep] = k.copy(meshInput);
        const t0 = performance.now();
        if (timedAll) {
          for (let i = 0; i <= last; i++) shapes[i] = exec(i);
          result = shapes[last]!;
        } else {
          result = exec(last);
        }
        const dt = performance.now() - t0;
        times.push(dt);
        spent += dt;
        if (spent > opts.budgetMs || rep + 1 >= opts.maxReps) break;
        k.releaseSince(inner);
      }
      times.sort((a, b) => a - b);
      const brep = k.toBREP(result!);
      return { status: 'ok', ms: times[times.length >> 1]!, reps: times.length, brep, mesh: extra };
    } catch (e) {
      const msg = e instanceof Error ? e.message : String(e);
      if (msg.startsWith('unsupported:')) return { status: 'unsupported', error: msg };
      return { status: 'error', error: msg.slice(0, 300) };
    } finally {
      k.releaseSince(mark);
    }
  }

  // ------------------------------------------------------------------ steps

  private step(s: Step, shapes: (H | null)[], onMesh: (m: RunOutcome['mesh']) => void): H {
    const k = this.k;
    const S = (i: number) => shapes[i] as H;
    const hashes = (h: H) => k.subShapeHashes(h, 'face', HASH_BOUND);
    switch (s.op) {
      case 'box':
        return k.makeBoxFromCorners(s.min, s.max) as H;
      case 'cylinder': {
        const n = norm(s.axis);
        const prof: Profile = { ...planeFrom(s.base, n), loops: [[{ kind: 'circle', center: { x: 0, y: 0 }, radius: s.radius }]] };
        return k.extrude(this.faces(prof), n.x * s.height, n.y * s.height, n.z * s.height) as H;
      }
      case 'sphere':
        return k.translate(k.makeSphere(s.radius), s.center.x, s.center.y, s.center.z) as H;
      case 'import':
        return k.importStep(readFileSync(resolve(CORPUS, s.file), 'utf8')) as H;
      case 'extrude': {
        const f = this.faces(s.profile);
        const n = norm(s.profile.normal);
        const d = s.distance;
        if (s.taper) return k.draftPrism(f, n.x * d, n.y * d, n.z * d, s.taper) as H;
        return k.extrude(f, n.x * d, n.y * d, n.z * d) as H;
      }
      case 'revolve': {
        const f = this.faces(s.profile);
        if (s.pitch) {
          // A screw motion: sweep the profile along a helix, keeping the axis as binormal.
          const wire = this.outerWire(s.profile);
          const a = norm(s.axisDirection);
          const p0 = toWorld(s.profile, centroid(s.profile.loops[0]!));
          const rel = sub(p0, s.axisOrigin);
          const along = dot(rel, a);
          const foot = add(s.axisOrigin, scale(a, along));
          const radius = Math.hypot(...xyz(sub(p0, foot)));
          const turns = s.angle / (2 * Math.PI);
          const helix = k.makeHelixWire(foot, a, s.pitch, s.pitch * turns, radius);
          return k.sweepOriented(wire, helix, SweepMode.FixedUp, a) as H;
        }
        return k.revolve(f, { point: s.axisOrigin, direction: s.axisDirection }, s.angle) as H;
      }
      case 'loft': {
        const wires = s.profiles.map((pr) => this.outerWire(pr));
        return k.loft(wires, true, !!s.ruled) as H;
      }
      case 'sweep': {
        const spine = this.pathWire(s.path);
        const wire = this.outerWire(s.profile);
        return k.pipe(k.makeFace(wire), spine) as H;
      }
      case 'fuse':
        return k.fuseWithHistory(S(s.a), S(s.b), [...hashes(S(s.a)), ...hashes(S(s.b))], HASH_BOUND).result as H;
      case 'cut':
        return k.cutWithHistory(S(s.a), S(s.b), [...hashes(S(s.a)), ...hashes(S(s.b))], HASH_BOUND).result as H;
      case 'intersect':
        return k.intersectWithHistory(S(s.a), S(s.b), [...hashes(S(s.a)), ...hashes(S(s.b))], HASH_BOUND).result as H;
      case 'cutMany': {
        const tools = s.tools.map(S);
        return k.booleanOp(BooleanOp.Cut, [S(s.target)], tools, {
          inputFaceHashes: hashes(S(s.target)), hashUpperBound: HASH_BOUND,
        }).result as H;
      }
      case 'translate':
        return k.translateWithHistory(S(s.shape), s.by.x, s.by.y, s.by.z, hashes(S(s.shape)), HASH_BOUND).result as H;
      case 'rotate':
        return k.rotateWithHistory(S(s.shape), { point: s.axisOrigin, direction: s.axisDirection }, s.angle, hashes(S(s.shape)), HASH_BOUND).result as H;
      case 'mirror':
        return k.mirrorWithHistory(S(s.shape), s.point, s.normal, hashes(S(s.shape)), HASH_BOUND).result as H;
      case 'scale':
        return k.scaleWithHistory(S(s.shape), s.center, s.factor, hashes(S(s.shape)), HASH_BOUND).result as H;
      case 'split': {
        const plane = this.planeFace(S(s.shape), s.origin, s.normal);
        return k.split(S(s.shape), [plane]) as H;
      }
      case 'fillet': {
        const edges = this.pickEdges(S(s.shape), s.edges.near);
        return k.filletWithHistory(S(s.shape), edges, s.radius, hashes(S(s.shape)), HASH_BOUND).result as H;
      }
      case 'chamfer': {
        const edges = this.pickEdges(S(s.shape), s.edges.near);
        return k.chamferWithHistory(S(s.shape), edges, s.distance, hashes(S(s.shape)), HASH_BOUND).result as H;
      }
      case 'shell': {
        const faces = this.pickFaces(S(s.shape), s.faces.near);
        return k.shellWithHistory(S(s.shape), faces, s.thickness, 1e-3, hashes(S(s.shape)), HASH_BOUND).result as H;
      }
      case 'draft': {
        const faces = this.pickFaces(S(s.shape), s.faces.near);
        return k.draftWithHistory(S(s.shape), faces, s.angle, s.pull, hashes(S(s.shape)), HASH_BOUND, { origin: s.neutral, normal: s.pull }).result as H;
      }
      case 'removeFaces': {
        const faces = this.pickFaces(S(s.shape), s.faces.near);
        return k.defeature(S(s.shape), faces, 0) as H;
      }
      case 'offsetFaces':
        throw new Error('unsupported: occt-wasm exposes no per-face offset');
      case 'stepRoundtrip': {
        const text = k.exportStep(S(s.shape));
        return k.importStep(text) as H;
      }
      case 'tessellate': {
        const m = k.tessellate(S(s.shape), { linearDeflection: s.linearDeflection, angularDeflection: s.angularDeflection });
        onMesh({ positions: m.positions, indices: m.indices });
        return S(s.shape);
      }
    }
  }

  /** Resolves geometric picks to edges: the edge nearest each point. Not timed in Bezier either. */
  pickEdges(shape: H, near: V3[]): H[] {
    const k = this.k;
    const edges = k.getSubShapes(shape, 'edge') as H[];
    return near.map((pt) => nearest(k, edges, pt));
  }
  pickFaces(shape: H, near: V3[]): H[] {
    const k = this.k;
    const faces = k.getSubShapes(shape, 'face') as H[];
    return near.map((pt) => nearest(k, faces, pt));
  }

  /** A square face on the plane, large enough to cut through the shape. */
  planeFace(shape: H, origin: V3, normal: V3): H {
    const k = this.k;
    const bb = k.getBoundingBox(shape);
    const size = 4 * Math.hypot(bb.xmax - bb.xmin, bb.ymax - bb.ymin, bb.zmax - bb.zmin) + 10;
    const pl = planeFrom(origin, norm(normal));
    const prof: Profile = { ...pl, loops: [[
      { kind: 'line', start: { x: -size, y: -size }, end: { x: size, y: -size } },
      { kind: 'line', start: { x: size, y: -size }, end: { x: size, y: size } },
      { kind: 'line', start: { x: size, y: size }, end: { x: -size, y: size } },
      { kind: 'line', start: { x: -size, y: size }, end: { x: -size, y: -size } },
    ]] };
    return this.faces(prof);
  }

  // ------------------------------------------------------------------ profiles

  private edges(pr: Profile, loop: Segment[]): H[] {
    const k = this.k;
    const W = (q: P2) => toWorld(pr, q);
    const out: H[] = [];
    for (const s of loop) {
      switch (s.kind) {
        case 'line':
          out.push(k.makeLineEdge(W(s.start), W(s.end)) as H);
          break;
        case 'arc':
          out.push(k.makeArcEdge(W(s.start), W(s.mid), W(s.end)) as H);
          break;
        case 'circle':
          out.push(k.makeCircleEdge(W(s.center), norm(pr.normal), s.radius) as H);
          break;
        case 'spline':
          for (let i = 0; i + 3 < s.poles.length; i += 3) out.push(k.makeBezierEdge(s.poles.slice(i, i + 4).map(W)) as H);
          break;
        case 'ellipse': {
          const a = Math.hypot(s.major.x, s.major.y);
          const xd = sub(W({ x: s.center.x + s.major.x, y: s.center.y + s.major.y }), W(s.center));
          if (s.sweep === undefined) {
            out.push(k.makeEllipseArc(W(s.center), norm(pr.normal), a, s.minor, 0, 2 * Math.PI, xd) as H);
          } else {
            const from = s.from ?? 0;
            out.push(k.makeEllipseArc(W(s.center), norm(pr.normal), a, s.minor, from, from + s.sweep, xd) as H);
          }
          break;
        }
      }
    }
    return out;
  }

  outerWire(pr: Profile): H {
    return this.k.makeWire(this.edges(pr, pr.loops[0]!)) as H;
  }

  pathWire(pr: Profile): H {
    return this.k.makeWire(this.edges(pr, pr.loops[0]!)) as H;
  }

  /** Faces of a profile: outer loops with the loops directly inside them as holes. */
  faces(pr: Profile): H {
    const k = this.k;
    const nest = nesting(pr.loops);
    const faces: H[] = [];
    for (let i = 0; i < pr.loops.length; i++) {
      if (nest.depth[i]! % 2) continue;
      let f = k.makeFace(k.makeWire(this.edges(pr, pr.loops[i]!))) as H;
      const holes = pr.loops.map((_, j) => j).filter((j) => nest.parent[j] === i);
      if (holes.length) f = k.addHolesInFace(f, holes.map((j) => k.makeWire(this.edges(pr, pr.loops[j]!)))) as H;
      faces.push(f);
    }
    return faces.length === 1 ? faces[0]! : (k.makeCompound(faces) as H);
  }
}

/** The item nearest the point; a tie is a mistake in the case, so it is refused. */
function nearest(k: OcctKernel, items: H[], pt: V3): H {
  const v = k.makeVertex(pt.x, pt.y, pt.z);
  let best = items[0]!, bd = Infinity, second = Infinity;
  for (const it of items) {
    const d = k.distanceBetween(it, v);
    if (d < bd) {
      second = bd;
      bd = d;
      best = it;
    } else if (d < second) second = d;
  }
  if (second - bd < 1e-7) throw new Error(`ambiguous pick near (${pt.x}, ${pt.y}, ${pt.z})`);
  return best;
}

// ------------------------------------------------------------------ small geometry helpers

export const sub = (a: V3, b: V3): V3 => ({ x: a.x - b.x, y: a.y - b.y, z: a.z - b.z });
export const add = (a: V3, b: V3): V3 => ({ x: a.x + b.x, y: a.y + b.y, z: a.z + b.z });
export const scale = (a: V3, s: number): V3 => ({ x: a.x * s, y: a.y * s, z: a.z * s });
export const dot = (a: V3, b: V3) => a.x * b.x + a.y * b.y + a.z * b.z;
export const cross = (a: V3, b: V3): V3 => ({ x: a.y * b.z - a.z * b.y, y: a.z * b.x - a.x * b.z, z: a.x * b.y - a.y * b.x });
export const xyz = (a: V3): [number, number, number] => [a.x, a.y, a.z];
export const norm = (a: V3): V3 => scale(a, 1 / Math.hypot(a.x, a.y, a.z));

export function toWorld(pr: { origin: V3; normal: V3; xDirection: V3 }, q: P2): V3 {
  const n = norm(pr.normal), x = norm(pr.xDirection);
  const y = cross(n, x);
  return add(pr.origin, add(scale(x, q.x), scale(y, q.y)));
}

/** A plane frame with the given normal (x direction chosen deterministically). */
export function planeFrom(origin: V3, n: V3): { origin: V3; normal: V3; xDirection: V3 } {
  const helper = Math.abs(n.x) < 0.9 ? { x: 1, y: 0, z: 0 } : { x: 0, y: 1, z: 0 };
  const x = norm(cross(cross(n, helper), n));
  return { origin, normal: n, xDirection: scale(x, -1) };
}

/** Polyline samples of a loop in profile coordinates. */
export function sampleLoop(loop: Segment[], perArc = 32): P2[] {
  const pts: P2[] = [];
  for (const s of loop) {
    if (s.kind === 'line') pts.push(s.start);
    else if (s.kind === 'circle') {
      for (let i = 0; i < 4 * perArc; i++) {
        const a = (i / (4 * perArc)) * 2 * Math.PI;
        pts.push({ x: s.center.x + s.radius * Math.cos(a), y: s.center.y + s.radius * Math.sin(a) });
      }
    } else if (s.kind === 'arc') {
      const c = circumcentre(s.start, s.mid, s.end);
      const a0 = Math.atan2(s.start.y - c.y, s.start.x - c.x);
      const am = Math.atan2(s.mid.y - c.y, s.mid.x - c.x);
      const a1 = Math.atan2(s.end.y - c.y, s.end.x - c.x);
      const ccw = ((am - a0 + 4 * Math.PI) % (2 * Math.PI)) < ((a1 - a0 + 4 * Math.PI) % (2 * Math.PI));
      let sweep = ((a1 - a0 + 4 * Math.PI) % (2 * Math.PI));
      if (!ccw) sweep -= 2 * Math.PI;
      const r = Math.hypot(s.start.x - c.x, s.start.y - c.y);
      for (let i = 0; i < perArc; i++) {
        const a = a0 + (sweep * i) / perArc;
        pts.push({ x: c.x + r * Math.cos(a), y: c.y + r * Math.sin(a) });
      }
    } else if (s.kind === 'spline') {
      for (let i = 0; i + 3 < s.poles.length; i += 3) {
        const [a, b, cc, d] = s.poles.slice(i, i + 4) as [P2, P2, P2, P2];
        for (let j = 0; j < perArc; j++) {
          const t = j / perArc, u = 1 - t;
          pts.push({
            x: u * u * u * a.x + 3 * u * u * t * b.x + 3 * u * t * t * cc.x + t * t * t * d.x,
            y: u * u * u * a.y + 3 * u * u * t * b.y + 3 * u * t * t * cc.y + t * t * t * d.y,
          });
        }
      }
    } else {
      const a = Math.hypot(s.major.x, s.major.y), rot = Math.atan2(s.major.y, s.major.x);
      const from = s.from ?? 0, sweep = s.sweep ?? 2 * Math.PI;
      for (let i = 0; i < 4 * perArc; i++) {
        const t = from + (sweep * i) / (4 * perArc);
        const x = a * Math.cos(t), y = s.minor * Math.sin(t);
        pts.push({ x: s.center.x + x * Math.cos(rot) - y * Math.sin(rot), y: s.center.y + x * Math.sin(rot) + y * Math.cos(rot) });
      }
    }
  }
  return pts;
}

function circumcentre(a: P2, b: P2, c: P2): P2 {
  const d = 2 * (a.x * (b.y - c.y) + b.x * (c.y - a.y) + c.x * (a.y - b.y));
  const a2 = a.x * a.x + a.y * a.y, b2 = b.x * b.x + b.y * b.y, c2 = c.x * c.x + c.y * c.y;
  return { x: (a2 * (b.y - c.y) + b2 * (c.y - a.y) + c2 * (a.y - b.y)) / d, y: (a2 * (c.x - b.x) + b2 * (a.x - c.x) + c2 * (b.x - a.x)) / d };
}

function centroid(loop: Segment[]): P2 {
  const pts = sampleLoop(loop);
  let A = 0, cx = 0, cy = 0;
  for (let i = 0; i < pts.length; i++) {
    const p = pts[i]!, q = pts[(i + 1) % pts.length]!;
    const w = p.x * q.y - q.x * p.y;
    A += w;
    cx += (p.x + q.x) * w;
    cy += (p.y + q.y) * w;
  }
  return { x: cx / (3 * A), y: cy / (3 * A) };
}

function insidePoly(pts: P2[], q: P2): boolean {
  let inside = false;
  for (let i = 0, j = pts.length - 1; i < pts.length; j = i++) {
    const a = pts[i]!, b = pts[j]!;
    if ((a.y > q.y) !== (b.y > q.y) && q.x < ((b.x - a.x) * (q.y - a.y)) / (b.y - a.y) + a.x) inside = !inside;
  }
  return inside;
}

/** Depth of each loop (how many loops contain it) and its direct parent. */
export function nesting(loops: Segment[][]): { depth: number[]; parent: number[] } {
  const samples = loops.map((l) => sampleLoop(l));
  const depth = loops.map(() => 0);
  const parent = loops.map(() => -1);
  const containers: number[][] = loops.map(() => []);
  for (let i = 0; i < loops.length; i++) {
    for (let j = 0; j < loops.length; j++) {
      if (i !== j && insidePoly(samples[j]!, samples[i]![0]!)) containers[i]!.push(j);
    }
    depth[i] = containers[i]!.length;
  }
  for (let i = 0; i < loops.length; i++) {
    for (const j of containers[i]!) if (depth[j] === depth[i]! - 1) parent[i] = j;
  }
  return { depth, parent };
}
