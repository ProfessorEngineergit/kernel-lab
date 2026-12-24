/**
 * One checker for every kernel. A result arrives as OCCT BREP text; it is read into OCCT (the
 * wasm build) only to measure it: solids, B-rep validity (BRepCheck), exact volume and area
 * (GProp; for 1e-9 volume checks a tight native integration, see tightVolumes), and a fine tessellation that is checked without OCCT: closed, manifold, oriented,
 * no self-intersections, genus, mesh volume close to the B-rep volume.
 */
import { OcctKernel } from 'occt-wasm';
import type { Case } from './program.ts';
import type { RunOutcome } from './driver.ts';
import { analyseMesh, type MeshReport } from './mesh.ts';
import { spawnSync } from 'node:child_process';
import { existsSync, mkdirSync, readFileSync, renameSync, writeFileSync, rmSync } from 'node:fs';
import { resolve } from 'node:path';

const CORPUS = resolve(import.meta.dirname, '../../corpus');
const TIGHTVOL = resolve(import.meta.dirname, '../tools/tightvol');
const MESHRETRY = resolve(import.meta.dirname, '../tools/meshretry');
const TIGHT_CACHE = resolve(import.meta.dirname, '../results/tight-refs.json');

/**
 * Volumes with a tight integration (native OCCT, BRepGProp at 1e-12), for the volume checks
 * that ask for 1e-9: OCCT's default integration differs by up to ~1e-6 between OCCT versions
 * and between two representations of the same part (results.md 2026-12-11), so at 1e-9 it
 * measures integration noise rather than the result. Both sides of such a check use this: the
 * reference is the tight volume of OCCT's own import of the case's STEP file, the measured
 * value the tight volume of the result, the same for every driver.
 */
function tightVolumes(paths: string[]): number[] {
  if (!existsSync(TIGHTVOL)) throw new Error('bench/tools/tightvol missing: run bench/tools/build.sh');
  const r = spawnSync(TIGHTVOL, paths, { encoding: 'utf8', timeout: 600000 });
  const vs = r.stdout.trim().split('\n').map((l) => Number(l.split(' ')[0]));
  if (vs.length !== paths.length) throw new Error(`tightvol: ${r.stderr}`);
  return vs;
}
let tightRefs: Record<string, number> | undefined;
function tightRef(file: string): number {
  tightRefs ??= existsSync(TIGHT_CACHE) ? JSON.parse(readFileSync(TIGHT_CACHE, 'utf8')) : {};
  if (tightRefs![file] === undefined) {
    tightRefs![file] = tightVolumes([resolve(CORPUS, file)])[0]!;
    // Several runs share the file: what they added since it was read is kept.
    const now = existsSync(TIGHT_CACHE) ? JSON.parse(readFileSync(TIGHT_CACHE, 'utf8')) : {};
    tightRefs = { ...now, ...tightRefs };
    const tmp = `${TIGHT_CACHE}.${process.pid}`;
    writeFileSync(tmp, JSON.stringify(tightRefs, null, 1) + '\n');
    renameSync(tmp, TIGHT_CACHE);
  }
  return tightRefs![file]!;
}
function tightOfBrep(brep: string): number {
  mkdirSync('/dev/shm/bench-tight', { recursive: true });
  const p = `/dev/shm/bench-tight/${process.pid}.brep`;
  writeFileSync(p, brep);
  try {
    return tightVolumes([p])[0]!;
  } finally {
    rmSync(p, { force: true });
  }
}

const EDGEVOL = resolve(import.meta.dirname, '../tools/edgevol');
const EDGE_REFS = resolve(import.meta.dirname, '../results/edge-refs.json');
let edgeRefs: Record<string, [number | null, number, number]> | undefined;

/**
 * The second look at a volume that missed. OCCT integrates along parameter curves, which in unclean files
 * lie up to a hundredth off the edges, and its integration errs by up to 1 % on some faces (results.md
 * 2026-12-23): then the reference itself is wrong. tools/edgevol measures the solid its 3D edges bound,
 * for the file and for the result alike. Says how far the result is from the file by that measure,
 * less how far it should be by OCCT's; undefined where the measure is not sure to within tol.
 */
function missByEdges(file: string, brep: string, want: number, tol: number): number | undefined {
  edgeRefs ??= existsSync(EDGE_REFS) ? JSON.parse(readFileSync(EDGE_REFS, 'utf8')) : {};
  const ref = edgeRefs![file];
  if (!ref || ref[0] === null || !existsSync(EDGEVOL) || !(ref[1] < 0.1 * tol)) return undefined;
  mkdirSync('/dev/shm/bench-tight', { recursive: true });
  const p = `/dev/shm/bench-tight/${process.pid}.ev.brep`;
  writeFileSync(p, brep);
  try {
    const [v, err, , lost] = (spawnSync(EDGEVOL, [p], { encoding: 'utf8', timeout: 300000 }).stdout ?? '').trim().split(' ').map(Number);
    return v !== undefined && err! < 0.1 * tol && lost === 0 ? v - ref[0] - (want - ref[2]) : undefined;
  } finally {
    rmSync(p, { force: true });
  }
}

const REFSPREAD = resolve(import.meta.dirname, '../tools/refspread');
const spreads = new Map<string, [number, number]>();
function spread(path: string): [number, number] | undefined {
  const [, lo, hi] = (spawnSync(REFSPREAD, [path], { encoding: 'utf8', timeout: 120000 }).stdout ?? '').trim().split(' ').map(Number);
  return Number.isFinite(lo) && Number.isFinite(hi) ? [lo!, hi!] : undefined;
}

/**
 * Whether the reference is no definite number. The volume integral of a closed solid is the same about every
 * point. In unclean files the faces do not meet at their edges, and in OCCT's reading the volume then depends on
 * the point by far more than the tolerance (dev4 88: 0.33, asked for 0.013). A failed result is marked, and still
 * counted as failed, if it closes itself (its own volume depends on the point by no more than the tolerance) and
 * its volume is one of those that the file has about the points of its box. The same for every driver.
 */
function closesWithin(file: string, brep: string, want: [number, number], from: number, tol: number): boolean {
  if (!existsSync(REFSPREAD)) return false;
  let ref = spreads.get(file);
  if (!ref) {
    ref = spread(resolve(CORPUS, file));
    if (!ref) return false;
    spreads.set(file, ref);
  }
  if (!(ref[1] - ref[0] > 2 * tol)) return false;
  mkdirSync('/dev/shm/bench-tight', { recursive: true });
  const p = `/dev/shm/bench-tight/${process.pid}.rs.brep`;
  writeFileSync(p, brep);
  try {
    const own = spread(p);
    return own !== undefined && own[1] - own[0] <= tol && own[0] >= want[0] + ref[0] - from && own[1] <= want[1] + ref[1] - from;
  } finally {
    rmSync(p, { force: true });
  }
}

/** How much larger the file's volume is by the tight integration than by the default one. */
function tightShift(file: string): number | undefined {
  edgeRefs ??= existsSync(EDGE_REFS) ? JSON.parse(readFileSync(EDGE_REFS, 'utf8')) : {};
  const ref = edgeRefs![file];
  return ref ? tightRef(file) - ref[2] : undefined;
}

/** Native BRepMesh with wire-start rotation for skipped faces (tools/meshretry.cpp). */
function meshRetry(brep: string, defl: number, quick = false): MeshReport | undefined {
  if (!existsSync(MESHRETRY)) throw new Error('bench/tools/meshretry missing: run bench/tools/build.sh');
  mkdirSync('/dev/shm/bench-tight', { recursive: true });
  const p = `/dev/shm/bench-tight/${process.pid}.mr.brep`, o = `/dev/shm/bench-tight/${process.pid}.mr.bin`;
  writeFileSync(p, brep);
  try {
    const r = spawnSync(MESHRETRY, [p, String(defl), o], { encoding: 'utf8', timeout: quick ? 60000 : 600000 });
    if (r.status !== 0) return undefined;
    const b = readFileSync(o);
    const nv = b.readUInt32LE(0);
    const positions = new Float64Array(b.buffer.slice(b.byteOffset + 4, b.byteOffset + 4 + nv * 24));
    const nt = b.readUInt32LE(4 + nv * 24);
    const off = 8 + nv * 24;
    const indices = new Uint32Array(b.buffer.slice(b.byteOffset + off, b.byteOffset + off + nt * 12));
    if (quick) {
      const r = analyseMesh({ positions, indices }, false);
      if (!r.closed || !r.manifold || !r.oriented) return undefined;
    }
    return analyseMesh({ positions, indices }, true);
  } finally {
    rmSync(p, { force: true });
    rmSync(o, { force: true });
  }
}

export interface Verdict {
  pass: boolean;
  /** Not counted either way: the driver does not offer the operation. */
  unsupported?: boolean;
  reasons: string[];
  solids?: number;
  valid?: boolean;
  volume?: number;
  /** Failed on a volume that the file itself does not settle: see closesWithin. No influence on `pass`. */
  openReference?: boolean;
  /** Tight integration, where the default one missed the expected volume. */
  volumeTight?: number;
  area?: number;
  faces?: number;
  mesh?: Omit<MeshReport, 'triangles' | 'vertices'> & { triangles: number };
}

type H = number & { __brand: 'ShapeHandle' };

export class Checker {
  k!: OcctKernel;
  async init(): Promise<void> {
    this.k = await OcctKernel.init();
  }

  check(c: Case, out: RunOutcome): Verdict {
    const e = c.expect;
    if (out.status === 'unsupported') return { pass: false, unsupported: true, reasons: [out.error ?? 'unsupported'] };
    if (e.fails) {
      return out.status === 'error'
        ? { pass: true, reasons: [] }
        : { pass: false, reasons: [out.status === 'ok' ? 'returned a shape for an impossible request' : out.status] };
    }
    if (out.status !== 'ok' || !out.brep) return { pass: false, reasons: [`${out.status}: ${out.error ?? ''}`] };
    const k = this.k;
    const mark = k.checkpoint();
    const reasons: string[] = [];
    const v: Verdict = { pass: false, reasons };
    try {
      const shape = k.fromBREP(out.brep) as H;
      const solids = k.getSubShapes(shape, 'solid') as H[];
      v.solids = solids.length;
      if (e.solidsAtLeast !== undefined) {
        if (solids.length < e.solidsAtLeast) reasons.push(`solids ${solids.length} < ${e.solidsAtLeast}`);
      } else {
        const wantSolids = e.solids ?? 1;
        if (solids.length !== wantSolids) reasons.push(`solids ${solids.length} != ${wantSolids}`);
      }
      // Shells or faces outside any solid are not a valid solid result.
      const inSolids = new Set(solids.flatMap((s) => k.subShapeHashes(s, 'face', 2147483647)));
      const loose = k.subShapeHashes(shape, 'face', 2147483647).filter((h) => !inSolids.has(h)).length;
      if (loose > 0) reasons.push(`${loose} faces outside solids`);
      v.valid = k.isValid(shape);
      if (!v.valid) reasons.push('BRepCheck: invalid');
      v.volume = solids.reduce((s, h) => s + k.getVolume(h), 0);
      v.area = k.getSurfaceArea(shape);
      // Faces per solid, summed: a face two solids share (a split) counts for each.
      v.faces = solids.reduce((n, s) => n + k.getSubShapes(s, 'face').length, 0);
      for (const s of solids) if (!(k.getVolume(s) > 0)) reasons.push('a solid with non-positive volume');
      const first = c.steps[0];
      if (e.volume !== undefined && (e.volumeTol ?? 1e-6) <= 1e-9 && first?.op === 'import') {
        // Strict check: tight integration on both sides (see tightVolumes).
        const ref = tightRef(first.file);
        const got = tightOfBrep(out.brep);
        // Two representations whose geometry agrees within OCCT's confusion distance (1e-7, the
        // default vertex tolerance) may differ in volume by up to area x 1e-7 with neither
        // wrong; a strict check cannot ask for less (results.md 2026-12-11).
        const tol = Math.max(e.volumeTol! * Math.abs(ref), 1e-7 * v.area);
        const off = Math.abs(got - ref) <= tol ? 0 : missByEdges(first.file, out.brep, e.volume, tol);
        if (off === undefined || !(Math.abs(off) <= tol)) {
          v.openReference = closesWithin(first.file, out.brep, [ref - tol, ref + tol], ref, tol);
          reasons.push(`tight volume ${got} != ${ref} (tolerance ${tol.toExponential(2)})`);
        }
      } else if (e.volume !== undefined) {
        const want = e.volume, tol = (e.volumeTol ?? 1e-6) * Math.abs(want);
        const fits = (x: number) => Math.abs(x - want) <= tol;
        if (!fits(v.volume) && !fits((v.volumeTight = tightOfBrep(out.brep)))) {
          // Only where the part itself is what is expected: other references do not come from the file's volume.
          const whole = first?.op === 'import' && (c.category === 'step' || c.category === 'split');
          const off = whole ? missByEdges(first.file, out.brep, want, tol) : undefined;
          if (off === undefined || !(Math.abs(off) <= tol)) {
            v.openReference = whole && closesWithin(first.file, out.brep, [want - tol, want + tol], tightRef(first.file), tol);
            reasons.push(`volume ${v.volume} (tight ${v.volumeTight}) != ${want}`);
          }
        }
      }
      // The default integration can be off by up to 1 % on a trimmed face with holes, depending on
      // where the surface's seam lies (results.md 2026-12-22). A volume that misses is confirmed
      // with the tight integration of the same result: same reference, same tolerance, every driver.
      if (e.volumeRange) {
        const [lo, hi] = e.volumeRange;
        const fits = (x: number) => x >= lo && x <= hi;
        if (!fits(v.volume) && !fits((v.volumeTight ??= tightOfBrep(out.brep)))) {
          const tol = (hi - lo) / 2;
          // The range lies around the file's volume by the default integration; the tight volume is
          // compared with one around the file's tight volume (dev2 703: they differ by 7e-5 of 0.017 taken).
          const by = first?.op === 'import' && c.category !== 'shell' ? tightShift(first.file) : undefined;
          const near = by !== undefined && fits(v.volumeTight! - by);
          const off = !near && first?.op === 'import' && c.category !== 'shell' ? missByEdges(first.file, out.brep, (lo + hi) / 2, tol) : undefined;
          if (!near && (off === undefined || !(Math.abs(off) <= tol))) {
            v.openReference = first?.op === 'import' && c.category !== 'shell' && closesWithin(first.file, out.brep, [lo, hi], tightRef(first.file), tol);
            reasons.push(`volume ${v.volume} (tight ${v.volumeTight}) outside [${lo}, ${hi}]`);
          }
        }
      }
      if (e.area !== undefined) {
        const tol = (e.areaTol ?? 1e-6) * Math.abs(e.area);
        if (!(Math.abs(v.area - e.area) <= tol)) reasons.push(`area ${v.area} != ${e.area}`);
      }
      if (e.faces !== undefined && v.faces !== e.faces) reasons.push(`faces ${v.faces} != ${e.faces}`);
      // Mesh checks, independent of OCCT's own notion of validity.
      const bb = k.getBoundingBox(shape);
      const diag = Math.hypot(bb.xmax - bb.xmin, bb.ymax - bb.ymin, bb.zmax - bb.zmin);
      const defl = Math.max(1e-4, 5e-4 * diag);
      // Each solid on its own: solids of one result may share faces, edges or points.
      const reps = solids.map((s) => {
        let r = this.meshReport(s, defl);
        if (!r.closed) {
          // BRepMesh can skip a valid face depending only on which edge its wire starts at
          // (results.md 2026-12-11). Confirm with native BRepMesh, which re-meshes such faces with
          // the wire's edge order rotated (the same face); a face it still skips keeps it open.
          const again = meshRetry(k.toBREP(s), defl);
          if (again && again.closed) r = again;
        }
        if (!r.closed || !r.manifold || !r.oriented || r.selfIntersections > 0) {
          // Two faces meeting at a wedge thinner than the deflection get coinciding or crossing
          // triangles (results.md, 2026-12-12 and 2026-12-22: wedges of 1 to 3 degrees). A solid that
          // really is open, non-manifold, misoriented or crosses itself is so at any deflection (dev2/3102
          // cut-12-holes: open at 0.04 only, closed at 0.005 to 0.03 and at 0.06):
          // confirm at finer ones before calling it wrong. Same for every driver.
          for (const by of [8, 32, 100]) {
            // (Native BRepMesh: minutes less than in WebAssembly on faces with long boundaries. A mesh
            // that takes it more than a minute confirms nothing: the complaint stands.)
            const fine = meshRetry(k.toBREP(s), defl / by, true);
            if (fine && fine.triangles > 4e6) break;
            if (fine && fine.closed && fine.manifold && fine.oriented && fine.selfIntersections === 0) {
              r = fine;
              break;
            }
          }
        }
        return r;
      });
      const rep = reps.reduce((a, r) => ({
        triangles: a.triangles + r.triangles, vertices: a.vertices + r.vertices, degenerate: a.degenerate + r.degenerate,
        closed: a.closed && r.closed, manifold: a.manifold && r.manifold, oriented: a.oriented && r.oriented,
        components: a.components + r.components, genus: a.genus + r.genus, volume: a.volume + r.volume,
        selfIntersections: a.selfIntersections + r.selfIntersections,
      }), { triangles: 0, vertices: 0, degenerate: 0, closed: true, manifold: true, oriented: true, components: 0, genus: 0, volume: 0, selfIntersections: 0 });
      v.mesh = rep;
      if (!rep.closed) reasons.push('mesh not closed');
      if (!rep.manifold) reasons.push('mesh not manifold');
      if (!rep.oriented) reasons.push('mesh not consistently oriented');
      if (rep.selfIntersections > 0) reasons.push(`self-intersections: ${rep.selfIntersections}`);
      if (e.genus !== undefined && rep.genus !== e.genus) reasons.push(`genus ${rep.genus} != ${e.genus}`);
      const meshTol = 2 * defl * v.area + 1e-9 * Math.abs(v.volume);
      // OCCT's default integration can miss by a percent (dev4 2341: 5533.5 for 5472.66): a volume that
      // does not agree is measured again, tightly, to the same tolerance, whatever the driver.
      const near = (x: number, tol: number) => Math.abs(x - v.volume) <= tol || Math.abs(x - (v.volumeTight ??= tightOfBrep(out.brep))) <= tol;
      if (!near(rep.volume, meshTol)) reasons.push(`mesh volume ${rep.volume} far from B-rep volume ${v.volume} (tight ${v.volumeTight})`);
      // The kernel's own display mesh, for the tessellate operation.
      if (out.mesh) {
        const own = analyseMesh(out.mesh, true);
        if (!own.closed) reasons.push('display mesh not closed');
        if (!own.manifold) reasons.push('display mesh not manifold');
        if (!own.oriented) reasons.push('display mesh not oriented');
        if (own.selfIntersections > 0) reasons.push(`display mesh self-intersections: ${own.selfIntersections}`);
        const step = c.steps[c.timed as number];
        const d = step && step.op === 'tessellate' ? step.linearDeflection : defl;
        if (!near(own.volume, 2 * d * v.area + 1e-9 * Math.abs(v.volume))) {
          reasons.push(`display mesh volume ${own.volume} far from ${v.volume} (tight ${v.volumeTight})`);
        }
      }
    } catch (err) {
      reasons.push(`checker: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      k.releaseSince(mark);
    }
    v.pass = reasons.length === 0;
    return v;
  }

  meshReport(shape: H, defl: number): MeshReport {
    // A copy carries no triangulation, so the mesh is always the checker's own, never one that
    // came with the BREP text.
    const m = this.k.tessellate(this.k.copy(shape), { linearDeflection: defl, angularDeflection: 0.2 });
    return analyseMesh({ positions: m.positions, indices: m.indices }, true);
  }
}
