/**
 * Kernel-independent checks on a triangle mesh of a result: closed, manifold, consistently
 * oriented, free of self-intersections; its genus and enclosed volume. Also a ray-casting volume
 * estimate for boolean combinations of input meshes (reference values for corpus booleans).
 */

export interface MeshInput {
  positions: Float32Array | Float64Array;
  indices: Uint32Array;
}

export interface MeshReport {
  triangles: number;
  vertices: number;
  degenerate: number;
  /** Every edge has a partner running the other way. */
  closed: boolean;
  /** No edge is used by more than two triangles. */
  manifold: boolean;
  /** No directed edge is used twice. */
  oriented: boolean;
  components: number;
  /** Sum of (2 - chi) / 2 over components. */
  genus: number;
  volume: number;
  selfIntersections: number;
}

/** Welds vertices with identical coordinates. Returns welded triangle indices. */
function weld(m: MeshInput): { tris: Uint32Array; count: number } {
  const map = new Map<string, number>();
  const remap = new Uint32Array(m.positions.length / 3);
  const pos = m.positions;
  for (let i = 0; i < remap.length; i++) {
    const key = `${pos[3 * i]},${pos[3 * i + 1]},${pos[3 * i + 2]}`;
    let id = map.get(key);
    if (id === undefined) {
      id = map.size;
      map.set(key, id);
    }
    remap[i] = id;
  }
  const tris = new Uint32Array(m.indices.length);
  for (let i = 0; i < tris.length; i++) tris[i] = remap[m.indices[i]!]!;
  return { tris, count: map.size };
}

export function analyseMesh(m: MeshInput, selfIntersect = true): MeshReport {
  const { tris, count } = weld(m);
  const nt = tris.length / 3;
  const directed = new Map<number, number>();
  let degenerate = 0;
  const live: number[] = [];
  for (let t = 0; t < nt; t++) {
    const a = tris[3 * t]!, b = tris[3 * t + 1]!, c = tris[3 * t + 2]!;
    if (a === b || b === c || a === c) {
      degenerate++;
      continue;
    }
    live.push(t);
    for (const [u, w] of [[a, b], [b, c], [c, a]] as const) {
      const k = u * count + w;
      directed.set(k, (directed.get(k) ?? 0) + 1);
    }
  }
  let closed = true, manifold = true, oriented = true;
  for (const [k, n] of directed) {
    const u = Math.floor(k / count), w = k - u * count;
    const back = directed.get(w * count + u) ?? 0;
    if (n > 1) oriented = false;
    if (back === 0) closed = false;
    if (n + back > 2) manifold = false;
  }
  // Components over triangles sharing vertices; Euler characteristic per component.
  const parent = new Int32Array(count).map((_, i) => i);
  const find = (x: number): number => {
    while (parent[x] !== x) x = parent[x] = parent[parent[x]!]!;
    return x;
  };
  for (const t of live) {
    const a = find(tris[3 * t]!), b = find(tris[3 * t + 1]!), c = find(tris[3 * t + 2]!);
    parent[b] = a;
    parent[find(c)] = a;
  }
  const comp = new Map<number, { v: Set<number>; e: Set<number>; f: number }>();
  for (const t of live) {
    const r = find(tris[3 * t]!);
    let s = comp.get(r);
    if (!s) comp.set(r, (s = { v: new Set(), e: new Set(), f: 0 }));
    s.f++;
    for (let i = 0; i < 3; i++) {
      const u = tris[3 * t + i]!, w = tris[3 * t + ((i + 1) % 3)]!;
      s.v.add(u);
      s.e.add(Math.min(u, w) * count + Math.max(u, w));
    }
  }
  let genus = 0;
  for (const s of comp.values()) genus += (2 - (s.v.size - s.e.size + s.f)) / 2;
  // Volume about the centroid of the vertices, in double precision.
  const P = m.positions;
  let cx = 0, cy = 0, cz = 0;
  const nv = P.length / 3;
  for (let i = 0; i < nv; i++) {
    cx += P[3 * i]!;
    cy += P[3 * i + 1]!;
    cz += P[3 * i + 2]!;
  }
  cx /= nv || 1;
  cy /= nv || 1;
  cz /= nv || 1;
  let vol = 0;
  const I = m.indices;
  for (const t of live) {
    const a = I[3 * t]!, b = I[3 * t + 1]!, c = I[3 * t + 2]!;
    const ax = P[3 * a]! - cx, ay = P[3 * a + 1]! - cy, az = P[3 * a + 2]! - cz;
    const bx = P[3 * b]! - cx, by = P[3 * b + 1]! - cy, bz = P[3 * b + 2]! - cz;
    const qx = P[3 * c]! - cx, qy = P[3 * c + 1]! - cy, qz = P[3 * c + 2]! - cz;
    vol += ax * (by * qz - bz * qy) - ay * (bx * qz - bz * qx) + az * (bx * qy - by * qx);
  }
  const selfIntersections = selfIntersect ? countSelfIntersections(m, tris, live) : -1;
  return {
    triangles: nt, vertices: count, degenerate, closed, manifold, oriented,
    components: comp.size, genus, volume: vol / 6, selfIntersections,
  };
}

// ------------------------------------------------------------------ self-intersections

interface Node {
  min: Float64Array;
  max: Float64Array;
  left: number;
  right: number;
  start: number;
  end: number;
}

function buildBvh(boxes: Float64Array, ids: Int32Array): Node[] {
  const nodes: Node[] = [];
  const build = (start: number, end: number): number => {
    const min = new Float64Array([Infinity, Infinity, Infinity]);
    const max = new Float64Array([-Infinity, -Infinity, -Infinity]);
    for (let i = start; i < end; i++) {
      const t = ids[i]!;
      for (let k = 0; k < 3; k++) {
        min[k] = Math.min(min[k]!, boxes[6 * t + k]!);
        max[k] = Math.max(max[k]!, boxes[6 * t + 3 + k]!);
      }
    }
    const id = nodes.length;
    nodes.push({ min, max, left: -1, right: -1, start, end });
    if (end - start <= 8) return id;
    let axis = 0;
    for (let k = 1; k < 3; k++) if (max[k]! - min[k]! > max[axis]! - min[axis]!) axis = k;
    const sub = Array.from(ids.subarray(start, end));
    sub.sort((a, b) => boxes[6 * a + axis]! + boxes[6 * a + 3 + axis]! - boxes[6 * b + axis]! - boxes[6 * b + 3 + axis]!);
    ids.set(sub, start);
    const mid = (start + end) >> 1;
    const l = build(start, mid);
    const r = build(mid, end);
    nodes[id]!.left = l;
    nodes[id]!.right = r;
    return id;
  };
  if (ids.length) build(0, ids.length);
  return nodes;
}

function countSelfIntersections(m: MeshInput, tris: Uint32Array, live: number[]): number {
  const P = m.positions, I = m.indices;
  const n = live.length;
  if (!n) return 0;
  const boxes = new Float64Array(6 * n);
  let diag = 0;
  {
    const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
    for (let i = 0; i < n; i++) {
      const t = live[i]!;
      for (let k = 0; k < 3; k++) {
        let a = Infinity, b = -Infinity;
        for (let j = 0; j < 3; j++) {
          const x = P[3 * I[3 * t + j]! + k]!;
          a = Math.min(a, x);
          b = Math.max(b, x);
        }
        boxes[6 * i + k] = a;
        boxes[6 * i + 3 + k] = b;
        lo[k] = Math.min(lo[k]!, a);
        hi[k] = Math.max(hi[k]!, b);
      }
    }
    diag = Math.hypot(hi[0]! - lo[0]!, hi[1]! - lo[1]!, hi[2]! - lo[2]!);
  }
  const eps = 1e-9 * diag;
  const ids = new Int32Array(n).map((_, i) => i);
  const nodes = buildBvh(boxes, ids);
  let hits = 0;
  const stack: number[] = [];
  for (let i = 0; i < n; i++) {
    stack.length = 0;
    stack.push(0);
    while (stack.length) {
      const nd = nodes[stack.pop()!]!;
      let overlap = true;
      for (let k = 0; k < 3; k++) {
        if (nd.min[k]! > boxes[6 * i + 3 + k]! + eps || nd.max[k]! < boxes[6 * i + k]! - eps) overlap = false;
      }
      if (!overlap) continue;
      if (nd.left >= 0) {
        stack.push(nd.left, nd.right);
        continue;
      }
      for (let q = nd.start; q < nd.end; q++) {
        const j = ids[q]!;
        if (j <= i) continue;
        const ti = live[i]!, tj = live[j]!;
        // Skip neighbours (sharing a welded vertex).
        let shared = false;
        for (let a = 0; a < 3 && !shared; a++) {
          for (let b = 0; b < 3; b++) if (tris[3 * ti + a] === tris[3 * tj + b]) shared = true;
        }
        if (shared) continue;
        let boxHit = true;
        for (let k = 0; k < 3; k++) {
          if (boxes[6 * j + k]! > boxes[6 * i + 3 + k]! + eps || boxes[6 * j + 3 + k]! < boxes[6 * i + k]! - eps) boxHit = false;
        }
        if (boxHit && trianglesCross(P, I, ti, tj, eps)) hits++;
      }
    }
  }
  return hits;
}

/** True when two triangles cross properly (not merely touch within eps, not coplanar). */
function trianglesCross(P: Float32Array | Float64Array, I: Uint32Array, s: number, t: number, eps: number): boolean {
  const pt = (tri: number, k: number): [number, number, number] => {
    const i = I[3 * tri + k]!;
    return [P[3 * i]!, P[3 * i + 1]!, P[3 * i + 2]!];
  };
  const A = [pt(s, 0), pt(s, 1), pt(s, 2)];
  const B = [pt(t, 0), pt(t, 1), pt(t, 2)];
  const sub = (a: number[], b: number[]) => [a[0]! - b[0]!, a[1]! - b[1]!, a[2]! - b[2]!];
  const cross = (a: number[], b: number[]) => [a[1]! * b[2]! - a[2]! * b[1]!, a[2]! * b[0]! - a[0]! * b[2]!, a[0]! * b[1]! - a[1]! * b[0]!];
  const dot = (a: number[], b: number[]) => a[0]! * b[0]! + a[1]! * b[1]! + a[2]! * b[2]!;
  const nA = cross(sub(A[1]!, A[0]!), sub(A[2]!, A[0]!));
  const nB = cross(sub(B[1]!, B[0]!), sub(B[2]!, B[0]!));
  const la = Math.hypot(...nA), lb = Math.hypot(...nB);
  if (la === 0 || lb === 0) return false;
  const dB = B.map((q) => dot(nA, sub(q, A[0]!)) / la);
  const dA = A.map((q) => dot(nB, sub(q, B[0]!)) / lb);
  const side = (d: number[]) => {
    const pos = d.some((x) => x > eps), neg = d.some((x) => x < -eps);
    return pos && neg;
  };
  if (!side(dB) || !side(dA)) return false;
  const L = cross(nA, nB);
  const interval = (T: number[][], d: number[]): [number, number] => {
    const proj = T.map((q) => dot(L, q));
    const ts: number[] = [];
    for (let i = 0; i < 3; i++) {
      const j = (i + 1) % 3;
      if ((d[i]! > 0) !== (d[j]! > 0)) {
        const f = d[i]! / (d[i]! - d[j]!);
        ts.push(proj[i]! + f * (proj[j]! - proj[i]!));
      }
    }
    return [Math.min(...ts), Math.max(...ts)];
  };
  const [a0, a1] = interval(A, dA);
  const [b0, b1] = interval(B, dB);
  const ll = Math.hypot(...L);
  const margin = eps * ll;
  return Math.min(a1, b1) - Math.max(a0, b0) > margin;
}

// ------------------------------------------------------------------ ray-cast volume

export type Combine = (inside: boolean[]) => boolean;

/**
 * Volume of a boolean combination of closed meshes, by casting a jittered grid of rays along each
 * axis (n x n per axis) and integrating the inside length along every ray. Returns the mean over
 * the three axes and the spread between them as an error estimate.
 */
export function raycastVolume(meshes: MeshInput[], combine: Combine, n = 384, seed = 1): { volume: number; spread: number } {
  const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
  for (const m of meshes) {
    for (let i = 0; i < m.positions.length; i += 3) {
      for (let k = 0; k < 3; k++) {
        lo[k] = Math.min(lo[k]!, m.positions[i + k]!);
        hi[k] = Math.max(hi[k]!, m.positions[i + k]!);
      }
    }
  }
  let rng = seed >>> 0 || 1;
  const rand = () => {
    rng ^= rng << 13; rng >>>= 0;
    rng ^= rng >>> 17;
    rng ^= rng << 5; rng >>>= 0;
    return rng / 4294967296;
  };
  const results: number[] = [];
  for (let axis = 0; axis < 3; axis++) {
    const u = (axis + 1) % 3, w = (axis + 2) % 3;
    const u0 = lo[u]!, w0 = lo[w]!;
    const du = (hi[u]! - u0) / n || 1, dw = (hi[w]! - w0) / n || 1;
    // Bucket triangles by the cells they meet: per row of cells (a strip in u), the triangle's
    // w-range within that strip. (Not its whole 2D box: long thin triangles would fill rows of
    // cells they never touch.) Compressed rows: cell c holds ids[start[c] .. start[c+1]].
    const tri: { m: number; a: number[]; b: number[]; c: number[] }[] = [];
    meshes.forEach((m, mi) => {
      const P = m.positions, I = m.indices;
      for (let t = 0; t < I.length; t += 3) {
        const q = [0, 1, 2].map((j) => [P[3 * I[t + j]!]!, P[3 * I[t + j]! + 1]!, P[3 * I[t + j]! + 2]!]);
        tri.push({ m: mi, a: q[0]!, b: q[1]!, c: q[2]! });
      }
    });
    const cells = (t: { a: number[]; b: number[]; c: number[] }, f: (cell: number) => void) => {
      const q = [t.a, t.b, t.c];
      const iu0 = Math.max(0, Math.floor((Math.min(q[0]![u]!, q[1]![u]!, q[2]![u]!) - u0) / du));
      const iu1 = Math.min(n - 1, Math.floor((Math.max(q[0]![u]!, q[1]![u]!, q[2]![u]!) - u0) / du));
      const iwLo = Math.max(0, Math.floor((Math.min(q[0]![w]!, q[1]![w]!, q[2]![w]!) - w0) / dw));
      const iwHi = Math.min(n - 1, Math.floor((Math.max(q[0]![w]!, q[1]![w]!, q[2]![w]!) - w0) / dw));
      for (let i = iu0; i <= iu1; i++) {
        // w-range of the triangle clipped to the strip [ua, ub] (padded by a sliver of a cell).
        const ua = u0 + (i - 1e-6) * du, ub = u0 + (i + 1 + 1e-6) * du;
        let wl = Infinity, wh = -Infinity;
        for (let k = 0; k < 3; k++) {
          const p = q[k]!, r = q[(k + 1) % 3]!;
          if (p[u]! >= ua && p[u]! <= ub) { wl = Math.min(wl, p[w]!); wh = Math.max(wh, p[w]!); }
          for (const x of [ua, ub]) {
            if ((p[u]! - x) * (r[u]! - x) < 0) {
              const y = p[w]! + ((x - p[u]!) / (r[u]! - p[u]!)) * (r[w]! - p[w]!);
              wl = Math.min(wl, y); wh = Math.max(wh, y);
            }
          }
        }
        if (!(wl <= wh)) continue;
        const iw0 = Math.max(iwLo, Math.floor((wl - w0) / dw - 1e-6));
        const iw1 = Math.min(iwHi, Math.floor((wh - w0) / dw + 1e-6));
        for (let j = iw0; j <= iw1; j++) f(i * n + j);
      }
    };
    const start = new Uint32Array(n * n + 1);
    for (const t of tri) cells(t, (c) => { start[c + 1]!++; });
    for (let c = 0; c < n * n; c++) start[c + 1]! += start[c]!;
    const ids = new Uint32Array(start[n * n]!);
    const fill = start.slice(0, n * n);
    tri.forEach((t, id) => cells(t, (c) => { ids[fill[c]!++] = id; }));
    let total = 0;
    const events: { z: number; m: number; s: number }[] = [];
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < n; j++) {
        const pu = u0 + (i + rand()) * du, pw = w0 + (j + rand()) * dw;
        events.length = 0;
        for (let q = start[i * n + j]!; q < start[i * n + j + 1]!; q++) {
          const { a, b, c, m } = tri[ids[q]!]!;
          const d = (b[u]! - a[u]!) * (c[w]! - a[w]!) - (c[u]! - a[u]!) * (b[w]! - a[w]!);
          if (d === 0) continue;
          const l1 = ((b[u]! - pu) * (c[w]! - pw) - (c[u]! - pu) * (b[w]! - pw)) / d;
          const l2 = ((c[u]! - pu) * (a[w]! - pw) - (a[u]! - pu) * (c[w]! - pw)) / d;
          const l3 = 1 - l1 - l2;
          if (l1 < 0 || l2 < 0 || l3 < 0) continue;
          events.push({ z: l1 * a[axis]! + l2 * b[axis]! + l3 * c[axis]!, m, s: d > 0 ? 1 : -1 });
        }
        if (!events.length) continue;
        events.sort((x, y) => x.z - y.z);
        const wind = new Array(meshes.length).fill(0);
        let prev = events[0]!.z;
        let inside = false;
        for (const e of events) {
          if (inside) total += e.z - prev;
          prev = e.z;
          // A triangle whose normal points along +axis (d > 0 for right-handed u,w,axis) is an exit.
          wind[e.m] -= e.s;
          inside = combine(wind.map((x) => x > 0));
        }
      }
    }
    results.push(total * du * dw);
  }
  const mean = (results[0]! + results[1]! + results[2]!) / 3;
  const spread = Math.max(...results) - Math.min(...results);
  return { volume: mean, spread };
}
