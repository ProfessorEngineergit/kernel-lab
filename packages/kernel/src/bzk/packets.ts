/**
 * Meshing a large body with several workers: its solids go out in packets, and what the others
 * made comes back in the numbers the kernel's own calls give, joined as if made here.
 */
import type { TessellationOptions } from '../types.js';

/** The solids in runs of about the same number of faces. */
export function packetsOf(faces: readonly number[], count: number) {
  const total = faces.reduce((sum, n) => sum + n, 0);
  const runs: { first: number; end: number }[] = [];
  let first = 0;
  let taken = 0;
  faces.forEach((n, index) => {
    taken += n;
    if (index < faces.length - 1 && taken < (total * (runs.length + 1)) / count) return;
    runs.push({ first, end: index + 1 });
    first = index + 1;
  });
  return runs;
}

const bytes = (a: Float64Array) => new Uint8Array(a.slice().buffer);
const numbers = (b: Uint8Array) => new Float64Array(b.slice().buffer);

/** Meshes: the faces of every solid, then the mesh. */
export function encodePacket(faces: readonly number[], mesh: Float64Array, edges: Float64Array) {
  const head = new Float64Array(1 + faces.length + mesh.length);
  head.set([faces.length, ...faces]);
  head.set(mesh, 1 + faces.length);
  return { meshes: bytes(head), edges: bytes(edges) };
}

interface Piece {
  first: number;
  end: number;
  mesh: Float64Array;
  edges: Float64Array;
}

const same = (a: readonly number[], b: readonly number[]) =>
  a.length === b.length && a.every((n, i) => n === b[i]);

export class AdoptedPackets {
  readonly #held = new Map<string, { solids: number; faces: number[]; pieces: Piece[] }>();

  #key(shape: number, o: TessellationOptions) {
    return `${String(shape)}|${String(o.linearDeflection)}|${String(o.angularDeflection)}`;
  }

  /** False when the packet is not of these solids. */
  adopt(
    shape: number,
    faces: number[],
    packet: { first: number; end: number; meshes: Uint8Array; edges: Uint8Array },
    options: TessellationOptions,
  ): boolean {
    const data = numbers(packet.meshes);
    const count = data[0] as number;
    const theirs = Array.from(data.subarray(1, 1 + count));
    if (!same(theirs, faces.slice(packet.first, packet.end))) return false;
    const key = this.#key(shape, options);
    const held = this.#held.get(key) ?? { solids: faces.length, faces, pieces: [] };
    held.pieces = held.pieces.filter((p) => p.end <= packet.first || p.first >= packet.end);
    held.pieces.push({
      first: packet.first,
      end: packet.end,
      mesh: data.slice(1 + count),
      edges: numbers(packet.edges),
    });
    held.pieces.sort((a, b) => a.first - b.first);
    this.#held.set(key, held);
    return true;
  }

  /** The pieces, when they make up the whole shape. */
  #whole(shape: number, options: TessellationOptions) {
    const held = this.#held.get(this.#key(shape, options));
    if (!held) return undefined;
    let at = 0;
    for (const piece of held.pieces) {
      if (piece.first !== at) return undefined;
      at = piece.end;
    }
    return at === held.solids ? held : undefined;
  }

  mesh(shape: number, options: TessellationOptions): Float64Array | undefined {
    const held = this.#whole(shape, options);
    if (!held) return undefined;
    const positions: Float64Array[] = [];
    const normals: Float64Array[] = [];
    const indices: Float64Array[] = [];
    const triangleFaces: Float64Array[] = [];
    const runs: number[] = [];
    let vertices = 0;
    let corners = 0;
    for (const { first, end, mesh } of held.pieces) {
      const v = mesh[0] as number;
      const n = mesh[1 + 6 * v] as number;
      const at = 2 + 6 * v;
      const base = held.faces.slice(0, first).reduce((sum, k) => sum + k, 0);
      positions.push(mesh.subarray(1, 1 + 3 * v));
      normals.push(mesh.subarray(1 + 3 * v, 1 + 6 * v));
      indices.push(mesh.subarray(at, at + n).map((i) => i + vertices));
      triangleFaces.push(mesh.subarray(at + n, at + n + n / 3).map((f) => f + base));
      const ends = end - first > 1 ? mesh.subarray(at + n + n / 3) : [n / 3, v];
      for (let i = 0; i < ends.length; i += 2)
        runs.push((ends[i] as number) + corners / 3, (ends[i + 1] as number) + vertices);
      vertices += v;
      corners += n;
    }
    return joined([
      [vertices],
      ...positions,
      ...normals,
      [corners],
      ...indices,
      ...triangleFaces,
      held.solids > 1 ? runs : [],
    ]);
  }

  edges(shape: number, options: TessellationOptions): Float64Array | undefined {
    const held = this.#whole(shape, options);
    if (!held) return undefined;
    const lines: Float64Array[] = [];
    const runs: number[] = [];
    let total = 0;
    for (const { first, end, edges } of held.pieces) {
      const count = edges[0] as number;
      let at = 1;
      for (let i = 0; i < count; i++) at += 1 + 3 * (edges[at] as number);
      lines.push(edges.subarray(1, at));
      for (const n of end - first > 1 ? edges.subarray(at) : [count]) runs.push(n + total);
      total += count;
    }
    return joined([[total], ...lines, held.solids > 1 ? runs : []]);
  }

  dispose(shape: number) {
    for (const key of this.#held.keys())
      if (key.startsWith(`${String(shape)}|`)) this.#held.delete(key);
  }
}

function joined(parts: readonly ArrayLike<number>[]): Float64Array {
  const out = new Float64Array(parts.reduce((sum, p) => sum + p.length, 0));
  let at = 0;
  for (const part of parts) {
    out.set(part, at);
    at += part.length;
  }
  return out;
}
