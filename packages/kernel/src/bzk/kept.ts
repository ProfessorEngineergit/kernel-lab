/**
 * What an import leaves in the shape store: its body, its colours and part names, and its display
 * once made. Under keys of its own beside OCCT's, whose entries bzk cannot read.
 */
import type { ImportNames } from '../import-colours.js';
import { opened, type ShapeStore, sealed } from '../shape-store.js';
import { NO_COLOUR } from '../step-colors.js';
import type { EdgeSet, Mesh, TessellationOptions } from '../types.js';

/** Change it with the byte format of a body (`native/bzk-glue/src/packet.rs`) or of a mesh. */
const FORMAT = 'bzk-2';

/** The display of a single solid made in less than this, in milliseconds, is not worth a file. */
const WORTH_KEEPING = 30;

export interface Parts {
  names: ImportNames | null;
  colours: Uint32Array | null;
}

type Numbers = Float32Array | Uint32Array;

const bytesOf = (a: Numbers) => new Uint8Array(a.buffer, a.byteOffset, a.byteLength);

/** Arrays end to end behind their lengths, all of four-byte numbers. */
function pack(arrays: readonly Numbers[]): Uint8Array {
  const head = Uint32Array.of(arrays.length, ...arrays.map((a) => a.length));
  const out = new Uint8Array([head, ...arrays].reduce((sum, a) => sum + a.byteLength, 0));
  let at = 0;
  for (const array of [head, ...arrays]) {
    out.set(bytesOf(array), at);
    at += array.byteLength;
  }
  return out;
}

/** The buffers `pack` joined, or null when these are not `count` of them. */
function unpack(bytes: Uint8Array, count: number): ArrayBuffer[] | null {
  const words = new Uint32Array(bytes.slice(0, 4 + 4 * count).buffer);
  if (words[0] !== count) return null;
  let at = 4 + 4 * count;
  const out = Array.from(words.subarray(1), (n) => {
    const part = bytes.slice(at, at + 4 * n);
    at += 4 * n;
    return part.buffer;
  });
  return at === bytes.byteLength ? out : null;
}

export class KeptImports {
  readonly #store: ShapeStore;
  /** Bodies read through the store, by their handle. */
  readonly #keys = new Map<number, string>();
  /** Displays known to be in the store. */
  readonly #written = new Set<string>();

  constructor(store: ShapeStore) {
    this.#store = store;
  }

  body(key: string) {
    return this.#read(`${key}-${FORMAT}`);
  }

  async keepBody(key: string, bytes: Uint8Array) {
    await this.#write(`${key}-${FORMAT}`, bytes);
  }

  remember(shape: number, key: string) {
    this.#keys.set(shape, key);
  }

  forget(shape: number) {
    this.#keys.delete(shape);
  }

  async parts(key: string): Promise<Parts | undefined> {
    const names = await this.#read(`${key}-${FORMAT}-names-1`);
    const colours = await this.#read(`${key}-${FORMAT}-colours-1`);
    if (!names || !colours || colours.byteLength % 4) return undefined;
    const read = new Uint32Array(colours.slice().buffer);
    return {
      names: JSON.parse(new TextDecoder().decode(names)) as ImportNames | null,
      colours: read.some((c) => c !== NO_COLOUR) ? read : null,
    };
  }

  async keepParts(key: string, parts: Parts) {
    const names = new TextEncoder().encode(JSON.stringify(parts.names));
    await this.#write(`${key}-${FORMAT}-names-1`, names);
    // One face without a colour stands for none: an entry cannot be empty.
    const colours = parts.colours ?? Uint32Array.of(NO_COLOUR);
    await this.#write(`${key}-${FORMAT}-colours-1`, bytesOf(colours));
  }

  /** The mesh of an import from the store, or made now and stored. */
  mesh(shape: number, options: TessellationOptions, make: () => Mesh): Promise<Mesh> {
    return this.#display(
      shape,
      'mesh',
      options,
      make,
      (mesh) => [
        mesh.positions,
        mesh.normals,
        mesh.indices,
        mesh.triangleFaces,
        mesh.solidTriangles ?? new Uint32Array(),
        mesh.solidVertices ?? new Uint32Array(),
      ],
      (mesh) => (mesh.solidTriangles?.length ?? 0) > 2,
      6,
      ([p, n, i, f, t, v]) => {
        const mesh: Mesh = {
          positions: new Float32Array(p as ArrayBuffer),
          normals: new Float32Array(n as ArrayBuffer),
          indices: new Uint32Array(i as ArrayBuffer),
          triangleFaces: new Uint32Array(f as ArrayBuffer),
        };
        if (t?.byteLength) mesh.solidTriangles = new Uint32Array(t);
        if (v?.byteLength) mesh.solidVertices = new Uint32Array(v);
        return mesh;
      },
    );
  }

  edges(shape: number, options: TessellationOptions, make: () => EdgeSet): Promise<EdgeSet> {
    return this.#display(
      shape,
      'edges-mesh',
      options,
      make,
      (edges) => [edges.positions, edges.polylineStarts, edges.solidLines ?? new Uint32Array()],
      (edges) => (edges.solidLines?.length ?? 0) > 2,
      3,
      ([p, s, l]) => {
        const edges: EdgeSet = {
          positions: new Float32Array(p as ArrayBuffer),
          polylineStarts: new Uint32Array(s as ArrayBuffer),
        };
        if (l?.byteLength) edges.solidLines = new Uint32Array(l);
        return edges;
      },
    );
  }

  async #display<T>(
    shape: number,
    what: string,
    options: TessellationOptions,
    make: () => T,
    split: (value: T) => Numbers[],
    several: (value: T) => boolean,
    count: number,
    join: (parts: ArrayBuffer[]) => T,
  ): Promise<T> {
    const body = this.#keys.get(shape);
    if (body === undefined) return make();
    const setting = `${String(options.linearDeflection)}-${String(options.angularDeflection)}`;
    const key = `${body}-${FORMAT}-display-2-${what}-${setting}`;
    const kept = await this.#read(key);
    const parts = kept && unpack(kept, count);
    if (parts) return join(parts);
    const start = performance.now();
    const made = make();
    const worth = several(made) || performance.now() - start >= WORTH_KEEPING;
    if (worth && !this.#written.has(key)) {
      this.#written.add(key);
      // Copied before the caller hands its arrays on to another thread.
      void this.#write(key, pack(split(made)));
    }
    return made;
  }

  async #read(key: string): Promise<Uint8Array | null> {
    try {
      const entry = await this.#store.read(key);
      return entry && (await opened(entry));
    } catch {
      return null;
    }
  }

  /** Failures are silent: storing only saves time later. */
  async #write(key: string, bytes: Uint8Array): Promise<void> {
    try {
      await this.#store.write(key, await sealed(bytes));
    } catch {
      // As above.
    }
  }
}
