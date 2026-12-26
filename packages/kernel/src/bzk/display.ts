import type { NumericCall } from './load.js';

// Share the former four 4 MiB allowances across mesh and outline calls.
const CACHE_BYTES = 16 * 1024 * 1024;

/** Keep at most one result per operation. The caller creates fresh transfer buffers. */
export class Display {
  readonly #last = new Map<number, { key: number | symbol; args: number[]; out: Float64Array }>();

  // The retained body outlives its original handle.
  readonly #handles = new Set<number>();
  #retained = Symbol();

  keep(id: number) {
    this.#handles.clear();
    this.#retained = Symbol();
    this.restore(id);
  }

  restore(id: number) {
    this.#handles.add(id);
  }

  read(call: NumericCall, op: number, args: number[]): Float64Array {
    const id = args[0] as number;
    const key = this.#handles.has(id) ? this.#retained : id;
    const hit = this.#last.get(op);
    if (
      hit?.key === key &&
      hit.args.length === args.length &&
      args.every((v, i) => i === 0 || v === hit.args[i])
    ) {
      this.#last.delete(op);
      this.#last.set(op, hit);
      return hit.out;
    }
    const out = call(op, args);
    if (out.byteLength <= CACHE_BYTES) {
      this.#last.delete(op);
      let bytes = out.byteLength;
      for (const entry of this.#last.values()) bytes += entry.out.byteLength;
      // Map iteration starts with the least recently used operation.
      for (const [old, entry] of this.#last) {
        if (bytes <= CACHE_BYTES) break;
        this.#last.delete(old);
        bytes -= entry.out.byteLength;
      }
      this.#last.set(op, { key, args, out });
    }
    return out;
  }

  dispose(id?: number) {
    if (id === undefined) this.#handles.clear();
    else this.#handles.delete(id);
    for (const [op, entry] of this.#last)
      if (id === undefined || entry.key === id) this.#last.delete(op);
  }
}
