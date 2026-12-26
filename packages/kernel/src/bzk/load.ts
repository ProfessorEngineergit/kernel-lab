/**
 * The bzk kernel as WebAssembly (built by `scripts/build-bzk.sh`), with the handful of system
 * calls it asks for. File data travels as bytes. Other calls use numbers (`native/bzk-glue`).
 */

export class Refused extends Error {}

/** A refusal already worded for the user. */
export class Worded extends Refused {}

interface Exports {
  memory: WebAssembly.Memory;
  __stack_pointer: WebAssembly.Global;
  bz_alloc_bytes(count: number): number;
  bz_release_file(): void;
  bz_read(op: number, pointer: number, count: number): number;
  bz_alloc(count: number): number;
  bz_call(op: number, pointer: number, count: number): number;
}

export type NumericCall = (op: number, args: ArrayLike<number>) => Float64Array;

export interface Call extends NumericCall {
  file(op: number, args: ArrayLike<number>): Uint8Array;
}

export async function loadBzk(bytes: BufferSource): Promise<Call> {
  let wasm: Exports | null = null;
  const view = () => new DataView((wasm as Exports).memory.buffer);
  const wasi: WebAssembly.ModuleImports = {
    clock_time_get: (_id: number, _precision: bigint, out: number) => {
      view().setBigUint64(out, BigInt(Math.round(performance.now() * 1e6)), true);
      return 0;
    },
    environ_sizes_get: (count: number, size: number) => {
      view().setUint32(count, 0, true);
      view().setUint32(size, 0, true);
      return 0;
    },
    environ_get: () => 0,
    random_get: (pointer: number, length: number) => {
      crypto.getRandomValues(new Uint8Array((wasm as Exports).memory.buffer, pointer, length));
      return 0;
    },
    fd_write: () => 0,
    proc_exit: (code: number) => {
      throw new Error(`bzk stopped with code ${String(code)}`);
    },
  };
  const { instance } = await WebAssembly.instantiate(bytes, { wasi_snapshot_preview1: wasi });
  const exports = instance.exports as unknown as Exports;
  wasm = exports;

  const call = (op: number, args: ArrayLike<number>) => {
    const stack = exports.__stack_pointer.value as number;
    try {
      let at: number;
      if (args instanceof Uint8Array) {
        const input = exports.bz_alloc_bytes(args.length);
        new Uint8Array(exports.memory.buffer, input, args.length).set(args);
        at = exports.bz_read(op, input, args.length);
      } else {
        const input = exports.bz_alloc(args.length);
        new Float64Array(exports.memory.buffer, input, args.length).set(args);
        at = exports.bz_call(op, input, args.length);
      }
      const length = new Float64Array(exports.memory.buffer, at, 1)[0] as number;
      const out = new Float64Array(exports.memory.buffer, at + 8, length).slice();
      if (out[0] !== 0) {
        throw new Refused(String.fromCharCode(...out.subarray(1)));
      }
      return out.subarray(1);
    } catch (error) {
      // A trap (a panic in the kernel) leaves the stack where it was; put it back.
      exports.__stack_pointer.value = stack;
      if (error instanceof WebAssembly.RuntimeError) {
        throw new Refused(`the kernel stopped inside this operation (${error.message})`);
      }
      throw error;
    }
  };

  return Object.assign(call, {
    file(op: number, args: ArrayLike<number>) {
      const [offset, size] = call(op, args);
      try {
        if (offset === undefined || size === undefined) throw new Refused('missing file span');
        return new Uint8Array(exports.memory.buffer, offset, size).slice();
      } finally {
        exports.bz_release_file();
      }
    },
  });
}
