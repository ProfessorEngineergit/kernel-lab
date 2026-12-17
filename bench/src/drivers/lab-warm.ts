/**
 * The kernel under test in WebAssembly, run the way Bezier runs it: one module compiled once in a
 * long-lived worker, a fresh instance per case. The engine's optimised code for the module stays
 * from case to case, as it does for occt-wasm, whose kernel lives in the bench worker throughout.
 * (lab-wasm starts a new node process per case, so every case starts cold.)
 *
 * WASI calls go through JavaScript wrappers (wrapWasi, below). Run with `node --expose-gc`: a
 * collection before each case, outside the timing, keeps one case's garbage out of the next.
 */
import { closeSync, existsSync, openSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { WASI } from 'node:wasi';
import type { Case } from '../program.ts';
import type { Driver, RunOptions, RunOutcome } from '../driver.ts';
import { encodeStep } from './occt-native.ts';

const CORPUS = resolve(import.meta.dirname, '../../../corpus');
const WASM = process.env.BZK_WASM ?? resolve(import.meta.dirname, '../../../kernel/target/wasm32-wasip1/release/bzk-run.wasm');

/**
 * Node 22 lets optimised wasm call its WASI functions as V8 fast API calls; WASI's allocator can
 * then start a garbage collection inside the call, which crashes V8 while it walks the wasm frame
 * (IterateTurbofanOptimizedFrame; core dump, results.md). Plain JavaScript wrappers make every
 * WASI call a regular call. WASI is only input, output and the clock: no geometry runs there.
 */
export function wrapWasi(imports: WebAssembly.Imports): WebAssembly.Imports {
  const out: WebAssembly.Imports = {};
  for (const [ns, fns] of Object.entries(imports)) {
    const w: Record<string, WebAssembly.ImportValue> = {};
    for (const [k, f] of Object.entries(fns)) {
      w[k] = typeof f === 'function' ? (...a: unknown[]) => (f as (...x: unknown[]) => unknown)(...a) as number : f;
    }
    out[ns] = w;
  }
  return out;
}

export class LabWasmWarmDriver implements Driver {
  readonly name = 'lab-wasm-warm';
  mod!: WebAssembly.Module;

  async init(): Promise<void> {
    if (!existsSync(WASM)) throw new Error(`build ${WASM} first`);
    this.mod = await WebAssembly.compile(readFileSync(WASM));
  }

  async run(c: Case, opts: RunOptions): Promise<RunOutcome> {
    const timed = c.timed === 'all' ? -1 : c.timed;
    const text = `${opts.maxReps} ${opts.budgetMs} ${timed} ${c.steps.length}\n${c.steps.map(encodeStep).join('\n')}\n`;
    const tag = `${process.pid}-${Math.random().toString(36).slice(2)}`;
    const base = `/dev/shm/lab-warm-${tag}`;
    const [inPath, outPath, errPath, brepPath, meshPath] = ['in', 'out', 'err', 'brep', 'mesh'].map((x) => `${base}.${x}`);
    writeFileSync(inPath, text);
    const fds = [openSync(inPath, 'r'), openSync(outPath, 'w'), openSync(errPath, 'w')];
    try {
      const wasi = new WASI({ version: 'preview1', args: ['bzk-run', CORPUS, brepPath, meshPath], preopens: { '/': '/' }, stdin: fds[0], stdout: fds[1], stderr: fds[2], returnOnExit: true });
      let code: number;
      // Node's WASI can start a garbage collection inside fd_read (memory pressure from the
      // previous cases' instances), which crashes V8 while it walks an optimised wasm frame. A
      // collection here, outside any timing, clears that pressure (needs node --expose-gc).
      (globalThis as { gc?: () => void }).gc?.();
      try {
        const inst = await WebAssembly.instantiate(this.mod, wrapWasi(wasi.getImportObject() as WebAssembly.Imports));
        code = wasi.start(inst);
      } catch (e) {
        return { status: 'crash', error: `trap: ${(e instanceof Error ? e.message : String(e)).slice(0, 200)}` };
      }
      for (const fd of fds) closeSync(fd);
      fds.length = 0;
      const lines = readFileSync(outPath, 'utf8').trim().split('\n');
      const line = lines.pop() ?? '';
      const refused = lines.find((l) => l.startsWith('refused '));
      if (code !== 0 || !line) return { status: 'crash', error: `exit ${code} ${readFileSync(errPath, 'utf8').slice(0, 200)}` };
      const [kind, ...rest] = line.split(' ');
      if (kind === 'unsupported') return { status: 'unsupported', error: rest.join(' '), ...(refused ? { refusedMs: Number(refused.split(' ')[1]) } : {}) };
      if (kind !== 'ok') return { status: 'error', error: rest.join(' ').slice(0, 300) };
      const out: RunOutcome = { status: 'ok', ms: Number(rest[0]), reps: Number(rest[1]), brep: readFileSync(brepPath, 'utf8') };
      if (existsSync(meshPath)) {
        const b = readFileSync(meshPath);
        const np = b.readUInt32LE(0), ni = b.readUInt32LE(4);
        const buf = b.buffer.slice(b.byteOffset + 8, b.byteOffset + 8 + 4 * (np + ni));
        out.mesh = { positions: new Float32Array(buf, 0, np), indices: new Uint32Array(buf, 4 * np, ni) };
      }
      return out;
    } finally {
      for (const fd of fds) closeSync(fd);
      for (const p of [inPath, outPath, errPath, brepPath, meshPath]) rmSync(p, { force: true });
    }
  }
}
