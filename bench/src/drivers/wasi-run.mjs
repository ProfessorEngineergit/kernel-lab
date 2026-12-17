// Runs the bzk runner compiled to WebAssembly (WASI) in Node's V8, the engine occt-wasm runs in.
import { readFileSync } from 'node:fs';
import { WASI } from 'node:wasi';
const [wasmPath, ...rest] = process.argv.slice(2);
const wasi = new WASI({ version: 'preview1', args: ['bzk-run', ...rest], preopens: { '/': '/' }, stdin: 0, stdout: 1, stderr: 2 });
const mod = await WebAssembly.compile(readFileSync(wasmPath));
// Plain JavaScript wrappers around the WASI functions: Node 22 calls them from optimised wasm as
// fast API calls, inside which WASI's allocator can start a garbage collection that crashes V8.
const wrap = (imports) => Object.fromEntries(Object.entries(imports).map(([ns, fns]) => [ns, Object.fromEntries(Object.entries(fns).map(([k, f]) => [k, typeof f === 'function' ? (...a) => f(...a) : f]))]));
const inst = await WebAssembly.instantiate(mod, wrap(wasi.getImportObject()));
wasi.start(inst);
