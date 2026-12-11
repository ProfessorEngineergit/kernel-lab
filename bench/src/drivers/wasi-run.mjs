// Runs the bzk runner compiled to WebAssembly (WASI) in Node's V8, the engine occt-wasm runs in.
import { readFileSync } from 'node:fs';
import { WASI } from 'node:wasi';
const [wasmPath, ...rest] = process.argv.slice(2);
const wasi = new WASI({ version: 'preview1', args: ['bzk-run', ...rest], preopens: { '/': '/' }, stdin: 0, stdout: 1, stderr: 2 });
const mod = await WebAssembly.compile(readFileSync(wasmPath));
const inst = await WebAssembly.instantiate(mod, wasi.getImportObject());
wasi.start(inst);
