/** The kernel under test (kernel/, Rust). Native: a process per case, same protocol as OCCT native. */
import { resolve } from 'node:path';
import { OcctNativeDriver } from './occt-native.ts';

export class LabDriver extends OcctNativeDriver {
  override readonly name: string;
  constructor(kind: 'native' | 'wasm') {
    super();
    if (kind === 'wasm') {
      this.name = 'lab-wasm';
      this.runner = process.execPath;
      // BZK_WASM_NODE_ARGS: extra node flags, e.g. --disable-wasm-trap-handler (in this container
      // V8's signal-based bounds checks crash node now and then; explicit checks are slower).
      // BZK_WASM: another build of the runner.
      const extra = (process.env.BZK_WASM_NODE_ARGS ?? '').split(' ').filter((x) => x);
      this.prefix = [...extra, resolve(import.meta.dirname, 'wasi-run.mjs'), process.env.BZK_WASM ?? resolve(import.meta.dirname, '../../../kernel/target/wasm32-wasip1/release/bzk-run.wasm')];
    } else {
      this.name = 'lab-native';
      // BZK_RUNNER: another build of the runner (development).
      this.runner = process.env.BZK_RUNNER ?? resolve(import.meta.dirname, '../../../kernel/target/release/bzk-run');
    }
  }
}
