/** The kernel under test (kernel/, Rust). Native: a process per case, same protocol as OCCT native. */
import { resolve } from 'node:path';
import { OcctNativeDriver } from './occt-native.ts';

export class LabDriver extends OcctNativeDriver {
  override readonly name: string;
  constructor(kind: 'native' | 'wasm') {
    super();
    if (kind === 'wasm') throw new Error('lab-wasm: not built yet');
    this.name = 'lab-native';
    this.runner = resolve(import.meta.dirname, '../../../kernel/target/release/bzk-run');
  }
}
