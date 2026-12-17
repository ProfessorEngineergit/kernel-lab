import type { Driver } from '../driver.ts';

export async function makeDriver(name: string): Promise<Driver> {
  switch (name) {
    case 'occt-wasm': {
      const { OcctWasmDriver } = await import('./occt-wasm.ts');
      return new OcctWasmDriver();
    }
    case 'occt-native': {
      const { OcctNativeDriver } = await import('./occt-native.ts');
      return new OcctNativeDriver();
    }
    case 'lab-native':
    case 'lab-wasm': {
      const { LabDriver } = await import('./lab.ts');
      return new LabDriver(name === 'lab-wasm' ? 'wasm' : 'native');
    }
    case 'lab-wasm-warm': {
      const { LabWasmWarmDriver } = await import('./lab-warm.ts');
      return new LabWasmWarmDriver();
    }
    case 'hybrid-native':
    case 'hybrid-wasm': {
      const { HybridDriver } = await import('./hybrid.ts');
      const kind = name === 'hybrid-wasm' ? 'wasm' : 'native';
      return new HybridDriver(name, await makeDriver(`lab-${kind}`), await makeDriver(`occt-${kind}`));
    }
    default:
      throw new Error(`unknown driver ${name}`);
  }
}
