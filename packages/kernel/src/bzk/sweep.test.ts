import { existsSync, readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { expect, it } from 'vitest';
import type { KernelResult } from '../errors.js';
import type { Profile } from '../kernel.js';
import { createOcctKernel } from '../occt-kernel.js';
import { createBzkKernel } from './bzk-kernel.js';

const binary = fileURLToPath(new URL('../../../../vendor/bzk/bzk.wasm', import.meta.url));
const section: Profile = {
  origin: { x: 1, y: 2, z: 5 },
  normal: { x: 0, y: 0, z: 1 },
  xDirection: { x: 1, y: 0, z: 0 },
  loops: [[{ kind: 'circle', center: { x: 0, y: 0 }, radius: 2 }]],
};
const line = (from: number, to: number, x = 0) => ({
  kind: 'line' as const,
  start: { x: 0, y: from },
  end: { x, y: to },
});
function spine(...segments: ReturnType<typeof line>[]): Profile {
  return { ...section, normal: { x: 0, y: -1, z: 0 }, loops: [segments] };
}
function value<T>(result: KernelResult<T>) {
  if (!result.ok) throw Error(result.error.message);
  return result.value;
}

it.skipIf(!existsSync(binary))(
  'sweeps connected collinear segments in both directions',
  async () => {
    const bzk = await createBzkKernel(readFileSync(binary));
    const occt = await createOcctKernel();
    for (const sign of [-1, 1]) {
      const path = spine(line(0, sign), line(sign, 5 * sign), line(5 * sign, 12 * sign));
      for (const kernel of [occt, bzk]) {
        const body = value(await kernel.sweep(section, path));
        const mass = value(await kernel.massProperties(body));
        expect(mass.volume).toBeCloseTo(48 * Math.PI, 5);
        expect(mass.centre.z).toBeCloseTo(5 + 6 * sign, 6);
        await kernel.dispose(body);
      }
    }
    expect(await bzk.liveShapeCount()).toBe(0);
  },
);

it.skipIf(!existsSync(binary))(
  'refuses gaps, reversals and degenerate spine frames, follows a bend',
  async () => {
    const kernel = await createBzkKernel(readFileSync(binary));
    const path = spine(line(0, 4));
    for (const bad of [
      spine(line(0, 1), line(2, 4)),
      spine(line(0, 3), line(3, 2)),
      { ...path, xDirection: path.normal },
    ]) {
      expect.soft((await kernel.sweep(section, bad)).ok).toBe(false);
    }
    // A bend is mitred; an edge without length changes nothing.
    for (const [good, length] of [
      [spine(line(0, 1), line(1, 4, 0.01)), 1 + Math.hypot(3, 0.01)],
      [spine(line(0, 1), line(1, 1)), 1],
    ] as const) {
      const body = value(await kernel.sweep(section, good));
      const { volume } = value(await kernel.massProperties(body));
      expect.soft(volume).toBeCloseTo(4 * Math.PI * length, 4);
      await kernel.dispose(body);
    }
    expect(await kernel.liveShapeCount()).toBe(0);
  },
);

it.skipIf(!existsSync(binary))(
  'keeps segmented sweep distances in a tilted section frame',
  async () => {
    const kernel = await createBzkKernel(readFileSync(binary));
    const profile = { ...section, normal: { x: 0, y: 3, z: 4 } };
    const path = {
      ...spine(line(-2, 1), line(1, 6)),
      origin: { x: 1, y: 3.2, z: 6.6 },
      normal: { x: 0, y: -4, z: 3 },
    };
    const body = value(await kernel.sweep(profile, path));
    const mass = value(await kernel.massProperties(body));
    expect(mass.volume).toBeCloseTo(32 * Math.PI, 6);
    expect(mass.centre.x).toBeCloseTo(1, 6);
    expect(mass.centre.y).toBeCloseTo(4.4, 6);
    expect(mass.centre.z).toBeCloseTo(8.2, 6);
    await kernel.dispose(body);
  },
);

it.skipIf(!existsSync(binary))(
  'rejects degenerate section frames before lofting or revolving',
  async () => {
    const kernel = await createBzkKernel(readFileSync(binary));
    const top = { ...section, origin: { ...section.origin, z: 10 } };
    const disk = {
      ...section,
      loops: [[{ kind: 'circle' as const, center: { x: 6, y: 0 }, radius: 2 }]],
    };
    const axis = { x: 0, y: 1, z: 0 };
    for (const xDirection of [section.normal, { x: 0, y: 0, z: 0 }, { x: 0, y: 0, z: -3 }]) {
      expect.soft((await kernel.loft([{ ...section, xDirection }, top])).ok).toBe(false);
      expect
        .soft((await kernel.revolve({ ...disk, xDirection }, disk.origin, axis, Math.PI * 2)).ok)
        .toBe(false);
    }
    expect
      .soft((await kernel.revolve(disk, { ...disk.origin, x: NaN }, axis, Math.PI * 2)).ok)
      .toBe(false);
    const loft = value(await kernel.loft([{ ...section, xDirection: { x: 2, y: 0, z: 1 } }, top]));
    expect(value(await kernel.massProperties(loft)).volume).toBeCloseTo(20 * Math.PI, 6);
    await kernel.dispose(loft);
    expect(await kernel.liveShapeCount()).toBe(0);
  },
);
