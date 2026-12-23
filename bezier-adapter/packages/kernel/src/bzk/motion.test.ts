import { existsSync, readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { expect, it } from 'vitest';
import type { KernelResult } from '../errors.js';
import { createBzkKernel } from './bzk-kernel.js';

const binary = fileURLToPath(new URL('../../../../vendor/bzk/bzk.wasm', import.meta.url));
const origin = { x: 0, y: 0, z: 0 };
const axis = { ...origin, z: 2 };
function value<T>(result: KernelResult<T>) {
  if (!result.ok) throw new Error(result.error.message);
  return result.value;
}

it.skipIf(!existsSync(binary))(
  'rejects invalid rigid motions before allocating a body',
  async () => {
    const kernel = await createBzkKernel(readFileSync(binary));
    const body = value(
      await kernel.extrude(
        {
          origin,
          normal: axis,
          xDirection: { ...origin, x: 1 },
          loops: [[{ kind: 'circle', center: { x: 3, y: 4 }, radius: 2 }]],
        },
        6,
      ),
    );
    for (const n of [NaN, Infinity, -Infinity]) {
      const bad = { ...origin, x: n };
      expect.soft((await kernel.translate(body, bad)).ok).toBe(false);
      expect.soft((await kernel.rotate(body, bad, axis, 1)).ok).toBe(false);
      expect.soft((await kernel.rotate(body, origin, bad, 1)).ok).toBe(false);
      expect.soft((await kernel.rotate(body, origin, axis, n)).ok).toBe(false);
    }
    expect.soft((await kernel.rotate(body, origin, origin, 1)).ok).toBe(false);
    expect
      .soft((await kernel.rotate(body, { ...origin, x: Number.MAX_VALUE }, axis, Math.PI)).ok)
      .toBe(false);
    expect.soft(await kernel.liveShapeCount()).toBe(1);
    const rotated = value(await kernel.rotate(body, { ...origin, x: 1 }, axis, Math.PI / 2)).shape;
    const moved = value(await kernel.translate(rotated, { x: 4, y: 3, z: -2 })).shape;
    const mass = value(await kernel.massProperties(moved));
    expect(mass.volume).toBeCloseTo(24 * Math.PI, 7);
    expect(mass.centre.x).toBeCloseTo(1, 7);
    expect(mass.centre.y).toBeCloseTo(5, 7);
    expect(mass.centre.z).toBeCloseTo(1, 7);
    for (const id of [body, rotated, moved]) await kernel.dispose(id);
    expect(await kernel.liveShapeCount()).toBe(0);
  },
);

it.skipIf(!existsSync(binary))(
  'never shares a corner with a translated copy, and a duplicate only where it lies',
  async () => {
    const kernel = await createBzkKernel(readFileSync(binary));
    const data = readFileSync(
      new URL('../../../../e2e/fixtures-files/box-30x20x12.step', import.meta.url),
      'utf8',
    );
    const body = value(await kernel.importStep(data));
    const faces = value(await kernel.describeFaces(body));
    const pick = async (coordinate: 'x' | 'y' | 'z') => {
      for (const [index, face] of faces.entries()) {
        if (value(await kernel.facePlane(face.id)).normal[coordinate] > 0.99) return index;
      }
      throw Error('Missing box face');
    };
    const indices = await Promise.all([pick('x'), pick('y'), pick('z')]);
    const ids = indices.map((index) => faces[index]?.id);
    const [x, y, z] = ids;
    if (x === undefined || y === undefined || z === undefined) throw Error('Missing box face');
    const corner = value(await kernel.sharedVertex([x, y, z]));
    if (!corner) throw Error('Missing shared corner');
    const place = value(await kernel.bounds(corner));
    await kernel.dispose(corner);
    expect(value(await kernel.sharedVertex([x, y]))).toBeNull();
    for (const other of [
      value(await kernel.duplicate(body)),
      value(await kernel.translate(body, { ...origin, x: 100 })).shape,
    ]) {
      const copy = value(await kernel.describeFaces(other));
      for (const [slot, index] of indices.entries()) {
        const face = copy[index];
        if (!face) throw Error('Missing copy face');
        const mixed = [x, y, z];
        mixed[slot] = face.id;
        const met = value(await kernel.sharedVertex(mixed));
        // A duplicate has its corner in the same place; a copy elsewhere has none to share.
        if (met === null) continue;
        expect.soft(value(await kernel.bounds(met))).toEqual(place);
        expect.soft(value(await kernel.bounds(other))).toEqual(value(await kernel.bounds(body)));
        await kernel.dispose(met);
      }
      for (const face of copy) await kernel.dispose(face.id);
      await kernel.dispose(other);
    }
    for (const face of faces) await kernel.dispose(face.id);
    await kernel.dispose(body);
    // Described faces stay for whoever comes back to them; nothing else does.
    expect(await kernel.liveShapeCount()).toBe(3 * faces.length);
  },
);
