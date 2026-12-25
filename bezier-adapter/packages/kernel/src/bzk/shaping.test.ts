import { existsSync, readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { beforeAll, describe, expect, it } from 'vitest';
import type { KernelResult } from '../errors.js';
import type { GeometryKernel, Profile } from '../kernel.js';
import type { ShapeId } from '../types.js';
import { createBzkKernel } from './bzk-kernel.js';
import type { Path, Shaping } from './shaping.js';

const binary = fileURLToPath(new URL('../../../../vendor/bzk/bzk.wasm', import.meta.url));
const at = (x: number, y: number, z: number) => ({ x, y, z });
const flat = (z: number) => ({ origin: at(0, 0, z), normal: at(0, 0, 1), xDirection: at(1, 0, 0) });
const rect = (z: number, a: number, b: number): Profile => {
  const p = [
    { x: -a, y: -b },
    { x: a, y: -b },
    { x: a, y: b },
    { x: -a, y: b },
  ];
  return {
    ...flat(z),
    loops: [
      p.map((start, i) => ({ kind: 'line', start, end: p[(i + 1) % 4] as (typeof p)[number] })),
    ],
  };
};
const circle = (z: number, radius: number): Profile => ({
  ...flat(z),
  loops: [[{ kind: 'circle', center: { x: 0, y: 0 }, radius }]],
});
function value<T>(result: KernelResult<T>) {
  if (!result.ok) throw new Error(result.error.message);
  return result.value;
}

describe.skipIf(!existsSync(binary))('bzk lofts and sweeps with options', () => {
  let kernel: GeometryKernel & Shaping;
  beforeAll(async () => {
    kernel = await createBzkKernel(readFileSync(binary));
  });
  const volume = async (id: ShapeId) => value(await kernel.massProperties(id)).volume;

  it('draws a cone to a point', async () => {
    const cone = value(await kernel.loftWith([{ profile: circle(0, 3) }, { point: at(0, 0, 8) }]));
    expect(await volume(cone)).toBeCloseTo(24 * Math.PI, 6);
  });
  it('leaves a face squarely and is one solid with its body', async () => {
    const block = value(await kernel.extrude(rect(0, 8, 5), 5));
    const faces = value(await kernel.describeFaces(block));
    const tops = await Promise.all(
      faces.map(async (f) => value(await kernel.facePlane(f.id)).normal.z > 0.5),
    );
    const top = faces[tops.indexOf(true)]?.id as ShapeId;
    const sections = [{ face: top }, { profile: circle(15, 4) }];
    const loft = value(await kernel.loftWith(sections, { start: { kind: 'square' } }));
    const straight = value(await kernel.loftWith(sections));
    expect(await volume(loft)).toBeGreaterThan(await volume(straight));
    const one = value(await kernel.fuse(block, loft)).shape;
    expect(value(await kernel.solidFaceGroups(one))).toHaveLength(1);
    expect(await volume(one)).toBeCloseTo(800 + (await volume(loft)), 6);
  });
  it('turns and shrinks an outline along a path in space', async () => {
    const line: Path = [{ kind: 'line', start: at(0, 0, 0), end: at(0, 0, 20) }];
    const plain = value(await kernel.sweepWith(rect(0, 4, 2), line));
    expect(await volume(plain)).toBeCloseTo(640, 6);
    const twisted = value(await kernel.sweepWith(rect(0, 4, 2), line, { twist: 90 }));
    expect(await volume(twisted)).toBeCloseTo(640, 4);
    const tapered = value(await kernel.sweepWith(rect(0, 4, 2), line, { scale: 0.5 }));
    expect(await volume(tapered)).toBeCloseTo((640 * 7) / 12, 6);
  });
  it('rounds an edge by a radius that grows along it', async () => {
    const block = value(await kernel.extrude(rect(0, 20, 10), 10));
    const ends = [at(-20, 10, 10), at(20, 10, 10)] as const;
    const picked: ShapeId[] = [];
    for (const id of value(await kernel.subShapes(block, 'edge'))) {
      const m = value(await kernel.measureShape(id));
      if (m.kind !== 'edge') continue;
      if ([m.start, m.end].every((p) => p.y > 9.9 && p.z > 9.9)) picked.push(id);
    }
    expect(picked).toHaveLength(1);
    const sizes = { at: ends.map((point, i) => ({ point, size: 1 + 3 * i })) };
    const made = value(await kernel.blendWith(block, picked, sizes)).shape;
    // The mean of r² from 1 to 4 is 7.
    expect(await volume(made)).toBeCloseTo(8000 - (1 - Math.PI / 4) * 7 * 40, 3);
    const parabola = value(await kernel.blendWith(block, picked, 3, { rho: 0.5 })).shape;
    expect(await volume(parabola)).toBeCloseTo(8000 - (9 / 6) * 40, 5);
    const none = await kernel.blendWith(block, picked, 50, 'curvature');
    expect(none.ok).toBe(false);
  });
  it('says why a shape cannot be made', async () => {
    const one = await kernel.loftWith([{ profile: circle(0, 3) }]);
    expect(one.ok).toBe(false);
    if (!one.ok) expect(one.error.message).toMatch(/^[A-Z].*\.$/);
  });
});
