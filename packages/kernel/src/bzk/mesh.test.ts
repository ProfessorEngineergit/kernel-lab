import { existsSync, readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { beforeAll, describe, expect, it } from 'vitest';
import type { KernelResult } from '../errors.js';
import type { GeometryKernel, Profile } from '../kernel.js';
import { createBzkKernel } from './bzk-kernel.js';

const binary = fileURLToPath(new URL('../../../../vendor/bzk/bzk.wasm', import.meta.url));
const origin = { x: 0, y: 0, z: 0 };
const frame = { origin, normal: { ...origin, z: 1 }, xDirection: { ...origin, x: 1 } };

function value<T>(result: KernelResult<T>) {
  if (!result.ok) throw new Error(result.error.message);
  return result.value;
}

function at(values: ArrayLike<number>, index: number) {
  const x = values[index];
  if (x === undefined || !Number.isFinite(x)) throw new Error(`Invalid mesh entry at ${index}`);
  return x;
}

describe.skipIf(!existsSync(binary))('bzk display mesh', () => {
  let kernel: GeometryKernel;
  beforeAll(async () => {
    kernel = await createBzkKernel(readFileSync(binary));
  });

  it('preserves circular rims and solid ranges on the display path', async () => {
    const disk: Profile = {
      ...frame,
      loops: [[{ kind: 'circle', center: { x: 0, y: 0 }, radius: 2 }]],
    };
    const part = value(await kernel.extrude(disk, 4));
    const other = value(await kernel.translate(part, { ...origin, x: 10 })).shape;
    const pair = value(await kernel.compound(part, other)).shape;
    const options = { linearDeflection: 0.05, angularDeflection: 0.3 };
    const mesh = value(await kernel.tessellate(pair, options));
    // The angular limit is tighter than the chord error on this radius; half of it is used.
    const n = Math.ceil((2 * Math.PI) / (options.angularDeflection / 2));
    expect(mesh.solidTriangles).toEqual(new Uint32Array([0, 4 * n, 8 * n]));
    const one = value(await kernel.tessellateSolids(pair, [1], options));
    expect(one.positions).toEqual(mesh.positions.slice(3 * at(mesh.solidVertices ?? [], 1)));
    expect(one.triangleFaces).toEqual(mesh.triangleFaces.slice(4 * n));
    expect([...new Set(one.triangleFaces)].sort()).toEqual([3, 4, 5]);
    for (const id of [part, other, pair]) await kernel.dispose(id);
  });

  it('keeps the small slice of a torus closed at display precision', async () => {
    const disk: Profile = {
      ...frame,
      loops: [[{ kind: 'circle', center: { x: 17.5, y: 0 }, radius: 1.5 }]],
    };
    const axis = { ...origin, y: 1 };
    const torus = value(await kernel.revolve(disk, origin, axis, 2 * Math.PI));
    const cut = value(await kernel.splitByPlane(torus, { ...origin, y: 1.46 }, axis)).shape;
    const { positions, indices } = value(
      await kernel.tessellateSolids(cut, [1], { linearDeflection: 0.035, angularDeflection: 0.2 }),
    );
    // The renderer duplicates vertices at hard edges. Join them by Float32 position.
    const point = (i: number) => positions.subarray(3 * i, 3 * i + 3).join(',');
    const segments = new Set<string>();
    for (let t = 0; t < indices.length; t += 3) {
      for (let k = 0; k < 3; k++) {
        const a = at(indices, t + k);
        const b = at(indices, t + ((k + 1) % 3));
        if (at(positions, 3 * a + 1) < Math.fround(1.46)) throw new Error('Wrong slice');
        expect(point(a)).not.toBe(point(b));
        segments.add(`${point(a)}>${point(b)}`);
      }
    }
    expect(indices.length).toBeGreaterThan(0);
    expect(segments.size).toBe(indices.length);
    expect([...segments].every((s) => segments.has(s.split('>').reverse().join('>')))).toBe(true);
    await kernel.dispose(cut);
    await kernel.dispose(torus);
  });

  it('respects chord and tangent limits at the ends of an eccentric ellipse', async () => {
    const profile: Profile = {
      ...frame,
      loops: [[{ kind: 'ellipse', center: { x: 0, y: 0 }, major: { x: 20, y: 0 }, minor: 2 }]],
    };
    const body = value(await kernel.extrude(profile, 3));
    const options = { linearDeflection: 0.001, angularDeflection: 0.2 };
    const { positions } = value(await kernel.tessellate(body, options));
    const angles = new Set<number>();
    for (let i = 0; i < positions.length; i += 3) {
      const x = at(positions, i) / 20;
      const y = at(positions, i + 1) / 2;
      if (positions[i + 2] === 0 && Math.abs(Math.hypot(x, y) - 1) < 1e-6) {
        angles.add(Math.atan2(y, x));
      }
    }
    expect(angles.size).toBeGreaterThan(3);
    const sorted = [...angles].sort((a, b) => a - b);
    sorted.push(at(sorted, 0) + 2 * Math.PI);
    for (let i = 1; i < sorted.length; i++) {
      const a = at(sorted, i - 1);
      const b = at(sorted, i);
      const mid = (a + b) / 2;
      // The tangent at mid is parallel to the chord. Measure the normal distance to it.
      const speed = Math.hypot(20 * Math.sin(mid), 2 * Math.cos(mid));
      const sag = (40 * (1 - Math.cos((b - a) / 2))) / speed;
      const dot = 400 * Math.sin(a) * Math.sin(b) + 4 * Math.cos(a) * Math.cos(b);
      const turn = Math.atan2(40 * Math.sin(b - a), dot);
      expect(b - a).toBeLessThan(Math.PI);
      expect(sag).toBeLessThanOrEqual(options.linearDeflection);
      expect(turn).toBeLessThanOrEqual(options.angularDeflection);
    }
    await kernel.dispose(body);
  });
});

it.skipIf(!existsSync(binary))(
  'respects chord and tangent limits on extracted conic rims',
  async () => {
    const kernel = await createBzkKernel(readFileSync(binary));
    for (const b of [2, 20]) {
      const profile: Profile = {
        ...frame,
        loops: [
          [
            b === 20
              ? { kind: 'circle', center: { x: 0, y: 0 }, radius: 20 }
              : { kind: 'ellipse', center: { x: 0, y: 0 }, major: { x: 20, y: 0 }, minor: b },
          ],
        ],
      };
      const body = value(await kernel.extrude(profile, 3));
      const options = { linearDeflection: 0.0002, angularDeflection: 0.04 };
      const lines = value(await kernel.extractEdges(body, options));
      const selected = value(await kernel.extractSolidEdges(body, [0], options));
      expect(selected.positions).toEqual(lines.positions);
      const coarse = value(
        await kernel.extractEdges(body, { linearDeflection: 0.1, angularDeflection: 0.3 }),
      );
      expect(coarse.positions.length).toBeLessThan(lines.positions.length);
      expect((await kernel.extractEdges(body, { ...options, angularDeflection: 1e-12 })).ok).toBe(
        false,
      );
      let count = 0,
        maxSag = 0,
        maxTurn = 0;
      for (const [i, start] of lines.polylineStarts.entries()) {
        const end = lines.polylineStarts[i + 1] ?? lines.positions.length;
        if (end - start <= 6) continue;
        count++;
        const angle = (j: number) =>
          Math.atan2(at(lines.positions, j + 1) / b, at(lines.positions, j) / 20);
        for (let j = start + 3; j < end; j += 3) {
          const from = angle(j - 3),
            to = angle(j);
          const delta = Math.atan2(Math.sin(to - from), Math.cos(to - from));
          const mid = from + delta / 2;
          const speed = Math.hypot(20 * Math.sin(mid), b * Math.cos(mid));
          maxSag = Math.max(maxSag, (20 * b * (1 - Math.cos(delta / 2))) / speed);
          const dot = 400 * Math.sin(from) * Math.sin(to) + b * b * Math.cos(from) * Math.cos(to);
          maxTurn = Math.max(maxTurn, Math.atan2(20 * b * Math.abs(Math.sin(delta)), dot));
        }
      }
      expect(count).toBe(2);
      expect.soft(maxSag).toBeLessThanOrEqual(options.linearDeflection);
      expect.soft(maxTurn).toBeLessThanOrEqual(options.angularDeflection);
      expect
        .soft((await kernel.extractEdges(body, { ...options, angularDeflection: NaN })).ok)
        .toBe(false);
      expect
        .soft((await kernel.extractEdges(body, { ...options, linearDeflection: 0 })).ok)
        .toBe(false);
      await kernel.dispose(body);
    }
  },
);

it.skipIf(!existsSync(binary))(
  'keeps conic outline ranges when selecting and restoring STEP parts',
  async () => {
    const kernel = await createBzkKernel(readFileSync(binary));
    for (const scale of [0.1, 1, 100]) {
      const disk: Profile = {
        ...frame,
        loops: [[{ kind: 'circle', center: { x: 0, y: 0 }, radius: 2 * scale }]],
      };
      const oval: Profile = {
        ...frame,
        origin: { ...origin, x: 40 * scale },
        loops: [
          [
            {
              kind: 'ellipse',
              center: { x: 0, y: 0 },
              major: { x: 20 * scale, y: 0 },
              minor: 2 * scale,
            },
          ],
        ],
      };
      const first = value(await kernel.extrude(disk, 4 * scale));
      const second = value(await kernel.extrude(oval, -3 * scale));
      const pair = value(await kernel.compound(first, second)).shape;
      const text = value(await kernel.exportStep(pair));
      for (const id of [first, second, pair]) await kernel.dispose(id);
      for (const linearDeflection of [0.05, 0.005]) {
        for (const angularDeflection of [0.3, 0.08]) {
          const options = { linearDeflection, angularDeflection };
          const body = value(await kernel.importStep(text, { reuse: true }));
          const full = value(await kernel.extractEdges(body, options));
          const ranges = full.solidLines;
          if (!ranges) throw Error('Missing solid ranges');
          expect(ranges).toHaveLength(3);
          await kernel.dispose(body);
          const restored = value(await kernel.importStep(text, { reuse: true }));
          const again = value(await kernel.extractEdges(restored, options));
          expect(again).toEqual(full);
          expect(again.positions.buffer).not.toBe(full.positions.buffer);
          expect(again.polylineStarts.buffer).not.toBe(full.polylineStarts.buffer);
          const reversed = value(await kernel.extractSolidEdges(restored, [1, 0], options));
          const split = at(full.polylineStarts, at(ranges, 1));
          const tail = full.positions.length - split;
          expect(reversed.positions.slice(0, tail)).toEqual(full.positions.slice(split));
          expect(reversed.positions.slice(tail)).toEqual(full.positions.slice(0, split));
          expect(reversed.solidLines).toEqual(
            new Uint32Array([0, at(ranges, 2) - at(ranges, 1), at(ranges, 2)]),
          );
          for (const which of [0, 1]) {
            const part = value(await kernel.extractSolidEdges(restored, [which], options));
            const from = at(ranges, which),
              to = at(ranges, which + 1);
            const start = at(full.polylineStarts, from),
              end = full.polylineStarts[to] ?? full.positions.length;
            expect(part.solidLines).toEqual(new Uint32Array([0, to - from]));
            expect(part.positions).toEqual(full.positions.slice(start, end));
            expect(part.polylineStarts).toEqual(
              full.polylineStarts.slice(from, to).map((n) => n - start),
            );
          }
          await kernel.dispose(restored);
        }
      }
    }
    expect(await kernel.liveShapeCount()).toBe(0);
  },
);

it.skipIf(!existsSync(binary))(
  'bounds cubic rim chords and tangent turns through extrusion and STEP',
  async () => {
    const kernel = await createBzkKernel(readFileSync(binary));
    const start = { x: 0, y: 0 },
      end = { x: 3, y: 0 };
    const arch: Profile = {
      ...frame,
      loops: [
        [
          { kind: 'spline', poles: [start, { x: 1, y: 4 }, { x: 2, y: 4 }, end] },
          { kind: 'line', start: end, end: start },
        ],
      ],
    };
    const part = value(await kernel.extrude(arch, 5));
    const restored = value(await kernel.importStep(value(await kernel.exportStep(part))));
    for (const body of [part, restored]) {
      const coarse = value(
        await kernel.extractEdges(body, { linearDeflection: 0.1, angularDeflection: 0.4 }),
      );
      for (const options of [
        { linearDeflection: 0.0001, angularDeflection: 0.4 },
        { linearDeflection: 0.1, angularDeflection: 0.02 },
      ]) {
        const lines = value(await kernel.extractEdges(body, options));
        expect.soft(lines.positions.length).toBeGreaterThan(coarse.positions.length);
        let count = 0,
          sag = 0,
          turn = 0;
        for (const [i, from] of lines.polylineStarts.entries()) {
          const to = lines.polylineStarts[i + 1] ?? lines.positions.length;
          if (to - from <= 6) continue;
          count++;
          // x=3t, y=12t(1-t), so the maximum distance to a chord occurs at its midpoint.
          for (let j = from + 3; j < to; j += 3) {
            const a = at(lines.positions, j - 3) / 3,
              b = at(lines.positions, j) / 3;
            const slope = 4 * (1 - a - b);
            sag = Math.max(sag, (3 * (b - a) ** 2) / Math.hypot(1, slope));
            turn = Math.max(turn, Math.abs(Math.atan(4 - 8 * a) - Math.atan(4 - 8 * b)));
          }
        }
        expect(count).toBe(2);
        expect.soft(sag).toBeLessThanOrEqual(options.linearDeflection);
        expect.soft(turn).toBeLessThanOrEqual(options.angularDeflection);
      }
      await kernel.dispose(body);
    }
  },
);
