import { existsSync, readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { describe, expect, it } from 'vitest';
import type { KernelResult } from '../errors.js';
import type { GeometryKernel, Profile } from '../kernel.js';
import { createOcctKernel } from '../occt-kernel.js';
import { createBzkKernel } from './bzk-kernel.js';

const binary = fileURLToPath(new URL('../../../../vendor/bzk/bzk.wasm', import.meta.url));
const origin = { x: 0, y: 0, z: 0 };
const normal = { x: 0, y: 0, z: 1 };
const ring: Profile = {
  origin,
  normal,
  xDirection: { x: 1, y: 0, z: 0 },
  loops: [6, 2].map((radius) => [{ kind: 'circle', center: { x: 3, y: 4 }, radius }]),
};
function value<T>(result: KernelResult<T>) {
  if (!result.ok) throw new Error(result.error.message);
  return result.value;
}
const disk = { ...ring, loops: ring.loops.slice(0, 1) };
describe.skipIf(!existsSync(binary))('drafted extrusions', () => {
  for (const distance of [10, -10])
    for (const angle of [10, -10]) {
      it(`drafts a circle by ${angle} degrees over ${distance}`, async () => {
        const occt = await createOcctKernel();
        const k = await createBzkKernel(readFileSync(binary));
        const mass = async (kernel: GeometryKernel) => {
          const id = value(await kernel.extrude(disk, distance, angle));
          const m = value(await kernel.massProperties(id));
          await kernel.dispose(id);
          return m;
        };
        const expected = await mass(occt);
        const r = 6 - Math.abs(distance) * Math.tan((angle * Math.PI) / 180);
        expect(expected.volume).toBeCloseTo(
          (Math.PI * Math.abs(distance) * (36 + 6 * r + r * r)) / 3,
          4,
        );
        const actual = await mass(k);
        expect(actual.volume).toBeCloseTo(expected.volume, 4);
        expect(actual.centre.x).toBeCloseTo(3, 5);
        expect(actual.centre.y).toBeCloseTo(4, 5);
        expect(actual.centre.z).toBeCloseTo(expected.centre.z, 5);
      });
    }

  const corners = [
    { x: 0, y: 0 },
    { x: 12, y: 0 },
    { x: 12, y: 8 },
    { x: 0, y: 8 },
  ];
  const rect: Profile = {
    ...ring,
    loops: [
      corners.map((start, i) => ({
        kind: 'line',
        start,
        end: corners[(i + 1) % 4] as typeof start,
      })),
    ],
  };
  it('keeps the rectangle on its original plane for both pull directions', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const occt = await createOcctKernel();
    for (const h of [-5, 5])
      for (const angle of [-8, 8]) {
        const d = 5 * Math.tan((angle * Math.PI) / 180);
        const expected = 5 * (96 - 20 * d + (4 * d * d) / 3);
        for (const reader of [occt, k]) {
          const id = value(await reader.extrude(rect, h, angle));
          const m = value(await reader.massProperties(id));
          expect(m.volume).toBeCloseTo(expected, 4);
          expect(Math.sign(m.centre.z)).toBe(Math.sign(h));
          await reader.dispose(id);
        }
      }
  });
  it('drafts outer and inner circles in opposite directions and round trips both walls', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const occt = await createOcctKernel();
    for (const distance of [10, -10])
      for (const angle of [2, -2]) {
        const expected = Math.PI * 10 * (32 - 80 * Math.tan((angle * Math.PI) / 180));
        const body = value(await k.extrude(ring, distance, angle));
        const m = value(await k.massProperties(body));
        expect(m.volume).toBeCloseTo(expected, 5);
        expect(m.centre.x).toBeCloseTo(3, 5);
        expect(m.centre.y).toBeCloseTo(4, 5);
        const inset = 10 * Math.tan((angle * Math.PI) / 180);
        const area = Math.PI * (64 - 16 * inset + 16 * Math.hypot(10, inset));
        expect(m.area).toBeCloseTo(area, 5);
        expect(m.centre.z).toBeCloseTo((distance * (16 - (16 * inset) / 3)) / (32 - 8 * inset), 5);
        const step = value(await k.exportStep(body));
        for (const reader of [occt, k]) {
          const back = value(await reader.importStep(step));
          const mass = value(await reader.massProperties(back));
          expect(mass.volume).toBeCloseTo(expected, 4);
          expect(mass.area).toBeCloseTo(area, 4);
          expect(mass.centre.z).toBeCloseTo(m.centre.z, 5);
          await reader.dispose(back);
        }
        await k.dispose(body);
      }
  });
  const circles = (...xs: number[]): Profile => ({
    ...disk,
    loops: [
      ...xs.map((x) => [{ kind: 'circle' as const, center: { x, y: 4 }, radius: 1 }]),
      ...disk.loops,
    ],
  });
  it('accepts multiple offset holes and checks clearances at both ends', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const body = value(await k.extrude(circles(1, 5), 5, 5));
    const d = 5 * Math.tan((5 * Math.PI) / 180);
    expect(value(await k.massProperties(body)).volume).toBeCloseTo(
      Math.PI * 5 * (34 - 8 * d - (d * d) / 3),
      5,
    );
    await k.dispose(body);
    for (const profile of [circles(2, 4.2), circles(7.5), circles(9), circles(2, 3)])
      expect((await k.extrude(profile, 5, 5)).ok).toBe(false);
    expect((await k.extrude(circles(3), 5, -15)).ok).toBe(false);
  });
  const plate = (...xs: number[]): Profile => ({
    ...rect,
    loops: [
      ...xs.map((x) => [{ kind: 'circle' as const, center: { x, y: 4 }, radius: 1 }]),
      ...rect.loops,
    ],
  });
  it('drafts a reverse or forward plate with round bores', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const occt = await createOcctKernel();
    for (const distance of [5, -5])
      for (const angle of [5, -5]) {
        const d = 5 * Math.tan((angle * Math.PI) / 180);
        for (const holes of [[6], [3], [3, 9]]) {
          const expected =
            5 * (96 - 20 * d + (4 * d * d) / 3 - holes.length * Math.PI * (1 + d + (d * d) / 3));
          const body = value(await k.extrude(plate(...holes), distance, angle));
          const ref = value(await occt.extrude(plate(...holes), distance, angle));
          const reference = value(await occt.massProperties(ref));
          await occt.dispose(ref);
          const verify = (mass: typeof reference) => {
            expect(mass.volume).toBeCloseTo(expected, 5);
            expect(mass.area).toBeCloseTo(reference.area, 5);
            expect(mass.centre.x).toBeCloseTo(reference.centre.x, 5);
            expect(mass.centre.z).toBeCloseTo(reference.centre.z, 5);
          };
          verify(value(await k.massProperties(body)));
          const step = value(await k.exportStep(body));
          for (const reader of [occt, k]) {
            const back = value(await reader.importStep(step));
            verify(value(await reader.massProperties(back)));
            await reader.dispose(back);
          }
          await k.dispose(body);
        }
      }
  });
  it('checks sloping sides on a reversed triangular pull in a rotated frame', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const a = { x: 0, y: 0 },
      b = { x: 8, y: 0 },
      c = { x: 0, y: 6 };
    const triangle = (x: number): Profile => ({
      origin: { x: 100, y: 40, z: 30 },
      normal: { x: 1, y: 0, z: 0 },
      xDirection: { x: 0, y: 1, z: 0 },
      loops: [
        [
          { kind: 'line', start: a, end: b },
          { kind: 'line', start: b, end: c },
          { kind: 'line', start: c, end: a },
        ],
        [{ kind: 'circle', center: { x, y: 2 }, radius: 0.5 }],
      ],
    });
    const body = value(await k.extrude(triangle(2), -2, 5));
    const d = 2 * Math.tan((5 * Math.PI) / 180);
    const expected =
      2 * (24 * (1 - d / 2 + (d * d) / 12) - Math.PI * (0.25 + 0.5 * d + (d * d) / 3));
    const m = value(await k.massProperties(body));
    expect(m.volume).toBeCloseTo(expected, 5);
    expect(m.centre.x).toBeLessThan(100);
    await k.dispose(body);
    expect((await k.extrude(triangle(4.2), -2, 5)).ok).toBe(false);
  });
  it('refuses bores reaching another wall at either end', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    for (const xs of [[1], [1.5], [10.5], [3, 5.5], [2, 2], [13]])
      for (const distance of [5, -5])
        expect((await k.extrude(plate(...xs), distance, 5)).ok).toBe(false);
    expect((await k.extrude(plate(0.9), 5, -5)).ok).toBe(false);
  });
  it('keeps both solids when drafted regions touch along just one rim', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const occt = await createOcctKernel();
    for (const distance of [5, -5])
      for (const reverse of [false, true]) {
        const centre = { ...ring, loops: ring.loops.slice(1) };
        const union = async (reader: GeometryKernel) => {
          const a = value(await reader.extrude(ring, distance, 2));
          const b = value(await reader.extrude(centre, distance, 2));
          const id = value(await (reverse ? reader.fuse(b, a) : reader.fuse(a, b))).shape;
          expect(value(await reader.solidFaceGroups(id))).toHaveLength(2);
          expect(value(await reader.describeFaces(id))).toHaveLength(7);
          const m = value(await reader.massProperties(id));
          if (reader === k && !reverse) {
            const step = value(await k.exportStep(id));
            for (const importer of [occt, k]) {
              const back = value(await importer.importStep(step));
              expect(value(await importer.solidFaceGroups(back))).toHaveLength(2);
              expect(value(await importer.massProperties(back)).volume).toBeCloseTo(m.volume, 5);
              await importer.dispose(back);
            }
          }
          for (const s of [a, b, id]) await reader.dispose(s);
          return m;
        };
        const ref = await union(occt),
          actual = await union(k);
        expect(actual.volume).toBeCloseTo(ref.volume, 5);
        expect(actual.area).toBeCloseTo(ref.area, 5);
        expect(actual.centre.z).toBeCloseTo(ref.centre.z, 5);
      }
  });
  it('joins overlapping drafts with two base and three end faces', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const occt = await createOcctKernel();
    for (const distance of [5, -5])
      for (const reverse of [false, true]) {
        const fuse = async (reader: GeometryKernel) => {
          const a = value(await reader.extrude(ring, distance, -2));
          const b = value(
            await reader.extrude({ ...ring, loops: ring.loops.slice(1) }, distance, -2),
          );
          const joined = value(await (reverse ? reader.fuse(b, a) : reader.fuse(a, b)));
          const id = joined.shape;
          expect(value(await reader.solidFaceGroups(id))).toHaveLength(1);
          const faces = value(await reader.describeFaces(id));
          // OCCT leaves the ring where the two ends overlap a face of its own.
          expect(faces).toHaveLength(reader === k ? 5 : 6);
          const areas = value(await reader.measureFaces(faces.map((f) => f.id)))
            .map((m) => m.area)
            .sort((a, b) => a - b);
          const mass = value(await reader.massProperties(id));
          if (reader === k) {
            const { modified, deleted, generated, unchanged } = joined.evolution;
            expect(deleted).toHaveLength(1);
            const hashes = [...unchanged, ...generated, ...modified.flatMap((f) => f.to)];
            expect(new Set(hashes)).toEqual(new Set(faces.map((f) => f.hash)));
            const step = value(await reader.exportStep(id));
            for (const importer of [occt, k]) {
              const back = value(await importer.importStep(step));
              expect(value(await importer.solidFaceGroups(back))).toHaveLength(1);
              expect(value(await importer.massProperties(back)).volume).toBeCloseTo(mass.volume, 5);
              await importer.dispose(back);
            }
          }
          for (const s of [a, b, id]) await reader.dispose(s);
          return { areas, mass };
        };
        const ref = await fuse(occt),
          actual = await fuse(k);
        expect(actual.mass.volume).toBeCloseTo(ref.mass.volume, 5);
        expect(actual.mass.area).toBeCloseTo(ref.mass.area, 5);
        expect(actual.mass.centre.z).toBeCloseTo(ref.mass.centre.z, 5);
      }
  });
  it('fills one bore of an expanding plate without removing neighbouring bores', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const occt = await createOcctKernel();
    for (const distance of [5, -5])
      for (const holes of [[6], [3, 9]]) {
        const centre = holes[0] as number;
        const tool: Profile = {
          ...rect,
          loops: [[{ kind: 'circle', center: { x: centre, y: 4 }, radius: 1 }]],
        };
        const fuse = async (reader: GeometryKernel) => {
          const a = value(await reader.extrude(plate(...holes), distance, -5));
          const b = value(await reader.extrude(tool, distance, -5));
          const joined = value(await (distance > 0 ? reader.fuse(a, b) : reader.fuse(b, a)));
          const id = joined.shape;
          expect(value(await reader.solidFaceGroups(id))).toHaveLength(1);
          const faces = value(await reader.describeFaces(id));
          expect(faces).toHaveLength((reader === k ? 7 : 8) + holes.length);
          const mass = value(await reader.massProperties(id));
          if (reader === k) {
            const { modified, deleted, generated, unchanged } = joined.evolution;
            expect(deleted).toHaveLength(1);
            const hashes = [...unchanged, ...generated, ...modified.flatMap((f) => f.to)];
            expect(new Set(hashes)).toEqual(new Set(faces.map((f) => f.hash)));
            const step = value(await reader.exportStep(id));
            for (const importer of [occt, k]) {
              const back = value(await importer.importStep(step));
              expect(value(await importer.massProperties(back)).volume).toBeCloseTo(mass.volume, 5);
              await importer.dispose(back);
            }
          }
          for (const s of [a, b, id]) await reader.dispose(s);
          return mass;
        };
        const ref = await fuse(occt),
          actual = await fuse(k);
        expect(actual.volume).toBeCloseTo(ref.volume, 5);
        expect(actual.area).toBeCloseTo(ref.area, 5);
        expect(actual.centre.x).toBeCloseTo(ref.centre.x, 5);
        expect(actual.centre.z).toBeCloseTo(ref.centre.z, 5);
      }
  });
  it('never clips a plug that protrudes through a sloping plate wall', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const a = value(await k.extrude(plate(6), 5, -5));
    const b = value(
      await k.extrude(
        { ...rect, loops: [[{ kind: 'circle', center: { x: 6, y: 4 }, radius: 1 }]] },
        5,
        -40,
      ),
    );
    const joined = await k.fuse(a, b);
    if (joined.ok) {
      const d = 5 * Math.tan((5 * Math.PI) / 180);
      const full = 5 * (96 + 20 * d + (4 * d * d) / 3);
      expect(value(await k.massProperties(joined.value.shape)).volume).toBeGreaterThan(full + 1e-4);
      await k.dispose(joined.value.shape);
    }
    await k.dispose(a);
    await k.dispose(b);
  });
  const opening = (left: number, right: number) => {
    const pts = [
      { x: left, y: 2 },
      { x: right, y: 2 },
      { x: right, y: 6 },
      { x: left, y: 6 },
    ];
    return pts.map((start, i) => ({
      kind: 'line' as const,
      start,
      end: pts[(i + 1) % 4] as typeof start,
    }));
  };
  it('tapers the inside of a polygonal frame opposite the outside', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const occt = await createOcctKernel();
    for (const angle of [5, -5])
      for (const distance of [5, -5]) {
        const loops = [...rect.loops, opening(3, 9)];
        const ref = value(await occt.extrude({ ...rect, loops }, distance, angle));
        const reference = value(await occt.massProperties(ref));
        await occt.dispose(ref);
        const id = value(await k.extrude({ ...rect, loops: loops.reverse() }, distance, angle));
        expect(value(await k.describeFaces(id))).toHaveLength(10);
        const actual = value(await k.massProperties(id));
        expect(actual.volume).toBeCloseTo(5 * (72 - 150 * Math.tan((angle * Math.PI) / 180)), 5);
        expect(actual.area).toBeCloseTo(reference.area, 5);
        expect(actual.centre.z).toBeCloseTo(reference.centre.z, 5);
        const step = value(await k.exportStep(id));
        for (const reader of [occt, k]) {
          const back = value(await reader.importStep(step));
          expect(value(await reader.massProperties(back)).volume).toBeCloseTo(reference.volume, 5);
          await reader.dispose(back);
        }
        await k.dispose(id);
      }
    // Walls that run into each other on the way; an opening beside the plate is a body of its own.
    for (const hole of [opening(0.5, 9), opening(3, 14)]) {
      expect((await k.extrude({ ...rect, loops: [...rect.loops, hole] }, 5, 5)).ok).toBe(false);
    }
  });
  it('says how far the walls can lean when they cannot lean as far as asked', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const disc = {
      ...rect,
      loops: [[{ kind: 'circle' as const, center: { x: 0, y: 0 }, radius: 1 }]],
    };
    const made = await k.extrude(disc, 20, 5);
    // The disc is a tip at atan(1 / 20), 2.86 degrees.
    expect(made).toMatchObject({ ok: false });
    if (!made.ok) expect(made.error.message).toMatch(/Up to 2\.8° fits\.$/);
    expect((await k.extrude(disc, 20, 2.8)).ok).toBe(true);
  });
  it('keeps separated polygonal openings and refuses colliding ones', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const pair = (x: number) => ({
      ...rect,
      loops: [opening(2, 5), ...rect.loops, opening(x, 10)],
    });
    const body = value(await k.extrude(pair(7), 5, 5));
    const d = 5 * Math.tan((5 * Math.PI) / 180);
    expect(value(await k.massProperties(body)).volume).toBeCloseTo(
      5 * (72 - 34 * d - (4 * d * d) / 3),
      5,
    );
    await k.dispose(body);
    expect((await k.extrude(pair(5.5), 5, 5)).ok).toBe(false);
  });
  it('rejects collapsed ends and unsupported holes', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    for (const profile of [disk, rect, ring])
      expect((await k.extrude(profile, 10, 45)).ok).toBe(false);
    expect((await k.extrude({ ...rect, loops: [...rect.loops, ...disk.loops] }, 10, 2)).ok).toBe(
      false,
    );
    expect((await k.extrude(disk, 10, NaN)).ok).toBe(false);
  });
});
