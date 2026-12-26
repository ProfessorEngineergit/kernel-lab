import { existsSync, readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { beforeAll, describe, expect, it } from 'vitest';
import type { KernelResult } from '../errors.js';
import type { GeometryKernel, Profile } from '../kernel.js';
import { createOcctKernel } from '../occt-kernel.js';
import type { ShapeId } from '../types.js';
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
describe.skipIf(!existsSync(binary))('bzk operations', () => {
  let kernel: GeometryKernel;
  beforeAll(async () => {
    kernel = await createBzkKernel(readFileSync(binary));
  });
  it('pulls both caps with the hole intact and refuses a curved wall', async () => {
    const body = value(await kernel.extrude(ring, 10));
    const faces = value(await kernel.describeFaces(body));
    expect(faces).toHaveLength(4);
    for (const face of faces) {
      if (face.surfaceType === 'plane') {
        const plane = value(await kernel.facePlane(face.id));
        for (const distance of [3, -4]) {
          const tool = value(await kernel.extrudeFace(face.id, distance));
          const mass = value(await kernel.massProperties(tool));
          expect(mass.volume).toBeCloseTo(Math.PI * (36 - 4) * Math.abs(distance), 6);
          expect(mass.centre.z).toBeCloseTo(plane.origin.z + (plane.normal.z * distance) / 2, 5);
          await kernel.dispose(tool);
        }
        expect((await kernel.extrudeFace(face.id, 0)).ok).toBe(false);
      } else expect((await kernel.extrudeFace(face.id, 2)).ok).toBe(false);
      await kernel.dispose(face.id);
    }
    await kernel.dispose(body);
  });
  it('splits a tube into two solids and tracks both halves of each wall', async () => {
    const body = value(await kernel.extrude(ring, 10));
    const result = value(await kernel.splitByPlane(body, { ...origin, z: 3 }, normal));
    expect(value(await kernel.solidFaceGroups(result.shape))).toHaveLength(2);
    expect(result.evolution.modified.filter((m) => m.to.length === 2)).toHaveLength(2);
    expect(value(await kernel.massProperties(result.shape)).volume).toBeCloseTo(320 * Math.PI, 6);
    expect((await kernel.splitByPlane(body, origin, origin)).ok).toBe(false);
  });
  it('reflects a tube in an offset plane without turning it inside out', async () => {
    const body = value(await kernel.extrude(ring, 10));
    const result = value(await kernel.mirror(body, { ...origin, x: 1 }, { ...origin, x: 2 }));
    const mass = value(await kernel.massProperties(result.shape));
    expect(mass.volume).toBeCloseTo(320 * Math.PI, 6);
    const stl = value(await kernel.exportStl(result.shape));
    const data = new DataView(stl.buffer, stl.byteOffset);
    let volume = 0;
    for (let at = 96; at < data.byteLength; at += 50) {
      const v = (i: number) => data.getFloat32(at + 4 * i, true);
      volume +=
        (v(0) * (v(4) * v(8) - v(5) * v(7)) +
          v(1) * (v(5) * v(6) - v(3) * v(8)) +
          v(2) * (v(3) * v(7) - v(4) * v(6))) /
        6;
    }
    // Chords approximate the circular walls. A reversed shell gives a negative sum.
    expect(volume / mass.volume).toBeCloseTo(1, 1);
    expect(mass.centre.x).toBeCloseTo(-1, 4);
    expect(value(await kernel.exportStep(result.shape))).toContain('CYLINDRICAL_SURFACE');
  });
  it('scales about a fixed point and rejects a collapsed body', async () => {
    const body = value(await kernel.extrude(ring, 10));
    const result = value(await kernel.scale(body, { ...origin, z: 2 }, 2));
    const mass = value(await kernel.massProperties(result.shape));
    expect(mass.volume).toBeCloseTo(8 * 320 * Math.PI, 6);
    expect(mass.centre.z).toBeCloseTo(8, 5);
    expect((await kernel.scale(body, origin, 0)).ok).toBe(false);
  });
  it('writes a binary STL with the requested mesh', async () => {
    const body = value(await kernel.extrude(ring, 10));
    const data = value(await kernel.exportStl(body));
    const count = new DataView(data.buffer, data.byteOffset).getUint32(80, true);
    expect(count).toBeGreaterThan(0);
    expect(count).toBe(value(await kernel.tessellate(body)).indices.length / 3);
    expect(data.length).toBe(84 + 50 * count);
  });
  it('turns an axial semicircle and a separate disk into closed round solids', async () => {
    const axis = { ...origin, y: 1 };
    const centre = { ...origin, y: 4 };
    const a = { x: 0, y: 1 },
      b = { x: 0, y: 7 };
    const ball: Profile = {
      ...ring,
      loops: [
        [
          { kind: 'arc', start: a, mid: { x: 3, y: 4 }, end: b },
          { kind: 'line', start: b, end: a },
        ],
      ],
    };
    const disk = (x: number): Profile => ({
      ...ring,
      loops: [[{ kind: 'circle', center: { x, y: 4 }, radius: 2 }]],
    });
    const occt = await createOcctKernel();
    for (const [profile, radius, volume, area] of [
      [ball, 3, 36 * Math.PI, 36 * Math.PI],
      [disk(-8), 10, 64 * Math.PI ** 2, 64 * Math.PI ** 2],
    ] as const) {
      const shape = value(await kernel.revolve(profile, origin, axis, -2 * Math.PI));
      const mass = value(await kernel.massProperties(shape));
      expect(mass.volume).toBeCloseTo(volume, 6);
      expect(mass.area).toBeCloseTo(area, 6);
      for (const k of ['x', 'y', 'z'] as const) expect(mass.centre[k]).toBeCloseTo(centre[k], 9);
      const box = value(await kernel.bounds(shape));
      expect(box.max.x).toBeCloseTo(radius, 6);
      expect(box.min.z).toBeCloseTo(-radius, 6);
      const mesh = value(await kernel.tessellate(shape));
      expect(mesh.indices.length).toBeGreaterThan(12);
      expect(mesh.positions.every(Number.isFinite)).toBe(true);
      const step = value(await kernel.exportStep(shape));
      const read = value(await occt.importStep(step));
      expect(value(await occt.massProperties(read)).volume).toBeCloseTo(volume, 4);
      const back = value(await kernel.importStep(step));
      expect(value(await kernel.massProperties(back)).volume).toBeCloseTo(volume, 4);
    }
    const tilted: Profile = {
      ...ring,
      origin: { x: 12, y: -1, z: 5 },
      normal: { x: 0, y: -0.8, z: 0.6 },
      loops: [[{ kind: 'circle', center: { x: 7, y: 0 }, radius: 1.5 }]],
    };
    const tube = value(
      await kernel.revolve(tilted, tilted.origin, { x: 0, y: 0.6, z: 0.8 }, 2 * Math.PI),
    );
    const props = value(await kernel.massProperties(tube));
    expect(props.volume).toBeCloseTo(2 * Math.PI ** 2 * 7 * 1.5 ** 2, 6);
    expect(props.area).toBeCloseTo(4 * Math.PI ** 2 * 7 * 1.5, 6);
    expect(value(await kernel.bounds(tube)).max.z).toBeCloseTo(5 + 7 * 0.6 + 1.5, 6);
    for (const x of [0, 1, 2])
      expect((await kernel.revolve(disk(x), origin, axis, 2 * Math.PI)).ok).toBe(false);
    expect((await kernel.revolve(ball, { ...origin, x: 1 }, axis, 2 * Math.PI)).ok).toBe(false);
  });
  it('turns axial triangles and trapezoids into cones without a cap at the apex', async () => {
    const occt = await createOcctKernel();
    const axis = { ...origin, y: 1 };
    for (const top of [0, 2, 7]) {
      const corners = [
        { x: 0, y: -1 },
        { x: 5, y: -1 },
        ...(top ? [{ x: top, y: 11 }] : []),
        { x: 0, y: 11 },
      ];
      const profile: Profile = {
        ...ring,
        loops: [
          corners.map((start, i) => ({
            kind: 'line',
            start,
            end: corners[(i + 1) % corners.length] as typeof start,
          })),
        ],
      };
      const expected = 4 * Math.PI * (25 + 5 * top + top * top);
      const area = Math.PI * (25 + top * top + (5 + top) * Math.hypot(12, 5 - top));
      for (const angle of [2 * Math.PI, -2 * Math.PI]) {
        const body = value(await kernel.revolve(profile, origin, axis, angle));
        const mass = value(await kernel.massProperties(body));
        expect(mass.volume).toBeCloseTo(expected, 5);
        expect(mass.area).toBeCloseTo(area, 5);
        expect(mass.centre.y).toBeCloseTo(
          -1 + (3 * (25 + 10 * top + 3 * top * top)) / (25 + 5 * top + top * top),
          5,
        );
        expect(value(await kernel.describeFaces(body))).toHaveLength(top ? 3 : 2);
        expect(value(await kernel.tessellate(body)).indices.length).toBeGreaterThan(12);
        const step = value(await kernel.exportStep(body));
        for (const reader of [kernel, occt]) {
          const back = value(await reader.importStep(step));
          expect(value(await reader.massProperties(back)).volume).toBeCloseTo(expected, 4);
        }
      }
      expect((await kernel.revolve(profile, { ...origin, x: 1 }, axis, 2 * Math.PI)).ok).toBe(
        false,
      );
    }
  });
  it('turns a rectangle about Y in either direction, fully or in part', async () => {
    const points = [
      { x: 2, y: 1 },
      { x: 6, y: 1 },
      { x: 6, y: 11 },
      { x: 2, y: 11 },
    ];
    const section: Profile = {
      ...ring,
      loops: [
        points.map((start, i) => ({
          kind: 'line',
          start,
          end: points[(i + 1) % 4] as typeof start,
        })),
      ],
    };
    const axis = { ...origin, y: 1 };
    for (const angle of [2 * Math.PI, Math.PI / 2, -Math.PI / 2]) {
      const body = value(await kernel.revolve(section, origin, axis, angle));
      const limits = value(await kernel.bounds(body));
      expect(limits.min.x).toBeCloseTo(angle > Math.PI ? -6 : 0, 7);
      expect(limits.max.x).toBeCloseTo(6, 7);
      expect(limits.min.z).toBeCloseTo(angle > 0 ? -6 : 0, 7);
      expect(limits.max.z).toBeCloseTo(angle < 0 || angle > Math.PI ? 6 : 0, 7);
      const mass = value(await kernel.massProperties(body));
      expect(mass.volume).toBeCloseTo(((36 - 4) * 10 * Math.abs(angle)) / 2, 6);
      expect(mass.centre.y).toBeCloseTo(6, 5);
      if (Math.abs(angle) < Math.PI) expect(Math.sign(mass.centre.z)).toBe(-Math.sign(angle));
    }
    expect((await kernel.revolve(section, { ...origin, x: 3 }, axis, Math.PI)).ok).toBe(false);
  });
  it('bounds curved sweeps at their extrema between mesh vertices', async () => {
    const ellipse: Profile = {
      ...ring,
      origin: { x: 11, y: -3, z: 8 },
      normal: { x: 0, y: 0.6, z: 0.8 },
      loops: [[{ kind: 'ellipse', center: { x: 0, y: 0 }, major: { x: 3, y: 4 }, minor: 2 }]],
    };
    const body = value(await kernel.extrude(ellipse, -5));
    const dx = Math.hypot(3, 1.6);
    const dy = Math.hypot(4, 1.2);
    for (const shape of [
      body,
      value(await kernel.importStep(value(await kernel.exportStep(body)))),
    ]) {
      const box = value(await kernel.bounds(shape));
      expect.soft(box.min.x).toBeCloseTo(11 - dx, 7);
      expect.soft(box.max.x).toBeCloseTo(11 + dx, 7);
      expect.soft(box.min.y).toBeCloseTo(-6 - 0.8 * dy, 7);
      expect.soft(box.max.y).toBeCloseTo(-3 + 0.8 * dy, 7);
      expect.soft(box.min.z).toBeCloseTo(4 - 0.6 * dy, 7);
      expect.soft(box.max.z).toBeCloseTo(8 + 0.6 * dy, 7);
    }

    const start = { x: 0, y: 0 };
    const end = { x: 4, y: 0 };
    const arch: Profile = {
      ...ring,
      loops: [
        [
          { kind: 'spline', poles: [start, { x: 0, y: 4 }, { x: 3, y: 2 }, end] },
          { kind: 'line', start: end, end: start },
        ],
      ],
    };
    // y(t) = 12t - 18t² + 6t³ peaks at t = 1 - 1/sqrt(3).
    const box = value(await kernel.bounds(value(await kernel.extrude(arch, 2))));
    expect(box.max.y).toBeCloseTo(4 / Math.sqrt(3), 7);
  });
  it('sweeps an ellipse and a cubic arch as exact curves', async () => {
    const occt = await createOcctKernel();
    const base = { x: 0, y: 0 };
    const end = { x: 4, y: 0 };
    const ellipse: Profile = {
      ...ring,
      loops: [[{ kind: 'ellipse', center: base, major: { x: 0, y: 5 }, minor: 2 }]],
    };
    const arch: Profile = {
      ...ring,
      loops: [
        [
          { kind: 'spline', poles: [base, { x: 0, y: 4 }, { x: 4, y: 4 }, end] },
          { kind: 'line', start: end, end: base },
        ],
      ],
    };
    // The arch has x=12t²-8t³, y=12t(1-t), integral y dx = 48/5.
    for (const [profile, area, curve] of [
      [ellipse, 10 * Math.PI, 'ELLIPSE'],
      [arch, 48 / 5, 'B_SPLINE_CURVE'],
    ] as const) {
      const body = value(await kernel.extrude(profile, 3));
      const step = value(await kernel.exportStep(body));
      expect(step).toContain(curve);
      const read = value(await occt.importStep(step));
      expect(value(await occt.massProperties(read)).volume).toBeCloseTo(area * 3, 5);
      await occt.dispose(read);
      const mass = value(await kernel.massProperties(body));
      // For the arch, the curved edge has length 8 and the base length 4.
      // Its first area moment about x is integral y² dx / 2 = 432/35.
      const curved = profile === arch;
      // Integrate speed over one full turn for the ellipse perimeter.
      const dt = (2 * Math.PI) / 4096;
      let perimeter = 0;
      for (let i = 0; i < 4096; i++)
        perimeter += dt * Math.hypot(5 * Math.sin(i * dt), 2 * Math.cos(i * dt));
      const expectedArea = 2 * area + 3 * (curved ? 8 + 4 : perimeter);
      expect.soft(mass.area).toBeCloseTo(expectedArea, 5);
      const imported = value(await kernel.importStep(step));
      const afterImport = value(await kernel.massProperties(imported));
      expect.soft(afterImport.area).toBeCloseTo(expectedArea, 5);
      expect.soft(afterImport.volume).toBeCloseTo(area * 3, 6);
      expect.soft(afterImport.centre.y).toBeCloseTo(curved ? 9 / 7 : 0, 6);
      expect.soft(mass.centre.x).toBeCloseTo(curved ? 2 : 0, 6);
      expect.soft(mass.centre.y).toBeCloseTo(curved ? 9 / 7 : 0, 6);
      expect.soft(mass.centre.z).toBeCloseTo(1.5, 6);
      const faces = value(await kernel.describeFaces(body));
      const measures = value(await kernel.measureFaces(faces.map((face) => face.id)));
      expect.soft(measures.reduce((sum, m) => sum + m.area, 0)).toBeCloseTo(expectedArea, 5);
      expect(mass.volume).toBeCloseTo(area * 3, 6);
      const tilted = {
        ...profile,
        origin: { x: 17, y: -11, z: 13 },
        normal: { x: 0, y: 0.6, z: 0.8 },
      };
      const reverse = value(await kernel.extrude(tilted, -7));
      const tiltedMass = value(await kernel.massProperties(reverse));
      expect(tiltedMass.volume).toBeCloseTo(area * 7, 6);
      expect(tiltedMass.area).toBeCloseTo(2 * area + 7 * (curved ? 12 : perimeter), 5);
      const y = curved ? 9 / 7 : 0;
      expect(tiltedMass.centre.x).toBeCloseTo(17 + (curved ? 2 : 0), 6);
      expect(tiltedMass.centre.y).toBeCloseTo(-11 + 0.8 * y - 0.6 * 3.5, 6);
      expect(tiltedMass.centre.z).toBeCloseTo(13 - 0.6 * y - 0.8 * 3.5, 6);
      for (const [i, face] of faces.entries()) {
        const facts = value(await kernel.measureShape(face.id));
        if (facts.kind !== 'face') throw new Error('Missing sweep face');
        expect(facts.area).toBeCloseTo(measures[i]?.area ?? Number.NaN, 6);
        if (face.surfaceType === 'plane' && Math.abs(facts.normal?.z ?? 0) > 0.99) {
          expect(facts.area).toBeCloseTo(area, 6);
          expect(facts.centre.y).toBeCloseTo(y, 6);
        }
      }
    }
  });
  it('measures the planar annuli, cylindrical walls and circular edges', async () => {
    const body = value(await kernel.extrude(ring, 10));
    const mass = value(await kernel.massProperties(body));
    expect.soft(mass.area).toBeCloseTo(224 * Math.PI, 6);
    const faces = value(await kernel.describeFaces(body));
    const measures = value(await kernel.measureFaces(faces.map((face) => face.id)));
    expect.soft(measures.reduce((sum, m) => sum + m.area, 0)).toBeCloseTo(224 * Math.PI, 6);
    for (const face of faces) {
      const facts = value(await kernel.measureShape(face.id));
      if (facts.kind !== 'face') throw new Error('missing face');
      const cyl = value(await kernel.faceCylinder(face.id));
      if (face.surfaceType === 'plane') {
        expect(cyl).toBeNull();
        expect(facts.area).toBeCloseTo(32 * Math.PI, 6);
        expect(Math.abs(facts.normal?.z ?? 0)).toBe(1);
      } else {
        expect(cyl?.height).toBeCloseTo(10, 6);
        expect(cyl?.inward).toBe(cyl?.radius === 2);
        expect(facts.area).toBeCloseTo(20 * Math.PI * (cyl?.radius ?? 0), 6);
      }
      expect(facts.centre.x).toBeCloseTo(3, 6);
      expect(facts.centre.y).toBeCloseTo(4, 6);
    }
    const edges = value(await kernel.subShapes(body, 'edge'));
    expect(edges).toHaveLength(4);
    for (const id of edges) {
      const facts = value(await kernel.measureShape(id));
      if (facts.kind !== 'edge') throw new Error('missing edge');
      expect(facts.closed).toBe(true);
      expect(facts.length).toBeCloseTo(2 * Math.PI * (facts.radius ?? 0), 6);
    }
  });
  it('distinguishes a gap, end contact and penetration', async () => {
    const a = value(await kernel.extrude(ring, 10));
    for (const [z, want] of [
      [11, 'apart'],
      [10, 'touching'],
      [9, 'overlapping'],
    ] as const) {
      const b = value(await kernel.translate(a, { ...origin, z })).shape;
      expect(value(await kernel.contact(a, b))).toBe(want);
    }
  });
  it('keeps the caps of a plug separate from coplanar annular faces', async () => {
    const tube = value(await kernel.extrude(ring, 10));
    const plug = value(
      await kernel.extrude(
        { ...ring, loops: [[{ kind: 'circle', center: { x: 3, y: 4 }, radius: 1 }]] },
        10,
      ),
    );
    const result = value(await kernel.fuse(tube, plug));
    // Two solids side by side: the first keeps its faces, the second's are new to it.
    expect(value(await kernel.solidFaceGroups(result.shape))).toHaveLength(2);
    expect(result.evolution.unchanged).toEqual(value(await kernel.faceHashes(tube)));
    expect(result.evolution.generated).toHaveLength(3);
    expect(result.evolution.modified).toEqual([]);
    expect(result.evolution.deleted).toEqual([]);
    expect(value(await kernel.massProperties(result.shape)).volume).toBeCloseTo(330 * Math.PI, 6);
  });
  it('tracks both sets of caps when splitting concentric solids', async () => {
    const tube = value(await kernel.extrude(ring, 10));
    const plug = value(
      await kernel.extrude(
        { ...ring, loops: [[{ kind: 'circle', center: { x: 3, y: 4 }, radius: 1 }]] },
        10,
      ),
    );
    const pair = value(await kernel.compound(tube, plug)).shape;
    const result = value(await kernel.splitByPlane(pair, { ...origin, z: 4 }, normal));
    expect(result.evolution.deleted).toEqual([]);
    expect(result.evolution.generated).toHaveLength(4);
  });
  it('keeps the plug caps when blending a plug inside a bore', async () => {
    const tube = value(await kernel.extrude(ring, 10));
    const points = [
      { x: 2, y: 3 },
      { x: 4, y: 3 },
      { x: 4, y: 5 },
      { x: 2, y: 5 },
    ];
    const plug = value(
      await kernel.extrude(
        {
          ...ring,
          loops: [
            points.map((start, i) => ({
              kind: 'line',
              start,
              end: points[(i + 1) % 4] as typeof start,
            })),
          ],
        },
        10,
      ),
    );
    const pair = value(await kernel.compound(tube, plug)).shape;
    const edges = value(await kernel.subShapes(pair, 'edge'));
    for (const edge of edges) {
      const facts = value(await kernel.measureShape(edge));
      if (facts.kind === 'edge' && facts.curve === 'line' && facts.length === 10) {
        const result = value(await kernel.fillet(pair, [edge], 0.25));
        expect(result.evolution.deleted).toEqual([]);
        expect(result.evolution.generated).toHaveLength(1);
        return;
      }
    }
    throw new Error('Missing vertical plug edge');
  });
  it('measures a quarter-round without classifying it as a complete cylinder', async () => {
    const points = [
      { x: 0, y: 0 },
      { x: 40, y: 0 },
      { x: 40, y: 20 },
      { x: 0, y: 20 },
    ];
    const box = value(
      await kernel.extrude(
        {
          ...ring,
          loops: [
            points.map((start, i) => ({
              kind: 'line',
              start,
              end: points[(i + 1) % 4] as typeof start,
            })),
          ],
        },
        15,
      ),
    );
    for (const id of value(await kernel.subShapes(box, 'edge'))) {
      const facts = value(await kernel.measureShape(id));
      if (facts.kind !== 'edge' || facts.length !== 20) continue;
      const rounded = value(await kernel.fillet(box, [id], 2)).shape;
      const wall = value(await kernel.describeFaces(rounded)).find(
        (f) => f.surfaceType === 'cylinder',
      );
      if (!wall) throw new Error('Missing round');
      expect(value(await kernel.faceCylinder(wall.id))).toBeNull();
      const m = value(await kernel.measureShape(wall.id));
      expect(m.kind === 'face' && m.area).toBeCloseTo(20 * Math.PI, 6);
      expect(m.radius).toBeCloseTo(2, 6);
      return;
    }
    throw new Error('Missing edge');
  });
  it('refuses a hollow tube whose offset bore consumes the outer wall', async () => {
    const body = value(await kernel.extrude(ring, 10));
    const faces = value(await kernel.describeFaces(body));
    const top = faces.find((f) => f.surfaceType === 'plane');
    if (!top) throw new Error('Missing cap');
    // The remaining radial gap is (6-t)-(2+t). At t=2 it closes.
    const safe = value(await kernel.shell(body, [top.id], 1));
    expect(value(await kernel.massProperties(safe.shape)).volume).toBeCloseTo(
      Math.PI * (320 - 9 * (25 - 9)),
      5,
    );
    for (const thickness of [2.1, 2])
      expect((await kernel.shell(body, [top.id], thickness)).ok).toBe(false);
  });
  it('rounds each circular rim of an imported cylinder', async () => {
    const file = new URL('../../../../e2e/fixtures-files/cylinder-r10-h10.step', import.meta.url);
    const body = value(await kernel.importStep(readFileSync(file, 'utf8')));
    const edges = value(await kernel.subShapes(body, 'edge'));
    expect(edges).toHaveLength(2);
    for (const id of edges) {
      const result = value(await kernel.fillet(body, [id], 1));
      const expected = Math.PI * (1000 - 20 * (1 - Math.PI / 4) + 5 / 3 - Math.PI / 2);
      expect(value(await kernel.massProperties(result.shape)).volume).toBeCloseTo(expected, 5);
    }
  });
  it('blends either end of a bore or boss and survives a STEP round trip', async () => {
    const occt = await createOcctKernel();
    const body = value(await kernel.extrude(ring, 10));
    const edges = value(await kernel.subShapes(body, 'edge'));
    expect(edges).toHaveLength(4);
    for (const id of edges) {
      const facts = value(await kernel.measureShape(id));
      if (facts.kind !== 'edge' || !facts.radius) throw new Error('Missing circular edge');
      const r = facts.radius;
      for (const mode of ['fillet', 'chamfer'] as const) {
        const result = value(await kernel[mode](body, [id], 1));
        // Integrate 2r delta ± delta² over the last millimetre. For the round
        // delta=1-sqrt(1-z²), for the bevel delta=z.
        const [first, second] =
          mode === 'fillet' ? [1 - Math.PI / 4, 5 / 3 - Math.PI / 2] : [0.5, 1 / 3];
        const expected = Math.PI * (320 - 2 * r * first - (r === 2 ? second : -second));
        expect(value(await kernel.massProperties(result.shape)).volume).toBeCloseTo(expected, 5);
        const step = value(await kernel.exportStep(result.shape));
        const read = value(await occt.importStep(step));
        expect(value(await occt.massProperties(read)).volume).toBeCloseTo(expected, 5);
        await occt.dispose(read);
      }
    }
  });
  it('says what would have fitted', async () => {
    const said = (r: { ok: boolean; error?: { message: string } }) =>
      r.ok ? 'made' : (r.error?.message ?? '');
    // Two edges of a 4 mm wall: rounds meet at 2 mm.
    const corners = [
      { x: 0, y: 0 },
      { x: 20, y: 0 },
      { x: 20, y: 4 },
      { x: 0, y: 4 },
    ];
    const sides = corners.map((start, k) => ({
      kind: 'line' as const,
      start,
      end: corners[(k + 1) % 4] ?? start,
    }));
    const wall = value(await kernel.extrude({ ...ring, loops: [sides] }, 10));
    const top: ShapeId[] = [];
    for (const id of value(await kernel.subShapes(wall, 'edge'))) {
      const box = value(await kernel.bounds(id));
      if (box.min.z > 9.999 && box.max.x - box.min.x > 19) top.push(id);
    }
    expect(top).toHaveLength(2);
    expect(said(await kernel.fillet(wall, top, 3))).toMatch(
      /3 mm round.* up to (2|1\.9) mm fits\./,
    );
    expect(said(await kernel.chamfer(wall, top, 3))).toMatch(
      /3 mm bevel.* up to (2|1\.9) mm fits\./,
    );
    const lid = value(await kernel.subShapes(wall, 'face')).slice(-1);
    expect(said(await kernel.shell(wall, lid, 6))).toMatch(/6 mm walls.* Up to [\d.]+ mm works\./);
  });
  it('fuses a cylinder on a corner with the seam on a wall', async () => {
    const k = kernel;
    const points = [
      { x: 0, y: 0 },
      { x: 10, y: 0 },
      { x: 10, y: 10 },
      { x: 0, y: 10 },
    ];
    const block = value(
      await k.extrude(
        {
          ...ring,
          loops: [
            points.map((start, i) => ({
              kind: 'line' as const,
              start,
              end: points[(i + 1) % 4] as typeof start,
            })),
          ],
        },
        10,
      ),
    );
    const disk = value(
      await k.extrude(
        {
          ...ring,
          origin: { ...origin, z: 10 },
          loops: [[{ kind: 'circle', center: { x: 0, y: 0 }, radius: 5 }]],
        },
        6,
      ),
    );
    const result = value(await k.fuse(block, disk));
    expect(value(await k.solidFaceGroups(result.shape))).toHaveLength(1);
    expect(value(await k.massProperties(result.shape)).volume).toBeCloseTo(1000 + 150 * Math.PI, 5);
    await k.dispose(result.shape);
  });
  function boxProfile(): Profile {
    const points = [
      { x: 0, y: 0 },
      { x: 20, y: 0 },
      { x: 20, y: 16 },
      { x: 0, y: 16 },
    ];
    const profile = {
      ...ring,
      loops: [
        points.map((start, i) => ({
          kind: 'line' as const,
          start,
          end: points[(i + 1) % 4] as typeof start,
        })),
      ],
    };
    return profile;
  }
  it('tilts planes at a picked edge or corner and refuses motion along an edge', async () => {
    for (const k of [await createOcctKernel(), kernel]) {
      const body = value(await k.extrude(boxProfile(), 10));
      const faces = new Map<string, typeof body>();
      for (const { id } of value(await k.describeFaces(body))) {
        const n = value(await k.facePlane(id)).normal;
        if (n.z > 0.99) faces.set('top', id);
        if (n.x > 0.99) faces.set('right', id);
        if (n.y > 0.99) faces.set('back', id);
      }
      const top = faces.get('top') as typeof body;
      const right = faces.get('right') as typeof body;
      const edge = value(await k.sharedEdge(top, right));
      const corner = value(await k.sharedVertex([top, right, faces.get('back') as typeof body]));
      if (!edge || !corner) throw new Error('missing box parts');
      for (const part of [edge, corner]) {
        const moved = value(await k.moveParts(body, [part], { by: { ...origin, z: 4 } }));
        expect(value(await k.massProperties(moved.shape)).volume).toBeCloseTo(20 * 16 * 12, 6);
        expect(value(await k.bounds(moved.shape)).max.z).toBeCloseTo(14, 5);
      }
      const angle = Math.PI / 12;
      const turn = { origin: { x: 20, y: 8, z: 10 }, axis: normal, angle };
      const twisted = value(await k.moveParts(body, [edge], { by: origin, turn })).shape;
      expect(value(await k.bounds(twisted)).max.x).toBeCloseTo(20 + 8 * Math.tan(angle), 4);
      const step = value(await k.exportStep(twisted));
      expect(step).toContain('B_SPLINE_SURFACE');
      const reader = await createOcctKernel();
      const read = value(await reader.importStep(step));
      expect(value(await reader.massProperties(read)).volume).toBeCloseTo(3200, 4);
      const measured = value(await k.measureFaces(value(await k.subShapes(twisted, 'face'))));
      const bottom = measured.find((m) => Math.abs(m.centre.z) < 1e-6);
      expect(bottom?.area).toBeCloseTo(320, 5);
      expect(bottom?.centre.x).toBeCloseTo(10, 5);
      const along = await k.moveParts(body, [edge], { by: { ...origin, y: 2 } });
      expect(along.ok).toBe(false);
      if (!along.ok) expect(along.error.message).toMatch(/changes nothing/);
    }
  });
  it('keeps the two bevel distances on the same faces as OCCT', async () => {
    const step = readFileSync(
      new URL('../../../../e2e/fixtures-files/box-30x20x12.step', import.meta.url),
      'utf8',
    );
    for (const source of ['extrude', 'step']) {
      const reference = new Map<string, number>();
      for (const k of [await createOcctKernel(), kernel]) {
        const body =
          source === 'step'
            ? value(await k.importStep(step))
            : value(await k.extrude(boxProfile(), 10));
        const volume = value(await k.massProperties(body)).volume;
        const faces = value(await k.subShapes(body, 'face'));
        const normalKey = async (id: typeof body) => {
          const n = value(await k.facePlane(id)).normal;
          return [n.x, n.y, n.z].map((v) => Math.round(v * 1e8)).join(',');
        };
        let count = 0;
        for (const [i, a] of faces.entries())
          for (const b of faces.slice(i + 1)) {
            const edge = value(await k.sharedEdge(a, b));
            if (!edge) continue;
            count++;
            const names = [await normalKey(a), await normalKey(b)].sort();
            const bevel = value(await k.chamfer(body, [edge], 2, 4));
            const facts = value(await k.measureShape(edge));
            if (facts.kind !== 'edge') throw new Error('expected edge');
            expect(value(await k.massProperties(bevel.shape)).volume).toBeCloseTo(
              volume - 4 * facts.length,
              4,
            );
            const modified = value(await k.subShapes(bevel.shape, 'face'));
            expect(modified).toHaveLength(7);
            for (const face of modified) {
              const name = await normalKey(face);
              const key = [...names, name].join('/');
              const area = value(await k.measureFaces([face]))[0]?.area as number;
              if (k === kernel) expect.soft(area, key).toBeCloseTo(reference.get(key) as number, 4);
              else reference.set(key, area);
            }
            if (k === kernel) {
              expect(bevel.evolution.generated).toHaveLength(1);
              expect((await k.chamfer(body, [edge], 2, 50)).ok).toBe(false);
            }
          }
        expect(count).toBe(12);
        expect(reference.size).toBe(84);
      }
    }
  });
  it('gives a round that is pulled another radius and leaves the walls beside it', async () => {
    const block = value(await kernel.extrude(boxProfile(), 10));
    const full = value(await kernel.massProperties(block)).volume;
    const upright: ShapeId[] = [];
    for (const edge of value(await kernel.subShapes(block, 'edge'))) {
      const { min, max } = value(await kernel.bounds(edge));
      if (max.z - min.z > 9) upright.push(edge);
    }
    const rounded = value(await kernel.fillet(block, upright.slice(0, 1), 2)).shape;
    const round = value(await kernel.describeFaces(rounded)).find(
      (f) => f.surfaceType === 'cylinder',
    );
    if (!round) throw new Error('no round');
    // Its middle is this many radii off the edge that was there.
    const off = Math.SQRT2 - 1;
    const left = (radius: number) => full - (1 - Math.PI / 4) * radius * radius * 10;
    for (const [distance, radius] of [
      [-off, 3],
      [off / 2, 1.5],
    ] as const) {
      const pulled = value(await kernel.offsetFaces(rounded, [round.id], distance));
      expect(value(await kernel.massProperties(pulled.shape)).volume).toBeCloseTo(left(radius), 6);
      expect(pulled.evolution.modified.map((m) => m.from)).toContain(round.hash);
    }
    expect((await kernel.offsetFaces(rounded, [round.id], 3 * off)).ok).toBe(false);
  });
  it('moves, offsets and drafts box walls without letting them cross', async () => {
    const profile = boxProfile();
    const block = value(await kernel.extrude(profile, 10));
    const sides = [],
      top = [];
    for (const { id } of value(await kernel.describeFaces(block))) {
      const n = value(await kernel.facePlane(id)).normal;
      if (n.z === 1) top.push(id);
      if (n.z === 0) sides.push(id);
    }
    expect(
      value(await kernel.massProperties(value(await kernel.offsetFaces(block, top, -2)).shape))
        .volume,
    ).toBeCloseTo(2560, 6);
    expect(
      value(
        await kernel.massProperties(
          value(await kernel.moveParts(block, top, { by: { ...origin, z: 2 } })).shape,
        ),
      ).volume,
    ).toBeCloseTo(3840, 6);
    expect((await kernel.offsetFaces(block, top, -11)).ok).toBe(false);
    const t = 20 * Math.tan(Math.PI / 36);
    const volume = 10 * (320 - 18 * t + (t * t) / 3);
    const id = value(await kernel.draftFaces(block, sides, Math.PI / 36, normal));
    expect(value(await kernel.massProperties(id)).volume).toBeCloseTo(volume, 6);
    const occt = await createOcctKernel();
    const reference = value(await occt.extrude(profile, 10, 5));
    expect(value(await occt.massProperties(reference)).volume).toBeCloseTo(volume, 6);
    expect((await kernel.draftFaces(block, sides, Math.PI / 3, normal)).ok).toBe(false);
  });
  it('closes a through hole and deletes only its wall', async () => {
    const tube = value(await kernel.extrude(ring, 10));
    for (const { id } of value(await kernel.describeFaces(tube))) {
      const c = await kernel.faceCylinder(id);
      const result = await kernel.removeFaces(tube, [id]);
      if (c.ok && c.value?.radius === 2) {
        const done = value(result);
        expect(done.evolution.deleted).toHaveLength(1);
        expect(value(await kernel.massProperties(done.shape)).volume).toBeCloseTo(360 * Math.PI, 6);
      } else expect(result.ok).toBe(false);
    }
  });
  it('keeps the same face and vertex ranges for batched and individual boxes', async () => {
    const a = value(await kernel.extrude(boxProfile(), 10));
    const b = value(await kernel.translate(a, { ...origin, z: 20 })).shape;
    const pair = value(await kernel.compound(a, b)).shape;
    const options = { linearDeflection: 0.1, angularDeflection: 0.2 };
    const mesh = value(await kernel.tessellate(pair, options));
    expect(mesh.solidTriangles).toEqual(new Uint32Array([0, 12, 24]));
    expect(mesh.solidVertices).toEqual(new Uint32Array([0, 24, 48]));
    expect(mesh).toEqual(value(await kernel.tessellateSolids(pair, [0, 1], options)));
    const edges = value(await kernel.extractEdges(pair, options));
    expect(edges.solidLines).toEqual(new Uint32Array([0, 12, 24]));
    expect(edges).toEqual(value(await kernel.extractSolidEdges(pair, [0, 1], options)));
    for (const id of [a, b, pair]) await kernel.dispose(id);
  });
  it('meshes a chosen solid without renumbering its faces', async () => {
    const a = value(await kernel.extrude(ring, 10));
    const b = value(await kernel.translate(a, { ...origin, z: 20 })).shape;
    const pair = value(await kernel.compound(a, b)).shape;
    const options = { linearDeflection: 0.1, angularDeflection: 0.2 };
    const mesh = value(await kernel.tessellate(pair, options));
    const edges = value(await kernel.extractEdges(pair, options));
    expect(mesh.solidTriangles).toHaveLength(3);
    expect(mesh.solidVertices).toHaveLength(3);
    expect(edges.solidLines).toHaveLength(3);
    const detail = value(await kernel.tessellateSolids(pair, [1], options));
    expect([...new Set(detail.triangleFaces)].sort()).toEqual([4, 5, 6, 7]);
    expect(detail.positions).toEqual(mesh.positions.slice(3 * (mesh.solidVertices?.[1] ?? 0)));
    const lines = value(await kernel.extractSolidEdges(pair, [1], options));
    expect(lines.positions).toEqual(
      edges.positions.slice(edges.polylineStarts[edges.solidLines?.[1] ?? 0]),
    );
    expect((await kernel.tessellateSolids(pair, [2], options)).ok).toBe(false);
    expect((await kernel.extractSolidEdges(pair, [-1], options)).ok).toBe(false);
    detail.positions.fill(0);
    expect(value(await kernel.tessellateSolids(pair, [1], options)).positions).not.toEqual(
      detail.positions,
    );
    await kernel.dispose(pair);
    expect((await kernel.tessellateSolids(pair, [1], options)).ok).toBe(false);
  });
  it('limits nearby solids and returns their parent face hashes', async () => {
    const a = value(await kernel.extrude(ring, 10));
    const b = value(await kernel.translate(a, { ...origin, z: 20 })).shape;
    const pair = value(await kernel.compound(a, b)).shape;
    const groups = value(await kernel.solidFaceGroups(pair));
    const touch = value(await kernel.translate(a, { ...origin, z: 10 })).shape;
    expect(value(await kernel.contactsNear(pair, touch, 1))).toBeNull();
    expect(value(await kernel.contactsNear(pair, touch, 2))).toEqual(
      groups.map((g) => ({ face: g[0], contact: 'touching' })),
    );
    const overlap = value(await kernel.translate(a, { ...origin, z: 21 })).shape;
    expect(value(await kernel.contactsNear(pair, overlap, 1))).toEqual([
      { face: groups[1]?.[0], contact: 'overlapping' },
    ]);
    expect(value(await kernel.contactsNear(a, a, 1))).toEqual([]);
  });
  it('changes either cylindrical radius without moving the other wall', async () => {
    const tube = value(await kernel.extrude(ring, 10));
    const occt = await createOcctKernel();
    let checked = 0;
    for (const { id } of value(await kernel.describeFaces(tube))) {
      const c = value(await kernel.faceCylinder(id));
      if (!c) continue;
      const next = value(await kernel.resizeCylinder(tube, id, c.inward ? 4 : 8));
      const want = 10 * Math.PI * (c.inward ? 36 - 16 : 64 - 4);
      expect(next.evolution.deleted).toEqual([]);
      expect(value(await kernel.massProperties(next.shape)).volume).toBeCloseTo(want, 6);
      const read = value(await occt.importStep(value(await kernel.exportStep(next.shape))));
      expect(value(await occt.massProperties(read)).volume).toBeCloseTo(want, 5);
      expect((await kernel.resizeCylinder(tube, id, c.inward ? 6 : 1)).ok).toBe(false);
      checked++;
    }
    expect(checked).toBe(2);
  });
  it('lofts coaxial circles and sweeps a disk on a straight spine', async () => {
    const disk = (z: number, radius: number): Profile => ({
      ...ring,
      origin: { ...origin, z },
      loops: [[{ kind: 'circle', center: { x: 3, y: 4 }, radius }]],
    });
    const path: Profile = {
      origin: { x: 3, y: 4, z: 0 },
      normal: { x: 0, y: -1, z: 0 },
      xDirection: ring.xDirection,
      loops: [[{ kind: 'line', start: { x: 0, y: 0 }, end: { x: 0, y: 12 } }]],
    };
    const occt = await createOcctKernel();
    for (const k of [kernel, occt]) {
      for (const [a, b] of [
        [2, 5],
        [5, 2],
        [4, 4],
      ] as const) {
        const body = value(await k.loft([disk(0, a), disk(12, b)], true));
        const expected = 4 * Math.PI * (a * a + a * b + b * b);
        expect(value(await k.massProperties(body)).volume).toBeCloseTo(expected, 5);
        if (k === kernel) {
          const read = value(await occt.importStep(value(await k.exportStep(body))));
          expect(value(await occt.massProperties(read)).volume).toBeCloseTo(expected, 5);
        }
      }
      const sweep = value(await k.sweep(disk(0, 2), path));
      expect(value(await k.massProperties(sweep)).volume).toBeCloseTo(48 * Math.PI, 5);
    }
    expect((await kernel.loft([disk(0, 2), disk(0, 3)])).ok).toBe(false);
    expect((await kernel.sweep(disk(0, 2), { ...path, normal })).ok).toBe(false);
  });
  it('returns both annular outlines and a section edge for each rim', async () => {
    const a = value(await kernel.extrude(ring, 10));
    const caps = value(await kernel.flatOutlines(a));
    expect(caps).toHaveLength(2);
    for (const cap of caps) {
      expect(cap.loops.map((l) => l.length)).toEqual([24, 24]);
      for (const [j, l] of cap.loops.entries()) {
        expect(l[0]).not.toEqual(l.at(-1));
        for (const p of l) expect(Math.hypot(p.x - 3, p.y - 4)).toBeCloseTo(j === 0 ? 6 : 2, 6);
      }
    }
    const plane = { origin: { ...origin, z: 4 }, normal, xDirection: ring.xDirection };
    const lines = value(await kernel.sectionByPlane(a, plane));
    expect(lines).toHaveLength(2);
    const radii = lines.map((l) => {
      expect(l.length).toBeGreaterThan(9);
      const r = Math.hypot((l[0] ?? 0) - 3, (l[1] ?? 0) - 4);
      for (let i = 0; i < l.length; i += 3) {
        expect(l[i + 2]).toBeCloseTo(4, 6);
        expect(Math.hypot((l[i] ?? 0) - 3, (l[i + 1] ?? 0) - 4)).toBeCloseTo(r, 6);
      }
      return Math.round(r);
    });
    const outside = { ...plane, origin: { ...origin, z: 12 } };
    expect(value(await kernel.sectionByPlane(a, outside))).toEqual([]);
    expect(radii.sort()).toEqual([2, 6]);
    expect((await kernel.sectionByPlane(a, { ...plane, normal: origin })).ok).toBe(false);
  });
  it('makes an inner band along both rims and rejects a band wider than the wall', async () => {
    const a = value(await kernel.extrude(ring, 10));
    let count = 0;
    for (const f of value(await kernel.describeFaces(a))) {
      if (f.surfaceType !== 'plane') continue;
      count++;
      const cap = value(await kernel.facePlane(f.id));
      for (const d of [3, -3]) {
        const band = value(await kernel.rimBand(f.id, 1, d));
        const p = value(await kernel.massProperties(band));
        expect(p.volume).toBeCloseTo(15 * Math.PI, 6);
        expect(p.centre.z).toBeCloseTo(cap.origin.z + (d * cap.normal.z) / 2, 6);
      }
      expect((await kernel.rimBand(f.id, 5, 1)).ok).toBe(false);
    }
    expect(count).toBe(2);
  });
  it('projects a convex solid with exact visible and hidden edges', async () => {
    const points = [
      { x: 0, y: 0 },
      { x: 20, y: 0 },
      { x: 20, y: 16 },
      { x: 0, y: 16 },
    ];
    const profile = {
      ...ring,
      loops: [
        points.map((start, i) => ({
          kind: 'line' as const,
          start,
          end: points[(i + 1) % 4] as typeof start,
        })),
      ],
    };
    const block = value(await kernel.extrude(profile, 10));
    const occt = await createOcctKernel();
    const reference = value(await occt.extrude(profile, 10));
    const canonical = (lines: number[][]) =>
      lines
        .map((l) =>
          [l.slice(0, 2), l.slice(-2)]
            .map((p) => p.map((x) => Math.round(x * 1e5)).join(','))
            .sort()
            .join('/'),
        )
        .sort();
    for (const view of ['front', 'right', 'top', 'isometric'] as const) {
      const a = value(await kernel.projectDrawing(block, view)),
        b = value(await occt.projectDrawing(reference, view));
      expect(a.vertices).toHaveLength(8);
      expect(canonical(a.visible)).toEqual(canonical(b.visible));
      expect(canonical(a.hidden)).toEqual(canonical(b.hidden));
    }
    const section = value(await kernel.sectionDrawing(block, 0.5));
    expect(canonical(section.visible)).toEqual(
      canonical(value(await occt.sectionDrawing(reference, 0.5)).visible),
    );
    for (const k of [kernel, occt])
      expect((await k.sectionDrawing(k === occt ? reference : block, 1)).ok).toBe(false);
    const seen = async (k: GeometryKernel) => {
      const tube = value(await k.extrude(ring, 10));
      const { visible, hidden, vertices } = value(await k.projectDrawing(tube, 'top'));
      return [visible.length, hidden.length, vertices?.length];
    };
    expect(await seen(kernel)).toEqual(await seen(occt));
  });
  it('previews the original edge on a separately disposable whole selection', async () => {
    const a = value(await kernel.extrude(ring, 10));
    const [face] = value(await kernel.describeFaces(a));
    const [edge] = value(await kernel.subShapes(a, 'edge'));
    if (!face || !edge) throw new Error('Missing topology');
    const part = value(await kernel.partition(a, [face.id]));
    expect(part.remainder).toBeNull();
    expect(part.selected).not.toBe(a);
    expect(value(await kernel.faceHashes(part.selected))).toEqual(
      value(await kernel.faceHashes(a)),
    );
    const preview = value(await kernel.fillet(part.selected, [edge], 1));
    expect(value(await kernel.massProperties(preview.shape)).volume).toBeLessThan(320 * Math.PI);
    await kernel.dispose(part.selected);
    expect(value(await kernel.massProperties(a)).volume).toBeCloseTo(320 * Math.PI, 6);
    const other = value(await kernel.duplicate(a));
    expect((await kernel.partition(other, [face.id])).ok).toBe(false);
  });
  it('rejects parent picks belonging to the other partition', async () => {
    const a = value(await kernel.extrude(ring, 10));
    const b = value(await kernel.translate(a, { x: 30, y: 0, z: 0 })).shape;
    const pair = value(await kernel.compound(a, b)).shape;
    const faces = value(await kernel.subShapes(pair, 'face'));
    const [face] = faces;
    const edges = value(await kernel.subShapes(pair, 'edge'));
    const [edge] = edges;
    if (!face || !edge) throw new Error('Missing topology');
    const parts = value(await kernel.partition(pair, [face]));
    if (!parts.remainder) throw new Error('Missing remainder');
    const blend = value(await kernel.fillet(parts.selected, [edge], 1)).shape;
    expect((await kernel.fillet(parts.remainder, [edge], 1)).ok).toBe(false);
    expect((await kernel.shell(parts.remainder, [face], 1)).ok).toBe(false);
    for (const id of [a, b, pair, ...faces, ...edges, parts.selected, parts.remainder, blend])
      await kernel.dispose(id);
  });
  it('wraps a raised or recessed rectangle along a cylinder', async () => {
    const k = kernel;
    const tube = value(await k.extrude(ring, 10));
    let wall: import('../types.js').ShapeId | undefined;
    for (const f of value(await k.describeFaces(tube))) {
      if (value(await k.faceCylinder(f.id))?.radius === 6) wall = f.id;
    }
    const points = [
      { x: -2, y: 1 },
      { x: 2, y: 1 },
      { x: 2, y: 9 },
      { x: -2, y: 9 },
    ];
    const profile = {
      origin: { x: 13, y: 4, z: 0 },
      xDirection: { x: 0, y: 1, z: 0 },
      normal: { x: 1, y: 0, z: 0 },
      loops: [
        points.map((start, i) => ({
          kind: 'line' as const,
          start,
          end: points[(i + 1) % 4] as typeof start,
        })),
      ],
    };
    if (!wall) throw new Error('Missing outside wall');
    const occt = await createOcctKernel();
    const x = 6 * Math.sin(2 / 6);
    const area = (r: number) => x * Math.sqrt(r * r - x * x) + r * r * Math.asin(x / r);
    for (const d of [1, -1]) {
      const tool = value(await k.wrapTool(wall, profile, d));
      const want = 8 * Math.abs(area(6 + d) - area(6));
      expect(value(await k.massProperties(tool)).volume).toBeCloseTo(want, 5);
      const read = value(await occt.importStep(value(await k.exportStep(tool))));
      expect(value(await occt.massProperties(read)).volume).toBeCloseTo(want, 5);
    }
    // Down to the axis and past it: all there is between the cuts, as with OCCT.
    const whole = value(await k.massProperties(value(await k.wrapTool(wall, profile, -6)))).volume;
    expect(whole).toBeCloseTo(8 * area(6), 4);
    const invalid = { ...profile, xDirection: profile.normal };
    expect((await k.wrapTool(wall, invalid, 1)).ok).toBe(false);
  });
});
