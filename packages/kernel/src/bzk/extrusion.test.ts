import { existsSync, readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { describe, expect, it } from 'vitest';
import type { GeometryKernel, Profile } from '../kernel.js';
import { createBzkKernel } from './bzk-kernel.js';

const binary = fileURLToPath(new URL('../../../../vendor/bzk/bzk.wasm', import.meta.url));
const origin = { x: 2, y: -3, z: 7 };
const normal = { x: 0, y: 0.6, z: 0.8 };
const xDirection = { x: 1, y: 0, z: 0 };
function circles(...rings: [number, number][]): Profile {
  return {
    origin,
    normal,
    xDirection,
    loops: rings.map(([x, radius]) => [{ kind: 'circle', center: { x, y: 0 }, radius }]),
  };
}

type Loop = Profile['loops'][number];
type Point = readonly [number, number];

/** Points along a loop, close enough together that 1e-3 separates touching from apart. */
function sampled(loop: Loop): Point[] {
  const points: Point[] = [];
  for (const s of loop) {
    const n = s.kind === 'line' ? 24 : 400;
    const turn = (c: { x: number; y: number }, u: Point, v: Point, from: number, sweep: number) => {
      for (let i = 0; i < n; i++) {
        const a = from + (sweep * i) / n;
        const [x, y] = [Math.cos(a), Math.sin(a)];
        points.push([c.x + u[0] * x + v[0] * y, c.y + u[1] * x + v[1] * y]);
      }
    };
    if (s.kind === 'line') {
      for (let i = 0; i < n; i++) {
        const t = i / n;
        points.push([s.start.x * (1 - t) + s.end.x * t, s.start.y * (1 - t) + s.end.y * t]);
      }
    } else if (s.kind === 'circle') turn(s.center, [s.radius, 0], [0, s.radius], 0, 2 * Math.PI);
    else if (s.kind === 'ellipse') {
      const { major, minor } = s;
      const k = minor / Math.hypot(major.x, major.y);
      const across: Point = [-major.y * k, major.x * k];
      turn(s.center, [major.x, major.y], across, s.from ?? 0, s.sweep ?? 2 * Math.PI);
    } else if (s.kind === 'arc') {
      // The caps here are half circles: the centre halves the chord.
      const c = { x: (s.start.x + s.end.x) / 2, y: (s.start.y + s.end.y) / 2 };
      turn(c, [s.start.x - c.x, s.start.y - c.y], [s.mid.x - c.x, s.mid.y - c.y], 0, Math.PI);
    } else if (s.kind === 'spline') {
      const p = s.poles as { x: number; y: number }[];
      for (let i = 0; i < n; i++) {
        const t = i / n;
        const w = [(1 - t) ** 3, 3 * t * (1 - t) ** 2, 3 * t * t * (1 - t), t ** 3];
        const at = (k: 'x' | 'y') => p.reduce((sum, q, j) => sum + q[k] * (w[j] as number), 0);
        points.push([at('x'), at('y')]);
      }
    } else throw Error('no samples for this edge');
  }
  return points;
}

/** The area between the loops, each one inside another a hole or an island; null if two meet. */
function between(loops: readonly Loop[]): number | null {
  const all = loops.map(sampled);
  const next = (p: Point[], i: number) => p[(i + 1) % p.length] as Point;
  const inside = ([x, y]: Point, p: Point[]) =>
    p.filter((a, i) => {
      const b = next(p, i);
      return a[1] > y !== b[1] > y && x < a[0] + ((b[0] - a[0]) * (y - a[1])) / (b[1] - a[1]);
    }).length %
      2 ===
    1;
  const gap = ([x, y]: Point, p: Point[]) =>
    Math.min(
      ...p.map((a, i) => {
        const b = next(p, i);
        const [u, v] = [b[0] - a[0], b[1] - a[1]];
        const t = Math.max(0, Math.min(1, ((x - a[0]) * u + (y - a[1]) * v) / (u * u + v * v)));
        return Math.hypot(a[0] + t * u - x, a[1] + t * v - y);
      }),
    );
  let area = 0;
  for (const p of all) {
    const others = all.filter((q) => q !== p);
    for (const q of others) {
      const first = inside(p[0] as Point, q);
      if (p.some((x) => inside(x, q) !== first || gap(x, q) < 1e-3)) return null;
    }
    const twice = p.reduce((sum, a, i) => sum + a[0] * next(p, i)[1] - next(p, i)[0] * a[1], 0);
    const depth = others.filter((q) => inside(p[0] as Point, q)).length;
    area += ((depth % 2 ? -1 : 1) * Math.abs(twice)) / 2;
  }
  return area;
}

/** Loops that meet are refused; loops apart enclose the material between them. */
async function settles(k: GeometryKernel, loops: Profile['loops'], height: number, name: string) {
  const area = between(loops);
  const body = await k.extrude({ origin, normal, xDirection, loops }, height);
  expect.soft(body.ok, `${name}: ${area}`).toBe(area !== null);
  if (!body.ok) return;
  const m = await k.massProperties(body.value);
  if (!m.ok) throw Error(m.error.message);
  const volume = (area ?? 0) * Math.abs(height);
  expect.soft(m.value.volume / volume, name).toBeCloseTo(1, 3);
  await k.dispose(body.value);
}

describe.skipIf(!existsSync(binary))('straight circular extrusions', () => {
  it('refuses invalid frames, heights and loops before allocating a body', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const disk = circles([0, 5]);
    const invalid: [Profile, number][] = [
      [disk, NaN],
      [disk, Infinity],
      [{ ...disk, normal: { x: 0, y: 0, z: 0 } }, 3],
      [{ ...disk, xDirection: normal }, 3],
      [{ ...disk, origin: { ...origin, x: NaN } }, 3],
      [{ ...disk, loops: [[]] }, 3],
      [circles([0, -1]), 3],
      [circles([0, 0]), 3],
      [circles([0, Infinity]), 3],
      [circles([NaN, 2]), 3],
    ];
    for (const [i, [profile, height]] of invalid.entries()) {
      expect((await k.extrude(profile, height)).ok, String(i)).toBe(false);
    }
    for (const rings of [
      circles([0, 5], [4, 1]),
      circles([0, 5], [6, 2]),
      circles([0, 5], [10, 1]),
      circles([0, 5], [-1, 2], [1, 2]),
      circles([0, 5], [0, 2], [0, 1]),
    ])
      await settles(k, rings.loops, 3, String(rings.loops.length));
    expect(await k.liveShapeCount()).toBe(0);
  });

  it('keeps separated bores on a tilted plane in either direction', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    for (const height of [-7, 7]) {
      const shape = await k.extrude(circles([-2, 1], [0, 5], [2, 1]), height);
      if (!shape.ok) throw Error(shape.error.message);
      const m = await k.massProperties(shape.value);
      if (!m.ok) throw Error(m.error.message);
      expect(m.value.volume).toBeCloseTo(Math.PI * (25 - 2) * 7, 6);
      for (const axis of ['x', 'y', 'z'] as const)
        expect(m.value.centre[axis]).toBeCloseTo(origin[axis] + (normal[axis] * height) / 2, 6);
      await k.dispose(shape.value);
    }
  });
});

function polygon(...points: [number, number][]): Profile['loops'][number] {
  return points.map(([x, y], i) => {
    const [u, v] = points[(i + 1) % points.length] as [number, number];
    return { kind: 'line', start: { x, y }, end: { x: u, y: v } };
  });
}

describe.skipIf(!existsSync(binary))('circular and polygonal rims', () => {
  const plate = polygon([-5, -5], [5, -5], [5, 1], [1, 1], [1, 5], [-5, 5]);
  const square = polygon([-1, -1], [1, -1], [1, 1], [-1, 1]);
  const disk = (x: number, y: number, radius: number): Profile['loops'][number] => [
    { kind: 'circle', center: { x, y }, radius },
  ];
  it('refuses loops that meet and keeps openings and islands apart from them', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const invalid: Profile['loops'][] = [
      [plate, disk(3, 3, 0.5)],
      [plate, disk(0, 0, Math.SQRT2)],
      [plate, disk(0, 0, 1.5)],
      [plate, disk(-4, 0, 1)],
      [disk(0, 0, 1.3), square],
      [disk(0, 0, 8), square, disk(0, 0, 0.5)],
      [disk(0, 0, 8), square, disk(0, 0, 2)],
      [disk(0, 0, 8), square, disk(2, 0, 1)],
    ];
    for (const [i, loops] of invalid.entries()) {
      await settles(k, loops, -4, String(i));
    }
    expect(await k.liveShapeCount()).toBe(0);
  });
  it('allows clearance past the ends of notch edges and separate mixed bores', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    for (const [loops, area] of [
      [[disk(0, 0, 1.25), plate], 84 - Math.PI * 1.25 ** 2],
      [[square, disk(3, 0, 1), disk(0, 0, 8)], 63 * Math.PI - 4],
    ] as const) {
      for (const height of [-4, 4]) {
        const s = await k.extrude({ origin, normal, xDirection, loops }, height);
        if (!s.ok) throw Error(s.error.message);
        const m = await k.massProperties(s.value);
        if (!m.ok) throw Error(m.error.message);
        expect(m.value.volume).toBeCloseTo(area * 4, 6);
        await k.dispose(s.value);
      }
    }
  });
});

describe.skipIf(!existsSync(binary))('polygonal extrusion loops', () => {
  const outer = polygon([0, 0], [12, 0], [12, 12], [8, 12], [8, 4], [4, 4], [4, 12], [0, 12]);
  const left = polygon([1, 6], [3, 6], [3, 10], [1, 10]);
  const right = polygon([9, 6], [11, 6], [11, 10], [9, 10]);
  it('refuses edge crossings even when both endpoints are inside', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const invalid: Profile['loops'][] = [
      [outer, polygon([1, 7], [11, 7], [11, 9], [1, 9])],
      [outer, polygon([5, 6], [7, 6], [7, 10], [5, 10])],
      [outer, polygon([1, 5], [4, 5], [4, 9], [1, 9])],
      [outer, left, polygon([1.5, 7], [2.5, 7], [2.5, 8], [1.5, 8])],
      [outer, left, polygon([2, 5], [3.5, 5], [3.5, 7], [2, 7])],
      [polygon([0, 0], [5, 4], [0, 4], [5, 0])],
      [polygon([0, 0], [5, 0], [2, 0], [2, 3], [0, 3])],
      [polygon([0, 0], [1, 0], [2, 0])],
    ];
    for (const [i, loops] of invalid.entries()) {
      if (loops.length > 1) await settles(k, loops, 4, String(i));
      else expect((await k.extrude({ origin, normal, xDirection, loops }, 4)).ok).toBe(false);
    }
    expect(await k.liveShapeCount()).toBe(0);
  });
  it('keeps separated islands of material joined by the base of a U', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    for (const height of [-4, 4]) {
      const s = await k.extrude(
        { origin, normal, xDirection, loops: [left, outer, right] },
        height,
      );
      if (!s.ok) throw Error(s.error.message);
      const m = await k.massProperties(s.value);
      if (!m.ok) throw Error(m.error.message);
      expect(m.value.volume).toBeCloseTo((144 - 32 - 16) * 4, 6);
      await k.dispose(s.value);
    }
  });
});

describe.skipIf(!existsSync(binary))('finite curve input', () => {
  it('refuses non-finite curve data and overflow in arc construction', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const start = { x: 0, y: 0 };
    const end = { x: 4, y: 0 };
    const close = { kind: 'line' as const, start: end, end: start };
    const invalid: Profile['loops'][number][] = [
      [{ kind: 'ellipse', center: { x: Infinity, y: 0 }, major: end, minor: 2 }],
      [{ kind: 'ellipse', center: start, major: { x: Infinity, y: 1 }, minor: 2 }],
      [{ kind: 'arc', start, mid: { x: 2, y: NaN }, end }, close],
      [{ kind: 'arc', start, mid: { x: 2, y: 1e200 }, end }, close],
      [{ kind: 'spline', poles: [start, { x: 1, y: Infinity }, { x: 2, y: 1 }, end] }, close],
    ];
    for (const [i, loop] of invalid.entries()) {
      expect(
        (await k.extrude({ origin, normal, xDirection, loops: [loop] }, 3)).ok,
        String(i),
      ).toBe(false);
    }
    expect(await k.liveShapeCount()).toBe(0);
  });
});

describe.skipIf(!existsSync(binary))('translated sketch coordinates', () => {
  it('keeps a small polygon outside its circular hole when local coordinates are large', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    for (const a of [-1e9, 1e9]) {
      const box = polygon([a - 3, a - 3], [a + 3, a - 3], [a + 3, a + 3], [a - 3, a + 3]);
      const p: Profile = {
        origin: { x: -a, y: -a, z: 0 },
        normal: { x: 0, y: 0, z: 1 },
        xDirection,
        loops: [box, [{ kind: 'circle', center: { x: a, y: a }, radius: 1 }]],
      };
      const shape = await k.extrude(p, 5);
      if (!shape.ok) throw Error(shape.error.message);
      const m = await k.massProperties(shape.value);
      if (!m.ok) throw Error(m.error.message);
      expect(m.value.volume).toBeCloseTo((36 - Math.PI) * 5, 6);
      expect(m.value.centre.x).toBeCloseTo(0, 7);
      expect(m.value.centre.y).toBeCloseTo(0, 7);
      expect(m.value.centre.z).toBeCloseTo(2.5, 7);
      expect(m.value.area).toBeCloseTo(2 * (36 - Math.PI) + 5 * (24 + 2 * Math.PI), 6);
      await k.dispose(shape.value);
    }
  });
});

describe.skipIf(!existsSync(binary))('elliptical and polygonal rims', () => {
  const box = polygon([-5, -5], [5, -5], [5, 5], [-5, 5]);
  const slot = polygon([-1, -0.5], [1, -0.5], [1, 0.5], [-1, 0.5]);
  function ellipse(
    x: number,
    y: number,
    dx: number,
    dy: number,
    minor: number,
  ): Profile['loops'][number] {
    return [
      {
        kind: 'ellipse',
        center: { x, y },
        major: { x: dx, y: dy },
        minor,
        from: 0.7,
        sweep: -2 * Math.PI,
      },
    ];
  }
  it('refuses tangent ellipses and keeps separate and nested ones', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const invalid: Profile['loops'][] = [
      [box, ellipse(3, 0, 2, 0, 1)],
      [box, ellipse(4, 0, 1.5, 2, 1)],
      [box, ellipse(7, 0, 1, 0, 0.5)],
      [box, slot, ellipse(0, 0, 2, 0, 1)],
      [box, slot, ellipse(0, 0, 0.5, 0, 0.25)],
      [ellipse(0, 0, 5, 0, 1), polygon([-1, -1], [1, -1], [1, 1], [-1, 1])],
    ];
    for (const [i, loops] of invalid.entries()) {
      await settles(k, loops, 4, String(i));
    }
    expect(await k.liveShapeCount()).toBe(0);
  });
  it('detects conic crossings between sample angles and keeps nested bores', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const a = 0.317;
    const dx = Math.cos(a),
      dy = Math.sin(a);
    const outer = ellipse(0, 0, 4 * dx, 4 * dy, 2);
    const circle = (d: number, r: number): Profile['loops'][number] => [
      { kind: 'circle', center: { x: dx * d, y: dy * d }, radius: r },
    ];
    const invalid: Profile['loops'][] = [
      [outer, circle(3, 1)],
      [outer, circle(3.00001, 1)],
      [circle(0, 4), outer],
      [circle(0, 4.2), ellipse(0.3 * dx, 0.3 * dy, 4 * dx, 4 * dy, 2)],
      [outer, ellipse(0, 0, -3 * dy, 3 * dx, 1)],
      [box, ellipse(-1, 0, 2, 0, 1), ellipse(1, 0, 2, 0, 1)],
      [box, outer, circle(0, 0.5)],
      [box, circle(0, 3), ellipse(0, 0, 1, 0, 0.5)],
      [box, ellipse(-2, 0, 2, 0, 1), ellipse(2, 0, 2, 0, 1)],
    ];
    for (const [i, loops] of invalid.entries()) {
      await settles(k, loops, 4, String(i));
    }
    expect(await k.liveShapeCount()).toBe(0);
  });
  it('retains rotated nonintersecting conic pairs in either loop order', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const oval = ellipse(0, 0, 2.4, 3.2, 2);
    const hole = ellipse(0, 0, 0.6, 0.8, 0.5);
    for (const [loops, area] of [
      [[oval, ...circles([0, 5]).loops], 17 * Math.PI],
      [[hole, oval], 7.5 * Math.PI],
      [[oval, ...circles([0, 1]).loops], 7 * Math.PI],
      [[box, ellipse(-2, 0, 1, 1, 0.5), ellipse(2, 0, -1, 1, 0.5)], 100 - Math.PI * Math.SQRT2],
    ] as const) {
      const s = await k.extrude({ origin, normal, xDirection, loops }, -4);
      if (!s.ok) throw Error(s.error.message);
      const m = await k.massProperties(s.value);
      if (!m.ok) throw Error(m.error.message);
      expect(m.value.volume).toBeCloseTo(area * 4, 6);
      await k.dispose(s.value);
    }
  });
  it('keeps a thin concentric elliptical rim', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const scale = 0.9999998;
    const loops = [ellipse(0, 0, 4, 0, 2), ellipse(0, 0, 4 * scale, 0, 2 * scale)];
    const s = await k.extrude({ origin, normal, xDirection, loops }, 4);
    if (!s.ok) throw Error(s.error.message);
    const m = await k.massProperties(s.value);
    if (!m.ok) throw Error(m.error.message);
    expect(m.value.volume).toBeCloseTo(32 * Math.PI * (1 - scale ** 2), 9);
    await k.dispose(s.value);
  });
  it('places a rotated ellipse on either side of the material boundary', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const oval = ellipse(0, 0, 2.4, 3.2, 2);
    for (const [loops, area] of [
      [[oval, box], 100 - 8 * Math.PI],
      [[slot, oval], 8 * Math.PI - 2],
    ] as const) {
      for (const height of [-4, 4]) {
        const s = await k.extrude({ origin, normal, xDirection, loops }, height);
        if (!s.ok) throw Error(s.error.message);
        const m = await k.massProperties(s.value);
        if (!m.ok) throw Error(m.error.message);
        expect(m.value.volume).toBeCloseTo(area * 4, 6);
        await k.dispose(s.value);
      }
    }
  });
});

describe.skipIf(!existsSync(binary))('separated extruded regions', () => {
  it('joins three separate cubic arches without flattening their walls', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const arch = async (x: number, y: number) => {
      const start = { x, y },
        end = { x: x + 3, y };
      const poles = [start, { x: x + 1, y: y + 4 }, { x: x + 2, y: y + 4 }, end];
      const s = await k.extrude(
        {
          origin,
          normal,
          xDirection,
          loops: [
            [
              { kind: 'spline', poles },
              { kind: 'line', start: end, end: start },
            ],
          ],
        },
        5,
      );
      if (!s.ok) throw Error(s.error.message);
      return s.value;
    };
    const a = await arch(0, 0),
      b = await arch(20, 20),
      c = await arch(20, 0);
    const pair = await k.fuse(a, b);
    if (!pair.ok) throw Error(pair.error.message);
    const all = await k.fuse(pair.value.shape, c);
    if (!all.ok) throw Error(all.error.message);
    const groups = await k.solidFaceGroups(all.value.shape);
    if (!groups.ok) throw Error(groups.error.message);
    expect(groups.value.map((g) => g.length)).toEqual([4, 4, 4]);
    const m = await k.massProperties(all.value.shape);
    if (!m.ok) throw Error(m.error.message);
    // x = 3t, y = 12t(1-t). The integral of y dx is 6.
    expect(m.value.volume).toBeCloseTo(3 * 6 * 5, 6);
    for (const id of [a, b, c, pair.value.shape, all.value.shape]) await k.dispose(id);
  });
  it('joins elliptical islands even when the previous pair spans the third', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const part = async (x: number, y: number) => {
      const s = await k.extrude(
        {
          origin,
          normal,
          xDirection,
          loops: [[{ kind: 'ellipse', center: { x, y }, major: { x: 2.4, y: 3.2 }, minor: 2 }]],
        },
        5,
      );
      if (!s.ok) throw Error(s.error.message);
      return s.value;
    };
    const a = await part(0, 0),
      b = await part(20, 20),
      c = await part(20, 0);
    const pair = await k.fuse(a, b);
    if (!pair.ok) throw Error(pair.error.message);
    const all = await k.fuse(pair.value.shape, c);
    if (!all.ok) throw Error(all.error.message);
    const groups = await k.solidFaceGroups(all.value.shape);
    if (!groups.ok) throw Error(groups.error.message);
    expect(groups.value.map((g) => g.length)).toEqual([3, 3, 3]);
    const m = await k.massProperties(all.value.shape);
    if (!m.ok) throw Error(m.error.message);
    expect(m.value.volume).toBeCloseTo(120 * Math.PI, 6);
    for (const id of [a, b, c, pair.value.shape, all.value.shape]) await k.dispose(id);
  });
});

describe.skipIf(!existsSync(binary))('thin curved rims', () => {
  function splitDisk(x: number, r: number): Profile['loops'][number] {
    const start = { x: x + r, y: 0 };
    const end = { x: x - r, y: 0 };
    return [
      { kind: 'arc', start, mid: { x, y: r }, end },
      { kind: 'arc', start: end, mid: { x, y: -r }, end: start },
    ];
  }

  it('refuses contact and repeated turns on split circular boundaries, keeps nested holes', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const rim = splitDisk(0, 10);
    const invalid: Profile['loops'][] = [
      [rim, ...circles([9, 1]).loops],
      [rim, splitDisk(9, 2)],
      [...circles([0, 10]).loops, splitDisk(12, 1)],
      [rim, splitDisk(0, 2), splitDisk(0, 1)],
      [rim, splitDisk(-1, 1), splitDisk(1, 1)],
      [rim, polygon([-1, -1], [11, -1], [11, 1], [-1, 1])],
      [[...rim, ...rim]],
    ];
    for (const [i, loops] of invalid.entries()) {
      if (loops.length > 1) await settles(k, loops, 5, String(i));
      else expect((await k.extrude({ origin, normal, xDirection, loops }, 5)).ok).toBe(false);
    }
    expect(await k.liveShapeCount()).toBe(0);
  });

  it('keeps both walls of each split circular opening', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const loops = [splitDisk(-4, 2), splitDisk(0, 10), splitDisk(4, 3)];
    const body = await k.extrude({ origin, normal, xDirection, loops }, -5);
    if (!body.ok) throw Error(body.error.message);
    const faces = await k.describeFaces(body.value);
    if (!faces.ok) throw Error(faces.error.message);
    expect(faces.value.filter((face) => face.surfaceType === 'cylinder')).toHaveLength(6);
    const m = await k.massProperties(body.value);
    if (!m.ok) throw Error(m.error.message);
    expect(m.value.volume).toBeCloseTo(Math.PI * (100 - 4 - 9) * 5, 6);
    await k.dispose(body.value);
  });

  it('keeps the two semicircles outside a slightly smaller circular bore', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const rim = splitDisk(0, 10);
    const bore = circles([0, 9.99]).loops;
    for (const loops of [
      [rim, ...bore],
      [...bore, rim],
    ]) {
      const shape = await k.extrude({ origin, normal, xDirection, loops }, 5);
      if (!shape.ok) throw Error(shape.error.message);
      const m = await k.massProperties(shape.value);
      if (!m.ok) throw Error(m.error.message);
      expect(m.value.volume).toBeCloseTo(Math.PI * (100 - 9.99 ** 2) * 5, 6);
      const faces = await k.describeFaces(shape.value);
      if (!faces.ok) throw Error(faces.error.message);
      const walls: number[] = [];
      let halves = 0;
      for (const face of faces.value) {
        const c = await k.faceCylinder(face.id);
        if (!c.ok) throw Error(c.error.message);
        if (c.value) {
          expect(c.value.inward).toBe(c.value.radius < 10);
          walls.push(c.value.radius);
        } else if (face.surfaceType === 'cylinder') {
          const facts = await k.measureShape(face.id);
          if (!facts.ok || facts.value.kind !== 'face') throw Error('missing half cylinder');
          expect(facts.value.area).toBeCloseTo(50 * Math.PI, 6);
          halves++;
        }
      }
      expect(walls).toEqual([9.99]);
      expect(halves).toBe(2);
      await k.dispose(shape.value);
    }
  });
});

describe.skipIf(!existsSync(binary))('split elliptical boundaries', () => {
  function oval(scale: number, x = 0): Profile['loops'][number] {
    return [0, Math.PI].map((from) => ({
      kind: 'ellipse',
      center: { x, y: 0 },
      major: { x: 3 * scale, y: 4 * scale },
      minor: 2 * scale,
      from,
      sweep: Math.PI,
    }));
  }

  it('refuses holes across the minor axis and repeated turns, keeps nested openings', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const rim = oval(1);
    const invalid: Profile['loops'][] = [
      [rim, ...circles([0, 2]).loops],
      [rim, oval(0.5, 2)],
      [...circles([0, 4]).loops, rim],
      [rim, oval(0.5), oval(0.2)],
      [rim, polygon([-2, -2], [2, -2], [2, 2], [-2, 2])],
      [[...rim, ...rim]],
    ];
    for (const [i, loops] of invalid.entries()) {
      if (loops.length > 1) await settles(k, loops, 5, String(i));
      else expect((await k.extrude({ origin, normal, xDirection, loops }, 5)).ok).toBe(false);
    }
    expect(await k.liveShapeCount()).toBe(0);
  });

  it('preserves both half ellipses on the inner and outer walls', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const loops = [oval(0.5), oval(1)];
    const body = await k.extrude({ origin, normal, xDirection, loops }, -5);
    if (!body.ok) throw Error(body.error.message);
    const faces = await k.describeFaces(body.value);
    if (!faces.ok) throw Error(faces.error.message);
    expect(faces.value).toHaveLength(6);
    const m = await k.massProperties(body.value);
    if (!m.ok) throw Error(m.error.message);
    expect(m.value.volume).toBeCloseTo(Math.PI * (10 - 2.5) * 5, 6);
    await k.dispose(body.value);
  });
});

describe.skipIf(!existsSync(binary))('degenerate curved profiles', () => {
  it('refuses flat splines and retraced curves, passes over edges without length', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const start = { x: 0, y: 0 };
    const end = { x: 3, y: 0 };
    const close = { kind: 'line' as const, start: end, end: start };
    const arc = { kind: 'arc' as const, start, mid: { x: 1.5, y: 1.5 }, end };
    const poles = [start, { x: 1, y: 4 }, { x: 2, y: 4 }, end];
    const invalid: Profile['loops'][number][] = [
      [{ kind: 'spline', poles: [start, { x: 1, y: 0 }, { x: 2, y: 0 }, end] }, close],
      [
        { kind: 'spline', poles },
        { kind: 'spline', poles: [...poles].reverse() },
      ],
    ];
    for (const [i, loop] of invalid.entries()) {
      const result = await k.extrude({ origin, normal, xDirection, loops: [loop] }, 5);
      expect.soft(result.ok, String(i)).toBe(false);
    }
    // An edge without length changes nothing.
    for (const point of [
      { kind: 'line' as const, start: end, end },
      { kind: 'spline' as const, poles: [end, end, end, end] },
    ]) {
      const body = await k.extrude({ origin, normal, xDirection, loops: [[arc, point, close]] }, 5);
      if (!body.ok) throw Error(body.error.message);
      const m = await k.massProperties(body.value);
      if (!m.ok) throw Error(m.error.message);
      expect(m.value.volume).toBeCloseTo(((2.25 * Math.PI) / 2) * 5, 6);
      await k.dispose(body.value);
    }
    expect(await k.liveShapeCount()).toBe(0);
  });
});

describe.skipIf(!existsSync(binary))('circular openings and trimmed arcs', () => {
  function cap(y: number, radius: number): Profile['loops'][number] {
    const start = { x: radius, y };
    const end = { x: -radius, y };
    return [
      { kind: 'arc', start, mid: { x: 0, y: y + radius }, end },
      { kind: 'line', start: end, end: start },
    ];
  }
  function disk(y: number, radius: number): Profile['loops'][number] {
    return [{ kind: 'circle', center: { x: 0, y }, radius }];
  }

  it('refuses bores touching a chord or curved wall, keeps those apart', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const rim = cap(0, 5);
    const invalid = [
      [rim, disk(-2, 1)],
      [rim, disk(0.5, 1)],
      [rim, disk(4, 1)],
      [rim, disk(4.5, 1)],
      [disk(0, 5), cap(2, 3)],
      [disk(0, 5), cap(2, 4)],
      [disk(0, 10), rim, disk(2, 1)],
      [disk(0, 10), rim, disk(5.5, 1)],
      [disk(0, 10), cap(0, 1), disk(0, 2)],
    ];
    for (const [i, loops] of invalid.entries()) {
      await settles(k, loops, 5, String(i));
    }
    expect(await k.liveShapeCount()).toBe(0);
  });

  it('keeps clear bores on either side of the arc and chord', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const rim = cap(0, 5);
    const cases: [Profile['loops'], number][] = [
      [[disk(2, 1), rim], 12.5 - 1],
      [[disk(0, 10), rim, disk(-2, 1), disk(7, 1)], 100 - 12.5 - 2],
    ];
    for (const [loops, area] of cases) {
      const result = await k.extrude({ origin, normal, xDirection, loops }, -5);
      if (!result.ok) throw Error(result.error.message);
      const m = await k.massProperties(result.value);
      if (!m.ok) throw Error(m.error.message);
      expect(m.value.volume).toBeCloseTo(area * Math.PI * 5, 6);
      await k.dispose(result.value);
    }
  });
});

describe.skipIf(!existsSync(binary))('circular openings below curved roofs', () => {
  const start = { x: 6, y: 0 };
  const end = { x: -6, y: 0 };
  const chord = { kind: 'line' as const, start: end, end: start };
  const roofs: [Profile['loops'][number], number][] = [
    [
      [{ kind: 'ellipse', center: { x: 0, y: 0 }, major: start, minor: 3, sweep: Math.PI }, chord],
      9 * Math.PI,
    ],
    [[{ kind: 'spline', poles: [start, { x: 2, y: 4 }, { x: -2, y: 4 }, end] }, chord], 24],
  ];
  function disk(y: number, radius: number): Profile['loops'][number] {
    return [{ kind: 'circle', center: { x: 0, y }, radius }];
  }

  it('refuses circles touching or crossing either roof, keeps one outside', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    for (const [roof] of roofs) {
      for (const y of [-1, 0.4, 2.5, 2.50001, 4]) {
        const loops = [roof, disk(y, 0.5)];
        await settles(k, loops, 4, String(y));
      }
    }
    expect(await k.liveShapeCount()).toBe(0);
  });

  it('preserves clear holes in a curved roof and the roof as a hole in a disk', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    for (const [roof, area] of roofs) {
      const cases: [Profile['loops'], number][] = [
        [[disk(2.49999, 0.5), roof], area - 0.25 * Math.PI],
        [[disk(0, 7), roof, disk(-2, 1)], 48 * Math.PI - area],
      ];
      for (const [loops, expected] of cases) {
        const result = await k.extrude({ origin, normal, xDirection, loops }, 4);
        if (!result.ok) throw Error(result.error.message);
        const m = await k.massProperties(result.value);
        if (!m.ok) throw Error(m.error.message);
        expect(m.value.volume).toBeCloseTo(expected * 4, 6);
        await k.dispose(result.value);
      }
    }
  });
});

describe.skipIf(!existsSync(binary))('elliptical openings and curved rims', () => {
  const start = { x: 5, y: 0 };
  const end = { x: -5, y: 0 };
  const roof: Profile['loops'][number] = [
    { kind: 'arc', start, mid: { x: 0, y: 5 }, end },
    { kind: 'line', start: end, end: start },
  ];
  function oval(y: number, xAxis: number, yAxis: number, minor: number): Profile['loops'][number] {
    return [{ kind: 'ellipse', center: { x: 0, y }, major: { x: xAxis, y: yAxis }, minor }];
  }

  it('refuses contact at the arc or chord and keeps nested cutouts', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const outer = oval(0, 7, 0, 6);
    const invalid = [
      [roof, oval(4, 0, 1, 0.5)],
      [roof, oval(0.5, 0.6, 0.8, 0.25)],
      [roof, oval(-2, 1, 0, 0.5)],
      [oval(0, 7, 0, 5), roof],
      [oval(0, 7, 0, 4), roof],
      [outer, roof, oval(2, 0.6, 0.8, 0.25)],
      [outer, roof, oval(5.2, 0.6, 0, 0.3)],
    ];
    for (const [i, loops] of invalid.entries()) {
      await settles(k, loops, 4, String(i));
    }
    expect(await k.liveShapeCount()).toBe(0);
  });

  it('keeps clear rotated ellipses inside and outside the semicircle', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const cases: [Profile['loops'], number][] = [
      [[oval(2, 0.6, 0.8, 0.25), roof], 12.5 - 0.25],
      [[oval(0, 7, 0, 6), roof, oval(-2, 0.6, 0.8, 0.25)], 42 - 12.5 - 0.25],
    ];
    for (const [loops, area] of cases) {
      const result = await k.extrude({ origin, normal, xDirection, loops }, -4);
      if (!result.ok) throw Error(result.error.message);
      const m = await k.massProperties(result.value);
      if (!m.ok) throw Error(m.error.message);
      expect(m.value.volume).toBeCloseTo(area * Math.PI * 4, 6);
      await k.dispose(result.value);
    }
  });
});

describe.skipIf(!existsSync(binary))('polygonal and curved boundaries', () => {
  const start = { x: 6, y: 0 };
  const end = { x: -6, y: 0 };
  const chord = { kind: 'line' as const, start: end, end: start };
  const roofs: [Profile['loops'][number], number][] = [
    [[{ kind: 'arc', start, mid: { x: 0, y: 6 }, end }, chord], 18 * Math.PI],
    [
      [{ kind: 'ellipse', center: { x: 0, y: 0 }, major: start, minor: 3, sweep: Math.PI }, chord],
      9 * Math.PI,
    ],
    [[{ kind: 'spline', poles: [start, { x: 2, y: 4 }, { x: -2, y: 4 }, end] }, chord], 24],
  ];
  const plate = polygon([-8, -8], [8, -8], [8, 8], [-8, 8]);
  const slot = polygon([-1, 1], [1, 1], [1, 2], [-1, 2]);

  it('refuses contacts between vertices and keeps loops apart from the rim', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    for (const [roof] of roofs) {
      const h = roof[0]?.kind === 'arc' ? 6 : 3;
      const invalid = [
        [roof, polygon([-1, -3], [1, -3], [1, -2], [-1, -2])],
        [roof, polygon([-1, -1], [1, -1], [1, 1], [-1, 1])],
        [roof, polygon([0, 1], [2, 1], [2, h], [0, h])],
        [plate, roof, slot],
        [plate, roof, polygon([-1, h], [1, h], [1, 7], [-1, 7])],
        [plate, roof, polygon([-2, h - 0.1], [2, h - 0.1], [2, 7], [-2, 7])],
        [polygon([-7, -1], [7, -1], [7, h], [-7, h]), roof],
        [plate, polygon([-7, -1], [7, -1], [7, 7], [-7, 7]), roof],
      ];
      for (const [i, loops] of invalid.entries()) {
        await settles(k, loops, 5, String(i));
      }
    }
    expect(await k.liveShapeCount()).toBe(0);
  });

  it('preserves clear holes on either side of the curved path', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    for (const [roof, area] of roofs) {
      const h = roof[0]?.kind === 'arc' ? 6 : 3;
      const y = h + 0.00001;
      const above = polygon([-1, y], [1, y], [1, 7], [-1, 7]);
      const cases: [Profile['loops'], number][] = [
        [[slot, roof], area - 2],
        [[roof, above, plate], 256 - area - 2 * (7 - y)],
      ];
      for (const [loops, expected] of cases) {
        const result = await k.extrude({ origin, normal, xDirection, loops }, -5);
        if (!result.ok) throw Error(result.error.message);
        const m = await k.massProperties(result.value);
        if (!m.ok) throw Error(m.error.message);
        expect(m.value.volume).toBeCloseTo(expected * 5, 6);
        await k.dispose(result.value);
      }
    }
  });
});

describe.skipIf(!existsSync(binary))('pairs of curved paths', () => {
  const box = polygon([-8, -8], [8, -8], [8, 8], [-8, 8]);
  function cap(y: number, rise: number, kind: string): Profile['loops'][number] {
    const start = { x: 3, y };
    const end = { x: -3, y };
    const chord = { kind: 'line' as const, start: end, end: start };
    if (kind === 'arc') return [{ kind, start, mid: { x: 0, y: y + rise }, end }, chord];
    if (kind === 'ellipse')
      return [
        {
          kind,
          center: { x: 0, y },
          major: { x: 3, y: 0 },
          minor: Math.abs(rise),
          sweep: Math.sign(rise) * Math.PI,
        },
        chord,
      ];
    const top = y + (4 * rise) / 3;
    return [{ kind: 'spline', poles: [start, { x: 1, y: top }, { x: -1, y: top }, end] }, chord];
  }
  const kinds = ['arc', 'ellipse', 'spline'];
  it('refuses touching and crossing interiors with separated endpoints', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    for (const a of kinds)
      for (const b of kinds) {
        for (const gap of [-0.01, 0]) {
          const loops = [box, cap(0, 3, a), cap(6 + gap, -3, b)];
          const body = await k.extrude({ origin, normal, xDirection, loops }, 4);
          expect.soft(body.ok, [a, b, gap].join('/')).toBe(false);
        }
      }
    const separate = [cap(0, 3, 'arc'), cap(-1, -2, 'ellipse')];
    await settles(k, separate, 4, 'separate');
    expect(await k.liveShapeCount()).toBe(0);
  });

  it('allows one inner curved rim and the same pair as an island', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const start = { x: 1, y: 1 };
    const end = { x: -1, y: 1 };
    const inner: Profile['loops'][number] = [
      { kind: 'arc', start, mid: { x: 0, y: 2 }, end },
      { kind: 'line', start: end, end: start },
    ];
    const outer = cap(0, 3, 'spline');
    const body = await k.extrude({ origin, normal, xDirection, loops: [inner, outer] }, 4);
    if (!body.ok) throw Error(body.error.message);
    const m = await k.massProperties(body.value);
    if (!m.ok) throw Error(m.error.message);
    expect(m.value.volume).toBeCloseTo((12 - Math.PI / 2) * 4, 6);
    await k.dispose(body.value);
    for (const loops of [
      [outer, inner, box],
      [inner, outer, box],
    ]) {
      await settles(k, loops, 4, 'nested');
    }
  });

  it('keeps separated openings across a narrow gap', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const area = (kind: string) => (kind === 'spline' ? 12 : 4.5 * Math.PI);
    for (const a of kinds)
      for (const b of kinds) {
        const loops = [cap(0, 3, a), box, cap(6.00001, -3, b)];
        const body = await k.extrude({ origin, normal, xDirection, loops }, -4);
        if (!body.ok) throw Error(body.error.message);
        const m = await k.massProperties(body.value);
        if (!m.ok) throw Error(m.error.message);
        expect(m.value.volume).toBeCloseTo((256 - area(a) - area(b)) * 4, 6);
        await k.dispose(body.value);
      }
  });
});

describe.skipIf(!existsSync(binary))('nonadjacent profile edges', () => {
  function bridge(kind: string, gap: number): Profile['loops'][number] {
    const start = { x: 3, y: 0 };
    const end = { x: -3, y: 0 };
    const y = (kind === 'ellipse' ? 2 : 3) + gap;
    const left = { x: -3, y };
    const right = { x: 3, y };
    const edges: Profile['loops'][number] = [
      { kind: 'line', start: end, end: left },
      { kind: 'line', start: left, end: right },
      { kind: 'line', start: right, end: start },
    ];
    if (kind === 'arc') return [{ kind, start, mid: { x: 0, y: 3 }, end }, ...edges];
    if (kind === 'ellipse')
      return [{ kind, center: { x: 0, y: 0 }, major: start, minor: 2, sweep: Math.PI }, ...edges];
    return [{ kind: 'spline', poles: [start, { x: 1, y: 4 }, { x: -1, y: 4 }, end] }, ...edges];
  }
  it('refuses a curve touching or crossing the opposite side of its own loop', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    for (const kind of ['arc', 'ellipse', 'spline']) {
      for (const gap of [-0.01, 0]) {
        const loops = [bridge(kind, gap)];
        const body = await k.extrude({ origin, normal, xDirection, loops }, 4);
        expect.soft(body.ok, kind).toBe(false);
      }
    }
    expect(await k.liveShapeCount()).toBe(0);
  });

  it('keeps a thin connecting strip above the curve', async () => {
    const k = await createBzkKernel(readFileSync(binary));
    const gap = 0.00001;
    for (const kind of ['arc', 'ellipse', 'spline']) {
      const loops = [bridge(kind, gap)];
      const result = await k.extrude({ origin, normal, xDirection, loops }, -4);
      if (!result.ok) throw Error(result.error.message);
      const m = await k.massProperties(result.value);
      if (!m.ok) throw Error(m.error.message);
      const h = kind === 'ellipse' ? 2 : 3;
      const removed = kind === 'spline' ? 12 : 1.5 * Math.PI * h;
      expect(m.value.volume).toBeCloseTo((6 * (h + gap) - removed) * 4, 6);
      await k.dispose(result.value);
    }
  });
});
