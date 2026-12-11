/**
 * Hard cases constructed by hand, each with its exact expected result worked out analytically
 * (volume, area, faces, genus, number of solids). Public by construction; licence: this repository.
 *
 * Conventions: millimetres; angles in radians unless named `taper` (degrees, as Bezier's extrude).
 * `fails: true` marks requests that have no valid answer: a kernel passes by refusing them.
 */
import type { Case, Step } from '../bench/src/program.ts';
import {
  XY, XZ, YZ, arc, bezierChainArea, circle, line, p, polygon, profile, rect, roundRect, slot, v,
} from '../bench/src/shapes.ts';

const PI = Math.PI;
const box = (x0: number, y0: number, z0: number, x1: number, y1: number, z1: number): Step => ({
  op: 'box', min: v(x0, y0, z0), max: v(x1, y1, z1),
});
const cyl = (base: [number, number, number], axis: [number, number, number], r: number, h: number): Step => ({
  op: 'cylinder', base: v(...base), axis: v(...axis), radius: r, height: h,
});

const cases: Case[] = [];
function add(c: Omit<Case, 'source'>): void {
  cases.push({ source: 'constructed', ...c });
}

// ---------------------------------------------------------------- extrude
add({
  id: 'extrude/rect', category: 'extrude', timed: 0,
  steps: [{ op: 'extrude', profile: profile(XY(), rect(0, 0, 10, 20)), distance: 5 }],
  expect: { volume: 1000, area: 700, faces: 6, genus: 0 },
});
add({
  id: 'extrude/circle', category: 'extrude', timed: 0,
  steps: [{ op: 'extrude', profile: profile(XY(), circle(0, 0, 5)), distance: 10 }],
  expect: { volume: 250 * PI, area: 150 * PI, faces: 3, genus: 0 },
});
add({
  id: 'extrude/rect-with-hole', category: 'extrude', timed: 0,
  steps: [{ op: 'extrude', profile: profile(XY(), rect(-20, -15, 20, 15), circle(0, 0, 5)), distance: 10 }],
  expect: { volume: (1200 - 25 * PI) * 10, area: 3800 + 50 * PI, faces: 7, genus: 1 },
});
add({
  id: 'extrude/slot', category: 'extrude', timed: 0,
  steps: [{ op: 'extrude', profile: profile(XY(), slot(0, 0, 20, 5)), distance: 4 }],
  expect: { volume: (200 + 25 * PI) * 4, area: 2 * (200 + 25 * PI) + (40 + 10 * PI) * 4, faces: 6, genus: 0 },
});
{
  const h = 10, t = Math.tan((5 * PI) / 180), s1 = 20, s2 = 20 - 2 * h * t;
  const slant = h / Math.cos((5 * PI) / 180);
  add({
    id: 'extrude/taper-5deg', category: 'extrude', timed: 0,
    steps: [{ op: 'extrude', profile: profile(XY(), rect(-10, -10, 10, 10)), distance: h, taper: 5 }],
    expect: {
      volume: (h / 3) * (s1 * s1 + s2 * s2 + s1 * s2),
      area: s1 * s1 + s2 * s2 + 4 * ((s1 + s2) / 2) * slant,
      faces: 6, genus: 0,
    },
    note: 'Bezier: positive taper leans walls in.',
  });
}
{
  const poles = [p(0, 0), p(10, -5), p(20, 5), p(30, 0), p(35, 10), p(25, 25), p(15, 20), p(5, 15), p(-5, 10), p(0, 0)];
  const area = bezierChainArea(poles);
  add({
    id: 'extrude/spline', category: 'extrude', timed: 0,
    steps: [{ op: 'extrude', profile: profile(XY(), [{ kind: 'spline', poles }]), distance: 3 }],
    expect: { volume: Math.abs(area) * 3, genus: 0 },
  });
}
{
  const n = Math.sqrt(1 / 3);
  const plane = { origin: v(5, -3, 2), normal: v(n, n, n), xDirection: v(Math.SQRT1_2, -Math.SQRT1_2, 0) };
  add({
    id: 'extrude/tilted-plane', category: 'extrude', timed: 0,
    steps: [{ op: 'extrude', profile: profile(plane, rect(0, 0, 10, 10), circle(5, 5, 2)), distance: 10 }],
    expect: { volume: (100 - 4 * PI) * 10, faces: 7, genus: 1 },
  });
}
add({
  id: 'extrude/round-rect', category: 'extrude', timed: 0,
  steps: [{ op: 'extrude', profile: profile(XY(), roundRect(0, 0, 30, 20, 4)), distance: 6 }],
  expect: { volume: (600 - (4 - PI) * 16) * 6, faces: 10, genus: 0 },
});
add({
  id: 'extrude/two-regions', category: 'extrude', timed: 0,
  steps: [{ op: 'extrude', profile: profile(XY(), rect(0, 0, 10, 10), rect(20, 0, 30, 10)), distance: 2 }],
  expect: { solids: 2, volume: 400, genus: 0 },
  note: 'Two disjoint outer loops: two solids.',
});

// ---------------------------------------------------------------- revolve
add({
  id: 'revolve/ring', category: 'revolve', timed: 0,
  steps: [{ op: 'revolve', profile: profile(XZ(), rect(10, 0, 14, 6)), axisOrigin: v(0, 0, 0), axisDirection: v(0, 0, 1), angle: 2 * PI }],
  expect: { volume: 576 * PI, area: 480 * PI, faces: 4, genus: 1 },
});
add({
  id: 'revolve/quarter', category: 'revolve', timed: 0,
  steps: [{ op: 'revolve', profile: profile(XZ(), rect(10, 0, 14, 6)), axisOrigin: v(0, 0, 0), axisDirection: v(0, 0, 1), angle: PI / 2 }],
  expect: { volume: 144 * PI, area: 120 * PI + 48, faces: 6, genus: 0 },
});
add({
  id: 'revolve/on-axis', category: 'revolve', timed: 0,
  steps: [{ op: 'revolve', profile: profile(XZ(), rect(0, 0, 5, 10)), axisOrigin: v(0, 0, 0), axisDirection: v(0, 0, 1), angle: 2 * PI }],
  expect: { volume: 250 * PI, area: 150 * PI, faces: 3, genus: 0 },
  note: 'Profile edge on the axis: degenerate geometry must not become a face.',
});
add({
  id: 'revolve/torus', category: 'revolve', timed: 0,
  steps: [{ op: 'revolve', profile: profile(XZ(), circle(10, 0, 2)), axisOrigin: v(0, 0, 0), axisDirection: v(0, 0, 1), angle: 2 * PI }],
  expect: { volume: 80 * PI * PI, area: 80 * PI * PI, faces: 1, genus: 1 },
});
add({
  id: 'revolve/cone-tip-on-axis', category: 'revolve', timed: 0,
  steps: [{ op: 'revolve', profile: profile(XZ(), polygon([p(0, 0), p(6, 0), p(0, 8)])), axisOrigin: v(0, 0, 0), axisDirection: v(0, 0, 1), angle: 2 * PI }],
  expect: { volume: (PI * 36 * 8) / 3, area: PI * 36 + PI * 6 * 10, faces: 2, genus: 0 },
});
add({
  id: 'revolve/helix-3-turns', category: 'revolve', timed: 0,
  steps: [{ op: 'revolve', profile: profile(XZ(), rect(10, 0, 12, 1)), axisOrigin: v(0, 0, 0), axisDirection: v(0, 0, 1), angle: 6 * PI, pitch: 3 }],
  expect: { volume: 6 * PI * 11 * 2, volumeTol: 1e-3, genus: 0 },
  note: 'Screw motion: volume = angle x first moment of the profile about the axis.',
});

// ---------------------------------------------------------------- loft
add({
  id: 'loft/ruled-frustum', category: 'loft', timed: 0,
  steps: [{ op: 'loft', ruled: true, profiles: [profile(XY(0), rect(-10, -10, 10, 10)), profile(XY(10), rect(-5, -5, 5, 5))] }],
  expect: { volume: 7000 / 3, faces: 6, genus: 0 },
});
add({
  id: 'loft/cone-frustum', category: 'loft', timed: 0,
  steps: [{ op: 'loft', profiles: [profile(XY(0), circle(0, 0, 10)), profile(XY(10), circle(0, 0, 5))] }],
  expect: { volume: (1750 * PI) / 3, volumeTol: 1e-5, faces: 3, genus: 0 },
});
add({
  id: 'loft/three-circles', category: 'loft', timed: 0,
  steps: [{ op: 'loft', profiles: [profile(XY(0), circle(0, 0, 10)), profile(XY(10), circle(0, 0, 10)), profile(XY(20), circle(0, 0, 10))] }],
  expect: { volume: 2000 * PI, volumeTol: 1e-4, faces: 3, genus: 0 },
});

// ---------------------------------------------------------------- sweep
add({
  id: 'sweep/line', category: 'sweep', timed: 0,
  steps: [{ op: 'sweep', profile: profile(YZ(0), circle(0, 0, 2)), path: profile(XY(), [line(p(0, 0), p(20, 0))]) }],
  expect: { volume: 80 * PI, area: 8 * PI + 80 * PI, faces: 3, genus: 0 },
});
{
  const c = 10 * Math.SQRT1_2;
  add({
    id: 'sweep/quarter-arc', category: 'sweep', timed: 0,
    steps: [{
      op: 'sweep',
      profile: { origin: v(10, 0, 0), normal: v(0, 1, 0), xDirection: v(1, 0, 0), loops: [circle(0, 0, 1)] },
      path: profile(XY(), [arc(p(10, 0), p(c, c), p(0, 10))]),
    }],
    expect: { volume: 5 * PI * PI, volumeTol: 1e-5, genus: 0 },
  });
}

// ---------------------------------------------------------------- boolean
add({
  id: 'boolean/box-minus-through-hole', category: 'boolean', timed: 2,
  steps: [box(0, 0, 0, 20, 20, 20), cyl([10, 10, -1], [0, 0, 1], 5, 22), { op: 'cut', a: 0, b: 1 }],
  expect: { volume: 8000 - 500 * PI, area: 2400 + 150 * PI, faces: 7, genus: 1 },
});
add({
  id: 'boolean/box-union-generic', category: 'boolean', timed: 2,
  steps: [box(0, 0, 0, 10, 10, 10), box(5, 5, 5, 15, 15, 15), { op: 'fuse', a: 0, b: 1 }],
  expect: { volume: 1875, area: 1050, faces: 12, genus: 0 },
});
add({
  id: 'boolean/box-union-shared-face', category: 'boolean', timed: 2,
  steps: [box(0, 0, 0, 10, 10, 10), box(10, 0, 0, 20, 10, 10), { op: 'fuse', a: 0, b: 1 }],
  expect: { volume: 2000, area: 1000, genus: 0 },
  note: 'Coincident faces.',
});
add({
  id: 'boolean/pocket-flush-top', category: 'boolean', timed: 2,
  steps: [box(0, 0, 0, 20, 20, 10), box(5, 5, 5, 15, 15, 10), { op: 'cut', a: 0, b: 1 }],
  expect: { volume: 3500, area: 1800, faces: 11, genus: 0 },
  note: 'Tool top coplanar with target top.',
});
add({
  id: 'boolean/pocket-overlapping-side', category: 'boolean', timed: 2,
  steps: [box(0, 0, 0, 20, 20, 10), box(-5, 5, 5, 10, 15, 10), { op: 'cut', a: 0, b: 1 }],
  expect: { volume: 4000 - 500, genus: 0 },
  note: 'Coplanar top and the tool sticks out of a side.',
});
add({
  id: 'boolean/cross-cylinders-equal-union', category: 'boolean', timed: 2,
  steps: [cyl([-15, 0, 0], [1, 0, 0], 5, 30), cyl([0, -15, 0], [0, 1, 0], 5, 30), { op: 'fuse', a: 0, b: 1 }],
  expect: { volume: 1500 * PI - 2000 / 3, area: 700 * PI - 400, genus: 0 },
  note: 'Equal radii: the surfaces touch tangentially where the intersection curves cross.',
});
add({
  id: 'boolean/cross-cylinders-equal-cut', category: 'boolean', timed: 2,
  steps: [cyl([-15, 0, 0], [1, 0, 0], 5, 30), cyl([0, -15, 0], [0, 1, 0], 5, 30), { op: 'cut', a: 0, b: 1 }],
  expect: { solids: 2, volume: 750 * PI - 2000 / 3 },
  note: 'Cut into two halves that touch at two points.',
});
add({
  id: 'boolean/cross-cylinders-unequal', category: 'boolean', timed: 2,
  steps: [cyl([-15, 0, 0], [1, 0, 0], 5, 30), cyl([0, -15, 0], [0, 1, 0], 3, 30), { op: 'fuse', a: 0, b: 1 }],
  expect: { volume: 750 * PI + 270 * PI - steinmetzUnequal(5, 3), volumeTol: 1e-6, genus: 0 },
});
add({
  id: 'boolean/sphere-touches-box-at-point', category: 'boolean', timed: 2,
  steps: [box(0, 0, 0, 10, 10, 10), { op: 'sphere', center: v(5, 5, 15), radius: 5 }, { op: 'fuse', a: 0, b: 1 }],
  expect: { solids: 2, volume: 1000 + (500 * PI) / 3 },
  note: 'Point contact.',
});
add({
  id: 'boolean/boxes-share-edge', category: 'boolean', timed: 2,
  steps: [box(0, 0, 0, 10, 10, 10), box(10, 10, 0, 20, 20, 10), { op: 'fuse', a: 0, b: 1 }],
  expect: { solids: 2, volume: 2000 },
  note: 'Edge contact.',
});
add({
  id: 'boolean/cylinder-tangent-to-face', category: 'boolean', timed: 2,
  steps: [box(0, 0, 0, 20, 20, 10), cyl([0, 10, 15], [1, 0, 0], 5, 20), { op: 'fuse', a: 0, b: 1 }],
  expect: { solids: 2, volume: 4000 + 500 * PI },
  note: 'Line contact, tangent.',
});
add({
  id: 'boolean/sliver-union', category: 'boolean', timed: 2,
  steps: [box(0, 0, 0, 10, 10, 10), box(1e-5, 0, 0, 10 + 1e-5, 10, 10), { op: 'fuse', a: 0, b: 1 }],
  expect: { volume: 1000.001, volumeTol: 1e-9, genus: 0 },
  note: 'Faces 1e-5 wide: tiny edges and coplanar overlap.',
});
add({
  id: 'boolean/sliver-intersect', category: 'boolean', timed: 2,
  steps: [box(0, 0, 0, 10, 10, 10), box(1e-5, 0, 0, 10 + 1e-5, 10, 10), { op: 'intersect', a: 0, b: 1 }],
  expect: { volume: 999.999, volumeTol: 1e-9, faces: 6, genus: 0 },
});
add({
  id: 'boolean/cylinder-on-box-edge', category: 'boolean', timed: 2,
  steps: [box(0, 0, 0, 20, 20, 10), cyl([0, 0, -1], [0, 0, 1], 5, 12), { op: 'cut', a: 0, b: 1 }],
  expect: { volume: 4000 - 62.5 * PI, faces: 7, genus: 0 },
  note: 'Cylinder axis on a box edge.',
});
add({
  id: 'boolean/sphere-slab', category: 'boolean', timed: 2,
  steps: [{ op: 'sphere', center: v(0, 0, 0), radius: 10 }, box(-20, -20, -4, 20, 20, 4), { op: 'intersect', a: 0, b: 1 }],
  expect: { volume: (2272 * PI) / 3, area: 328 * PI, faces: 3, genus: 0 },
});
add({
  id: 'boolean/octagon-from-rotated-boxes', category: 'boolean', timed: 3,
  steps: [box(-5, -5, -5, 5, 5, 5), box(-5, -5, -5, 5, 5, 5),
    { op: 'rotate', shape: 1, axisOrigin: v(0, 0, 0), axisDirection: v(0, 0, 1), angle: PI / 4 },
    { op: 'intersect', a: 0, b: 2 }],
  expect: { volume: 2000 * (Math.SQRT2 - 1), faces: 10, genus: 0 },
});
add({
  id: 'boolean/coaxial-coincident-cylinders', category: 'boolean', timed: 2,
  steps: [cyl([0, 0, 0], [0, 0, 1], 5, 10), cyl([0, 0, 5], [0, 0, 1], 5, 10), { op: 'fuse', a: 0, b: 1 }],
  expect: { volume: 375 * PI, area: 200 * PI, genus: 0 },
  note: 'Coincident curved surfaces.',
});
add({
  id: 'boolean/stepped-shaft', category: 'boolean', timed: 2,
  steps: [cyl([0, 0, 0], [0, 0, 1], 5, 10), cyl([0, 0, 0], [0, 0, 1], 3, 20), { op: 'fuse', a: 0, b: 1 }],
  expect: { volume: 340 * PI, area: 25 * PI + 16 * PI + 9 * PI + 100 * PI + 60 * PI, genus: 0 },
  note: 'Coaxial, coplanar bottom faces (left split or merged: face count not checked).',
});
add({
  id: 'boolean/sphere-minus-sphere', category: 'boolean', timed: 2,
  steps: [{ op: 'sphere', center: v(0, 0, 0), radius: 10 }, { op: 'sphere', center: v(10, 0, 0), radius: 10 }, { op: 'cut', a: 0, b: 1 }],
  expect: { volume: (2750 * PI) / 3, faces: 2, genus: 0 },
});
{
  // A plate with 12 holes cut in one call ("12 cuts at once").
  const steps: Step[] = [box(0, 0, 0, 120, 90, 5)];
  for (let i = 0; i < 4; i++) for (let j = 0; j < 3; j++) steps.push(cyl([22.5 + 25 * i, 20 + 25 * j, -1], [0, 0, 1], 3, 7));
  steps.push({ op: 'cutMany', target: 0, tools: steps.map((_, i) => i).filter((i) => i > 0) });
  add({
    id: 'boolean/plate-12-holes-at-once', category: 'cut12', timed: steps.length - 1, steps,
    expect: { volume: 54000 - 540 * PI, area: 23700 + 144 * PI, faces: 18, genus: 12 },
  });
}
{
  // Twelve holes crossing each other and the plate's edge, cut at once.
  const steps: Step[] = [box(0, 0, 0, 60, 60, 10)];
  for (let i = 0; i < 12; i++) {
    const a = (i * 2 * PI) / 12;
    steps.push(cyl([30 + 20 * Math.cos(a), 30 + 20 * Math.sin(a), -1], [0, 0, 1], 7, 12));
  }
  steps.push({ op: 'cutMany', target: 0, tools: steps.map((_, i) => i).filter((i) => i > 0) });
  add({
    id: 'boolean/ring-of-12-overlapping-holes', category: 'cut12', timed: steps.length - 1, steps,
    expect: { solids: 2, volume: 36000 - 10 * overlappingDiscsArea(12, 20, 7), volumeTol: 1e-6, genus: 1 },
    note: 'Neighbouring holes overlap; the tools form a closed ring, so a plug comes loose.',
  });
}

// ---------------------------------------------------------------- fillet
add({
  id: 'fillet/one-edge', category: 'fillet', timed: 1,
  steps: [box(0, 0, 0, 20, 20, 10), { op: 'fillet', shape: 0, edges: { near: [v(10, 0, 10)] }, radius: 2 }],
  expect: { volume: 4000 - 80 + 20 * PI, area: 1512 + 22 * PI, faces: 7, genus: 0 },
});
{
  const a = 16, b = 12, c = 8, r = 2;
  const near = [
    v(10, 0, 0), v(10, 16, 0), v(10, 0, 12), v(10, 16, 12),
    v(0, 8, 0), v(20, 8, 0), v(0, 8, 12), v(20, 8, 12),
    v(0, 0, 6), v(20, 0, 6), v(0, 16, 6), v(20, 16, 6),
  ];
  add({
    id: 'fillet/all-12-edges', category: 'fillet', timed: 1,
    steps: [box(0, 0, 0, 20, 16, 12), { op: 'fillet', shape: 0, edges: { near }, radius: r }],
    expect: {
      volume: a * b * c + 2 * r * (a * b + b * c + a * c) + PI * r * r * (a + b + c) + (4 / 3) * PI * r ** 3,
      area: 2 * (a * b + b * c + a * c) + 2 * PI * r * (a + b + c) + 4 * PI * r * r,
      faces: 26, genus: 0,
    },
    note: 'Rounded box: three fillets meet at every corner.',
  });
}
{
  const r = 2;
  const removed = r * r * (1 - PI / 4) * 72 - 4 * r ** 3 * (5 / 3 - PI / 2);
  add({
    id: 'fillet/top-4-edges', category: 'fillet', timed: 1,
    steps: [box(0, 0, 0, 20, 16, 12), { op: 'fillet', shape: 0, edges: { near: [v(10, 0, 12), v(10, 16, 12), v(0, 8, 12), v(20, 8, 12)] }, radius: r }],
    expect: { volume: 3840 - removed, faces: 10, genus: 0 },
    note: 'A closed chain; the corners meet in mitres.',
  });
}
add({
  id: 'fillet/eats-top-face', category: 'fillet', timed: 1,
  steps: [box(0, 0, 0, 20, 4, 10), { op: 'fillet', shape: 0, edges: { near: [v(10, 0, 10), v(10, 4, 10)] }, radius: 2 }],
  expect: { volume: 640 + 40 * PI, faces: 7, genus: 0 },
  note: 'Radius equals half the width: the top face disappears.',
});
add({
  id: 'fillet/too-big', category: 'fillet', timed: 1,
  steps: [box(0, 0, 0, 20, 4, 10), { op: 'fillet', shape: 0, edges: { near: [v(10, 0, 10), v(10, 4, 10)] }, radius: 2.5 }],
  expect: { fails: true },
  note: 'Two fillets wider than the face between them: no valid result; must refuse.',
});
{
  const R = 10, r = 2;
  const xc = (r * (5 / 6 - PI / 4)) / (1 - PI / 4);
  const removed = 2 * PI * (R - xc) * r * r * (1 - PI / 4);
  add({
    id: 'fillet/cylinder-rim', category: 'fillet', timed: 1,
    steps: [cyl([0, 0, 0], [0, 0, 1], 10, 10), { op: 'fillet', shape: 0, edges: { near: [v(10 * Math.cos(1), 10 * Math.sin(1), 10)] }, radius: r }],
    expect: { volume: 1000 * PI - removed, faces: 4, genus: 0 },
  });
}
add({
  id: 'fillet/concave-edge', category: 'fillet', timed: 1,
  steps: [
    { op: 'extrude', profile: profile(XZ(), polygon([p(0, 0), p(20, 0), p(20, 4), p(4, 4), p(4, 20), p(0, 20)])), distance: -10 },
    { op: 'fillet', shape: 0, edges: { near: [v(4, 5, 4)] }, radius: 3 },
  ],
  expect: { volume: (80 + 64) * 10 + 9 * (1 - PI / 4) * 10, faces: 9, genus: 0 },
  note: 'Adds material in an inside corner.',
});
{
  // Fillet across a boolean seam: the edge where a boss meets a plate.
  add({
    id: 'fillet/boss-root', category: 'fillet', timed: 3,
    steps: [box(0, 0, 0, 40, 40, 5), cyl([20, 20, 5], [0, 0, 1], 8, 10), { op: 'fuse', a: 0, b: 1 },
      { op: 'fillet', shape: 2, edges: { near: [v(20 + 8 * Math.cos(1), 20 + 8 * Math.sin(1), 5)] }, radius: 2 }],
    expect: { volume: 8000 + 640 * PI + filletRingAdded(8, 2), volumeTol: 1e-6, genus: 0 },
  });
}

// ---------------------------------------------------------------- chamfer
add({
  id: 'chamfer/one-edge', category: 'chamfer', timed: 1,
  steps: [box(0, 0, 0, 20, 20, 10), { op: 'chamfer', shape: 0, edges: { near: [v(10, 0, 10)] }, distance: 2 }],
  expect: { volume: 3960, faces: 7, genus: 0 },
});
add({
  id: 'chamfer/top-4-edges', category: 'chamfer', timed: 1,
  steps: [box(0, 0, 0, 20, 16, 12), { op: 'chamfer', shape: 0, edges: { near: [v(10, 0, 12), v(10, 16, 12), v(0, 8, 12), v(20, 8, 12)] }, distance: 1.5 }],
  expect: { volume: 3840 - 76.5, faces: 10, genus: 0 },
});
add({
  id: 'chamfer/hole-edge', category: 'chamfer', timed: 3,
  steps: [box(0, 0, 0, 20, 20, 10), cyl([10, 10, -1], [0, 0, 1], 4, 12), { op: 'cut', a: 0, b: 1 },
    { op: 'chamfer', shape: 2, edges: { near: [v(10 + 4 * Math.cos(1), 10 + 4 * Math.sin(1), 10)] }, distance: 1 }],
  expect: { volume: 4000 - 160 * PI - PI * ((1 / 3) * (25 + 20 + 16) - 16), faces: 8, genus: 1 },
  note: 'Countersink-like conical face.',
});

// ---------------------------------------------------------------- shell
add({
  id: 'shell/box-open-top', category: 'shell', timed: 1,
  steps: [box(0, 0, 0, 20, 16, 12), { op: 'shell', shape: 0, faces: { near: [v(10, 8, 12)] }, thickness: 1 }],
  expect: { volume: 3840 - 18 * 14 * 11, faces: 11, genus: 0 },
});
add({
  id: 'shell/cylinder-open-top', category: 'shell', timed: 1,
  steps: [cyl([0, 0, 0], [0, 0, 1], 10, 10), { op: 'shell', shape: 0, faces: { near: [v(0, 0, 10)] }, thickness: 1 }],
  expect: { volume: 271 * PI, faces: 5, genus: 0 },
});
for (const t of [1, 4]) {
  const a = 30, b = 20, c = 10, r = 3;
  const inner = (a - 2 * t) * (b - 2 * t) - (4 - PI) * Math.max(r - t, 0) ** 2;
  add({
    id: `shell/rounded-box-t${t}-r3`, category: 'shell', timed: 2,
    steps: [box(0, 0, 0, a, b, c),
      { op: 'fillet', shape: 0, edges: { near: [v(0, 0, 5), v(30, 0, 5), v(0, 20, 5), v(30, 20, 5)] }, radius: r },
      { op: 'shell', shape: 1, faces: { near: [v(15, 10, 10)] }, thickness: t }],
    expect: { volume: (a * b - (4 - PI) * r * r) * c - inner * (c - t), genus: 0 },
    note: t > r ? 'Shell thicker than the fillet: inner corners become sharp.' : 'Shell thinner than the fillet.',
  });
}

// ---------------------------------------------------------------- draft
{
  const h = 10, t = Math.tan((5 * PI) / 180);
  const A1 = 20 * 16, A2 = (20 - 2 * h * t) * (16 - 2 * h * t), Am = (20 - h * t) * (16 - h * t);
  add({
    id: 'draft/box-sides-5deg', category: 'draft', timed: 1,
    steps: [box(0, 0, 0, 20, 16, 10), { op: 'draft', shape: 0, faces: { near: [v(10, 0, 5), v(10, 16, 5), v(0, 8, 5), v(20, 8, 5)] }, angle: (5 * PI) / 180, pull: v(0, 0, 1), neutral: v(0, 0, 0) }],
    expect: { volume: (h / 6) * (A1 + A2 + 4 * Am), faces: 6, genus: 0 },
    note: 'Walls lean in going up the pull direction; bottom face keeps its size.',
  });
}

// ---------------------------------------------------------------- moving and removing faces
add({
  id: 'offset/top-face', category: 'offset', timed: 1,
  steps: [box(0, 0, 0, 20, 16, 10), { op: 'offsetFaces', shape: 0, faces: { near: [v(10, 8, 10)] }, distance: 3 }],
  expect: { volume: 20 * 16 * 13, faces: 6, genus: 0 },
});
add({
  id: 'offset/hole-wall', category: 'offset', timed: 3,
  steps: [box(0, 0, 0, 20, 20, 10), cyl([10, 10, -1], [0, 0, 1], 5, 12), { op: 'cut', a: 0, b: 1 },
    { op: 'offsetFaces', shape: 2, faces: { near: [v(15, 10, 5)] }, distance: 1 }],
  expect: { volume: 4000 - 160 * PI, faces: 7, genus: 1 },
  note: 'Outward from the material: the hole shrinks to radius 4.',
});
add({
  id: 'remove/hole', category: 'remove', timed: 3,
  steps: [box(0, 0, 0, 20, 20, 10), cyl([10, 10, -1], [0, 0, 1], 5, 12), { op: 'cut', a: 0, b: 1 },
    { op: 'removeFaces', shape: 2, faces: { near: [v(15, 10, 5)] } }],
  expect: { volume: 4000, faces: 6, genus: 0 },
});
add({
  id: 'remove/fillet', category: 'remove', timed: 2,
  steps: [box(0, 0, 0, 20, 20, 10), { op: 'fillet', shape: 0, edges: { near: [v(10, 0, 10)] }, radius: 2 },
    { op: 'removeFaces', shape: 1, faces: { near: [v(10, 2 - 2 * Math.SQRT1_2, 8 + 2 * Math.SQRT1_2)] } }],
  expect: { volume: 4000, faces: 6, genus: 0 },
});

// ---------------------------------------------------------------- split
add({
  id: 'split/cylinder-through-axis', category: 'split', timed: 1,
  steps: [cyl([0, 0, 0], [0, 0, 1], 5, 10), { op: 'split', shape: 0, origin: v(0, 0, 0), normal: v(1, 0, 0) }],
  expect: { solids: 2, volume: 250 * PI, faces: 8 },
});
add({
  id: 'split/plane-on-face', category: 'split', timed: 1,
  steps: [box(0, 0, 0, 10, 10, 10), { op: 'split', shape: 0, origin: v(0, 0, 10), normal: v(0, 0, 1) }],
  expect: { solids: 1, volume: 1000, faces: 6 },
  note: 'The plane only touches the boundary: nothing to split.',
});
add({
  id: 'split/diagonal-through-edges', category: 'split', timed: 1,
  steps: [box(0, 0, 0, 10, 10, 10), { op: 'split', shape: 0, origin: v(0, 0, 0), normal: v(Math.SQRT1_2, -Math.SQRT1_2, 0) }],
  expect: { solids: 2, volume: 1000, faces: 10 },
});
add({
  id: 'split/u-into-three', category: 'split', timed: 1,
  steps: [
    { op: 'extrude', profile: profile(XZ(), polygon([p(0, 0), p(30, 0), p(30, 20), p(20, 20), p(20, 5), p(10, 5), p(10, 20), p(0, 20)])), distance: -5 },
    { op: 'split', shape: 0, origin: v(0, 0, 12), normal: v(0, 0, 1) }],
  expect: { solids: 3, volume: (600 - 150) * 5 },
});

// ---------------------------------------------------------------- transforms
add({
  id: 'transform/rotate', category: 'transform', timed: 1,
  steps: [box(0, 0, 0, 10, 20, 30), { op: 'rotate', shape: 0, axisOrigin: v(1, 2, 3), axisDirection: v(1, 1, 0), angle: 0.7 }],
  expect: { volume: 6000, area: 2200, faces: 6, genus: 0 },
});
add({
  id: 'transform/mirror', category: 'transform', timed: 1,
  steps: [box(0, 0, 0, 10, 20, 30), { op: 'mirror', shape: 0, point: v(0, 0, 0), normal: v(1, 2, 3) }],
  expect: { volume: 6000, area: 2200, faces: 6, genus: 0 },
});
add({
  id: 'transform/scale', category: 'transform', timed: 1,
  steps: [cyl([0, 0, 0], [0, 0, 1], 5, 10), { op: 'scale', shape: 0, center: v(1, 1, 1), factor: 2 }],
  expect: { volume: 2000 * PI, area: 600 * PI, faces: 3, genus: 0 },
});

// ---------------------------------------------------------------- rebuild of a feature history
{
  // A bracket: plate, 12 holes cut one after another, top rim rounded, then shelled from below.
  const steps: Step[] = [{ op: 'extrude', profile: profile(XY(), rect(0, 0, 120, 90)), distance: 10 }];
  let cur = 0;
  for (let i = 0; i < 4; i++) for (let j = 0; j < 3; j++) {
    steps.push({ op: 'extrude', profile: profile(XY(-1), circle(22.5 + 25 * i, 20 + 25 * j, 3)), distance: 12 });
    steps.push({ op: 'cut', a: cur, b: steps.length - 1 });
    cur = steps.length - 1;
  }
  steps.push({ op: 'fillet', shape: cur, edges: { near: [v(60, 0, 10), v(60, 90, 10), v(0, 45, 10), v(120, 45, 10)] }, radius: 2 });
  const r = 2;
  const removed = r * r * (1 - PI / 4) * 420 - 4 * r ** 3 * (5 / 3 - PI / 2);
  add({
    id: 'rebuild/plate-12-holes-rim', category: 'rebuild', timed: 'all', steps,
    expect: { volume: 108000 - 12 * 90 * PI - removed, genus: 12 },
    note: 'The whole history is timed: what a rebuild after a small change costs without caching.',
  });
}

/** Volume (per unit length of the other) of two perpendicular cylinders' common part, radii R > r. */
function steinmetzUnequal(R: number, r: number): number {
  // Common volume = 8 * integral_0^r sqrt(r^2 - z^2) * sqrt(R^2 - z^2) dz (Gauss-Legendre, 64 pts).
  const n = 2000;
  let s = 0;
  for (let i = 0; i < n; i++) {
    // Midpoint rule in theta: z = r sin(theta), dz = r cos(theta) dtheta (smooth integrand).
    const th = ((i + 0.5) / n) * (PI / 2);
    const z = r * Math.sin(th);
    s += r * Math.cos(th) * Math.sqrt(R * R - z * z) * r * Math.cos(th);
  }
  return 8 * s * (PI / 2 / n);
}

/** Area of the union of n discs of radius r with centres evenly on a circle of radius R. */
function overlappingDiscsArea(n: number, R: number, r: number): number {
  const d = 2 * R * Math.sin(PI / n); // distance between neighbours
  if (d >= 2 * r) return n * PI * r * r;
  const lens = 2 * r * r * Math.acos(d / (2 * r)) - (d / 2) * Math.sqrt(4 * r * r - d * d);
  return n * PI * r * r - n * lens; // only neighbours overlap for these sizes
}

/** Material a fillet of radius r adds at the root of a boss of radius R on a flat face. */
function filletRingAdded(R: number, r: number): number {
  // Cross-section: square corner region r^2(1 - pi/4) outside the boss, centroid at R + xc.
  const xc = (r * (5 / 6 - PI / 4)) / (1 - PI / 4);
  return 2 * PI * (R + xc) * r * r * (1 - PI / 4);
}

export default cases;
