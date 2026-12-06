/** Helpers to write benchmark programs: planes, profiles and points. */
import type { P2, Profile, Segment, V3 } from './program.ts';

export const v = (x: number, y: number, z: number): V3 => ({ x, y, z });
export const p = (x: number, y: number): P2 => ({ x, y });

export interface Plane {
  origin: V3;
  normal: V3;
  xDirection: V3;
}
export const XY = (z = 0): Plane => ({ origin: v(0, 0, z), normal: v(0, 0, 1), xDirection: v(1, 0, 0) });
/** The XZ plane seen so that local y is world +z (normal -y). */
export const XZ = (y = 0): Plane => ({ origin: v(0, y, 0), normal: v(0, -1, 0), xDirection: v(1, 0, 0) });
/** The YZ plane: local x is world +y, local y is world +z. */
export const YZ = (x = 0): Plane => ({ origin: v(x, 0, 0), normal: v(1, 0, 0), xDirection: v(0, 1, 0) });

export const profile = (plane: Plane, ...loops: Segment[][]): Profile => ({ ...plane, loops });

export const line = (a: P2, b: P2): Segment => ({ kind: 'line', start: a, end: b });
export const arc = (a: P2, m: P2, b: P2): Segment => ({ kind: 'arc', start: a, mid: m, end: b });
export const circle = (cx: number, cy: number, r: number): Segment[] => [
  { kind: 'circle', center: p(cx, cy), radius: r },
];

export function polygon(pts: P2[]): Segment[] {
  return pts.map((a, i) => line(a, pts[(i + 1) % pts.length]!));
}
export const rect = (x0: number, y0: number, x1: number, y1: number): Segment[] =>
  polygon([p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)]);

/** A slot: two semicircles of radius r joined by straight sides, centres `len` apart on x. */
export function slot(cx: number, cy: number, len: number, r: number): Segment[] {
  const h = len / 2;
  return [
    line(p(cx - h, cy - r), p(cx + h, cy - r)),
    arc(p(cx + h, cy - r), p(cx + h + r, cy), p(cx + h, cy + r)),
    line(p(cx + h, cy + r), p(cx - h, cy + r)),
    arc(p(cx - h, cy + r), p(cx - h - r, cy), p(cx - h, cy - r)),
  ];
}

/** A rectangle with round corners of radius r. */
export function roundRect(x0: number, y0: number, x1: number, y1: number, r: number): Segment[] {
  const c = r * (1 - Math.SQRT1_2);
  return [
    line(p(x0 + r, y0), p(x1 - r, y0)),
    arc(p(x1 - r, y0), p(x1 - c, y0 + c), p(x1, y0 + r)),
    line(p(x1, y0 + r), p(x1, y1 - r)),
    arc(p(x1, y1 - r), p(x1 - c, y1 - c), p(x1 - r, y1)),
    line(p(x1 - r, y1), p(x0 + r, y1)),
    arc(p(x0 + r, y1), p(x0 + c, y1 - c), p(x0, y1 - r)),
    line(p(x0, y1 - r), p(x0, y0 + r)),
    arc(p(x0, y0 + r), p(x0 + c, y0 + c), p(x0 + r, y0)),
  ];
}

/** Signed area of a closed chain of cubic Bézier pieces (Green's theorem, exact quadrature). */
export function bezierChainArea(poles: P2[]): number {
  // 5-point Gauss-Legendre is exact for the degree-5 integrand x*y'.
  const g = [
    [-0.906179845938664, 0.236926885056189],
    [-0.538469310105683, 0.478628670499366],
    [0, 0.568888888888889],
    [0.538469310105683, 0.478628670499366],
    [0.906179845938664, 0.236926885056189],
  ];
  let area = 0;
  for (let i = 0; i + 3 < poles.length; i += 3) {
    const [a, b, c, d] = [poles[i]!, poles[i + 1]!, poles[i + 2]!, poles[i + 3]!];
    for (const [xi, w] of g) {
      const t = (xi! + 1) / 2;
      const s = 1 - t;
      const x = s * s * s * a.x + 3 * s * s * t * b.x + 3 * s * t * t * c.x + t * t * t * d.x;
      const y = s * s * s * a.y + 3 * s * s * t * b.y + 3 * s * t * t * c.y + t * t * t * d.y;
      const dx = 3 * (s * s * (b.x - a.x) + 2 * s * t * (c.x - b.x) + t * t * (d.x - c.x));
      const dy = 3 * (s * s * (b.y - a.y) + 2 * s * t * (c.y - b.y) + t * t * (d.y - c.y));
      area += (w! / 2) * 0.5 * (x * dy - y * dx);
    }
  }
  return area;
}
