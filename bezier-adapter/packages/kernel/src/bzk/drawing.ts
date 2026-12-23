import type { DrawingDirection, DrawingProjection, drawingBasis } from '../projection.js';
import type { Vec3 } from '../types.js';

export function polylines(a: Float64Array) {
  const lines: number[][] = [];
  for (let i = 0; i < a.length; ) {
    const n = a[i++] as number;
    lines.push(Array.from(a.subarray(i, i + n)));
    i += n;
  }
  return lines;
}
export function projection(
  direction: DrawingDirection,
  frame: ReturnType<typeof drawingBasis>,
  a: Float64Array,
): DrawingProjection {
  const { toViewer, right, up } = frame;
  const vertices: NonNullable<DrawingProjection['vertices']> = [];
  let i = 1;
  while (vertices.length < (a[0] as number)) {
    const world = { x: a[i++] as number, y: a[i++] as number, z: a[i++] as number };
    const dot = (v: Vec3) => v.x * world.x + v.y * world.y + v.z * world.z;
    vertices.push({ world, point: [dot(right), dot(up)], depth: dot(toViewer) });
  }
  const visible: number[][] = [],
    hidden: number[][] = [];
  while (i < a.length) {
    const p = vertices[a[i++] as number],
      q = vertices[a[i++] as number];
    if (!p || !q) throw new Error('Missing projection vertex');
    (a[i++] ? visible : hidden).push([...p.point, ...q.point]);
  }
  return { direction, vertices, visible, hidden };
}
