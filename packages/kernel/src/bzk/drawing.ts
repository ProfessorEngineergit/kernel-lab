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
  const seen = a[i++] as number;
  const flat = polylines(a.subarray(i)).map((line) => {
    const out: number[] = [];
    for (let k = 0; k + 2 < line.length; k += 3) {
      const [x, y, z] = [line[k] as number, line[k + 1] as number, line[k + 2] as number];
      const dot = (v: Vec3) => v.x * x + v.y * y + v.z * z;
      out.push(dot(right), dot(up));
    }
    return out;
  });
  return { direction, vertices, visible: flat.slice(0, seen), hidden: flat.slice(seen) };
}
