import { Refused as GeometryRefused } from '../occt-support.js';
import {
  apply,
  dot,
  length,
  motionOf,
  NONE,
  sub,
  tiltOf,
  twistOf,
  unit,
} from '../tweak-geometry.js';
import type { PartMotion, Vec3 } from '../types.js';
import { Refused } from './load.js';

/** The same hinges as tweakParts, with one optional ruled quadrilateral. */
export function planeMoves(data: Float64Array, motion: PartMotion): number[] {
  let at = 0;
  const read = () => data[at++] as number;
  const point = (): Vec3 => ({ x: read(), y: read(), z: read() });
  const points = () => Array.from({ length: read() }, point);
  const whole = motionOf(motion);
  const turned = motion.turn && Math.abs(motion.turn.angle) > NONE;
  const moves: number[] = [];
  let twist: number[] | undefined;
  try {
    while (at < data.length) {
      const id = read();
      const normal = point();
      const outline = points();
      const picked = points();
      const base = outline[0];
      if (!base) throw new Refused('empty face');
      const matrix = !picked.length
        ? whole
        : turned
          ? twistOf(outline, normal, picked, whole)
          : tiltOf(outline, normal, picked, motion.by);
      if (!matrix) continue;
      if (matrix.length === 24) {
        if (twist || outline.length !== 4 || picked.length !== 2)
          throw new Refused('expected a single twisted wall');
        twist = [id, ...matrix.slice(12)];
        continue;
      }
      const p = apply(matrix, base);
      const n = unit(apply(matrix, normal, true));
      if (length(sub(n, normal)) < NONE && Math.abs(dot(sub(p, base), normal)) < NONE) continue;
      moves.push(id, p.x, p.y, p.z, n.x, n.y, n.z);
    }
  } catch (error) {
    if (error instanceof GeometryRefused) throw new Refused(error.message);
    throw error;
  }
  if (twist) {
    if (moves.length) throw new Refused('the neighbouring faces must stay in their planes');
    return [0, ...twist];
  }
  if (!moves.length) throw new Refused('This move changes nothing. Move across the adjacent faces');
  return [moves.length / 7, ...moves];
}
