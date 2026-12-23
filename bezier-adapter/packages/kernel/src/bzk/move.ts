import { Refused as GeometryRefused } from '../occt-support.js';
import { length, type Matrix, motionOf, NONE, tiltOf, twistOf } from '../tweak-geometry.js';
import type { PartMotion, Vec3 } from '../types.js';
import { Refused } from './load.js';

/**
 * How each face with something picked on it moves (the hinges of `tweak-parts.ts`): the numbers
 * the kernel's move takes. `data` lists the faces, as the picks call writes them.
 */
export function faceMoves(data: Float64Array, motion: PartMotion): number[] {
  let at = 0;
  const read = () => data[at++] as number;
  const point = (): Vec3 => ({ x: read(), y: read(), z: read() });
  const points = () => Array.from({ length: read() }, point);
  const whole = motionOf(motion);
  const turned = motion.turn !== undefined && Math.abs(motion.turn.angle) > NONE;
  const moves: number[] = [];
  let count = 0;
  try {
    while (at < data.length) {
      const id = read();
      const flat = read() === 1;
      const itself = read() === 1;
      const normal = point();
      const outline = points();
      const picked = points();
      let matrix: Matrix | null = whole;
      if (!itself && flat)
        matrix = turned
          ? twistOf(outline, normal, picked, whole)
          : tiltOf(outline, normal, picked, motion.by);
      if (matrix === null) continue;
      count++;
      const ruled = matrix.length === 24;
      moves.push(id, Number(ruled), ...(ruled ? matrix.slice(12) : matrix));
    }
  } catch (error) {
    if (error instanceof GeometryRefused) throw new Refused(error.message);
    throw error;
  }
  if (count === 0 || (length(motion.by) < NONE && !turned))
    throw new Refused(
      'This move changes nothing: it runs along what you picked. Move it across the faces beside it',
    );
  return [count, ...moves];
}
