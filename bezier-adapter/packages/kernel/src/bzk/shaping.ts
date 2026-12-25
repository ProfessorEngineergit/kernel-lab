import type { KernelResult } from '../errors.js';
import type { Profile } from '../kernel.js';
import type { ShapeId, ShapeWithHistory, Vec3 } from '../types.js';

/** A piece of a path, a guide or a centre line, in space. `edge` stands for an edge of a solid. */
export type PathSegment =
  | { kind: 'line'; start: Vec3; end: Vec3 }
  | { kind: 'arc'; start: Vec3; mid: Vec3; end: Vec3 }
  | { kind: 'circle'; center: Vec3; normal: Vec3; radius: number }
  | { kind: 'spline'; poles: readonly Vec3[] }
  | { kind: 'edge'; edge: ShapeId };
export type Path = readonly PathSegment[];

/** An outline of a loft: a sketch, a flat face of a solid, or, first or last, a point. */
export type LoftSection = { profile: Profile } | { face: ShapeId } | { point: Vec3 };

/**
 * How the walls leave the first outline or reach the last one. `strength` is how far they keep to it, 1 by
 * default. `tangent` goes on the faces beside a face section, `angle` is in degrees outwards; at
 * a point `round` is tangent to a plane and `straight` like a cone.
 */
export type LoftEnd = { strength?: number } & (
  | { kind: 'free' | 'square' | 'tangent' | 'straight' }
  | { kind: 'angle'; angle: number }
  | { kind: 'along' | 'round'; direction: Vec3 }
);

export interface LoftOptions {
  ruled?: boolean;
  /** Back to the first outline. */
  closed?: boolean;
  start?: LoftEnd;
  end?: LoftEnd;
  /** Curves on the walls, each of which touches every outline. */
  guides?: readonly Path[];
  /** The guides turn and scale the outline as a whole. */
  keepShape?: boolean;
  centreLine?: Path;
}

export interface SweepOptions {
  /** Degrees over the whole path. */
  twist?: number;
  /** Size of the outline at the end of the path. */
  scale?: number;
  /** A curve the outline keeps facing, */
  guide?: Path;
  /** and grows with the distance to. */
  guideScales?: boolean;
}

/**
 * The shape across a blend: a ball's arc, one that takes on the curvature of the faces, a conic (`rho` between
 * 0 and 1: 0.5 is a parabola, more goes further into the corner), or flat.
 */
export type BlendSection = 'round' | 'curvature' | 'chamfer' | { rho: number };

/** One size, or sizes at places on the run of edges, evenly or smoothly from one to the next. */
export type BlendSize = number | { at: readonly { point: Vec3; size: number }[]; smooth?: boolean };

/** What bzk offers beyond Bezier's interface. */
export interface Shaping {
  /** Directions at the ends, points, guides, a centre line, closed. */
  loftWith(sections: readonly LoftSection[], options?: LoftOptions): Promise<KernelResult<ShapeId>>;
  /** Paths in space, twist, scale and a guide. */
  sweepWith(profile: Profile, path: Path, options?: SweepOptions): Promise<KernelResult<ShapeId>>;
  /** Rounds and bevels with sizes that change along the edges, and with other sections. */
  blendWith(
    solid: ShapeId,
    edges: readonly ShapeId[],
    size: BlendSize,
    section?: BlendSection,
  ): Promise<KernelResult<ShapeWithHistory>>;
  /** A blend between two faces that share no edge, over what lies between them. */
  blendFaces(
    solid: ShapeId,
    faces: readonly [ShapeId, ShapeId],
    size: number,
    section?: BlendSection,
  ): Promise<KernelResult<ShapeWithHistory>>;
}

type Encode = (profile: Profile) => number[];
const xyz = (v: Vec3) => [v.x, v.y, v.z];

function encodePath(path: Path): number[] {
  const one = (s: PathSegment): number[] => {
    switch (s.kind) {
      case 'line':
        return [0, ...xyz(s.start), ...xyz(s.end)];
      case 'arc':
        return [1, ...xyz(s.start), ...xyz(s.mid), ...xyz(s.end)];
      case 'circle':
        return [2, ...xyz(s.center), ...xyz(s.normal), s.radius];
      case 'spline':
        return [4, s.poles.length, ...s.poles.flatMap(xyz)];
      case 'edge':
        return [5, s.edge];
    }
  };
  return [path.length, ...path.flatMap(one)];
}

function encodeEnd(end: LoftEnd = { kind: 'free' }): number[] {
  const k = end.strength ?? 1;
  switch (end.kind) {
    case 'free':
      return [0, k];
    case 'square':
      return [1, k];
    case 'angle':
      return [2, k, end.angle];
    case 'along':
      return [3, k, ...xyz(end.direction)];
    case 'tangent':
      return [4, k];
    case 'round':
      return [5, k, ...xyz(end.direction)];
    case 'straight':
      return [6, k];
  }
}

const optional = (path?: Path) => (path ? [1, ...encodePath(path)] : [0]);

export function encodeLoft(sections: readonly LoftSection[], o: LoftOptions, sketch: Encode) {
  const guides = o.guides ?? [];
  return [
    ...[o.ruled, o.closed, o.keepShape].map((x) => Number(x === true)),
    ...encodeEnd(o.start),
    ...encodeEnd(o.end),
    guides.length,
    ...guides.flatMap(encodePath),
    ...optional(o.centreLine),
    sections.length,
    ...sections.flatMap((s) => {
      if ('profile' in s) return [0, ...sketch(s.profile)];
      return 'face' in s ? [1, s.face] : [2, ...xyz(s.point)];
    }),
  ];
}

export function encodeSweep(profile: Profile, path: Path, o: SweepOptions, sketch: Encode) {
  return [
    o.twist ?? 0,
    o.scale ?? 1,
    Number(o.guide !== undefined),
    Number(o.guideScales === true),
    ...(o.guide ? encodePath(o.guide) : []),
    ...encodePath(path),
    ...sketch(profile),
  ];
}

const encodeSection = (s: BlendSection): number[] =>
  typeof s === 'object' ? [2, s.rho] : [{ round: 0, curvature: 1, chamfer: 3 }[s], 0];

export function encodeBlend(
  solid: ShapeId,
  edges: readonly ShapeId[],
  size: BlendSize,
  section: BlendSection,
) {
  const sizes =
    typeof size === 'number'
      ? [0, size]
      : [size.smooth ? 2 : 1, size.at.length, ...size.at.flatMap((x) => [...xyz(x.point), x.size])];
  return [solid, ...encodeSection(section), ...sizes, edges.length, ...edges];
}

export function encodeFaceBlend(
  solid: ShapeId,
  faces: readonly ShapeId[],
  size: number,
  section: BlendSection,
) {
  return [solid, ...encodeSection(section), size, faces.length, ...faces];
}
