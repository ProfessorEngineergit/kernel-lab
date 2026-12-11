/**
 * Kernel-neutral benchmark programs. A case is a list of steps in Bezier's vocabulary
 * (reference/kernel.ts); steps refer to earlier steps by index. Every driver (OCCT in
 * WebAssembly, native OCCT, the lab kernel) runs the same program; one checker judges all results.
 */

export interface V3 {
  x: number;
  y: number;
  z: number;
}
export interface P2 {
  x: number;
  y: number;
}

export type Segment =
  | { kind: 'line'; start: P2; end: P2 }
  | { kind: 'arc'; start: P2; mid: P2; end: P2 }
  | { kind: 'circle'; center: P2; radius: number }
  | { kind: 'spline'; poles: P2[] }
  | { kind: 'ellipse'; center: P2; major: P2; minor: number; from?: number; sweep?: number };

export interface Profile {
  loops: Segment[][];
  origin: V3;
  normal: V3;
  xDirection: V3;
}

/** Picks edges by geometry, so every kernel picks the same ones: the edge nearest each point. */
export interface EdgePick {
  near: V3[];
}
/** Picks faces by geometry: the face nearest each point. */
export interface FacePick {
  near: V3[];
}

export type Step =
  | { op: 'extrude'; profile: Profile; distance: number; taper?: number }
  | { op: 'revolve'; profile: Profile; axisOrigin: V3; axisDirection: V3; angle: number; pitch?: number }
  | { op: 'loft'; profiles: Profile[]; ruled?: boolean }
  | { op: 'sweep'; profile: Profile; path: Profile }
  | { op: 'box'; min: V3; max: V3 }
  | { op: 'cylinder'; base: V3; axis: V3; radius: number; height: number }
  | { op: 'sphere'; center: V3; radius: number }
  | { op: 'import'; file: string }
  | { op: 'fuse' | 'cut' | 'intersect'; a: number; b: number }
  | { op: 'cutMany'; target: number; tools: number[] }
  | { op: 'translate'; shape: number; by: V3 }
  | { op: 'rotate'; shape: number; axisOrigin: V3; axisDirection: V3; angle: number }
  | { op: 'mirror'; shape: number; point: V3; normal: V3 }
  | { op: 'scale'; shape: number; center: V3; factor: number }
  | { op: 'split'; shape: number; origin: V3; normal: V3 }
  | { op: 'fillet'; shape: number; edges: EdgePick; radius: number }
  | { op: 'chamfer'; shape: number; edges: EdgePick; distance: number }
  | { op: 'shell'; shape: number; faces: FacePick; thickness: number }
  | { op: 'draft'; shape: number; faces: FacePick; angle: number; pull: V3; neutral: V3 }
  | { op: 'offsetFaces'; shape: number; faces: FacePick; distance: number }
  | { op: 'removeFaces'; shape: number; faces: FacePick }
  | { op: 'stepRoundtrip'; shape: number }
  | { op: 'tessellate'; shape: number; linearDeflection: number; angularDeflection: number };

/** What a correct result must satisfy. Every given field is checked. */
export interface Expect {
  /** The request has no valid answer: the kernel must refuse it (an error), not return a shape. */
  fails?: boolean;
  /** Number of solids in the result (default 1). */
  solids?: number;
  /** Instead of an exact count: at least this many solids (splits and booleans on corpus models). */
  solidsAtLeast?: number;
  /** Exact volume with relative tolerance (default 1e-6). */
  volume?: number;
  volumeTol?: number;
  /** Exact area with relative tolerance (default 1e-6). */
  area?: number;
  areaTol?: number;
  /** Number of faces (convention-independent cases only). */
  faces?: number;
  /** Genus of each solid's boundary, summed (holes through the part). */
  genus?: number;
  /** The result volume lies in [min, max] (fillet sanity bounds where no exact value exists). */
  volumeRange?: [number, number];
}

export interface Case {
  id: string;
  /** Operation family, for the per-category report. */
  category: string;
  /** Where the inputs come from: 'constructed', 'nist', 'abc'. */
  source: string;
  steps: Step[];
  /** Index of the step that is timed and checked; 'all' times the whole program (rebuilds). */
  timed: number | 'all';
  expect: Expect;
  /** Why the case is here. */
  note?: string;
}
