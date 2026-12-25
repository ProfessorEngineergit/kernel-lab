/**
 * Bezier's `Kernel` over the bzk kernel, with no other kernel behind it: what bzk cannot do is
 * refused, so the step that asked for it is taken back. Local branch only, while bzk is
 * unfinished.
 */

import { CONTACT_TOLERANCE } from '../contacts.js';
import { err, type KernelError, type KernelErrorCode, type KernelResult, ok } from '../errors.js';
import { partForFaces, stlOf } from '../export-parts.js';
import type {
  GeometryKernel,
  ImportOptions,
  Profile,
  ProfileSegment,
  StepPart,
} from '../kernel.js';
import type { DrawingDirection } from '../projection.js';
import { drawingBasis } from '../projection.js';
import { COMBINE_REFUSED } from '../refine-history.js';
import { keyOf, type ShapeStore } from '../shape-store.js';
import type {
  EdgeSet,
  EvolutionData,
  FaceHash,
  Mesh,
  PartMotion,
  ShapeFacts,
  ShapeId,
  ShapeWithHistory,
  TessellationOptions,
  Vec3,
} from '../types.js';
import { DEFAULT_TESSELLATION } from '../types.js';
import { Display } from './display.js';
import { polylines, projection } from './drawing.js';
import { KeptImports, type Parts } from './kept.js';
import { type Call, loadBzk, Refused, Worded } from './load.js';
import { faceMoves } from './move.js';
import { AdoptedPackets, encodePacket, packetsOf } from './packets.js';
import { placedParts } from './parts.js';
import {
  type BlendSection,
  type BlendSize,
  encodeBlend,
  encodeFaceBlend,
  encodeLoft,
  encodeSweep,
  type LoftOptions,
  type LoftSection,
  type Path,
  type Shaping,
  type SweepOptions,
} from './shaping.js';

const SURFACES = [
  'plane',
  'cylinder',
  'cone',
  'sphere',
  'torus',
  'bspline',
  'extrusion',
  'revolution',
];

const CURVES = ['line', 'circle', 'ellipse', 'bspline'];

const OPS = {
  count: 0,
  extrude: 1,
  taper: 51,
  taperFits: 69,
  boolean: 2,
  translate: 3,
  tessellate: 4,
  edges: 5,
  faces: 6,
  hashes: 7,
  bounds: 8,
  mass: 9,
  subShapes: 10,
  facePlane: 11,
  measureFaces: 12,
  dispose: 13,
  blend: 14,
  bevel: 52,
  fits: 64,
  shell: 15,
  sharedEdge: 16,
  importStep: 17,
  importAndKeep: 53,
  importWithSources: 63,
  writeBody: 62,
  restore: 54,
  forget: 55,
  partSources: 56,
  importMesh: 51,
  exportStep: 57,
  exportProducts: 58,
  duplicate: 19,
  compound: 20,
  solidFaces: 21,
  partition: 22,
  sharedVertex: 23,
  rotate: 24,
  extrudeFace: 25,
  split: 26,
  mirror: 27,
  scale: 28,
  revolve: 29,
  measure: 30,
  cylinder: 31,
  contact: 32,
  offsetFaces: 33,
  pickedFaces: 49,
  moveFaces: 50,
  importIges: 59,
  writePacket: 60,
  readPacket: 61,
  draftFaces: 35,
  removeFaces: 36,
  detail: 37,
  outlines: 38,
  nearby: 39,
  resize: 40,
  loft: 41,
  loftWith: 65,
  sweepWith: 66,
  blendWith: 67,
  blendFaces: 68,
  sweep: 42,
  flat: 43,
  section: 44,
  band: 45,
  project: 46,
  horizontal: 47,
  wrap: 48,
} as const;

const unfit = (what: 'round' | 'bevel', size: number, fits = 0) =>
  `A ${String(size)} mm ${what} does not fit on this edge. ` +
  `Try a smaller ${what === 'round' ? 'radius' : 'distance'}` +
  (fits > 0 ? `: up to ${String(fits)} mm fits.` : '.');

const xyz = (v: Vec3) => [v.x, v.y, v.z];
const vec = (a: Float64Array, i: number): Vec3 => ({
  x: a[i] as number,
  y: a[i + 1] as number,
  z: a[i + 2] as number,
});
const shape = (n: number) => n as ShapeId;

/** `message` is for the user; the kernel's own words go along as detail, for bug reports. */
/** Refusals of the kernel with a reason the user can act on. */
const SHOWN: ReadonlyMap<string, string> = new Map([
  ['smooth edge', 'This edge is already smooth, so there is no corner to work on.'],
  [
    'revolve: the turns run into each other',
    'The turns would run into each other. Use a larger pitch or a lower profile.',
  ],
]);

function refusal(code: KernelErrorCode, message: string, error: unknown): KernelResult<never> {
  if (error instanceof Worded) return err(code, error.message);
  if (!(error instanceof Refused)) throw error;
  return err(code, SHOWN.get(error.message) ?? message, error.message);
}

function encodeSegment(segment: ProfileSegment): number[] {
  switch (segment.kind) {
    case 'line':
      return [0, segment.start.x, segment.start.y, segment.end.x, segment.end.y];
    case 'arc':
      return [
        1,
        segment.start.x,
        segment.start.y,
        segment.mid.x,
        segment.mid.y,
        segment.end.x,
        segment.end.y,
      ];
    case 'circle':
      return [2, segment.center.x, segment.center.y, segment.radius];
    case 'ellipse':
      return [
        3,
        segment.center.x,
        segment.center.y,
        segment.major.x,
        segment.major.y,
        segment.minor,
        segment.from ?? 0,
        segment.sweep ?? 2 * Math.PI,
      ];
    case 'spline': {
      const poles = segment.poles;
      if (poles.length < 4 || (poles.length - 1) % 3) throw new Refused('invalid cubic spline');
      return [4, poles.length, ...poles.flatMap((p) => [p.x, p.y])];
    }
  }
}

function encodeProfile(profile: Profile, distance: number): number[] {
  return [
    ...xyz(profile.origin),
    ...xyz(profile.normal),
    ...xyz(profile.xDirection),
    distance,
    profile.loops.length,
    ...profile.loops.flatMap((loop) => [loop.length, ...loop.flatMap(encodeSegment)]),
  ];
}

/** Reads [new id, modified, generated, deleted, unchanged] as the boolean and blend calls return it. */
function history(out: Float64Array): ShapeWithHistory {
  let at = 1;
  const next = () => out[at++] as number;
  const list = () => Array.from({ length: next() }, () => next() as FaceHash);
  const modified = Array.from({ length: next() }, () => ({ from: next() as FaceHash, to: list() }));
  const evolution: EvolutionData = {
    modified,
    generated: list(),
    deleted: list(),
    unchanged: list(),
  };
  return { shape: shape(out[0] as number), evolution };
}

class Bzk {
  readonly #call: Call;
  // The WASM instance retains one immutable body independently of live handles.
  #keptKey: string | undefined;
  readonly #parts = new Map<string, Parts>();
  readonly #store: KeptImports | undefined;
  readonly #display = new Display();
  /** Meshes other workers made. */
  readonly #adopted = new AdoptedPackets();
  /** Hashes of the face handles given out, for calls that take faces and need hashes. */
  readonly #hashOfFace = new Map<number, FaceHash>();

  constructor(call: Call, store?: ShapeStore) {
    this.#call = call;
    this.#store = store && new KeptImports(store);
  }

  async #try<T>(
    code: KernelErrorCode,
    message: string,
    run: () => T | Promise<T>,
  ): Promise<KernelResult<T>> {
    try {
      return ok(await run());
    } catch (error) {
      return refusal(code, message, error);
    }
  }

  async extrude(profile: Profile, distance: number, taper = 0) {
    const run = (op: number, ...more: number[]) =>
      this.#try('open-profile', 'This sketch could not be turned into a solid.', () =>
        shape(this.#call(op, [...encodeProfile(profile, distance), ...more])[0] as number),
      );
    if (taper === 0) return run(OPS.extrude);
    const made = await run(OPS.taper, taper);
    if (made.ok) return made;
    // A sketch that only leans too far is told how far it could.
    const found = await run(OPS.taperFits, taper);
    if (!found.ok || !(found.value > 0)) return made;
    const words =
      `The walls run into each other when they lean by ${String(taper)}°. ` +
      `Up to ${String(Math.sign(taper) * found.value)}° fits.`;
    return err(made.error.code, words, made.error.detail);
  }

  loft(profiles: readonly Profile[], ruled = false) {
    return this.#try('open-profile', 'These sections could not be lofted into a solid.', () =>
      shape(
        this.#call(
          OPS.loft,
          profiles.flatMap((p) => encodeProfile(p, Number(ruled))),
        )[0] as number,
      ),
    );
  }
  loftWith(sections: readonly LoftSection[], options: LoftOptions = {}) {
    return this.#shaped(OPS.loftWith, () =>
      encodeLoft(sections, options, (p) => encodeProfile(p, 0)),
    );
  }
  sweepWith(profile: Profile, path: Path, options: SweepOptions = {}) {
    return this.#shaped(OPS.sweepWith, () =>
      encodeSweep(profile, path, options, (p) => encodeProfile(p, 0)),
    );
  }
  blendWith(
    solid: ShapeId,
    edges: readonly ShapeId[],
    size: BlendSize,
    section: BlendSection = 'round',
  ) {
    return this.#said('radius-too-large', () =>
      history(this.#call(OPS.blendWith, encodeBlend(solid, edges, size, section))),
    );
  }
  blendFaces(
    solid: ShapeId,
    faces: readonly [ShapeId, ShapeId],
    size: number,
    section: BlendSection = 'round',
  ) {
    return this.#said('radius-too-large', () =>
      history(this.#call(OPS.blendFaces, encodeFaceBlend(solid, faces, size, section))),
    );
  }
  #shaped(op: number, args: () => number[]) {
    return this.#said('open-profile', () => shape(this.#call(op, args())[0] as number));
  }
  /** The kernel's reasons for these are sentences for the user. */
  async #said<T>(
    code: 'open-profile' | 'radius-too-large',
    make: () => T,
  ): Promise<KernelResult<T>> {
    const made = await this.#try(code, '', make);
    if (made.ok || made.error.message) return made;
    const said = made.error.detail ?? 'This shape could not be made';
    const text = said.replace(/^\w+: /, '');
    return err(code, `${text.charAt(0).toUpperCase()}${text.slice(1)}.`, said);
  }
  sweep(profile: Profile, path: Profile) {
    return this.#try('open-profile', 'The profile could not be swept along this path.', () =>
      shape(
        this.#call(OPS.sweep, [
          ...encodeProfile(profile, 0),
          ...encodeProfile(path, 0),
        ])[0] as number,
      ),
    );
  }
  revolve(profile: Profile, origin: Vec3, axis: Vec3, angle: number, pitch = 0) {
    return this.#try('open-profile', 'This sketch could not be revolved into a solid.', () => {
      const args = [...encodeProfile(profile, angle), ...xyz(origin), ...xyz(axis), pitch];
      return shape(this.#call(OPS.revolve, args)[0] as number);
    });
  }

  extrudeFace(face: ShapeId, distance: number) {
    return this.#try(
      'invalid-result',
      'This face could not be extruded. Select a flat face and a non-zero distance.',
      () => shape(this.#call(OPS.extrudeFace, [face, distance])[0] as number),
    );
  }

  #boolean(
    kind: 'fuse' | 'cut' | 'intersect',
    a: ShapeId,
    b: ShapeId,
    message: string,
    merge = false,
    followTool = false,
  ) {
    const code = { fuse: 0, cut: 1, intersect: 2 }[kind];
    return this.#try('boolean-failed', message, () =>
      history(this.#call(OPS.boolean, [code, a, b, Number(merge), Number(followTool)])),
    );
  }

  fuse(a: ShapeId, b: ShapeId, options?: { merge?: boolean }) {
    return this.#boolean('fuse', a, b, COMBINE_REFUSED.shapes, options?.merge);
  }
  cut(target: ShapeId, tool: ShapeId) {
    return this.#boolean('cut', target, tool, 'This cut could not be applied.');
  }
  intersect(a: ShapeId, b: ShapeId) {
    return this.#boolean('intersect', a, b, 'These two shapes could not be intersected.');
  }
  combine(kind: 'fuse' | 'cut' | 'intersect', target: ShapeId, tool: ShapeId) {
    return this.#boolean(kind, target, tool, COMBINE_REFUSED[kind], false, true);
  }

  splitByPlane(solid: ShapeId, origin: Vec3, normal: Vec3) {
    return this.#try('boolean-failed', 'This body could not be split there.', () =>
      history(this.#call(OPS.split, [solid, ...xyz(origin), ...xyz(normal)])),
    );
  }

  mirror(solid: ShapeId, point: Vec3, normal: Vec3) {
    return this.#try('invalid-result', 'This body could not be mirrored.', () =>
      history(this.#call(OPS.mirror, [solid, ...xyz(point), ...xyz(normal)])),
    );
  }

  scale(solid: ShapeId, center: Vec3, factor: number | Vec3) {
    const by = typeof factor === 'number' ? [factor, factor, factor] : xyz(factor);
    return this.#try('invalid-result', 'This body could not be scaled.', () =>
      history(this.#call(OPS.scale, [solid, ...xyz(center), ...by])),
    );
  }

  async exportStl(solid: ShapeId, options?: TessellationOptions) {
    const mesh = await this.tessellate(solid, options);
    return mesh.ok ? ok(stlOf(mesh.value)) : mesh;
  }

  translate(solid: ShapeId, by: Vec3) {
    return this.#try('unknown', 'This body could not be moved.', () =>
      history(this.#call(OPS.translate, [solid, ...xyz(by)])),
    );
  }
  rotate(solid: ShapeId, origin: Vec3, axis: Vec3, angle: number) {
    return this.#try('unknown', 'This body could not be rotated.', () =>
      history(this.#call(OPS.rotate, [solid, ...xyz(origin), ...xyz(axis), angle])),
    );
  }

  duplicate(solid: ShapeId) {
    return this.#try('unknown', 'This body could not be copied.', () =>
      shape(this.#call(OPS.duplicate, [solid])[0] as number),
    );
  }
  compound(original: ShapeId, copy: ShapeId) {
    return this.#try('unknown', 'These bodies could not be kept side by side.', () =>
      history(this.#call(OPS.compound, [original, copy])),
    );
  }

  solidFaceGroups(solid: ShapeId) {
    return this.#try('unknown', 'The bodies could not be read.', () => {
      const out = this.#call(OPS.solidFaces, [solid]);
      let at = 1;
      return Array.from({ length: out[0] as number }, () => {
        const count = out[at++] as number;
        const faces = Array.from(out.subarray(at, at + count)) as FaceHash[];
        at += count;
        return faces;
      });
    });
  }

  partitionByHashes(solid: ShapeId, faces: readonly FaceHash[]) {
    return this.#try('unknown', 'The selected body could not be found.', () => {
      const out = this.#call(OPS.partition, [solid, faces.length, ...faces]);
      return {
        selected: shape(out[0] as number),
        remainder: out[1] ? shape(out[1]) : null,
      };
    });
  }
  partition(solid: ShapeId, faces: readonly ShapeId[]) {
    const hashes = faces.map((face) => this.#hashOfFace.get(face) as FaceHash);
    return this.partitionByHashes(solid, hashes);
  }

  subShapes(solid: ShapeId, type: 'face' | 'edge' | 'vertex' | 'solid') {
    return this.#try('unknown', `The ${type}s of this shape could not be read.`, () => {
      const kind = { face: 0, edge: 1, vertex: 2, solid: 3 }[type];
      const ids = Array.from(this.#call(OPS.subShapes, [solid, kind]), shape);
      if (type === 'face') {
        const hashes = this.#call(OPS.hashes, [solid]);
        for (const [i, id] of ids.entries()) this.#hashOfFace.set(id, hashes[i] as FaceHash);
      }
      return ids;
    });
  }

  describeFaces(solid: ShapeId) {
    return this.#try('unknown', 'The faces of this shape could not be read.', () => {
      const out = this.#call(OPS.faces, [solid]);
      return Array.from({ length: out[0] as number }, (_, i) => {
        const id = shape(out[1 + 3 * i] as number);
        const hash = out[2 + 3 * i] as FaceHash;
        this.#hashOfFace.set(id, hash);
        return { id, hash, surfaceType: SURFACES[out[3 + 3 * i] as number] as string };
      });
    });
  }

  faceHashes(solid: ShapeId) {
    return this.#try(
      'unknown',
      'The faces of this shape could not be read.',
      () => Array.from(this.#call(OPS.hashes, [solid])) as FaceHash[],
    );
  }

  measureFaces(faces: readonly ShapeId[]) {
    return this.#try('unknown', 'These faces could not be measured.', () => {
      const out = this.#call(OPS.measureFaces, [faces.length, ...faces]);
      return faces.map((_, i) => ({ area: out[4 * i] as number, centre: vec(out, 4 * i + 1) }));
    });
  }

  massProperties(solid: ShapeId) {
    return this.#try('unknown', 'This body could not be measured.', () => {
      const out = this.#call(OPS.mass, [solid]);
      return { volume: out[0] as number, area: out[1] as number, centre: vec(out, 2) };
    });
  }

  bounds(solid: ShapeId) {
    return this.#try('unknown', 'The extents of this shape could not be read.', () => {
      const out = this.#call(OPS.bounds, [solid]);
      return { min: vec(out, 0), max: vec(out, 3) };
    });
  }

  measureShape(id: ShapeId) {
    return this.#try('invalid-result', 'This could not be measured.', (): ShapeFacts => {
      const a = this.#call(OPS.measure, [id]);
      const radius = a[3] || null;
      if (a[0] === 0)
        return {
          kind: 'face',
          surface: SURFACES[a[1] as number] as string,
          area: a[2] as number,
          radius,
          centre: vec(a, 4),
          normal: a[1] === 0 ? vec(a, 7) : null,
        };
      return {
        kind: 'edge',
        curve: CURVES[a[1] as number] as string,
        length: a[2] as number,
        radius,
        closed: a[4] === 1,
        start: vec(a, 5),
        end: vec(a, 8),
        centre: radius ? vec(a, 11) : null,
      };
    });
  }

  resizeCylinder(solid: ShapeId, face: ShapeId, radius: number) {
    return this.#try(
      'invalid-result',
      'This radius does not fit this cylindrical wall. Try a smaller change.',
      () => history(this.#call(OPS.resize, [solid, face, radius])),
    );
  }

  wrapTool(face: ShapeId, profile: Profile, depth: number) {
    return this.#try('invalid-result', 'This could not be wrapped onto the face.', () =>
      shape(this.#call(OPS.wrap, [face, ...encodeProfile(profile, depth)])[0] as number),
    );
  }
  rimBand(face: ShapeId, width: number, distance: number) {
    return this.#try('invalid-result', 'No band could be laid along this rim.', () =>
      shape(this.#call(OPS.band, [face, width, distance])[0] as number),
    );
  }
  faceCylinder(face: ShapeId) {
    return this.#try('invalid-result', 'This face could not be classified.', () => {
      const a = this.#call(OPS.cylinder, [face]);
      return a.length
        ? {
            radius: a[0] as number,
            height: a[1] as number,
            inward: a[2] === 1,
            origin: vec(a, 3),
            axis: vec(a, 6),
            radial: vec(a, 9),
          }
        : null;
    });
  }

  contact(a: ShapeId, b: ShapeId) {
    return this.#try(
      'invalid-result',
      'Could not tell whether these bodies meet.',
      (): 'apart' | 'touching' | 'overlapping' => {
        const state = this.#call(OPS.contact, [a, b, CONTACT_TOLERANCE])[0];
        return state === 0 ? 'apart' : state === 1 ? 'touching' : 'overlapping';
      },
    );
  }

  contactsNear(body: ShapeId, near: ShapeId, limit: number) {
    return this.#try('invalid-result', 'Could not find the bodies it meets.', () => {
      const pairs = this.#call(OPS.nearby, [body, near, limit, CONTACT_TOLERANCE]);
      if (pairs[0] === -1) return null;
      const found: { face: FaceHash; contact: 'touching' | 'overlapping' }[] = [];
      for (let i = 0; i < pairs.length; i += 2)
        found.push({
          face: pairs[i] as FaceHash,
          contact: pairs[i + 1] === 1 ? 'touching' : 'overlapping',
        });
      return found;
    });
  }

  flatOutlines(solid: ShapeId) {
    return this.#try('invalid-result', 'The faces of this shape could not be read.', () => {
      const a = this.#call(OPS.flat, [solid]);
      const faces = [];
      let i = 0;
      while (i < a.length) {
        const origin = vec(a, i),
          normal = vec(a, i + 3);
        i += 6;
        const loops = Array.from({ length: a[i++] as number }, () =>
          Array.from({ length: a[i++] as number }, () => {
            const p = vec(a, i);
            i += 3;
            return p;
          }),
        );
        faces.push({ origin, normal, loops });
      }
      return faces;
    });
  }
  sectionByPlane(solid: ShapeId, plane: { origin: Vec3; normal: Vec3; xDirection: Vec3 }) {
    return this.#try('invalid-result', 'The part could not be cut by the sketch plane.', () => {
      const a = this.#call(OPS.section, [solid, ...xyz(plane.origin), ...xyz(plane.normal)]);
      return polylines(a);
    });
  }
  projectDrawing(solid: ShapeId, direction: DrawingDirection) {
    return this.#try('invalid-result', 'The drawing projection could not be built.', () => {
      const frame = drawingBasis(direction);
      return projection(direction, frame, this.#call(OPS.project, [solid, ...xyz(frame.toViewer)]));
    });
  }
  sectionDrawing(solid: ShapeId, fraction: number) {
    return this.#try('invalid-result', 'The section could not be computed.', () => ({
      direction: 'section' as const,
      hidden: [],
      visible: polylines(this.#call(OPS.horizontal, [solid, fraction])).map((line) =>
        line.filter((_, i) => i % 3 !== 2),
      ),
    }));
  }
  facePlane(face: ShapeId) {
    return this.#try('unknown', 'Only a flat face can be sketched on.', () => {
      const out = this.#call(OPS.facePlane, [face]);
      return { origin: vec(out, 0), normal: vec(out, 3) };
    });
  }

  sharedEdge(a: ShapeId, b: ShapeId) {
    return this.#try('unknown', 'These two faces do not meet along an edge.', () => {
      const id = this.#call(OPS.sharedEdge, [a, b])[0] as number;
      return id ? shape(id) : null;
    });
  }
  sharedVertex(faces: readonly ShapeId[]) {
    return this.#try('unknown', 'These faces do not meet at one corner.', () => {
      const id = this.#call(OPS.sharedVertex, [faces.length, ...faces])[0] as number;
      return id ? shape(id) : null;
    });
  }

  tessellate(solid: ShapeId, options: TessellationOptions = DEFAULT_TESSELLATION) {
    return this.tessellateSolids(solid, undefined, options);
  }

  tessellateSolids(
    solid: ShapeId,
    solids: readonly number[] | undefined,
    options: TessellationOptions,
  ) {
    return this.#try('unknown', 'This shape could not be meshed for display.', () => {
      const make = () => this.#mesh(solid, solids, options);
      return solids || !this.#store ? make() : this.#store.mesh(solid, options, make);
    });
  }

  #mesh(solid: ShapeId, solids: readonly number[] | undefined, options: TessellationOptions) {
    const made = solids ? undefined : this.#adopted.mesh(solid, options);
    const out =
      made ??
      this.#display.read(this.#call, solids ? OPS.detail : OPS.tessellate, [
        solid,
        options.linearDeflection,
        options.angularDeflection,
        ...(solids ? [solids.length, ...solids] : []),
      ]);
    const vertices = out[0] as number;
    const positions = new Float32Array(out.subarray(1, 1 + 3 * vertices));
    const normals = new Float32Array(out.subarray(1 + 3 * vertices, 1 + 6 * vertices));
    let at = 1 + 6 * vertices;
    const corners = out[at++] as number;
    const indices = new Uint32Array(out.subarray(at, at + corners));
    at += corners;
    const triangleFaces = new Uint32Array(out.subarray(at, at + corners / 3));
    at += triangleFaces.length;
    const mesh: Mesh = { positions, normals, indices, triangleFaces };
    if (at < out.length) {
      const n = (out.length - at) / 2;
      mesh.solidTriangles = Uint32Array.from({ length: n + 1 }, (_, i) =>
        i === 0 ? 0 : (out[at + 2 * i - 2] as number),
      );
      mesh.solidVertices = Uint32Array.from({ length: n + 1 }, (_, i) =>
        i === 0 ? 0 : (out[at + 2 * i - 1] as number),
      );
    }
    return mesh;
  }

  extractEdges(solid: ShapeId, options: TessellationOptions = DEFAULT_TESSELLATION) {
    return this.extractSolidEdges(solid, undefined, options);
  }

  extractSolidEdges(
    solid: ShapeId,
    solids: readonly number[] | undefined,
    options: TessellationOptions,
  ) {
    return this.#try('unknown', 'The edges of this shape could not be drawn.', () => {
      const make = () => this.#edges(solid, solids, options);
      return solids || !this.#store ? make() : this.#store.edges(solid, options, make);
    });
  }

  #edges(solid: ShapeId, solids: readonly number[] | undefined, options: TessellationOptions) {
    const made = solids ? undefined : this.#adopted.edges(solid, options);
    const out =
      made ??
      this.#display.read(this.#call, solids ? OPS.outlines : OPS.edges, [
        solid,
        options.linearDeflection,
        options.angularDeflection,
        ...(solids ? [solids.length, ...solids] : []),
      ]);
    let at = 1;
    const polylineStarts = new Uint32Array(out[0] as number);
    let floats = 0;
    for (let line = 0; line < polylineStarts.length; line++) {
      polylineStarts[line] = floats;
      const count = 3 * (out[at++] as number);
      floats += count;
      at += count;
    }
    const positions = new Float32Array(floats);
    let from = 1;
    for (const start of polylineStarts) {
      const count = 3 * (out[from++] as number);
      positions.set(out.subarray(from, from + count), start);
      from += count;
    }
    const edges: EdgeSet = { positions, polylineStarts };
    if (at < out.length) edges.solidLines = new Uint32Array([0, ...out.subarray(at)]);
    return edges;
  }

  #blend(solid: ShapeId, fillet: boolean, size: number, edges: readonly ShapeId[]) {
    const what = fillet ? 'round' : 'bevel';
    const made = this.#try('radius-too-large', unfit(what, size), () =>
      history(this.#call(OPS.blend, [solid, fillet ? 1 : 0, size, edges.length, ...edges])),
    );
    return this.#saying(made, fillet ? 1 : 0, solid, size, edges, (fits) =>
      unfit(what, size, fits),
    );
  }

  /** A refusal of a size with the largest that works, if one is found in a moment. */
  async #saying(
    made: Promise<KernelResult<ShapeWithHistory>>,
    what: 0 | 1 | 2,
    solid: ShapeId,
    size: number,
    picks: readonly ShapeId[],
    words: (fits: number) => string,
  ): Promise<KernelResult<ShapeWithHistory>> {
    const result = await made;
    if (result.ok || SHOWN.has(result.error.detail ?? '')) return result;
    const found = await this.#try('unknown', '', () =>
      this.#call(OPS.fits, [what, solid, size, picks.length, ...picks]),
    );
    const fits = found.ok ? (found.value[0] ?? 0) : 0;
    return fits > 0 ? err(result.error.code, words(fits), result.error.detail) : result;
  }
  fillet(solid: ShapeId, edges: readonly ShapeId[], radius: number) {
    return this.#blend(solid, true, radius, edges);
  }
  chamfer(solid: ShapeId, edges: readonly ShapeId[], distance: number, other?: number) {
    if (other !== undefined && other !== distance) {
      return this.#try('radius-too-large', unfit('bevel', distance), () =>
        history(this.#call(OPS.bevel, [solid, distance, other, edges.length, ...edges])),
      );
    }
    return this.#blend(solid, false, distance, edges);
  }

  shell(solid: ShapeId, facesToRemove: readonly ShapeId[], thickness: number) {
    const message = (hint: string) =>
      `Hollowing this shape to ${String(thickness)} mm walls failed — the walls would ` +
      `run into each other. ${hint}`;
    const made = this.#try('self-intersection', message('Try a thinner wall.'), () =>
      history(this.#call(OPS.shell, [solid, thickness, facesToRemove.length, ...facesToRemove])),
    );
    return this.#saying(made, 2, solid, thickness, facesToRemove, (fits) =>
      message(`Up to ${String(fits)} mm works.`),
    );
  }

  offsetFaces(solid: ShapeId, faces: readonly ShapeId[], distance: number) {
    return this.#try('invalid-result', 'These faces could not be pushed out.', () =>
      history(this.#call(OPS.offsetFaces, [solid, faces.length, ...faces, distance])),
    );
  }
  moveParts(solid: ShapeId, parts: readonly ShapeId[], motion: PartMotion) {
    return this.#try('invalid-result', 'This face or edge could not be moved.', () => {
      const picked = this.#call(OPS.pickedFaces, [solid, parts.length, ...parts]);
      return history(this.#call(OPS.moveFaces, [solid, ...faceMoves(picked, motion)]));
    });
  }
  draftFaces(solid: ShapeId, faces: readonly ShapeId[], angle: number, pull: Vec3) {
    return this.#try('invalid-result', 'These faces could not be tilted.', () =>
      shape(
        this.#call(OPS.draftFaces, [
          solid,
          faces.length,
          ...faces,
          angle,
          ...xyz(pull),
        ])[0] as number,
      ),
    );
  }
  removeFaces(solid: ShapeId, faces: readonly ShapeId[]) {
    return this.#try(
      'invalid-result',
      'The faces around these cannot close the gap they leave.',
      () => history(this.#call(OPS.removeFaces, [solid, faces.length, ...faces])),
    );
  }
  /**
   * With a store, a file read before comes back from there. Without one the last import is held
   * in the kernel.
   */
  importStep(data: string, options: ImportOptions = {}) {
    const bytes = () => new TextEncoder().encode(data);
    if (!options.reuse) return this.#read(OPS.importStep, bytes(), 'STEP file');
    const key = options.key ?? keyOf(data);
    const store = this.#store;
    return this.#try('io-failed', 'This STEP file could not be read.', async () => {
      if (store === undefined && key === this.#keptKey) return this.#restore();
      const kept = await this.#fromStore(key);
      if (kept !== null) return kept;
      const result = this.#call(store ? OPS.importWithSources : OPS.importAndKeep, bytes());
      const id = shape(result[0] as number);
      const parts = this.#parts.get(key) ?? placedParts(data, result.subarray(1));
      this.#parts.set(key, parts);
      if (store) {
        store.remember(id, key);
        await store.keepBody(key, this.#call.file(OPS.writeBody, [id]));
        await store.keepParts(key, parts);
      } else {
        this.#keptKey = key;
        this.#display.keep(id);
      }
      return id;
    });
  }
  async #fromStore(key: string): Promise<ShapeId | null> {
    const bytes = await this.#store?.body(key);
    if (!bytes) return null;
    try {
      const id = shape(this.#call(OPS.readPacket, bytes)[0] as number);
      this.#store?.remember(id, key);
      return id;
    } catch (error) {
      if (error instanceof Refused) return null;
      throw error;
    }
  }
  #restore() {
    const id = shape(this.#call(OPS.restore, [])[0] as number);
    this.#display.restore(id);
    return id;
  }
  importMesh(stl: Uint8Array) {
    return this.#read(OPS.importMesh, stl, 'mesh', ' as a shape');
  }
  importIges(data: string) {
    return this.#read(OPS.importIges, new TextEncoder().encode(data), 'IGES file');
  }
  #read(op: number, bytes: Uint8Array, what: string, as = '') {
    return this.#try('io-failed', `This ${what} could not be read${as}.`, () =>
      shape(this.#call(op, bytes)[0] as number),
    );
  }
  exportStep(solid: ShapeId) {
    return this.#try('io-failed', 'This shape could not be written as STEP.', () =>
      new TextDecoder().decode(this.#call.file(OPS.exportStep, [solid])),
    );
  }
  async exportStepFile(solid: ShapeId, parts?: readonly StepPart[]) {
    if (!parts?.length)
      return this.#try('io-failed', 'This shape could not be written as STEP.', () =>
        this.#call.file(OPS.exportStep, [solid]),
      );
    const groups = await this.solidFaceGroups(solid);
    if (!groups.ok) return groups;
    const lookup = partForFaces(parts);
    const encoder = new TextEncoder();
    const args: number[] = [solid];
    for (const faces of groups.value) {
      const part = lookup(faces);
      const name = encoder.encode(part?.name ?? '');
      args.push(part?.colour ?? -1, name.length);
      for (const byte of name) args.push(byte);
    }
    return this.#try('io-failed', 'This shape could not be written as STEP.', () =>
      this.#call.file(OPS.exportProducts, args),
    );
  }

  dispose(solid: ShapeId) {
    this.#display.dispose(solid);
    this.#adopted.dispose(solid);
    this.#store?.forget(solid);
    this.#hashOfFace.delete(solid);
    this.#call(OPS.dispose, [solid]);
    return Promise.resolve();
  }
  liveShapeCount() {
    return Promise.resolve(this.#call(OPS.count, [])[0] as number);
  }
  flushStore() {
    this.#parts.clear();
    if (this.#keptKey !== undefined) {
      this.#call(OPS.forget, []);
      this.#keptKey = undefined;
    }
    this.#display.dispose();
    return Promise.resolve();
  }
  splitForMeshing(solid: ShapeId, count: number) {
    return this.#try('invalid-result', 'This shape could not be shared out for meshing.', () => {
      const parts = this.#faceCounts(solid);
      if (parts.length < count) return null;
      return packetsOf(parts, count).map(({ first, end }) => ({
        first,
        end,
        brep: this.#call.file(OPS.writePacket, [solid, first, end]),
      }));
    });
  }
  meshPacket(brep: Uint8Array, options: TessellationOptions) {
    return this.#try('invalid-result', 'This shape could not be meshed for display.', () => {
      const id = shape(this.#call(OPS.readPacket, brep)[0] as number);
      try {
        const args = [id, options.linearDeflection, options.angularDeflection];
        const counts = this.#faceCounts(id);
        return encodePacket(counts, this.#call(OPS.tessellate, args), this.#call(OPS.edges, args));
      } finally {
        this.#call(OPS.dispose, [id]);
      }
    });
  }
  adoptMeshes(
    solid: ShapeId,
    packet: { first: number; end: number; meshes: Uint8Array; edges: Uint8Array },
    options: TessellationOptions,
  ) {
    return this.#try('invalid-result', 'This shape could not be meshed for display.', () =>
      this.#adopted.adopt(solid, this.#faceCounts(solid), packet, options),
    );
  }
  /** How many faces each solid has. */
  #faceCounts(solid: ShapeId) {
    const out = this.#call(OPS.solidFaces, [solid]);
    const counts: number[] = [];
    for (let at = 1; at < out.length; at += (out[at] as number) + 1) counts.push(out[at] as number);
    return counts;
  }
  importKept(key: string) {
    return this.#try('io-failed', 'This STEP file could not be read.', () => {
      if (this.#store) return this.#fromStore(key);
      return key === this.#keptKey ? this.#restore() : null;
    });
  }
  /** What is known of an import's parts, from the file's text where nothing else tells. */
  async #lookup(key: string, data?: string): Promise<Parts | undefined> {
    const known = this.#parts.get(key) ?? (await this.#store?.parts(key));
    if (known !== undefined || data === undefined) {
      if (known !== undefined) this.#parts.set(key, known);
      return known;
    }
    const parts = placedParts(data, this.#call(OPS.partSources, new TextEncoder().encode(data)));
    this.#parts.set(key, parts);
    await this.#store?.keepParts(key, parts);
    return parts;
  }
  importNames(key: string, data?: string) {
    return this.#try('io-failed', 'The part names of this file could not be read.', async () => {
      const names = (await this.#lookup(key, data))?.names;
      return names ? { names: [...names.names], faces: [...names.faces] } : names;
    });
  }
  importColours(key: string, data?: string) {
    return this.#try('io-failed', 'The colours of this file could not be read.', async () => {
      const colours = (await this.#lookup(key, data))?.colours;
      return colours ? colours.slice() : colours;
    });
  }
}

/** Every call of the interface bzk has no answer to yet is refused by name. */
function refuseTheRest(kernel: Bzk): GeometryKernel & Shaping {
  return new Proxy(kernel, {
    get(target, name) {
      // Not a promise, or `await createBzkKernel()` would call it.
      if (name === 'then') return undefined;
      const own = (target as unknown as Record<string | symbol, unknown>)[name];
      if (typeof own === 'function') return own.bind(target);
      const refused: KernelError = {
        code: 'unknown',
        message: `The bzk kernel cannot do this yet (${String(name)}).`,
      };
      return () => Promise.resolve({ ok: false, error: refused });
    },
  }) as unknown as GeometryKernel & Shaping;
}

export async function createBzkKernel(
  bytes: BufferSource,
  options: { store?: ShapeStore | undefined } = {},
): Promise<GeometryKernel & Shaping> {
  return refuseTheRest(new Bzk(await loadBzk(bytes), options.store));
}
