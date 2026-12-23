/**
 * Both kernels side by side: bzk first, OCCT for what bzk cannot do. Shapes never mix: OCCT's ids
 * carry an offset, and every call goes to the kernel that owns the shapes it names. Which kernel
 * builds new shapes is set per rebuild (`setEngine`, `@bezier/core`). Local branch only.
 */

import { ok } from '../errors.js';
import type { GeometryKernel } from '../kernel.js';

export type Engine = 'bzk' | 'occt';

/** Added to OCCT's shape ids. Far above bzk's ids and face hashes, and still an exact number. */
const OCCT = 2 ** 50;

/** Reading files is OCCT's: documents with imports are built by OCCT anyway. */
const READS = new Set([
  'importStep',
  'importKept',
  'importIges',
  'importMesh',
  'importNames',
  'importColours',
]);

/** Calls that make a shape from data alone, so only the chosen kernel can decide who does it. */
const FRESH = new Set(['extrude', 'revolve', 'loft', 'sweep', 'meshPacket', 'flushStore']);

/** Calls whose value is a shape id, or null. */
const ONE_ID = new Set([
  'extrude',
  'extrudeFace',
  'revolve',
  'loft',
  'sweep',
  'wrapTool',
  'duplicate',
  'rimBand',
  'importStep',
  'importKept',
  'importIges',
  'importMesh',
  'sharedEdge',
  'sharedVertex',
]);

/** Drawing queries can fall back to OCCT on a copy passed over as STEP. */
const BY_COPY = new Set(['sectionByPlane', 'sectionDrawing', 'projectDrawing']);

type Loose = Record<string, (...args: unknown[]) => Promise<unknown>>;

function names(value: unknown): boolean {
  if (typeof value === 'number') return value >= OCCT;
  if (Array.isArray(value)) return value.some(names);
  return false;
}

function untag(value: unknown): unknown {
  if (typeof value === 'number') return value >= OCCT ? value - OCCT : value;
  return Array.isArray(value) ? value.map(untag) : value;
}

const tag = (id: unknown) => (typeof id === 'number' ? id + OCCT : id);

function tagResult(method: string, result: unknown): unknown {
  const answer = result as { ok?: boolean; value?: unknown };
  if (answer?.ok !== true || answer.value === null || answer.value === undefined) return result;
  let value: unknown = answer.value;
  if (ONE_ID.has(method)) value = tag(value);
  else if (method === 'subShapes') value = (value as number[]).map(tag);
  else if (method === 'describeFaces')
    value = (value as { id: number }[]).map((face) => ({ ...face, id: tag(face.id) }));
  else if (typeof value === 'object') {
    const record = value as Record<string, unknown>;
    if ('shape' in record) value = { ...record, shape: tag(record.shape) };
    else if ('selected' in record)
      value = { ...record, selected: tag(record.selected), remainder: tag(record.remainder) };
  }
  return { ...answer, value };
}

export function createHybridKernel(bzk: GeometryKernel, occt: GeometryKernel): GeometryKernel {
  const fast = bzk as unknown as Loose;
  const safe = occt as unknown as Loose;
  let engine: Engine = 'bzk';

  const onOcct = async (method: string, args: unknown[]) => {
    const result = await (safe[method] as Loose[string]).apply(occt, args.map(untag));
    return tagResult(method, result);
  };

  /** bzk's body as a STEP file OCCT reads, for one query. */
  const byCopy = async (method: string, args: unknown[]) => {
    const text = await (fast.exportStep as Loose[string])(args[0]);
    const step = text as { ok: boolean; value?: string };
    if (!step.ok) return text;
    const read = (await safe.importStep?.call(occt, step.value)) as { ok: boolean; value: number };
    if (!read.ok) return read;
    try {
      return await (safe[method] as Loose[string]).apply(occt, [read.value, ...args.slice(1)]);
    } finally {
      await safe.dispose?.call(occt, read.value);
    }
  };

  return new Proxy({} as Loose, {
    get(_, name) {
      if (typeof name !== 'string' || name === 'then') return undefined;
      if (name === 'setEngine')
        return (next: Engine) => {
          engine = next;
          return Promise.resolve(ok(null));
        };
      if (name === 'liveShapeCount')
        return async () =>
          ((await fast.liveShapeCount?.()) as unknown as number) +
          ((await safe.liveShapeCount?.call(occt)) as unknown as number);
      return (...args: unknown[]) => {
        if (args.some(names) || READS.has(name) || (FRESH.has(name) && engine === 'occt'))
          return onOcct(name, args);
        if (BY_COPY.has(name)) {
          return (fast[name] as Loose[string])(...args).then((answer) =>
            (answer as { ok: boolean }).ok ? answer : byCopy(name, args),
          );
        }
        return (fast[name] as Loose[string])(...args);
      };
    },
  }) as unknown as GeometryKernel;
}
