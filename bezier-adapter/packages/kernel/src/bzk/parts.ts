import { NO_COLOUR, visitStepSolids } from '../step-colors.js';

interface Part {
  name: string | null;
  colour: number;
  faces: readonly number[] | null;
}

/** Pairs of STEP entity number and face count, one per placed solid in kernel order. */
export function placedParts(data: string, sources: Float64Array) {
  const parts = new Map<number, Part>();
  visitStepSolids(data, (id, name, colour, faces) => {
    parts.set(id, { name, colour, faces: faces.some((c) => c !== NO_COLOUR) ? faces : null });
  });
  const names: (string | null)[] = [];
  const faces: number[] = [];
  let colours: Uint32Array | null = null;
  let total = 0;
  for (let i = 1; i < sources.length; i += 2) total += sources[i] as number;
  let offset = 0;
  for (let i = 0; i < sources.length; i += 2) {
    const part = parts.get(sources[i] as number);
    const count = sources[i + 1] as number;
    faces.push(count);
    names.push(part?.name ?? null);
    const start = offset;
    offset += count;
    if (!part || !count) continue;
    const overrides = part.faces?.length === count ? part.faces : null;
    if (part.colour === NO_COLOUR && !overrides) continue;
    // Leave colourless assemblies unallocated, including repeated instances.
    colours ??= new Uint32Array(total).fill(NO_COLOUR);
    if (part.colour !== NO_COLOUR) colours.fill(part.colour, start, offset);
    if (overrides) {
      for (let j = 0; j < count; j++) {
        const own = overrides[j];
        if (own !== undefined && own !== NO_COLOUR) colours[start + j] = own;
      }
    }
  }
  return {
    names: names.some((n) => n !== null) ? { names, faces } : null,
    colours,
  };
}
