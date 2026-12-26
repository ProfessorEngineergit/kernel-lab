/**
 * The names and colours a STEP file gives its solids, read from its text: products through the
 * representations that list a solid, colours through the styled items on it, its shells and faces.
 */
import { NO_COLOUR } from '../step-colors.js';

/** An argument: a reference, a string, a list, or anything else as written. */
type Arg = { ref: number } | { text: string } | Arg[] | string;

export interface StepPartLook {
  name: string | null;
  /** The solid's own colour. */
  colour: number;
  /** The colour of every face, in shell order. */
  faces: readonly number[];
}

const NAMED: Readonly<Record<string, number>> = {
  red: 0xff0000,
  green: 0x00ff00,
  blue: 0x0000ff,
  yellow: 0xffff00,
  magenta: 0xff00ff,
  cyan: 0x00ffff,
  black: 0x000000,
  white: 0xffffff,
};

/** What Open CASCADE calls a product nobody named. */
const PLACEHOLDER = 'SOLID';

/** Where a style of each type names what its colour comes from. */
const STYLE_ARGUMENT: Readonly<Record<string, number>> = {
  PRESENTATION_STYLE_ASSIGNMENT: 0,
  PRESENTATION_STYLE_BY_CONTEXT: 0,
  SURFACE_STYLE_USAGE: 1,
  SURFACE_SIDE_STYLE: 1,
  SURFACE_STYLE_FILL_AREA: 0,
  SURFACE_STYLE_RENDERING: 1,
  SURFACE_STYLE_RENDERING_WITH_PROPERTIES: 1,
  FILL_AREA_STYLE: 1,
  FILL_AREA_STYLE_COLOUR: 1,
};

const RENDERING = /\bSURFACE_STYLE_RENDERING\s*(?=\()/;
const PLACEMENT = /\bREPRESENTATION_RELATIONSHIP\s*(?=\()/;

const refOf = (arg: Arg | undefined): number | undefined =>
  typeof arg === 'object' && 'ref' in arg ? arg.ref : undefined;
const textOf = (arg: Arg | undefined): string | undefined =>
  typeof arg === 'object' && 'text' in arg ? arg.text : undefined;
const refsOf = (arg: Arg | undefined): number[] =>
  (Array.isArray(arg) ? arg : [arg]).map(refOf).filter((r) => r !== undefined);

function push<K, V>(map: Map<K, V[]>, key: K, value: V) {
  const list = map.get(key);
  if (list) list.push(value);
  else map.set(key, [value]);
}

const fromHex = (hex: string, digits: number) =>
  (hex.match(new RegExp(`.{${String(digits)}}`, 'g')) ?? [])
    .map((h) => String.fromCodePoint(Math.min(parseInt(h, 16), 0x10ffff)))
    .join('');

/** A string as written between its quotes (ISO 10303-21, 6.4.3). */
function decoded(raw: string): string {
  const text = raw.replace(/''/g, "'");
  if (!text.includes('\\')) return text;
  return text.replace(
    /\\X2\\((?:[\dA-F]{4})*)\\X0\\|\\X4\\((?:[\dA-F]{8})*)\\X0\\|\\X\\([\dA-F]{2})|\\S\\(.)|\\P[A-I]\\|\\\\/gi,
    (all, two?: string, four?: string, one?: string, high?: string) => {
      // UTF-16 code units: pairs of them make one character by themselves.
      if (two !== undefined)
        return (two.match(/.{4}/g) ?? []).map((h) => String.fromCharCode(parseInt(h, 16))).join('');
      if (four !== undefined) return fromHex(four, 8);
      if (one !== undefined) return fromHex(one, 2);
      if (high !== undefined) return String.fromCharCode(high.charCodeAt(0) + 128);
      return all === '\\\\' ? '\\' : '';
    },
  );
}

/** The argument list that opens at `from`. */
function argumentsAt(text: string, from: number): Arg[] {
  let at = from + 1;
  const list = (): Arg[] => {
    const out: Arg[] = [];
    while (at < text.length) {
      const c = text[at] as string;
      if (c === ')') {
        at += 1;
        break;
      }
      if (c === ',' || c <= ' ') at += 1;
      else if (c === '(') {
        at += 1;
        out.push(list());
      } else if (c === "'") {
        const start = ++at;
        for (;;) {
          const close = text.indexOf("'", at);
          if (close < 0) return out;
          at = close + 1;
          if (text[at] !== "'") break;
          at += 1;
        }
        out.push({ text: decoded(text.slice(start, at - 1)) });
      } else {
        const start = at;
        while (at < text.length && !",()'".includes(text[at] as string)) at += 1;
        const word = text.slice(start, at).trim();
        out.push(/^#\d+$/.test(word) ? { ref: Number(word.slice(1)) } : word);
        // A typed value, such as POSITIVE_LENGTH_MEASURE(0.1).
        if (text[at] === '(') {
          at += 1;
          list();
        }
      }
    }
    return out;
  };
  return list();
}

/** Every statement up to its `;`, without comments. */
function eachStatement(text: string, visit: (statement: string) => void) {
  let start = 0;
  let before = '';
  let at = 0;
  while (at < text.length) {
    const code = text.charCodeAt(at);
    if (code === 39) {
      const close = text.indexOf("'", at + 1);
      if (close < 0) return;
      at = close + 1;
    } else if (code === 47 && text.charCodeAt(at + 1) === 42) {
      before += text.slice(start, at);
      const close = text.indexOf('*/', at + 2);
      if (close < 0) return;
      at = start = close + 2;
    } else if (code === 59) {
      visit(before + text.slice(start, at));
      before = '';
      at = start = at + 1;
    } else at += 1;
  }
}

/** The name if someone gave it, rather than the program that wrote the file. */
function given(name: string | undefined): string | undefined {
  const trimmed = name?.trim() ?? '';
  return trimmed === '' || /^(Open CASCADE|NONE$|UNKNOWN$)/i.test(trimmed) ? undefined : trimmed;
}

/** Red, green and blue as numbers from 0 to 1, or undefined when they are not that. */
function rgbOf(channels: readonly Arg[]): number | undefined {
  if (channels.length !== 3) return undefined;
  let out = 0;
  for (const channel of channels) {
    const value = typeof channel === 'string' && channel !== '' ? Number(channel) : Number.NaN;
    if (!Number.isFinite(value)) return undefined;
    out = out * 256 + Math.round(Math.min(1, Math.max(0, value)) * 255);
  }
  return out;
}

/** What the file says of each solid, by its entity number. */
export function stepParts(data: string): (solid: number) => StepPartLook | undefined {
  const solids = new Map<number, number[]>();
  const labels = new Map<number, string>();
  const shells = new Map<number, number[]>();
  /** An oriented shell or face, by the one it turns. */
  const turned = new Map<number, number>();
  const colours = new Map<number, number>();
  const styles = new Map<number, number[]>();
  const styled: { id: number; styles: number[]; item: number; over: number | undefined }[] = [];
  // From a solid to its product: the representations that list it, those they are linked to,
  // the shape each is of, and from there the definition, its formation and the product.
  const listedIn = new Map<number, number[]>();
  const linked = new Map<number, number[]>();
  const shapesOf = new Map<number, number[]>();
  const definitionOf = new Map<number, number>();
  const formationOf = new Map<number, number>();
  const productOf = new Map<number, number>();
  const productName = new Map<number, string>();
  const representations: [number, number[]][] = [];

  const keep = (map: Map<number, number>, id: number, arg: Arg | undefined) => {
    const ref = refOf(arg);
    if (ref !== undefined) map.set(id, ref);
  };

  eachStatement(data, (statement) => {
    const head = /^\s*#(\d+)\s*=\s*([A-Z0-9_]*)\s*(?=\()/i.exec(statement);
    if (!head) return;
    const id = Number(head[1]);
    let type = (head[2] as string).toUpperCase();
    let open = head[0].length;
    if (type === '') {
      // An entity of several types: a rendering has a colour, a placement links two shapes.
      const part = RENDERING.exec(statement) ?? PLACEMENT.exec(statement);
      if (!part) return;
      type = part[0].startsWith('R')
        ? 'SHAPE_REPRESENTATION_RELATIONSHIP'
        : 'SURFACE_STYLE_RENDERING';
      open = part.index + part[0].length;
    }
    const args = () => argumentsAt(statement, open);
    const styleArgument = STYLE_ARGUMENT[type];
    if (styleArgument !== undefined) {
      styles.set(id, refsOf(args()[styleArgument]));
      return;
    }
    if (type.endsWith('SHAPE_REPRESENTATION')) {
      representations.push([id, refsOf(args()[1])]);
      return;
    }
    switch (type) {
      case 'COLOUR_RGB': {
        const colour = rgbOf(args().slice(1));
        if (colour !== undefined) colours.set(id, colour);
        return;
      }
      case 'DRAUGHTING_PRE_DEFINED_COLOUR': {
        const colour = NAMED[textOf(args()[0])?.toLowerCase() ?? ''];
        if (colour !== undefined) colours.set(id, colour);
        return;
      }
      case 'STYLED_ITEM':
      case 'OVER_RIDING_STYLED_ITEM': {
        const [, by, on, over] = args();
        const item = refOf(on);
        if (item !== undefined) styled.push({ id, styles: refsOf(by), item, over: refOf(over) });
        return;
      }
      case 'MANIFOLD_SOLID_BREP':
      case 'BREP_WITH_VOIDS':
      case 'SHELL_BASED_SURFACE_MODEL': {
        const [name, outer, voids] = args();
        const label = given(textOf(name));
        // "Body1", "Body1 (1)", "Solid 3": a body of the program it came from, not a name.
        if (label && !/^(body|solid|part|brep)[\s_-]*\d*(\s*\(\d+\))?$/i.test(label))
          labels.set(id, label);
        solids.set(id, [...refsOf(outer), ...refsOf(voids)]);
        return;
      }
      case 'CLOSED_SHELL':
      case 'OPEN_SHELL':
        shells.set(id, refsOf(args()[1]));
        return;
      case 'ORIENTED_CLOSED_SHELL':
      case 'ORIENTED_OPEN_SHELL':
      case 'ORIENTED_FACE':
        keep(turned, id, args()[2]);
        return;
      case 'SHAPE_REPRESENTATION_RELATIONSHIP': {
        const [one, other] = args().slice(2, 4).map(refOf);
        if (one === undefined || other === undefined) return;
        push(linked, one, other);
        push(linked, other, one);
        return;
      }
      case 'SHAPE_DEFINITION_REPRESENTATION': {
        const [shape, representation] = args().map(refOf);
        if (shape !== undefined && representation !== undefined)
          push(shapesOf, representation, shape);
        return;
      }
      case 'PRODUCT_DEFINITION_SHAPE':
        keep(definitionOf, id, args()[2]);
        return;
      case 'PRODUCT_DEFINITION':
      case 'PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS':
        keep(formationOf, id, args()[2]);
        return;
      case 'PRODUCT_DEFINITION_FORMATION':
      case 'PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE':
        keep(productOf, id, args()[2]);
        return;
      case 'PRODUCT': {
        const [short, name] = args();
        const own = given(textOf(name)) ?? given(textOf(short));
        if (own !== undefined) productName.set(id, own);
      }
    }
  });
  for (const [representation, items] of representations)
    for (const item of items) if (solids.has(item)) push(listedIn, item, representation);

  const through = (map: Map<number, number>, id: number | undefined) =>
    id === undefined ? undefined : map.get(id);
  const namesOf = (representation: number) =>
    (shapesOf.get(representation) ?? [])
      .map((shape) => through(productOf, through(formationOf, through(definitionOf, shape))))
      .map((product) => (product === undefined ? undefined : productName.get(product)))
      .filter((name) => name !== undefined);
  /**
   * The product nearest to a solid; none where two different ones are equally near. The placeholder
   * a writer gives a part inside a named one counts only where nothing else is named.
   */
  const nameOf = (solid: number): string | undefined => {
    let placeholder: string | undefined;
    let level = listedIn.get(solid) ?? [];
    const seen = new Set(level);
    while (level.length) {
      const names = new Set(level.flatMap(namesOf));
      if (names.delete(PLACEHOLDER)) placeholder = PLACEHOLDER;
      if (names.size) return names.size === 1 ? [...names][0] : undefined;
      level = level
        .flatMap((r) => linked.get(r) ?? [])
        .filter((r) => {
          const fresh = !seen.has(r);
          seen.add(r);
          return fresh;
        });
    }
    return placeholder;
  };

  const colourOf = (id: number, depth = 0): number | undefined => {
    const own = colours.get(id);
    if (own !== undefined || depth > 8) return own;
    for (const next of styles.get(id) ?? []) {
      const found = colourOf(next, depth + 1);
      if (found !== undefined) return found;
    }
    return undefined;
  };
  // On each item, the last colour that no other one there overrides.
  const looks = new Map<number, { id: number; colour: number; over: number | undefined }[]>();
  for (const { id, styles: by, item, over } of styled) {
    const colour = by.map((s) => colourOf(s)).find((c) => c !== undefined);
    if (colour !== undefined) push(looks, item, { id, colour, over });
  }
  const itemColour = new Map<number, number>();
  for (const [item, list] of looks) {
    const overridden = new Set(list.map((look) => look.over));
    const look = list.filter((l) => !overridden.has(l.id)).at(-1) ?? list.at(-1);
    if (look) itemColour.set(item, look.colour);
  }
  /** The colour of a shell or face, or else of the one it turns. */
  const onItem = (id: number) => itemColour.get(id) ?? itemColour.get(turned.get(id) ?? -1);

  return (solid) => {
    const parts = solids.get(solid);
    if (!parts) return undefined;
    const faces = parts.flatMap((shell) => {
      const inherited = onItem(shell) ?? NO_COLOUR;
      const own = shells.get(turned.get(shell) ?? shell) ?? [];
      return own.map((face) => onItem(face) ?? inherited);
    });
    return {
      name: nameOf(solid) ?? labels.get(solid) ?? null,
      colour: itemColour.get(solid) ?? NO_COLOUR,
      faces,
    };
  };
}
