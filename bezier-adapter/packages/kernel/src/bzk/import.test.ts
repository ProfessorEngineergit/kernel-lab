import { existsSync, readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { describe, expect, it, vi } from 'vitest';
import type { KernelResult } from '../errors.js';
import type { GeometryKernel } from '../kernel.js';
import { createOcctKernel } from '../occt-kernel.js';
import { keyOf } from '../shape-store.js';
import { createBzkKernel } from './bzk-kernel.js';
import { placedParts } from './parts.js';

const binary = fileURLToPath(new URL('../../../../vendor/bzk/bzk.wasm', import.meta.url));

function value<T>(result: KernelResult<T>) {
  if (!result.ok) throw new Error(result.error.message);
  return result.value;
}

async function sample(kernel: Awaited<ReturnType<typeof createBzkKernel>>) {
  const a = { x: 0, y: 0 };
  const b = { x: 4, y: 0 };
  const c = { x: 0, y: 3 };
  const prism = value(
    await kernel.extrude(
      {
        origin: { ...a, z: 0 },
        normal: { ...a, z: 1 },
        xDirection: { x: 1, y: 0, z: 0 },
        loops: [
          [
            { kind: 'line', start: a, end: b },
            { kind: 'line', start: b, end: c },
            { kind: 'line', start: c, end: a },
          ],
        ],
      },
      5,
    ),
  );
  const text = value(await kernel.exportStep(prism));
  return { prism, text };
}

it('matches repeated solids by source even when their face signatures coincide', () => {
  const data = `
#41=MANIFOLD_SOLID_BREP('Left',#3);
#42=MANIFOLD_SOLID_BREP('Right',#3);
#3=CLOSED_SHELL('',(#4,#5));
#4=ADVANCED_FACE('',(),#6,.T.);
#5=ADVANCED_FACE('',(),#6,.F.);
#6=PLANE('',#7);
#8=COLOUR_RGB('',0.,0.,1.);
#9=PRESENTATION_STYLE_ASSIGNMENT((#8));
#10=STYLED_ITEM('',(#9),#42);`;
  const result = placedParts(data, new Float64Array([42, 2, 41, 2, 42, 2]));
  expect(result.names).toEqual({ names: ['Right', 'Left', 'Right'], faces: [2, 2, 2] });
  expect(result.colours).toEqual(new Uint32Array([255, 255, 0xffffffff, 0xffffffff, 255, 255]));
});

describe.skipIf(!existsSync(binary))('bzk file input', () => {
  it('keeps the converted STEP body after refusing an incompatible measure', async () => {
    const kernel = await createBzkKernel(readFileSync(binary));
    const { prism, text } = await sample(kernel);
    await kernel.dispose(prism);
    const feet = text
      .replace('SI_UNIT(.MILLI.,.METRE.)', "CONVERSION_BASED_UNIT('foot',#9000)")
      .replace(
        'DATA;',
        `DATA;
#9000=MEASURE_WITH_UNIT(LENGTH_MEASURE(12.),#9001);
#9001=(CONVERSION_BASED_UNIT('inch',#9002)LENGTH_UNIT()NAMED_UNIT(*));
#9002=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#9003);
#9003=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));`,
      );
    const invalid = feet.replace('LENGTH_MEASURE(25.4)', 'PLANE_ANGLE_MEASURE(25.4)');
    for (const reuse of [false, true]) {
      const body = value(await kernel.importStep(feet, { reuse }));
      expect(value(await kernel.massProperties(body)).volume / 304.8 ** 3).toBeCloseTo(30, 8);
      await kernel.dispose(body);
      expect((await kernel.importStep(invalid, { reuse })).ok).toBe(false);
      expect(value(await kernel.importKept(keyOf(invalid)))).toBeNull();
    }
    const restored = value(await kernel.importKept(keyOf(feet)));
    if (restored === null) throw new Error('Missing scaled STEP body');
    expect(value(await kernel.massProperties(restored)).volume / 304.8 ** 3).toBeCloseTo(30, 8);
    await kernel.dispose(restored);
    expect(await kernel.liveShapeCount()).toBe(0);
  });

  it('reuses one opted-in STEP body with independent lifetimes', async () => {
    const kernel = await createBzkKernel(readFileSync(binary));
    const { prism, text } = await sample(kernel);
    await kernel.dispose(prism);
    const key = keyOf(text);
    await kernel.dispose(value(await kernel.importStep(text)));
    expect(value(await kernel.importKept(key))).toBeNull();
    const first = value(await kernel.importStep(text, { reuse: true }));
    await kernel.dispose(first);
    expect(await kernel.liveShapeCount()).toBe(0);
    expect((await kernel.importStep('', { reuse: true })).ok).toBe(false);
    const kept = value(await kernel.importKept(key));
    if (kept === null) throw new Error('Missing kept import');
    const again = value(await kernel.importStep(text, { reuse: true, key }));
    expect(new Set([first, kept, again]).size).toBe(3);
    await kernel.dispose(again);
    const other = text.replace('DATA;', 'DATA;/*second*/');
    const second = value(await kernel.importStep(other, { reuse: true, key: keyOf(other) }));
    expect(value(await kernel.importKept(key))).toBeNull();
    await kernel.flushStore();
    expect(value(await kernel.importKept(keyOf(other)))).toBeNull();
    for (const id of [kept, second]) {
      expect(value(await kernel.massProperties(id)).volume).toBeCloseTo(30, 7);
      await kernel.dispose(id);
    }
    expect(await kernel.liveShapeCount()).toBe(0);
  });

  it('keeps part names and face colour overrides by STEP entity', async () => {
    const kernel = await createBzkKernel(readFileSync(binary));
    const { prism, text } = await sample(kernel);
    await kernel.dispose(prism);
    const solid = text.match(/(#\d+)=MANIFOLD_SOLID_BREP/)?.[1];
    const face = text.match(/CLOSED_SHELL\('[^']*',\((#\d+)/)?.[1];
    expect(solid && face).toBeTruthy();
    const file = text.replace("PRODUCT('part','part'", "PRODUCT('part','Bracket'").replace(
      'ENDSEC;\nEND-ISO',
      `
#800=COLOUR_RGB('',1.,0.,0.);
#801=PRESENTATION_STYLE_ASSIGNMENT((#800));
#802=STYLED_ITEM('',(#801),${solid});
#803=COLOUR_RGB('',0.,1.,0.);
#804=PRESENTATION_STYLE_ASSIGNMENT((#803));
#805=STYLED_ITEM('',(#804),${face});
ENDSEC;\nEND-ISO`,
    );
    const key = keyOf(file);
    expect(value(await kernel.importNames(key))).toBeUndefined();
    await kernel.dispose(value(await kernel.importStep(file, { reuse: true, key })));
    expect(value(await kernel.importNames(key))).toEqual({ names: ['Bracket'], faces: [5] });
    const colours = new Uint32Array([0x00ff00, 0xff0000, 0xff0000, 0xff0000, 0xff0000]);
    expect(value(await kernel.importColours(key))).toEqual(colours);
    await kernel.flushStore();
    expect(value(await kernel.importColours(key))).toBeUndefined();
    expect(value(await kernel.importColours(key, file))).toEqual(colours);
    expect(await kernel.liveShapeCount()).toBe(0);
  });

  it('keeps parent face selections when a whole piece is selected again', async () => {
    const kernel = await createBzkKernel(readFileSync(binary));
    const { prism } = await sample(kernel);
    const copy = value(await kernel.translate(prism, { x: 8, y: 0, z: 0 })).shape;
    const pair = value(await kernel.compound(prism, copy)).shape;
    const [left, right] = value(await kernel.solidFaceGroups(pair));
    if (!left || !right) throw new Error('missing prism group');
    const parts = value(await kernel.partitionByHashes(pair, right));
    if (!parts.remainder) throw new Error('missing remainder');
    const whole = value(await kernel.partitionByHashes(parts.selected, right));
    expect(whole.remainder).toBeNull();
    await kernel.dispose(parts.selected);
    expect((await kernel.partitionByHashes(whole.selected, left)).ok).toBe(false);
    const again = value(await kernel.partitionByHashes(whole.selected, right));
    expect(again.remainder).toBeNull();
    const mass = value(await kernel.massProperties(again.selected));
    expect(mass.centre.x).toBeCloseTo(8 + 4 / 3, 6);
    for (const id of [prism, copy, pair, parts.remainder, whole.selected, again.selected])
      await kernel.dispose(id);
    expect(await kernel.liveShapeCount()).toBe(0);
  });

  it('keeps cavity faces with the host across unit changes and cached reads', async () => {
    const kernel = await createBzkKernel(readFileSync(binary));
    const { prism } = await sample(kernel);
    const inner = value(await kernel.scale(prism, { x: 1, y: 1, z: 2 }, 0.5)).shape;
    const hollow = value(await kernel.cut(prism, inner)).shape;
    const text = value(await kernel.exportStep(hollow));
    for (const id of [prism, inner, hollow]) await kernel.dispose(id);
    const voidId = text.match(/(#\d+)=ORIENTED_CLOSED_SHELL/)?.[1];
    if (!voidId) throw Error('missing cavity');
    const styled = text.replace("PRODUCT('part','part'", "PRODUCT('part','Housing'").replace(
      'DATA;',
      `DATA;
#9000=COLOUR_RGB('',0.,1.,0.);
#9001=PRESENTATION_STYLE_ASSIGNMENT((#9000));
#9002=STYLED_ITEM('',(#9001),${voidId});`,
    );
    for (const scale of [1, 10]) {
      const file = scale === 1 ? styled : styled.replace('.MILLI.', '.CENTI.');
      const key = keyOf(file);
      const body = value(await kernel.importStep(file, { reuse: true, key }));
      // A cavity marked the wrong way round is one all the same.
      const marked = file.replace(/(ORIENTED_CLOSED_SHELL\('[^']*',\*,#\d+,)\.F\./, '$1.T.');
      expect(marked).not.toBe(file);
      const turned = value(await kernel.importStep(marked));
      expect(value(await kernel.massProperties(turned)).volume / scale ** 3).toBeCloseTo(26.25, 7);
      await kernel.dispose(turned);
      const invalid = file.replace(/(ORIENTED_CLOSED_SHELL\('[^']*',\*,)#\d+/, '$1#999999');
      expect(invalid).not.toBe(file);
      expect((await kernel.importStep(invalid, { reuse: true })).ok).toBe(false);
      expect(value(await kernel.importKept(keyOf(invalid)))).toBeNull();
      const restored = value(await kernel.importKept(key));
      if (restored === null) throw Error('missing cached body');
      expect(value(await kernel.importNames(key))).toEqual({ names: ['Housing'], faces: [10] });
      const colours = new Uint32Array(10).fill(0xffffffff).fill(0x00ff00, 5);
      expect(value(await kernel.importColours(key))).toEqual(colours);
      for (const id of [body, restored]) {
        expect(value(await kernel.solidFaceGroups(id)).map((group) => group.length)).toEqual([10]);
        expect(value(await kernel.massProperties(id)).volume / scale ** 3).toBeCloseTo(
          30 * (1 - 0.5 ** 3),
          7,
        );
        await kernel.dispose(id);
      }
    }
    await kernel.flushStore();
    expect(await kernel.liveShapeCount()).toBe(0);
  });

  it('keeps cavity shells separate after partitioning a compound', async () => {
    const kernel = await createBzkKernel(readFileSync(binary));
    const { prism } = await sample(kernel);
    const inner = value(await kernel.scale(prism, { x: 1, y: 1, z: 2 }, 0.5)).shape;
    const hollow = value(await kernel.cut(prism, inner)).shape;
    const copy = value(await kernel.translate(prism, { x: 8, y: 0, z: 0 })).shape;
    const pair = value(await kernel.compound(hollow, copy)).shape;
    const groups = value(await kernel.solidFaceGroups(pair));
    for (const [index, hashes] of groups.entries()) {
      const partition = value(await kernel.partitionByHashes(pair, hashes.slice(-1)));
      if (!partition.remainder) throw Error('missing remainder');
      const part = index ? partition.remainder : partition.selected;
      const text = value(await kernel.exportStep(part));
      expect(text).toContain('BREP_WITH_VOIDS');
      const restored = value(await kernel.importStep(text));
      expect(value(await kernel.massProperties(restored)).volume).toBeCloseTo(26.25, 7);
      for (const id of [restored, partition.remainder, partition.selected])
        await kernel.dispose(id);
    }
    for (const id of [prism, inner, hollow, copy, pair]) await kernel.dispose(id);
  });

  it('copies STEP output as independent bytes without a numeric array per character', async () => {
    const kernel = await createBzkKernel(readFileSync(binary));
    const { prism, text } = await sample(kernel);
    const expected = new TextEncoder().encode(text);
    const copies = vi.spyOn(Float64Array.prototype, 'slice');
    let bytes: Uint8Array;
    try {
      bytes = value(await kernel.exportStepFile(prism));
      expect(
        copies.mock.results.some((r) => r.type === 'return' && r.value.length >= expected.length),
      ).toBe(false);
    } finally {
      copies.mockRestore();
    }
    const second = value(await kernel.exportStepFile(prism));
    second.fill(0);
    expect(bytes).toEqual(expected);
    await kernel.dispose(prism);
    expect((await kernel.exportStepFile(prism)).ok).toBe(false);
    const restored = value(await kernel.importStep(new TextDecoder().decode(bytes)));
    expect(value(await kernel.massProperties(restored)).volume).toBeCloseTo(30, 7);
    await kernel.dispose(restored);
  });

  it('exports STEP products and colours by face ownership in solid order', async () => {
    const kernel = await createBzkKernel(readFileSync(binary));
    const { prism } = await sample(kernel);
    const copy = value(await kernel.translate(prism, { x: 8, y: 0, z: 0 })).shape;
    const pair = value(await kernel.compound(prism, copy)).shape;
    const [left, right] = value(await kernel.solidFaceGroups(pair));
    if (!left || !right) throw Error('missing prism group');
    const names = ["Bügel #42; Bob's (L)", '右側'];
    const file = value(
      await kernel.exportStepFile(pair, [
        { name: names[1] as string, faces: right.slice(-1), colour: 0 },
        { name: names[0] as string, faces: left.slice(1, 2), colour: 0x2384dc },
      ]),
    );
    const text = new TextDecoder().decode(file);
    const key = keyOf(text);
    const restored = value(await kernel.importStep(text, { reuse: true, key }));
    expect(value(await kernel.importNames(key))).toEqual({ names, faces: [5, 5] });
    expect(value(await kernel.importColours(key))).toEqual(
      new Uint32Array(10).fill(0x2384dc, 0, 5),
    );
    expect(value(await kernel.massProperties(restored)).volume).toBeCloseTo(60, 7);
    for (const id of [prism, copy, pair, restored]) await kernel.dispose(id);
  });

  it('keeps an independent product beside a located STEP component', async () => {
    const writer = await createOcctKernel();
    const kernel = await createBzkKernel(readFileSync(binary));
    const { prism } = await sample(writer);
    const { prism: second } = await sample(writer);
    const shifted = value(await writer.translate(second, { x: 8, y: 0, z: 0 })).shape;
    const pair = value(await writer.compound(prism, shifted)).shape;
    const [left, right] = value(await writer.solidFaceGroups(pair));
    if (!left || !right) throw Error('missing prism group');
    const file = value(
      await writer.exportStepFile(pair, [
        { name: 'Fixed', faces: left, colour: 0xff0000 },
        { name: 'Shifted', faces: right, colour: 0 },
      ]),
    );
    for (const id of [prism, second, shifted, pair]) await writer.dispose(id);
    const text = new TextDecoder().decode(file);
    expect(text).toContain('NEXT_ASSEMBLY_USAGE_OCCURRENCE');
    const key = keyOf(text);
    const body = value(await kernel.importStep(text, { reuse: true, key }));
    const restored = value(await kernel.importKept(key));
    if (restored === null) throw Error('missing cached solids');
    for (const id of [body, restored]) {
      const groups = value(await kernel.solidFaceGroups(id));
      expect(groups.map((g) => g.length)).toEqual([5, 5]);
      const mass = value(await kernel.massProperties(id));
      expect(mass.volume).toBeCloseTo(60, 6);
      expect(mass.centre.x).toBeCloseTo(4 + 4 / 3, 6);
      await kernel.dispose(id);
    }
    const names = value(await kernel.importNames(key));
    expect(names?.names).toEqual(['Fixed', 'Shifted']);
    expect(names?.faces).toEqual([5, 5]);
    expect(value(await kernel.importColours(key))).toEqual(
      new Uint32Array(10).fill(0xff0000, 0, 5),
    );
    await kernel.flushStore();
    expect(await kernel.liveShapeCount()).toBe(0);
  });

  it('passes STEP bytes without expanding the file into a numeric call', async () => {
    const kernel = await createBzkKernel(readFileSync(binary));
    const data = `DATA;/*${'ö'.repeat(65536)}*/ENDSEC;`;
    const bytes = new TextEncoder().encode(data).length;
    const copies = vi.spyOn(Float64Array.prototype, 'set');
    try {
      expect((await kernel.importStep(data)).ok).toBe(false);
      expect(copies.mock.calls.some(([source]) => source.length >= bytes)).toBe(false);
    } finally {
      copies.mockRestore();
    }
    expect(await kernel.liveShapeCount()).toBe(0);
  });

  it('accepts a large UTF-8 STEP file and an offset STL view after bad input', async () => {
    const kernel = await createBzkKernel(readFileSync(binary));
    expect((await kernel.importMesh(new Uint8Array())).ok).toBe(false);
    expect((await kernel.importStep('')).ok).toBe(false);
    const { prism, text } = await sample(kernel);
    const padded = text.replace('DATA;', `DATA;/*${'Größe'.repeat(200000)}*/`);
    expect(padded.length).toBeGreaterThan(1000000);
    const step = value(await kernel.importStep(padded));
    const stl = value(await kernel.exportStl(step));
    const packet = new Uint8Array(stl.length + 17).fill(255);
    packet.set(stl, 7);
    const mesh = value(await kernel.importMesh(packet.subarray(7, 7 + stl.length)));
    for (const body of [prism, step, mesh]) {
      expect(value(await kernel.massProperties(body)).volume).toBeCloseTo(30, 7);
      await kernel.dispose(body);
    }
    expect(await kernel.liveShapeCount()).toBe(0);
  });
});

it('ignores reference-like text in STEP labels, style names and comments', () => {
  const data = `
#41=MANIFOLD_SOLID_BREP('Bracket #91; Bob''s (left)',#3);
#3=CLOSED_SHELL('Set #92',(#4,#5));
#4=ADVANCED_FACE('',(),#6,.T.);
#5=ADVANCED_FACE('',(),#6,.F.);
#6=PLANE('',#7);
#8=COLOUR_RGB('',0.,0.,1.);
#9=PRESENTATION_STYLE_ASSIGNMENT((#8));
#10=STYLED_ITEM('(#22) #4',(#9),#41);
#22=COLOUR_RGB('',1.,0.,0.);
#23=PRESENTATION_STYLE_ASSIGNMENT((#22));
#24=STYLED_ITEM('',(#23),#5);`;
  for (const text of [
    data,
    data.replace('#3=CLOSED_SHELL', "/* Bob's #8; */ #3=/* ' */CLOSED_SHELL"),
    data.replace('(#4,#5)', '(#4,/* #999 */#5)'),
    data.replace('#10=', "/* #10=STYLED_ITEM('',(#23),#41); */ #10="),
  ]) {
    const parts = placedParts(text, new Float64Array([41, 2]));
    expect(parts.names).toEqual({ names: ["Bracket #91; Bob's (left)"], faces: [2] });
    expect(parts.colours).toEqual(new Uint32Array([0x0000ff, 0xff0000]));
  }
});

it('inherits the face colour through orientation and honours an explicit override', () => {
  const data = `
#41=MANIFOLD_SOLID_BREP('Bracket',#3);
#3=CLOSED_SHELL('',(#11,#12));
#11=ORIENTED_FACE('',*,#4,.T.);
#12=ORIENTED_FACE('',*,#5,.F.);
#4=ADVANCED_FACE('',(),#6,.T.);
#5=ADVANCED_FACE('',(),#6,.F.);
#6=PLANE('',#7);
#8=COLOUR_RGB('',0.,0.,1.);
#9=PRESENTATION_STYLE_ASSIGNMENT((#8));
#10=STYLED_ITEM('',(#9),#4);
#13=STYLED_ITEM('',(#9),#5);
#22=COLOUR_RGB('',1.,0.,0.);
#23=PRESENTATION_STYLE_ASSIGNMENT((#22));
#24=STYLED_ITEM('',(#23),#12);`;
  const result = placedParts(data, new Float64Array([41, 2]));
  expect(result.colours).toEqual(new Uint32Array([0x0000ff, 0xff0000]));
});

it.skipIf(!existsSync(binary))('keeps the short arc when trim and edge both reverse', async () => {
  const kernel = await createBzkKernel(readFileSync(binary));
  const origin = { x: 0, y: 0, z: 0 };
  const start = { x: 5, y: 0 };
  const end = { x: 0, y: 5 };
  const profile = {
    origin,
    normal: { x: 0, y: 0, z: 1 },
    xDirection: { x: 1, y: 0, z: 0 },
    loops: [
      [
        { kind: 'arc' as const, start, mid: { x: 4, y: 3 }, end },
        { kind: 'line' as const, start: end, end: origin },
        { kind: 'line' as const, start: origin, end: start },
      ],
    ],
  };
  const body = value(await kernel.extrude(profile, 3));
  const text = value(await kernel.exportStep(body));
  await kernel.dispose(body);
  const circle = text.match(/(#\d+)=CIRCLE\(/)?.[1];
  if (!circle) throw Error('missing arc');
  const wrapped = text.replace(`,${circle},.T.);`, ',#9000,.F.);').replace(
    'DATA;',
    `DATA;
#9000=TRIMMED_CURVE('',${circle},(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(1.5707963267948966)),.F.,.PARAMETER.);`,
  );
  expect(wrapped).toContain(',#9000,.F.);');
  // Check descending parameters as well as the edge-defined arc above.
  const descending = wrapped.replace(
    '(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(1.5707963267948966))',
    '(PARAMETER_VALUE(1.5707963267948966)),(PARAMETER_VALUE(0.))',
  );
  expect(descending).not.toBe(wrapped);
  for (const source of [wrapped, descending]) {
    const imported = value(await kernel.importStep(source));
    expect(value(await kernel.massProperties(imported)).volume).toBeCloseTo((75 * Math.PI) / 4, 6);
    await kernel.dispose(imported);
  }
});

it('keeps unstyled offsets and black overrides across repeated STEP sources', () => {
  const shape = `
#1=MANIFOLD_SOLID_BREP('Bracket',#2);
#2=CLOSED_SHELL('',(#3,#4));
#5=COLOUR_RGB('',0.,0.,0.);
#6=STYLED_ITEM('',(#5),#4);`;
  const sources = new Float64Array([99, 2, 1, 2, 1, 1, 1, 2, 99, 1]);
  const none = 0xffffffff;
  const result = placedParts(shape, sources);
  expect(result.colours).toEqual(new Uint32Array([none, none, none, 0, none, none, 0, none]));
  expect(placedParts(shape, new Float64Array([1, 1, 99, 2])).colours).toBeNull();
});

it('resolves the nearest unambiguous product through cyclic STEP shape links', () => {
  const shape = `
#1=MANIFOLD_SOLID_BREP('Bracket',#2);
#2=CLOSED_SHELL('',(#3,#4));
#5=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#1),#99);
#6=SHAPE_REPRESENTATION('',(),#99);
#7=SHAPE_REPRESENTATION('',(),#99);
#8=SHAPE_REPRESENTATION('',(),#99);
#10=SHAPE_DEFINITION_REPRESENTATION(#11,#7);
#11=PRODUCT_DEFINITION_SHAPE('','',#12);
#12=PRODUCT_DEFINITION('design','',#13,#98);
#13=PRODUCT_DEFINITION_FORMATION('','',#14);
#14=PRODUCT('A','Left foot','',(#97));
#15=SHAPE_REPRESENTATION_RELATIONSHIP('','',#5,#6);
#16=SHAPE_REPRESENTATION_RELATIONSHIP('','',#6,#8);
#17=SHAPE_REPRESENTATION_RELATIONSHIP('','',#8,#5);`;
  const name = (file: string) => placedParts(file, new Float64Array([1, 2])).names?.names[0];
  const linked = `${shape}#18=SHAPE_REPRESENTATION_RELATIONSHIP('','',#6,#7);`;
  expect.soft(name(shape)).toBe('Bracket');
  expect.soft(name(linked)).toBe('Left foot');
  const second = `
#20=SHAPE_DEFINITION_REPRESENTATION(#21,#8);
#21=PRODUCT_DEFINITION_SHAPE('','',#22);
#22=PRODUCT_DEFINITION('design','',#23,#98);
#23=PRODUCT_DEFINITION_FORMATION('','',#24);
#24=PRODUCT('B','Right foot','',(#97));`;
  expect.soft(name(linked + second)).toBe('Right foot');
  const tied = linked.replace('#6,#7', '#5,#7');
  expect.soft(name(tied + second)).toBe('Bracket');
  expect.soft(name(second + tied)).toBe('Bracket');
  expect.soft(name(tied + second.replace('#21,#8', '#21,#5'))).toBe('Right foot');
  const direct = shape.replace('#11,#7', '#11,#5');
  const shared = second.replace('#21,#8', '#21,#5');
  expect.soft(name(direct + shared)).toBe('Bracket');
  expect.soft(name(shared + direct)).toBe('Bracket');
  expect.soft(name(direct + shared.replace('Right foot', 'Left foot'))).toBe('Left foot');
});

it('resolves explicit STEP style overrides in any statement order', () => {
  const shape = `
#1=MANIFOLD_SOLID_BREP('Bracket',#2);
#2=CLOSED_SHELL('',(#3,#4));
#5=COLOUR_RGB('',1.,0.,0.);
#6=COLOUR_RGB('',0.,1.,0.);
#7=COLOUR_RGB('',0.,0.,1.);
#8=COLOUR_RGB('',0.,0.,0.);`;
  const base = "#10=STYLED_ITEM('',(#5),#1);";
  const first = "#11=OVER_RIDING_STYLED_ITEM('',(#6),#1,#10);";
  const last = "#12=OVER_RIDING_STYLED_ITEM('',(#7),#1,#11);";
  const face = "#13=OVER_RIDING_STYLED_ITEM('',(#8),#3,#12);";
  const read = (...records: string[]) =>
    placedParts(shape + records.join(''), new Float64Array([1, 2, 1, 2])).colours;
  for (const order of [
    [base, first, last],
    [last, first, base],
    [first, base, last],
    [last, base, first],
  ]) {
    expect.soft(read(face, ...order)).toEqual(new Uint32Array([0, 255, 0, 255]));
  }
  expect
    .soft(read(base, first, last.replace('(#7)', '(#99)')))
    .toEqual(new Uint32Array(4).fill(0xff00));
  expect
    .soft(read(base, first.replace('#10);', '#12);'), last))
    .toEqual(new Uint32Array(4).fill(0xff0000));
});

it('accepts named STEP surface colours without applying curve colours to faces', () => {
  const shape = `
#1=MANIFOLD_SOLID_BREP('Bracket',#2);
#2=CLOSED_SHELL('',(#3,#4));
#5=FILL_AREA_STYLE_COLOUR('',#6);
#7=FILL_AREA_STYLE('',(#5));
#8=SURFACE_STYLE_FILL_AREA(#7);
#9=SURFACE_SIDE_STYLE('',(#8));
#10=SURFACE_STYLE_USAGE(.BOTH.,#9);
#11=PRESENTATION_STYLE_ASSIGNMENT((#14,#10));
#12=STYLED_ITEM('',(#11),#1);
#13=DRAUGHTING_PRE_DEFINED_COLOUR('blue');
#14=CURVE_STYLE('',#15,POSITIVE_LENGTH_MEASURE(0.1),#13);`;
  const colours = (definition: string) =>
    placedParts(`${shape}#6=${definition};`, new Float64Array([1, 2])).colours;
  for (const [name, rgb] of Object.entries({
    red: 0xff0000,
    green: 0xff00,
    blue: 255,
    cyan: 0xffff,
    magenta: 0xff00ff,
    yellow: 0xffff00,
    white: 0xffffff,
    black: 0,
  })) {
    expect
      .soft(colours(`DRAUGHTING_PRE_DEFINED_COLOUR('${name}')`))
      .toEqual(new Uint32Array(2).fill(rgb));
  }
  expect.soft(colours("DRAUGHTING_PRE_DEFINED_COLOUR('unknown')")).toBeNull();
  expect
    .soft(colours("COLOUR_RGB('tone 7',1.E-1, .5, +1.)"))
    .toEqual(new Uint32Array(2).fill(0x1a80ff));
  for (const fields of ['0.,1.,#13', '0.,1.,5.bad', '1.,0.,0.,1.', '1.E999,0.,0.']) {
    expect.soft(colours(`COLOUR_RGB('',${fields})`)).toBeNull();
  }
});

it('takes the STEP rendering surface colour independently of rendering properties', () => {
  const shape = `
#1=MANIFOLD_SOLID_BREP('Bracket',#2);
#2=CLOSED_SHELL('',(#3,#4));
#5=COLOUR_RGB('',1.,0.,0.);
#6=COLOUR_RGB('',0.,0.,1.);
#9=SURFACE_SIDE_STYLE('',(#8));
#10=SURFACE_STYLE_USAGE(.BOTH.,#9);
#11=PRESENTATION_STYLE_ASSIGNMENT((#10));
#12=STYLED_ITEM('',(#11),#1);`;
  const read = (style: string) =>
    placedParts(`${shape}#8=${style};`, new Float64Array([1, 2])).colours;
  for (const style of [
    'SURFACE_STYLE_RENDERING(.NORMAL_SHADING.,#5)',
    'SURFACE_STYLE_RENDERING_WITH_PROPERTIES(.NORMAL_SHADING., #5,(#6))',
    '(SURFACE_STYLE_RENDERING(.NORMAL_SHADING.,#5) SURFACE_STYLE_RENDERING_WITH_PROPERTIES((#6)))',
  ])
    expect.soft(read(style)).toEqual(new Uint32Array(2).fill(0xff0000));
  expect.soft(read('SURFACE_STYLE_RENDERING_WITH_PROPERTIES(.NORMAL_SHADING., $,(#6))')).toBeNull();
  expect
    .soft(read('SURFACE_STYLE_RENDERING_WITH_PROPERTIES(.NORMAL_SHADING., #99,(#6))'))
    .toBeNull();
});

it.skipIf(!existsSync(binary))(
  'keeps the previous STEP solid after incomplete topology',
  async () => {
    const kernel = await createBzkKernel(readFileSync(binary));
    const { prism, text } = await sample(kernel);
    await kernel.dispose(prism);
    await kernel.dispose(value(await kernel.importStep(text, { reuse: true })));
    for (const bad of [
      text.replace(/FACE_BOUND\('',(#\d+),\.T\.\)/, "FACE_BOUND('',$1,$)"),
      text.replace('DATA;', "DATA;#9000=CLOSED_SHELL('',());#9001=MANIFOLD_SOLID_BREP('',#9000);"),
      text.replace('DATA;', "DATA;#9000=FACETED_BREP('',#9001);"),
      text.replace('DATA;', "DATA;#9000=CSG_SOLID('',#9001);"),
      text.replace(/=VECTOR\('',(#\d+),1\.\)/, "=VECTOR('',$1,0.)"),
      ...[
        'AXIS2_PLACEMENT_3D',
        'PLANE',
        'VECTOR',
        'LINE',
        'CLOSED_SHELL',
        'ADVANCED_FACE',
        'FACE_BOUND',
        'EDGE_LOOP',
        'ORIENTED_EDGE',
        'EDGE_CURVE',
        'VERTEX_POINT',
      ].map((kind) => text.replace(new RegExp(`=${kind}[^;]*;`), `=${kind}('');`)),
    ]) {
      expect(bad).not.toBe(text);
      for (const reuse of [false, true]) {
        const result = await kernel.importStep(bad, { reuse });
        expect(result.ok).toBe(false);
        if (!result.ok) expect(result.error.detail).toContain('STEP:');
      }
      const names = await kernel.importNames(keyOf(bad), bad);
      expect(names.ok).toBe(false);
      expect(value(await kernel.importKept(keyOf(bad)))).toBeNull();
      const restored = value(await kernel.importKept(keyOf(text)));
      if (restored === null) throw Error('Missing previous solid');
      expect(value(await kernel.massProperties(restored)).volume).toBeCloseTo(30, 7);
      await kernel.dispose(restored);
      expect(await kernel.liveShapeCount()).toBe(0);
    }
  },
);

it('keeps shell colours local and honours oriented shell and face overrides', () => {
  const shape = `
#1=BREP_WITH_VOIDS('Bracket',#2,(#5));
#2=CLOSED_SHELL('',(#3,#4));
#5=ORIENTED_CLOSED_SHELL('',*,#6,.F.);
#6=CLOSED_SHELL('',(#7,#8));
#9=COLOUR_RGB('',1.,0.,0.);
#10=COLOUR_RGB('',0.,1.,0.);
#11=COLOUR_RGB('',0.,0.,1.);
#12=COLOUR_RGB('',0.,0.,0.);
#13=STYLED_ITEM('',(#9),#2);`;
  const read = (text: string) => placedParts(text, new Float64Array([1, 4])).colours;
  const red = 0xff0000,
    green = 0xff00,
    blue = 255;
  expect.soft(read(shape)).toEqual(new Uint32Array([red, red, 0xffffffff, 0xffffffff]));
  const inner = `${shape}#14=STYLED_ITEM('',(#10),#6);`;
  expect.soft(read(inner)).toEqual(new Uint32Array([red, red, green, green]));
  const wrapped = `${inner}#15=STYLED_ITEM('',(#11),#5);#16=STYLED_ITEM('',(#12),#7);`;
  expect.soft(read(wrapped)).toEqual(new Uint32Array([red, red, 0, blue]));
  expect
    .soft(read(`${wrapped}#17=STYLED_ITEM('',(#10),#1);`))
    .toEqual(new Uint32Array([red, red, 0, blue]));
});

it.skipIf(!existsSync(binary))(
  'keeps valid conic bodies when a STEP radius or frame is invalid',
  async () => {
    const kernel = await createBzkKernel(readFileSync(binary));
    const body = value(
      await kernel.extrude(
        {
          origin: { x: 0, y: 0, z: 0 },
          normal: { x: 0, y: 0, z: 1 },
          xDirection: { x: 1, y: 0, z: 0 },
          loops: [[{ kind: 'circle', center: { x: 0, y: 0 }, radius: 5 }]],
        },
        3,
      ),
    );
    const text = value(await kernel.exportStep(body));
    await kernel.dispose(body);
    await kernel.dispose(value(await kernel.importStep(text, { reuse: true })));
    const axis = /AXIS2_PLACEMENT_3D\('',(#\d+),(#\d+),#\d+\)/;
    for (const invalid of [
      text.replace(axis, "AXIS2_PLACEMENT_3D('',$1,$2,$2)"),
      text.replace(axis, "AXIS2_PLACEMENT_3D('',$1,$2,*)"),
      ...['CIRCLE', 'CYLINDRICAL_SURFACE'].flatMap((kind) =>
        ['-5.', '0.', '1.E999'].map((radius) =>
          text.replace(
            new RegExp(String.raw`=${kind}\('',#(\d+),[^)]+\)`),
            `=${kind}('',#$1,${radius})`,
          ),
        ),
      ),
    ]) {
      expect(invalid).not.toBe(text);
      for (const reuse of [false, true])
        expect((await kernel.importStep(invalid, { reuse })).ok).toBe(false);
      expect((await kernel.importColours(keyOf(invalid), invalid)).ok).toBe(false);
      const restored = value(await kernel.importKept(keyOf(text)));
      if (restored === null) throw Error('Missing retained cylinder');
      expect(value(await kernel.massProperties(restored)).volume).toBeCloseTo(75 * Math.PI, 6);
      await kernel.dispose(restored);
    }
    expect(await kernel.liveShapeCount()).toBe(0);
  },
);
