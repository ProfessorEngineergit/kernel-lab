/**
 * Development check of bzk's STEP import on every corpus model: the shared checker's verdict,
 * with the volume of OCCT's own import of the same file as reference (to 1e-6), and both times.
 *
 *   node src/try-import.ts [id-regex]
 */
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { spawnSync } from 'node:child_process';
import { OcctKernel } from 'occt-wasm';
import { Checker } from './check.ts';
import type { Case } from './program.ts';

const CORPUS = resolve(import.meta.dirname, '../../corpus');
const RUNNER = process.env.BZK_RUNNER ?? resolve(import.meta.dirname, '../../kernel/target/release/bzk-run');
const manifest = JSON.parse(readFileSync(resolve(CORPUS, 'manifest.json'), 'utf8')).models as { id: string; file: string }[];
const re = process.argv[2] ? new RegExp(process.argv[2]) : null;
const k = await OcctKernel.init();
let checker = new Checker();
await checker.init();
let pass = 0, fail = 0, unsup = 0;
const why = new Map<string, number>();
for (const m of manifest) {
  if (re && !re.test(m.id)) continue;
  const mark = k.checkpoint();
  let refVol = NaN;
  try {
    // The solid's volume: some files also carry open construction surfaces (NIST ctc_02, 04, 05),
    // which OCCT's import keeps beside the solid and which would count in the whole shape's volume.
    const s = k.importStep(readFileSync(resolve(CORPUS, m.file), 'utf8'));
    const solids = k.getSubShapes(s, 'solid');
    refVol = solids.length === 1 ? k.getVolume(solids[0]!) : NaN;
  } catch { /* reference missing */ }
  k.releaseSince(mark);
  const brepPath = `/dev/shm/try-import-${process.pid}.brep`;
  const r = spawnSync(RUNNER, [CORPUS, brepPath], { input: `1 0 0 1\nimport ${m.file}\n`, encoding: 'utf8', timeout: 60000 });
  const line = (r.stdout ?? '').trim();
  if (line.startsWith('unsupported')) {
    unsup++;
    const w = line.replace(/\(.*\)/, '').replace(/[0-9.e+-]+/g, '#');
    why.set(w, (why.get(w) ?? 0) + 1);
    console.log(`- ${m.id}  ${line}`);
    continue;
  }
  if (!line.startsWith('ok')) {
    fail++;
    console.log(`✗ ${m.id}  ${line || r.stderr?.slice(0, 300)}`);
    continue;
  }
  // Optional native BRepCheck first (BZK_BREPCHECK=path to a tool printing 'valid 0|1' and
  // status counts): an invalid shape can stall the wasm checker's mesher.
  if (process.env.BZK_BREPCHECK) {
    const n = spawnSync(process.env.BZK_BREPCHECK, [brepPath], { encoding: 'utf8', timeout: 30000 });
    if (!(n.stdout ?? '').includes('valid 1')) {
      fail++;
      const st = (n.stdout ?? 'timeout').split('\n').filter((l) => /^\d+  /.test(l)).join(', ');
      console.log(`✗ ${m.id}  ${line.split(' ')[1]} ms  native BRepCheck: ${st || 'timeout'}`);
      const w = 'BRepCheck ' + st.replace(/\d+  /g, '');
      why.set(w, (why.get(w) ?? 0) + 1);
      continue;
    }
  }
  const brep = readFileSync(brepPath, 'utf8');
  const c = { id: m.id, category: 'import', source: 'x', steps: [], timed: 0, expect: { solids: 1, volume: refVol, volumeTol: 1e-6 } } as unknown as Case;
  let v = checker.check(c, { status: 'ok', brep } as never);
  if (v.reasons.some((x) => x.includes('memory access'))) {
    // The wasm heap is broken after a crash: a fresh checker, once more on this model.
    checker = new Checker();
    await checker.init();
    v = checker.check(c, { status: 'ok', brep } as never);
    if (v.reasons.some((x) => x.includes('memory access'))) { checker = new Checker(); await checker.init(); }
  }
  if (v.pass) pass++;
  else fail++;
  console.log(`${v.pass ? '✓' : '✗'} ${m.id}  ${line.split(' ')[1]} ms  ${v.reasons.join('; ')}`);
  if (!v.pass) { const w = v.reasons.join('; ').replace(/[0-9.e+-]+/g, '#'); why.set(w, (why.get(w) ?? 0) + 1); }
}
console.log(`\n${pass} pass, ${fail} fail, ${unsup} unsupported`);
for (const [w, n] of [...why].sort((a, b) => b[1] - a[1])) console.log(`  ${n}  ${w}`);
