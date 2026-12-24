/**
 * Runs every case on one driver, checks each result and appends one JSON line per case.
 *
 *   node src/run.ts --driver occt-wasm [--filter regex] [--ids file] [--source constructed|nist|abc]
 *                   [--out results/x.jsonl] [--reps 5] [--budget 1000] [--timeout 60000] [--resume]
 *
 * --resume keeps the rows already in the output file (of the same build) and runs the rest.
 * --judged a.jsonl[,b.jsonl] measures times only: the verdict on a case is the last one in these files, for builds
 * whose results are the same (changed.ts tells). A case without one is judged; so are one that ends differently and
 * one that failed (the checks may have become more exact since).
 */
import { Worker } from 'node:worker_threads';
import { appendFileSync, existsSync, mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { dirname, resolve } from 'node:path';
import { parseArgs } from 'node:util';
import { Checker } from './check.ts';
import { allCases } from './cases.ts';
import type { Case } from './program.ts';
import type { RunOutcome } from './driver.ts';

const { values: args } = parseArgs({
  options: {
    driver: { type: 'string', default: 'occt-wasm' },
    filter: { type: 'string' },
    ids: { type: 'string' },
    source: { type: 'string' },
    category: { type: 'string' },
    out: { type: 'string' },
    reps: { type: 'string', default: '5' },
    budget: { type: 'string', default: '1000' },
    timeout: { type: 'string', default: '60000' },
    quiet: { type: 'boolean', default: false },
    resume: { type: 'boolean', default: false },
    judged: { type: 'string' },
  },
});

const driverName = args.driver!;
const out = resolve(args.out ?? `results/${driverName}.jsonl`);
mkdirSync(dirname(out), { recursive: true });
// A run stopped in the middle of a line leaves a partial last line: dropped.
const kept = args.resume && existsSync(out) ? readFileSync(out, 'utf8').split('\n').slice(0, -1) : [];
const rows = kept.map((l) => JSON.parse(l) as { id: string; pass: boolean; unsupported: boolean });
writeFileSync(out, kept.map((l) => l + '\n').join(''));

let cases: Case[] = await allCases();
if (args.filter) cases = cases.filter((c) => new RegExp(args.filter!).test(c.id));
if (args.ids) {
  const ids = new Set(readFileSync(args.ids, 'utf8').split(/\s+/));
  cases = cases.filter((c) => ids.has(c.id));
}
if (args.source) cases = cases.filter((c) => c.source === args.source);
if (args.category) cases = cases.filter((c) => c.category === args.category);

type Row = Record<string, unknown> & { id: string; status: string; pass: boolean; unsupported: boolean };
const judged = new Map<string, Row>();
for (const f of args.judged?.split(',') ?? [])
  for (const l of readFileSync(f, 'utf8').split('\n')) if (l) judged.set(JSON.parse(l).id, JSON.parse(l));

const checker = new Checker();
await checker.init();

let worker: Worker | null = null;
async function startWorker(): Promise<Worker> {
  const w = new Worker(new URL('./worker.ts', import.meta.url), { workerData: { driver: driverName } });
  await new Promise<void>((res, rej) => {
    w.once('message', () => res());
    w.once('error', rej);
  });
  return w;
}

async function runOne(c: Case): Promise<RunOutcome> {
  worker ??= await startWorker();
  const w = worker;
  return await new Promise<RunOutcome>((res) => {
    const timer = setTimeout(() => {
      w.removeAllListeners();
      void w.terminate();
      worker = null;
      res({ status: 'timeout', error: `over ${args.timeout} ms` });
    }, Number(args.timeout));
    w.once('message', (m: RunOutcome) => {
      clearTimeout(timer);
      w.removeAllListeners('error');
      res(m);
    });
    w.once('error', (e) => {
      clearTimeout(timer);
      w.removeAllListeners();
      worker = null;
      res({ status: 'crash', error: e.message.slice(0, 300) });
    });
    w.postMessage({ case: c, opts: { maxReps: Number(args.reps), budgetMs: Number(args.budget), timeoutMs: Number(args.timeout) - 1000 } });
  });
}

let pass = 0, fail = 0, unsupported = 0;
for (const r of rows) {
  if (r.unsupported) unsupported++;
  else if (r.pass) pass++;
  else fail++;
}
const done = new Set(rows.map((r) => r.id));
for (const c of cases) {
  if (done.has(c.id)) continue;
  const o = await runOne(c);
  const known = judged.get(c.id);
  if (known && known.status === o.status && (known.pass || known.unsupported)) {
    if (known.unsupported) unsupported++;
    else pass++;
    appendFileSync(out, JSON.stringify({ ...known, ms: o.ms ?? null, reps: o.reps ?? 0, refusedMs: o.refusedMs ?? null }) + '\n');
    continue;
  }
  const v = checker.check(c, o);
  if (v.unsupported) unsupported++;
  else if (v.pass) pass++;
  else fail++;
  const row = {
    id: c.id, category: c.category, source: c.source, driver: driverName,
    status: o.status, engine: o.engine ?? null, ms: o.ms ?? null, reps: o.reps ?? 0, refusedMs: o.refusedMs ?? null,
    pass: v.pass, unsupported: !!v.unsupported, reasons: v.reasons, ...(v.openReference && { openReference: true }),
    solids: v.solids, valid: v.valid, volume: v.volume, area: v.area, faces: v.faces,
    mesh: v.mesh ? { closed: v.mesh.closed, manifold: v.mesh.manifold, oriented: v.mesh.oriented, genus: v.mesh.genus, selfIntersections: v.mesh.selfIntersections, triangles: v.mesh.triangles } : null,
  };
  appendFileSync(out, JSON.stringify(row) + '\n');
  if (!args.quiet) {
    const mark = v.unsupported ? '·' : v.pass ? '✓' : '✗';
    console.log(`${mark} ${c.id.padEnd(48)} ${o.ms !== undefined ? o.ms.toFixed(3).padStart(10) + ' ms' : ''.padStart(13)}  ${v.reasons.join('; ').slice(0, 160)}`);
  }
}
console.log(`\n${driverName}: ${pass} pass, ${fail} fail, ${unsupported} unsupported, of ${cases.length}; wrote ${out}`);
await worker?.terminate();
process.exit(0);
