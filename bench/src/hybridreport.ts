/**
 * What a user of the hybrid kernel sees: bzk where it takes the case, OCCT where bzk refuses
 * (as Bezier runs it, and as the hybrid driver does), against OCCT alone. Both files must come
 * from the same build kind (native against native, WASM against WASM).
 *
 *   node src/hybridreport.ts bzk.jsonl occt.jsonl
 *
 * Per category:
 *   - solved: cases the hybrid solves (bzk's pass, or OCCT's outcome where bzk refused) against
 *     the cases OCCT solves alone; and how many of the cases bzk takes
 *   - wrong:  bzk results that fail the check (they stand: the hybrid does not hide them)
 *   - speed:  geometric mean of OCCT time / hybrid time over the cases both solve (a refused case
 *     counts at OCCT's time, 1x), and the ratio of total time over the cases both solve
 * A refusal adds bzk's time before it gave up (the runner's "refused <ms>" line, recorded as
 * refusedMs) to OCCT's time. Runs made before that line existed have none; the count of such
 * refusals is printed.
 */
import { readFileSync } from 'node:fs';

type Row = { id: string; category: string; pass: boolean; unsupported: boolean; ms: number | null; refusedMs?: number | null };
const load = (f: string) => new Map<string, Row>(readFileSync(f, 'utf8').trim().split('\n').filter(Boolean)
  .map((l) => { const r = JSON.parse(l) as Row; return [r.id, r]; }));
const [fb, fo] = process.argv.slice(2);
if (!fb || !fo) { console.error('usage: node src/hybridreport.ts bzk.jsonl occt.jsonl'); process.exit(2); }
const b = load(fb), o = load(fo);
const cats = [...new Set([...b.values(), ...o.values()].map((r) => r.category))].sort();
const gm = (xs: number[]) => (xs.length ? Math.exp(xs.reduce((s, x) => s + Math.log(x), 0) / xs.length) : NaN);
let noRefusalTime = 0;
const f1 = (x: number) => (Number.isFinite(x) ? `${x.toFixed(1)}x` : '–');

console.log('| category | cases | hybrid solves | OCCT solves | bzk takes | wrong | speed, geo mean (n) | speed, total |');
console.log('|---|---|---|---|---|---|---|---|');
for (const c of [...cats, 'ALL']) {
  const ids = [...new Set([...b.keys(), ...o.keys()])].filter((id) => c === 'ALL' || (b.get(id) ?? o.get(id))!.category === c);
  let hs = 0, os = 0, takes = 0, wrong = 0, th = 0, to = 0;
  const ratios: number[] = [];
  for (const id of ids) {
    const x = b.get(id), y = o.get(id);
    const bzk = !!x && !x.unsupported;
    if (bzk) takes++;
    if (bzk && !x!.pass) wrong++;
    const hp = bzk ? x!.pass : !!y?.pass;
    // A refusal costs bzk's time before it gave up on top of OCCT's, where the run recorded it.
    const hms = bzk ? x!.ms : y?.ms != null ? y.ms + (x?.refusedMs ?? 0) : null;
    if (c === 'ALL' && !bzk && x && x.refusedMs == null && x.unsupported) noRefusalTime++;
    if (hp) hs++;
    if (y?.pass) os++;
    if (hp && y?.pass && hms && y.ms) { ratios.push(y.ms / hms); th += hms; to += y.ms; }
  }
  console.log(`| ${c} | ${ids.length} | ${hs} | ${os} | ${takes} | ${wrong} | ${f1(gm(ratios))} (${ratios.length}) | ${f1(th ? to / th : NaN)} |`);
}
console.log(`\nrefusals without a recorded refusal time (counted at OCCT's time alone): ${noRefusalTime}`);
