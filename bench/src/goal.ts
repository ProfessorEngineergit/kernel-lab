/**
 * The goal report: per category, the four criteria set for bzk against native OCCT.
 *
 *   node src/goal.ts bzk.jsonl occt-native.jsonl
 *
 * For each category:
 *   - keep:   of the cases OCCT solves, how many bzk solves too (goal: all)
 *   - beyond: of the cases OCCT does not solve, how many bzk solves (goal: at least half)
 *   - wrong:  cases where bzk returned a result that fails the check (goal: 0; a refusal,
 *             marked unsupported, is not wrong)
 *   - speed:  geometric mean of OCCT time / bzk time over the cases both solve, and the ratio of
 *             total time over every case both ran, whatever the outcome (goal: 20x)
 * A case missing from either file counts as not solved by that side.
 */
import { readFileSync } from 'node:fs';

type Row = { id: string; category: string; pass: boolean; unsupported: boolean; ms: number | null };
const load = (f: string) => new Map<string, Row>(readFileSync(f, 'utf8').trim().split('\n').filter(Boolean)
  .map((l) => { const r = JSON.parse(l) as Row; return [r.id, r]; }));
const [fb, fo] = process.argv.slice(2);
if (!fb || !fo) { console.error('usage: node src/goal.ts bzk.jsonl occt-native.jsonl'); process.exit(2); }
const b = load(fb), o = load(fo);
const cats = [...new Set([...b.values(), ...o.values()].map((r) => r.category))].sort();
const gm = (xs: number[]) => (xs.length ? Math.exp(xs.reduce((s, x) => s + Math.log(x), 0) / xs.length) : NaN);
const f1 = (x: number) => (Number.isFinite(x) ? `${x.toFixed(1)}x` : '–');

console.log('| category | cases | keep (OCCT solves) | beyond (OCCT fails) | wrong | refused | speed, both solve (n) | speed, total time |');
console.log('|---|---|---|---|---|---|---|---|');
for (const c of [...cats, 'ALL']) {
  const ids = [...new Set([...b.keys(), ...o.keys()])].filter((id) => c === 'ALL' || (b.get(id) ?? o.get(id))!.category === c);
  let ok = 0, keep = 0, bad = 0, beyond = 0, wrong = 0, refused = 0, tb = 0, to = 0;
  const ratios: number[] = [];
  for (const id of ids) {
    const x = b.get(id), y = o.get(id);
    const bs = !!x?.pass, os = !!y?.pass;
    if (os) { ok++; if (bs) keep++; } else { bad++; if (bs) beyond++; }
    if (x && !x.pass && !x.unsupported) wrong++;
    if (!x || x.unsupported) refused++;
    if (bs && os && x!.ms && y!.ms) ratios.push(y!.ms / x!.ms);
    if (x?.ms && y?.ms) { tb += x.ms; to += y.ms; }
  }
  const pct = (a: number, n: number) => (n ? `${a}/${n} (${Math.round((100 * a) / n)}%)` : '–');
  console.log(`| ${c} | ${ids.length} | ${pct(keep, ok)} | ${pct(beyond, bad)} | ${wrong} | ${refused} | ${f1(gm(ratios))} (${ratios.length}) | ${f1(tb ? to / tb : NaN)} |`);
}
