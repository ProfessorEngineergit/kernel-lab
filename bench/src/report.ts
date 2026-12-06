/**
 * Compares result files: per category, how many cases each driver gets right, and the geometric
 * mean of the speedup of the first file over each other one, over cases both get right.
 *
 *   node src/report.ts results/lab-native.jsonl results/occt-native.jsonl [results/occt-wasm.jsonl]
 */
import { readFileSync } from 'node:fs';

type Row = { id: string; category: string; driver: string; pass: boolean; unsupported: boolean; ms: number | null };
const files = process.argv.slice(2);
const sets = files.map((f) => new Map<string, Row>(readFileSync(f, 'utf8').trim().split('\n').filter(Boolean).map((l) => { const r = JSON.parse(l) as Row; return [r.id, r]; })));
const names = sets.map((s) => [...s.values()][0]?.driver ?? '?');
const cats = [...new Set(sets.flatMap((s) => [...s.values()].map((r) => r.category)))].sort();
const head = ['category', ...names.map((n) => `${n} pass/total`), ...names.slice(1).map((n) => `speedup vs ${n} (n)`)];
console.log(`| ${head.join(' | ')} |\n|${head.map(() => '---').join('|')}|`);
const allRatios: number[][] = names.slice(1).map(() => []);
for (const c of [...cats, 'ALL']) {
  const cells: string[] = [c];
  for (const s of sets) {
    const rows = [...s.values()].filter((r) => c === 'ALL' || r.category === c);
    const counted = rows.filter((r) => !r.unsupported);
    cells.push(`${counted.filter((r) => r.pass).length}/${rows.length}${rows.length - counted.length ? ` (${rows.length - counted.length} unsup.)` : ''}`);
  }
  sets.slice(1).forEach((s, i) => {
    const ratios: number[] = [];
    for (const [id, a] of sets[0]!) {
      const b = s.get(id);
      if (!b || !(c === 'ALL' || a.category === c)) continue;
      if (a.pass && b.pass && a.ms && b.ms) ratios.push(b.ms / a.ms);
    }
    if (c !== 'ALL') allRatios[i]!.push(...ratios);
    const gm = ratios.length ? Math.exp(ratios.reduce((x, r) => x + Math.log(r), 0) / ratios.length) : NaN;
    cells.push(ratios.length ? `${gm.toFixed(1)}x (${ratios.length})` : '–');
  });
  console.log(`| ${cells.join(' | ')} |`);
}
