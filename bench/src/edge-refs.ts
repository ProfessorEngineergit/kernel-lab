/**
 * Volumes of the corpus files as their 3D edges bound them (tools/edgevol), kept in results/edge-refs.json:
 * file -> [volume by the edges, its uncertainty, OCCT's default volume the cases were made from].
 * The first is null where the measure is not sure (some boundary point has no foot on its surface).
 * The checker uses them as the second reference where a volume misses. Files already listed are kept.
 *
 *   node src/edge-refs.ts [set ...]     (default: corpus dev2 dev3 holdout; also dev4)
 */
import { spawnSync } from 'node:child_process';
import { existsSync, readFileSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import type { Case } from './program.ts';

const here = import.meta.dirname;
const OUT = resolve(here, '../results/edge-refs.json');
const refs: Record<string, [number | null, number, number]> = existsSync(OUT) ? JSON.parse(readFileSync(OUT, 'utf8')) : {};
const sets = process.argv.length > 2 ? process.argv.slice(2) : ['corpus', 'dev2', 'dev3', 'holdout'];
for (const set of sets) {
  for (const c of JSON.parse(readFileSync(resolve(here, `../cases/${set}.json`), 'utf8')) as Case[]) {
    const first = c.steps[0];
    if (c.category !== 'step' || first?.op !== 'import' || c.expect.volume === undefined || refs[first.file] !== undefined) continue;
    const r = spawnSync(resolve(here, '../tools/edgevol'), [resolve(here, '../../corpus', first.file)], { encoding: 'utf8', timeout: 300000 });
    const [v, err, , lost] = (r.stdout ?? '').trim().split('\n').pop()!.split(' ').map(Number);
    refs[first.file] = Number.isFinite(v) && lost === 0 ? [v!, err!, c.expect.volume] : [null, 0, c.expect.volume];
    writeFileSync(OUT, JSON.stringify(refs, null, 1) + '\n');
  }
}
console.log(Object.keys(refs).length, 'files');
