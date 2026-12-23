/**
 * Which cases give another result with a new runner: every case is run once with both, and the
 * written B-rep and mesh are compared byte for byte. Only those need the checks again.
 *
 *   node src/changed.ts <old runner> <new runner> [--jobs 4] [--filter regex] --out ids.txt
 *
 * BENCH_SET picks the set as in run.ts. Prints one line per case that went from a result to a
 * refusal or back. Feed the ids to `run.ts --ids ids.txt`.
 */
import { spawn } from 'node:child_process';
import { createHash } from 'node:crypto';
import { existsSync, mkdtempSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { join, resolve } from 'node:path';
import { allCases } from './cases.ts';
import { encodeStep } from './drivers/occt-native.ts';

const argv = process.argv.slice(2);
const opt = (n: string, d: string) => (argv.includes(n) ? argv[argv.indexOf(n) + 1]! : d);
const [a, b] = argv as [string, string];
const jobs = Number(opt('--jobs', '4'));
const filter = new RegExp(opt('--filter', ''));
const set = process.env.BENCH_SET ?? 'corpus';
const cases = (await allCases()).filter((c) => filter.test(c.id));
const dir = mkdtempSync('/dev/shm/changed-');
const corpus = resolve(new URL('../../corpus', import.meta.url).pathname);

function once(bin: string, text: string, tag: string): Promise<{ status: string; hash: string }> {
  const brep = join(dir, `${tag}.brep`);
  const mesh = join(dir, `${tag}.mesh`);
  rmSync(brep, { force: true });
  rmSync(mesh, { force: true });
  return new Promise((done) => {
    const p = spawn(bin, [corpus, brep, mesh], { stdio: ['pipe', 'pipe', 'ignore'], timeout: 60000 });
    let out = '';
    p.stdout.on('data', (d) => (out += d));
    p.stdin.on('error', () => {});
    p.on('error', () => done({ status: 'error', hash: '' }));
    p.on('close', (code) => {
      const status = code === null ? 'timeout' : /^unsupported/m.test(out) ? 'refused' : /^ok/m.test(out) ? 'ok' : 'error';
      const h = createHash('sha1');
      if (status === 'ok') for (const f of [brep, mesh]) if (existsSync(f)) h.update(readFileSync(f));
      done({ status, hash: h.digest('hex') });
    });
    p.stdin.end(text);
  });
}

const changed: string[] = [];
let next = 0;
await Promise.all(
  Array.from({ length: jobs }, async (_, j) => {
    while (next < cases.length) {
      const c = cases[next++]!;
      const text = `1 1e12 ${c.timed === 'all' ? -1 : c.timed} ${c.steps.length}\n${c.steps.map(encodeStep).join('\n')}\n`;
      const x = await once(a, text, `a${j}`);
      const y = await once(b, text, `b${j}`);
      if (x.status !== y.status) console.log(`${c.id} ${x.status} -> ${y.status}`);
      if (x.status !== y.status || x.hash !== y.hash) changed.push(c.id);
    }
  }),
);
rmSync(dir, { recursive: true, force: true });
writeFileSync(opt('--out', 'changed.txt'), `${changed.sort().join('\n')}\n`);
console.log(`${set}: ${changed.length} of ${cases.length} cases changed`);
