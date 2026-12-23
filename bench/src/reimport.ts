/**
 * Writes the result of every case as STEP and reads it again: which results cannot be read back.
 *
 *   node src/reimport.ts <runner> [--jobs 4] [--filter regex]
 *
 * BENCH_SET picks the set as in run.ts. Prints the cases whose own result is refused; the runner's
 * plain prisms, which have no export, are left out.
 */
import { spawn } from 'node:child_process';
import { mkdtempSync, rmSync } from 'node:fs';
import { join, resolve } from 'node:path';
import { allCases } from './cases.ts';
import { encodeStep } from './drivers/occt-native.ts';

const argv = process.argv.slice(2);
const opt = (n: string, d: string) => (argv.includes(n) ? argv[argv.indexOf(n) + 1]! : d);
const bin = argv[0]!;
const filter = new RegExp(opt('--filter', ''));
const skip = new Set(['import', 'tessellate', 'step']);
const cases = (await allCases()).filter((c) => filter.test(c.id) && !skip.has(c.category));
const dir = mkdtempSync('/dev/shm/reimport-');
const corpus = resolve(new URL('../../corpus', import.meta.url).pathname);

function run(steps: string[], j: number): Promise<string> {
  return new Promise((done) => {
    const p = spawn(bin, [corpus, join(dir, `${j}.brep`)], { stdio: ['pipe', 'pipe', 'ignore'], timeout: 60000 });
    let out = '';
    p.stdout.on('data', (d) => (out += d));
    p.stdin.on('error', () => {});
    p.on('close', () => done(out.trim().split('\n').at(-1) ?? ''));
    p.stdin.end(`1 1e12 ${steps.length - 1} ${steps.length}\n${steps.join('\n')}\n`);
  });
}

let next = 0;
let read = 0;
let lost = 0;
await Promise.all(
  Array.from({ length: Number(opt('--jobs', '4')) }, async (_, j) => {
    while (next < cases.length) {
      const c = cases[next++]!;
      const steps = c.steps.map(encodeStep);
      const again = await run([...steps, `stepRoundtrip ${steps.length - 1}`], j);
      if (again.startsWith('ok')) {
        read++;
      } else if (again !== 'unsupported STEP export of this shape kind' && (await run(steps, j)).startsWith('ok')) {
        lost++;
        console.log(`${c.id} ${again}`);
      }
    }
  }),
);
rmSync(dir, { recursive: true, force: true });
console.log(`${process.env.BENCH_SET ?? 'corpus'}: ${read} read back, ${lost} not`);
