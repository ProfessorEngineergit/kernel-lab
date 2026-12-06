/** Print a case's program in the drivers' text protocol: node src/dump.ts <case id> [reps]. */
import cases from '../../corpus/constructed.ts';
import { encodeStep } from './drivers/occt-native.ts';
const c = cases.find((x) => x.id === process.argv[2]);
if (!c) throw new Error(`no case ${process.argv[2]}`);
const reps = Number(process.argv[3] ?? 5);
const timed = c.timed === 'all' ? -1 : c.timed;
process.stdout.write(`${reps} 1e12 ${timed} ${c.steps.length}\n${c.steps.map(encodeStep).join('\n')}\n`);
