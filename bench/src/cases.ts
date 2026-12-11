import { existsSync, readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import type { Case } from './program.ts';
import constructed from '../../corpus/constructed.ts';

/** Constructed cases plus the generated corpus cases (bench/cases/corpus.json, see gen-corpus.ts). */
export async function allCases(): Promise<Case[]> {
  // BENCH_SET=holdout: only the held-out models (bench/cases/holdout.json), for the report.
  const set = process.env.BENCH_SET ?? 'corpus';
  const file = resolve(import.meta.dirname, `../cases/${set}.json`);
  const corpus: Case[] = existsSync(file) ? JSON.parse(readFileSync(file, 'utf8')) : [];
  return set === 'corpus' ? [...constructed, ...corpus] : corpus;
}
