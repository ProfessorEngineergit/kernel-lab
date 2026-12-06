import { existsSync, readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import type { Case } from './program.ts';
import constructed from '../../corpus/constructed.ts';

/** Constructed cases plus the generated corpus cases (bench/cases/corpus.json, see gen-corpus.ts). */
export async function allCases(): Promise<Case[]> {
  const file = resolve(import.meta.dirname, '../cases/corpus.json');
  const corpus: Case[] = existsSync(file) ? JSON.parse(readFileSync(file, 'utf8')) : [];
  return [...constructed, ...corpus];
}
