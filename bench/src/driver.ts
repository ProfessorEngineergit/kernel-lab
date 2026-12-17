import type { Case } from './program.ts';
import type { MeshInput } from './mesh.ts';

export interface RunOptions {
  /** Most repetitions of the timed step. */
  maxReps: number;
  /** Stop repeating once this much time was spent on the timed step. */
  budgetMs: number;
  /** Per-case limit for drivers that run cases in their own process. */
  timeoutMs?: number;
}

export interface RunOutcome {
  status: 'ok' | 'error' | 'unsupported' | 'timeout' | 'crash';
  error?: string;
  /** Median time of the timed step (or of the whole program), milliseconds. */
  ms?: number;
  reps?: number;
  /** For a refusal: how long the kernel worked on the timed step before refusing (ms). */
  refusedMs?: number;
  /** The result as OCCT BREP text, so one checker judges every kernel. */
  brep?: string;
  /** For `tessellate`: the kernel's own mesh. */
  mesh?: MeshInput;
  /** For combined drivers: which kernel produced the result. */
  engine?: string;
}

export interface Driver {
  readonly name: string;
  init(): Promise<void>;
  run(c: Case, opts: RunOptions): Promise<RunOutcome>;
}
