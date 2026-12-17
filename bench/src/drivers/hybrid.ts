/**
 * bzk where it supports the case, OCCT otherwise: the shape of the kernel behind Bezier's Kernel
 * interface (CLAUDE.md, success criterion 3). A case bzk reports as unsupported goes to OCCT; any
 * other bzk outcome (ok, error, crash) stands, so bzk's failures are not hidden. The time of a
 * case that falls back is OCCT's plus the time bzk spent on it before refusing.
 */
import type { Case } from '../program.ts';
import type { Driver, RunOptions, RunOutcome } from '../driver.ts';

export class HybridDriver implements Driver {
  readonly name: string;
  private lab: Driver;
  private occt: Driver;
  constructor(name: string, lab: Driver, occt: Driver) {
    this.name = name;
    this.lab = lab;
    this.occt = occt;
  }
  async init(): Promise<void> {
    await this.lab.init();
    await this.occt.init();
  }
  async run(c: Case, opts: RunOptions): Promise<RunOutcome> {
    const o = await this.lab.run(c, opts);
    if (o.status !== 'unsupported') return { ...o, engine: 'bzk' };
    const r = await this.occt.run(c, opts);
    return { ...r, ...(r.ms !== undefined ? { ms: r.ms + (o.refusedMs ?? 0) } : {}), engine: 'occt' };
  }
}
