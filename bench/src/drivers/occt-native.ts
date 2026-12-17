/**
 * Baseline driver: native OCCT (system OCCT 7.6, see bench/occt-native). Each case runs in a fresh
 * process (`runner`), so a crash or hang costs only that case. The program is sent as flat text.
 */
import { spawnSync } from 'node:child_process';
import { existsSync, readFileSync, rmSync } from 'node:fs';
import { resolve } from 'node:path';
import type { Case, Profile, Step, V3 } from '../program.ts';
import type { Driver, RunOptions, RunOutcome } from '../driver.ts';

const RUNNER = resolve(import.meta.dirname, '../../occt-native/runner');
const CORPUS = resolve(import.meta.dirname, '../../../corpus');

const f = (x: number) => (Number.isFinite(x) ? x.toPrecision(17) : '0');
const p3 = (v: V3) => `${f(v.x)} ${f(v.y)} ${f(v.z)}`;

export function encodeProfile(pr: Profile): string {
  const loops = pr.loops.map((loop) => {
    const segs = loop.map((s) => {
      switch (s.kind) {
        case 'line': return `l ${f(s.start.x)} ${f(s.start.y)} ${f(s.end.x)} ${f(s.end.y)}`;
        case 'arc': return `a ${f(s.start.x)} ${f(s.start.y)} ${f(s.mid.x)} ${f(s.mid.y)} ${f(s.end.x)} ${f(s.end.y)}`;
        case 'circle': return `c ${f(s.center.x)} ${f(s.center.y)} ${f(s.radius)}`;
        case 'spline': return `s ${s.poles.length} ${s.poles.map((q) => `${f(q.x)} ${f(q.y)}`).join(' ')}`;
        case 'ellipse': return `e ${f(s.center.x)} ${f(s.center.y)} ${f(s.major.x)} ${f(s.major.y)} ${f(s.minor)} ${f(s.from ?? 0)} ${f(s.sweep ?? 0)} ${s.sweep === undefined ? 1 : 0}`;
      }
    });
    return `${loop.length} ${segs.join(' ')}`;
  });
  return `P ${p3(pr.origin)} ${p3(pr.normal)} ${p3(pr.xDirection)} ${pr.loops.length} ${loops.join(' ')}`;
}

export function encodeStep(s: Step): string {
  const pts = (ps: V3[]) => `${ps.length} ${ps.map(p3).join(' ')}`;
  switch (s.op) {
    case 'box': return `box ${p3(s.min)} ${p3(s.max)}`;
    case 'cylinder': return `cylinder ${p3(s.base)} ${p3(s.axis)} ${f(s.radius)} ${f(s.height)}`;
    case 'sphere': return `sphere ${p3(s.center)} ${f(s.radius)}`;
    case 'import': return `import ${s.file}`;
    case 'extrude': return `extrude ${encodeProfile(s.profile)} ${f(s.distance)} ${f(s.taper ?? 0)}`;
    case 'revolve': return `revolve ${encodeProfile(s.profile)} ${p3(s.axisOrigin)} ${p3(s.axisDirection)} ${f(s.angle)} ${f(s.pitch ?? 0)}`;
    case 'loft': return `loft ${s.ruled ? 1 : 0} ${s.profiles.length} ${s.profiles.map(encodeProfile).join(' ')}`;
    case 'sweep': return `sweep ${encodeProfile(s.profile)} ${encodeProfile(s.path)}`;
    case 'fuse': case 'cut': case 'intersect': return `${s.op} ${s.a} ${s.b}`;
    case 'cutMany': return `cutMany ${s.target} ${s.tools.length} ${s.tools.join(' ')}`;
    case 'translate': return `translate ${s.shape} ${p3(s.by)}`;
    case 'rotate': return `rotate ${s.shape} ${p3(s.axisOrigin)} ${p3(s.axisDirection)} ${f(s.angle)}`;
    case 'mirror': return `mirror ${s.shape} ${p3(s.point)} ${p3(s.normal)}`;
    case 'scale': return `scale ${s.shape} ${p3(s.center)} ${f(s.factor)}`;
    case 'split': return `split ${s.shape} ${p3(s.origin)} ${p3(s.normal)}`;
    case 'fillet': return `fillet ${s.shape} ${f(s.radius)} ${pts(s.edges.near)}`;
    case 'chamfer': return `chamfer ${s.shape} ${f(s.distance)} ${pts(s.edges.near)}`;
    case 'shell': return `shell ${s.shape} ${f(s.thickness)} ${pts(s.faces.near)}`;
    case 'draft': return `draft ${s.shape} ${f(s.angle)} ${p3(s.pull)} ${p3(s.neutral)} ${pts(s.faces.near)}`;
    case 'offsetFaces': return `offsetFaces ${s.shape} ${f(s.distance)} ${pts(s.faces.near)}`;
    case 'removeFaces': return `removeFaces ${s.shape} ${pts(s.faces.near)}`;
    case 'stepRoundtrip': return `stepRoundtrip ${s.shape}`;
    case 'tessellate': return `tessellate ${s.shape} ${f(s.linearDeflection)} ${f(s.angularDeflection)}`;
  }
}

export class OcctNativeDriver implements Driver {
  readonly name: string = 'occt-native';
  protected runner = RUNNER;
  /** Arguments before the runner's own (a script, for runners that need an interpreter). */
  protected prefix: string[] = [];
  async init(): Promise<void> {
    if (!existsSync(this.runner)) throw new Error(`build ${this.runner} first`);
  }
  async run(c: Case, opts: RunOptions): Promise<RunOutcome> {
    const timed = c.timed === 'all' ? -1 : c.timed;
    const text = `${opts.maxReps} ${opts.budgetMs} ${timed} ${c.steps.length}\n${c.steps.map(encodeStep).join('\n')}\n`;
    const tag = `${process.pid}-${Math.random().toString(36).slice(2)}`;
    const brepPath = `/dev/shm/occt-native-${tag}.brep`, meshPath = `/dev/shm/occt-native-${tag}.mesh`;
    try {
      const r = spawnSync(this.runner, [...this.prefix, CORPUS, brepPath, meshPath], { input: text, encoding: 'utf8', timeout: opts.timeoutMs ?? 60000 });
      if (r.error && (r.error as NodeJS.ErrnoException).code === 'ETIMEDOUT') return { status: 'timeout', error: 'timeout' };
      const lines = (r.stdout ?? '').trim().split('\n');
      const line = lines.pop() ?? '';
      const refused = lines.find((l) => l.startsWith('refused '));
      if (r.status !== 0 || !line) return { status: 'crash', error: `exit ${r.status} ${r.signal ?? ''} ${(r.stderr ?? '').slice(0, 200)}` };
      const [kind, ...rest] = line.split(' ');
      if (kind === 'unsupported') return { status: 'unsupported', error: rest.join(' '), ...(refused ? { refusedMs: Number(refused.split(' ')[1]) } : {}) };
      if (kind !== 'ok') return { status: 'error', error: rest.join(' ').slice(0, 300) };
      const out: RunOutcome = { status: 'ok', ms: Number(rest[0]), reps: Number(rest[1]), brep: readFileSync(brepPath, 'utf8') };
      if (existsSync(meshPath)) {
        const b = readFileSync(meshPath);
        const np = b.readUInt32LE(0), ni = b.readUInt32LE(4);
        const buf = b.buffer.slice(b.byteOffset + 8, b.byteOffset + 8 + 4 * (np + ni));
        out.mesh = { positions: new Float32Array(buf, 0, np), indices: new Uint32Array(buf, 4 * np, ni) };
      }
      return out;
    } finally {
      rmSync(brepPath, { force: true });
      rmSync(meshPath, { force: true });
    }
  }
}
