// node src/benchmarks.cjs "<title>" ours.jsonl[,more] theirs.jsonl[,more] …  (triples): the tables of BENCHMARKS.md on stdout.
// Every case counts once; a time only where both results pass the same check.
const fs = require("fs");
const read = (l) => new Map(l.split(",").flatMap((f) => fs.readFileSync(f, "utf8").trim().split("\n").map(JSON.parse)).map((r) => [r.id, r]));
const GROUPS = [
  ["Booleans: fuse, cut, intersect", ["boolean"]],
  ["12 holes in one cut", ["cut12"]],
  ["Split by a plane", ["split"]],
  ["Fillets", ["fillet", "fillet-in"]],
  ["Chamfers", ["chamfer", "chamfer-in"]],
  ["Shell", ["shell"]],
  ["Move faces", ["offset"]],
  ["Remove faces", ["remove"]],
  ["Draft (tilt faces)", ["draft"]],
  ["STEP import", ["import"]],
  ["STEP export and import again", ["step"]],
  ["Mesh for display", ["mesh", "tessellate"]],
  ["Extrude, revolve, loft, sweep", ["extrude", "revolve", "loft", "sweep"]],
];
const known = new Set(GROUPS.flatMap((g) => g[1]));
const pct = (a, b) => (b ? `${((100 * a) / b).toFixed(1)} %` : "–");
const x = (v) => (Number.isFinite(v) ? `${v.toFixed(1)}×` : "–");
const row = (name, rows, their) => {
  let ok = 0, occt = 0, kept = 0, wrong = 0, theirWrong = 0, n = 0, t = 0, q = 0;
  const f = [];
  for (const r of rows) {
    const o = their.get(r.id);
    if (!o) continue;
    n++;
    if (r.pass) ok++;
    else if (!r.unsupported) wrong++;
    if (o.pass) { occt++; if (r.pass) kept++; }
    else if (!o.unsupported && o.status === "ok") theirWrong++;
    if (r.pass && o.pass && r.ms && o.ms) { f.push(o.ms / r.ms); t += r.ms; q += o.ms; }
  }
  if (!n) return;
  f.sort((a, b) => a - b);
  const geo = Math.exp(f.reduce((s, v) => s + Math.log(v), 0) / f.length);
  const cells = [name, n, `**${x(geo)}**`, x(f[f.length >> 1]), x(q / t), pct(f.filter((v) => v > 1).length, f.length), pct(ok, n), pct(occt, n), pct(kept, occt), `${wrong} / ${theirWrong}`];
  console.log(`| ${cells.join(" | ")} |`);
};
for (let i = 2; i + 2 < process.argv.length; i += 3) {
  const [title, ours, theirs] = process.argv.slice(i, i + 3);
  const a = [...read(ours).values()], o = read(theirs);
  const left = new Set(a.map((r) => r.category).filter((c) => !known.has(c)));
  if (left.size) console.error(`not in any group: ${[...left].join(", ")}`);
  console.log(`\n### ${title}\n`);
  console.log("| Operation | cases | faster (geometric mean) | median | summed time | cases where bzk is faster | bzk solves | OCCT solves | of OCCT's, bzk solves | wrong results, bzk / OCCT |");
  console.log("|---|---|---|---|---|---|---|---|---|---|");
  for (const [name, cats] of GROUPS) row(name, a.filter((r) => cats.includes(r.category)), o);
  row("**All**", a, o);
}
