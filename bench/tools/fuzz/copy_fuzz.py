# Usage: python3 copy_fuzz.py <bzk-run> <iterations> <seed> [ENV_SWITCH ...]
# Booleans of a development-set model with a copy of itself under a new random rotation and
# shift (the corpus has one fixed rotation per model); fuse, cut and intersect of each pair in
# both kernels. Flags: a bzk result that is invalid, a volume that differs from OCCT's valid
# result, or bzk's three volumes inconsistent (fuse + common = 2 V). Only corpus.json models
# (never the holdout set).
import json, math, os, random, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = os.path.join(HERE, "../..")
S = os.environ.get("FUZZ_DIR", "/tmp/bzk-fuzz"); os.makedirs(S + "/cp", exist_ok=True)
BZK = sys.argv[1]; N = int(sys.argv[2]); seed = int(sys.argv[3]); extra = sys.argv[4:]
OCCT = BENCH + "/occt-native/runner"; TV = BENCH + "/tools/tightvol"; BC = BENCH + "/tools/brepcheck"
CORPUS = os.path.join(BENCH, "../corpus")
rnd = random.Random(seed); TAG = "c%d" % seed
env = dict(os.environ); [env.__setitem__(k, "1") for k in extra]
d = json.load(open(BENCH + "/cases/corpus.json")); cases = d["cases"] if isinstance(d, dict) else d
models = {}
for c in cases:
    m = c["id"].rsplit("/", 1)[0]
    if c["id"].endswith("cut-turned-copy"):
        models.setdefault(m, {})["file"] = c["steps"][0]["file"]; models[m]["ctr"] = c["steps"][2]["axisOrigin"]
    if c["id"].endswith("cut-shifted-copy"):
        b = c["steps"][2]["by"]; models.setdefault(m, {})["size"] = (b["x"] / 0.23, b["y"] / 0.19, b["z"] / 0.29)
models = {k: v for k, v in models.items() if "file" in v and "size" in v}
names = sorted(models)
def num(x): return "%.17g" % x
def vol(p):
    try: return float(subprocess.run([TV, p], capture_output=True, text=True, timeout=120).stdout.split()[0])
    except Exception: return float("nan")
def valid(p): return subprocess.run([BC, p], capture_output=True, text=True, timeout=300).stdout.strip().split("\n")[0] == "valid 1"
stats = {}
def bump(k): stats[k] = stats.get(k, 0) + 1
for it in range(N):
    m = rnd.choice(names); M = models[m]
    ax = [rnd.gauss(0, 1) for _ in range(3)]; l = math.sqrt(sum(x * x for x in ax)); ax = [x / l for x in ax]
    ang = math.radians(rnd.uniform(1, 40)) * rnd.choice([1, -1])
    sh = [M["size"][i] * rnd.uniform(-0.3, 0.3) for i in range(3)]
    c = M["ctr"]
    head = "import %s\nimport %s\nrotate 1 %s %s %s %s %s %s %s\ntranslate 2 %s %s %s\n" % (M["file"], M["file"], num(c["x"]), num(c["y"]), num(c["z"]), *map(num, ax), num(ang), *map(num, sh))
    vb, vo = {}, {}
    for op in ["fuse", "cut", "intersect"]:
        prog = "1 1e12 4 5\n" + head + "%s 0 3\n" % op
        rb = subprocess.run([BZK, CORPUS, "/dev/shm/cb%s.brep" % TAG], input=prog, capture_output=True, text=True, env=env, timeout=600)
        ro = subprocess.run([OCCT, CORPUS, "/dev/shm/co%s.brep" % TAG, "/dev/shm/co%s.mesh" % TAG], input=prog, capture_output=True, text=True, timeout=600)
        bok, ook = rb.stdout.startswith("ok"), ro.stdout.startswith("ok")
        b_ms = float(rb.stdout.split()[1]) if bok else None
        o_ms = float(ro.stdout.split()[1]) if ook else None
        bv = vol("/dev/shm/cb%s.brep" % TAG) if bok else None
        ov = vol("/dev/shm/co%s.brep" % TAG) if ook else None
        bval = valid("/dev/shm/cb%s.brep" % TAG) if bok and bv and abs(bv) > 0 else bok
        oval = valid("/dev/shm/co%s.brep" % TAG) if ook and ov and abs(ov) > 0 else ook
        vb[op], vo[op] = (bv if bok and bval else None), (ov if ook and oval else None)
        bad = None
        if bok and not bval: bad = "bzk invalid"
        key = (op, "bok" if bok else "bref", "ook" if ook and oval else "obad")
        name = "%s-%d-%s" % (TAG, it, op)
        if bad:
            open(S + "/cp/%s.in" % name, "w").write(prog); print(name, m, bad, flush=True); key += ("BAD",)
        elif not bok and ook and oval:
            open(S + "/cp/REF-%s.in" % name, "w").write(prog); key += (rb.stdout.strip()[:60],)
        bump(key)
        if bok and ook and b_ms and o_ms: stats.setdefault("ms", [0.0, 0.0]); stats["ms"][0] += b_ms; stats["ms"][1] += o_ms
    # volume checks
    V = vol_in = None
    if all(vb[o] is not None for o in vb) or all(vo[o] is not None for o in vo):
        ref = vo if all(vo[o] is not None for o in vo) else vb
        V = 0.5 * (ref["fuse"] + ref["intersect"])
    for op in vb:
        if vb[op] is None: continue
        name = "%s-%d-%s" % (TAG, it, op)
        tolv = 1e-6 * (V or abs(vb[op]))
        if vo[op] is not None and abs(vb[op] - vo[op]) > tolv:
            open(S + "/cp/DIFF-%s.in" % name, "w").write("1 1e12 4 5\n" + head + "%s 0 3\n" % op)
            print(name, m, "differs from OCCT: %.10g vs %.10g" % (vb[op], vo[op]), flush=True); bump((op, "DIFF"))
    if all(vb[o] is not None for o in vb):
        tolv = 1e-6 * V if V else 1e-6
        # fuse + intersect = 2 V, cut = V - intersect (with V from OCCT's or bzk's own pair)
        if V and abs(vb["cut"] - (V - vb["intersect"])) > tolv:
            print("%s-%d" % (TAG, it), m, "inconsistent cut %.10g vs %.10g" % (vb["cut"], V - vb["intersect"]), flush=True); bump(("INCONSISTENT",))
for k, v in sorted(stats.items(), key=lambda x: str(x)): print(v, k)
