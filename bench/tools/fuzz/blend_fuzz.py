# Random fillet/chamfer cases on skewed (convex or star-shaped) prisms written as STEP by bzk;
# both kernels import the same file; volumes and validity compared. Usage:
#   python3 blend_fuzz.py <bzk-run> <iterations> <seed> [ENV_SWITCH ...]
import math, os, random, subprocess, sys
S = os.environ.get("FUZZ_DIR", "/tmp/bzk-fuzz")
for d in ("tc", "tb"): os.makedirs(os.path.join(S, d), exist_ok=True)
BZK = sys.argv[1]
N = int(sys.argv[2]); seed = int(sys.argv[3]); extra = sys.argv[4:] 
OCCT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../") + "occt-native/runner"
TV = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../") + "tools/tightvol"
BC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../") + "tools/brepcheck"
rnd = random.Random(seed)
TAG = "s%d" % seed
env = dict(os.environ); [env.__setitem__(k, "1") for k in extra]
def num(x): return "%.17g" % x
def vol(p):
    try:
        o = subprocess.run([TV, p], capture_output=True, text=True, timeout=60).stdout.split()
        return float(o[0])
    except Exception: return float("nan")
stats = {}
for it in range(N):
    k = rnd.randint(4, 8)
    angs = sorted(rnd.uniform(0, 2*math.pi) for _ in range(k))
    if max([angs[i+1]-angs[i] for i in range(k-1)] + [angs[0] + 2*math.pi - angs[-1]]) > 0.9*math.pi: continue
    rad = [rnd.uniform(5, 15) for _ in range(k)]
    pts = [(rad[i]*math.cos(angs[i]), rad[i]*math.sin(angs[i])) for i in range(k)]
    # convex hull to keep it convex
    pts = sorted(set(pts))
    def cr(o,a,b): return (a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])
    lo=[];up=[]
    for p in pts:
        while len(lo)>=2 and cr(lo[-2],lo[-1],p)<=1e-9: lo.pop()
        lo.append(p)
    for p in reversed(pts):
        while len(up)>=2 and cr(up[-2],up[-1],p)<=1e-9: up.pop()
        up.append(p)
    hull = lo[:-1]+up[:-1]
    if rnd.random() < 0.7:
        hull = [(rad[i]*math.cos(angs[i]), rad[i]*math.sin(angs[i])) for i in range(k)]
        if min(math.dist(hull[j], hull[(j+1)%k]) for j in range(k)) < 1.0: continue
    if len(hull) < 3: continue
    m = len(hull)
    d = rnd.uniform(8, 25); skew = rnd.uniform(-1.2, 1.2)
    prof = "P 0 0 0 0 0 1 1 0 0 1 %d " % m + " ".join("l %s %s %s %s" % (num(hull[i][0]), num(hull[i][1]), num(hull[(i+1)%m][0]), num(hull[(i+1)%m][1])) for i in range(m))
    step = S + "/tc/m%s.step" % TAG
    e2 = dict(env); e2["BZK_TEST_SKEW"] = num(skew); e2["BZK_TEST_STEP"] = step
    subprocess.run([BZK, S+"/tc", "/dev/shm/g%s.brep" % TAG], input="1 1e12 1 1\ngextrude %s %s 0\n" % (prof, num(d)), capture_output=True, text=True, env=e2)
    # the input must be a valid solid of positive volume (in OCCT)
    imp = "1 1e12 0 1\nimport m%s.step\n" % TAG
    ri = subprocess.run([OCCT, S+"/tc", "/dev/shm/i%s.brep" % TAG, "/dev/shm/i%s.mesh" % TAG], input=imp, capture_output=True, text=True, timeout=120)
    vi = vol("/dev/shm/i%s.brep" % TAG)
    vc = subprocess.run([BC, "/dev/shm/i%s.brep" % TAG], capture_output=True, text=True).stdout.strip().split("\n")[0]
    if not ri.stdout.startswith("ok") or not (vi > 0) or vc != "valid 1":
        stats[("bad input",)] = stats.get(("bad input",), 0) + 1
        continue
    # pick an edge: a cap edge (top) or a side edge
    i = rnd.randrange(m)
    a, b = hull[i], hull[(i+1)%m]
    lens = [math.dist(hull[j], hull[(j+1)%m]) for j in range(m)]
    if rnd.random() < 0.6:
        z = d if rnd.random() < 0.5 else 0.0
        mid = ((a[0]+b[0])/2 + skew*z, (a[1]+b[1])/2, z)
        kind = "cap"
    else:
        mid = (a[0] + skew*d/2, a[1], d/2)
        kind = "side"
    r = rnd.uniform(0.03, 0.25) * min(min(lens), d)
    op = rnd.choice(["fillet", "chamfer"])
    prog = "1 1e12 1 2\nimport m%s.step" % TAG + "\n%s 0 %s 1 %s %s %s\n" % (op, num(r), num(mid[0]), num(mid[1]), num(mid[2]))
    rb = subprocess.run([BZK, S+"/tc", "/dev/shm/b%s.brep" % TAG], input=prog, capture_output=True, text=True, env=env, timeout=120)
    ro = subprocess.run([OCCT, S+"/tc", "/dev/shm/o%s.brep" % TAG, "/dev/shm/o%s.mesh" % TAG], input=prog, capture_output=True, text=True, timeout=120)
    bok = rb.stdout.startswith("ok"); ook = ro.stdout.startswith("ok")
    reflex = "reflex end" in rb.stderr
    key = (op, kind, "bok" if bok else "bref", "ook" if ook else "ofail", "reflex" if reflex else "")
    note = ""
    if bok and ook:
        vb, vo = vol("/dev/shm/b%s.brep" % TAG), vol("/dev/shm/o%s.brep" % TAG)
        valid = subprocess.run([BC, "/dev/shm/b%s.brep" % TAG], capture_output=True, text=True).stdout.strip().split("\n")[0]
        rel = abs(vb-vo)/abs(vo)
        if rel > 1e-7 or "valid" not in valid or "invalid" in valid:
            note = "DIFF rel %.2e vb %.9g vo %.9g check %s" % (rel, vb, vo, valid[:40])
            key = key + ("DIFF",)
            name = "diff-%s-%d" % (TAG, it); os.system("cp %s %s/tc/%s.step" % (step, S, name))
            open(S+"/tc/%s.in" % name, "w").write(prog.replace("m%s.step" % TAG, name + ".step"))
    if bok and not ook:
        valid = subprocess.run([BC, "/dev/shm/b%s.brep" % TAG], capture_output=True, text=True).stdout.strip().split("\n")[0]
        print(it, op, kind, "OCCT fails;", "reflex" if reflex else "", "bzk check:", valid[:60], "occt:", ro.stdout.strip()[:80])
        name = "ofail-%s-%d" % (TAG, it); os.system("cp %s %s/tc/%s.step" % (step, S, name))
        open(S+"/tc/%s.in" % name, "w").write(prog.replace("m%s.step" % TAG, name + ".step"))
    stats[key] = stats.get(key, 0) + 1
    if note: print(it, op, kind, "skew", round(skew,3), note, rb.stderr.strip().split("\n")[-1][:80] if not bok else "")
for k, v in sorted(stats.items(), key=lambda x: -x[1]): print(v, k)
