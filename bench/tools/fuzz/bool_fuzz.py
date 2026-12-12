# Usage: python3 bool_fuzz.py <bzk-run> <iterations> <seed> [ENV_SWITCH ...]
# Random boolean cases on general B-reps (skewed prisms, cylinders), both kernels from the same
# STEP files; checks validity, consistency of fuse/cut/intersect volumes and agreement with OCCT.
import math, os, random, subprocess, sys
S = os.environ.get("FUZZ_DIR", "/tmp/bzk-fuzz")
for d in ("tc", "tb"): os.makedirs(os.path.join(S, d), exist_ok=True)
BZK = sys.argv[1]; N = int(sys.argv[2]); seed = int(sys.argv[3]); extra = sys.argv[4:]
OCCT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../") + "occt-native/runner"
TV = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../") + "tools/tightvol"; BC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../") + "tools/brepcheck"
rnd = random.Random(seed); TAG = "b%d" % seed
env = dict(os.environ); [env.__setitem__(k, "1") for k in extra]
os.makedirs(S + "/tb", exist_ok=True)
def num(x): return "%.17g" % x
def vol(p):
    try: return float(subprocess.run([TV, p], capture_output=True, text=True, timeout=60).stdout.split()[0])
    except Exception: return float("nan")
def valid(p): return subprocess.run([BC, p], capture_output=True, text=True).stdout.strip().split("\n")[0] == "valid 1"
def unitv(v): l = math.sqrt(sum(x*x for x in v)); return [x/l for x in v]
def cross(a, b): return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
def rdir(): return unitv([rnd.gauss(0,1) for _ in range(3)])
def axisdir(): return rnd.choice([[1,0,0],[0,1,0],[0,0,1],[-1,0,0],[0,-1,0],[0,0,-1]])
def prism(path, o, n, xd, star, d, skew):
    k = rnd.randint(3, 7)
    angs = sorted(rnd.uniform(0, 2*math.pi) for _ in range(k))
    if max([angs[i+1]-angs[i] for i in range(k-1)] + [angs[0] + 2*math.pi - angs[-1]]) > 0.9*math.pi: return None
    if not star: rad = [rnd.uniform(6, 10)] * k
    else: rad = [rnd.uniform(4, 10) for _ in range(k)]
    pts = [(rad[i]*math.cos(angs[i]), rad[i]*math.sin(angs[i])) for i in range(k)]
    if min(math.dist(pts[j], pts[(j+1)%k]) for j in range(k)) < 1.0: return None
    prof = "P %s %s %s %s %s %s %s %s %s 1 %d " % (*map(num, o), *map(num, n), *map(num, xd), k) + " ".join("l %s %s %s %s" % (num(pts[i][0]), num(pts[i][1]), num(pts[(i+1)%k][0]), num(pts[(i+1)%k][1])) for i in range(k))
    e2 = dict(env); e2["BZK_TEST_SKEW"] = num(skew); e2["BZK_TEST_STEP"] = path
    subprocess.run([BZK, S+"/tb", "/dev/shm/g%s.brep" % TAG], input="1 1e12 0 1\ngextrude %s %s 0\n" % (prof, num(d)), capture_output=True, text=True, env=e2)
    return prof
def cyl(path, b, a, r, h):
    e2 = dict(env); e2["BZK_TEST_STEP"] = path
    subprocess.run([BZK, S+"/tb", "/dev/shm/g%s.brep" % TAG], input="1 1e12 0 1\ngcylinder %s %s %s %s %s %s %s %s\n" % (*map(num, b), *map(num, a), num(r), num(h)), capture_output=True, text=True, env=e2)
def okinput(path):
    r = subprocess.run([OCCT, S+"/tb", "/dev/shm/i%s.brep" % TAG, "/dev/shm/i%s.mesh" % TAG], input="1 1e12 0 1\nimport %s\n" % os.path.basename(path), capture_output=True, text=True, timeout=120)
    return r.stdout.startswith("ok") and vol("/dev/shm/i%s.brep" % TAG) > 0 and valid("/dev/shm/i%s.brep" % TAG)
stats = {}
def bump(k): stats[k] = stats.get(k, 0) + 1
for it in range(N):
    pa, pb = S + "/tb/a%s.step" % TAG, S + "/tb/b%s.step" % TAG
    # A: a prism along an axis, from z = 0.
    na = axisdir(); xa = unitv(cross(na, [0.3, 0.5, 0.7]))
    da = rnd.uniform(8, 20)
    if prism(pa, [0, 0, 0], na, xa, rnd.random() < 0.5, da, rnd.choice([0, 0, rnd.uniform(-0.8, 0.8)])) is None: continue
    kinds = ["generic", "generic", "coplanar", "cylinder", "tangent-cyl", "axis-cyl"] + (["equal-cyl"] * 3 if os.environ.get("FUZZ_EQUAL") else [])
    kind = rnd.choice(kinds)
    if kind == "equal-cyl":
        # Two cylinders of one radius on axes that cross (pipes of one size meeting: a cross or
        # a tee when B ends inside A); the sections cross where the surfaces touch.
        r = rnd.uniform(1, 5); a1 = rdir(); a2 = rdir(); ha = rnd.uniform(15, 30)
        cyl(pa, [-0.5 * ha * a1[i] for i in range(3)], a1, r, ha)
        c = [rnd.uniform(-0.3, 0.3) * ha * a1[i] for i in range(3)]
        hb = rnd.uniform(10, 30); s0 = rnd.choice([-0.5 * hb, rnd.uniform(-0.5, 0.0) * r - 0.0])
        cyl(pb, [c[i] + s0 * a2[i] for i in range(3)], a2, r, hb)
    elif kind == "generic":
        nb = rdir(); xb = unitv(cross(nb, rdir()))
        prism(pb, [rnd.uniform(-6, 6) for _ in range(3)], nb, xb, rnd.random() < 0.5, rnd.uniform(8, 20), rnd.choice([0, rnd.uniform(-0.8, 0.8)]))
    elif kind == "coplanar":
        # same axis, starting on A's top or bottom plane, or overlapping in height
        z0 = rnd.choice([0.0, da, rnd.uniform(0, da)])
        o = [na[i]*z0 + rnd.uniform(-5, 5)*(1 - abs(na[i])) for i in range(3)]
        prism(pb, o, na, unitv(cross(na, rdir())), rnd.random() < 0.5, rnd.choice([da - z0 if da > z0 else 5.0, rnd.uniform(3, 15)]), 0)
    else:
        if kind == "axis-cyl": a = na
        else: a = rdir() if kind == "cylinder" else unitv(cross(na, rdir()))
        r = rnd.uniform(1, 5); h = rnd.uniform(10, 30)
        b = [rnd.uniform(-5, 5) for _ in range(3)]
        if kind == "tangent-cyl":
            # axis parallel to A's top plane at distance r from it
            b = [b[i] - na[i]*sum(b[j]*na[j] for j in range(3)) + na[i]*(da + r*rnd.choice([1, -1])) for i in range(3)]
        cyl(pb, b, a, r, h)
    if not okinput(pa) or not okinput(pb): bump(("bad input",)); continue
    res = {}
    for op in ["fuse", "cut", "intersect"]:
        prog = "1 1e12 2 3\nimport a%s.step\nimport b%s.step\n%s 0 1\n" % (TAG, TAG, op)
        rb = subprocess.run([BZK, S+"/tb", "/dev/shm/rb%s.brep" % TAG], input=prog, capture_output=True, text=True, env=env, timeout=300)
        ro = subprocess.run([OCCT, S+"/tb", "/dev/shm/ro%s.brep" % TAG, "/dev/shm/ro%s.mesh" % TAG], input=prog, capture_output=True, text=True, timeout=300)
        bok, ook = rb.stdout.startswith("ok"), ro.stdout.startswith("ok")
        vb = vol("/dev/shm/rb%s.brep" % TAG) if bok else None
        vo = vol("/dev/shm/ro%s.brep" % TAG) if ook else None
        bv = valid("/dev/shm/rb%s.brep" % TAG) if bok and vb and abs(vb) > 1e-9 else bok
        ov = valid("/dev/shm/ro%s.brep" % TAG) if ook and vo and abs(vo) > 1e-9 else ook
        res[op] = (bok, vb, bv, ook, vo, ov, rb.stdout.strip()[:60], prog)
    VA, VB = vol("/dev/shm/i%s.brep" % TAG), None
    # volumes of the inputs
    subprocess.run([OCCT, S+"/tb", "/dev/shm/ia%s.brep" % TAG, "/dev/null"], input="1 1e12 0 1\nimport a%s.step\n" % TAG, capture_output=True, text=True)
    VA = vol("/dev/shm/ia%s.brep" % TAG)
    subprocess.run([OCCT, S+"/tb", "/dev/shm/ib%s.brep" % TAG, "/dev/null"], input="1 1e12 0 1\nimport b%s.step\n" % TAG, capture_output=True, text=True)
    VB = vol("/dev/shm/ib%s.brep" % TAG)
    for op, (bok, vb, bv, ook, vo, ov, msg, prog) in res.items():
        key = [kind, op, "bok" if bok else "bref " + msg[:70], "ook" if (ook and ov) else "obad"]
        bad = None
        if bok and not bv: bad = "bzk invalid"
        elif bok and ook and ov and vo is not None and abs(vb - vo) > 1e-6 * max(VA, VB): bad = "differs from OCCT: %.9g vs %.9g" % (vb, vo)
        # consistency among bzk's own results
        if bad is None and bok and res["intersect"][0] and res["intersect"][2]:
            vi = res["intersect"][1] or 0.0
            exp = {"fuse": VA + VB - vi, "cut": VA - vi, "intersect": vi}[op]
            if abs(vb - exp) > 1e-6 * max(VA, VB): bad = "inconsistent: %.9g vs %.9g from intersect" % (vb, exp)
        if not bok and ook and ov:
            name = "REF-%s-%d-%s" % (TAG, it, op)
            os.system("cp %s %s/tb/A-%s.step; cp %s %s/tb/B-%s.step" % (pa, S, name, pb, S, name))
            open(S + "/tb/%s.in" % name, "w").write(prog.replace("a%s.step" % TAG, "A-%s.step" % name).replace("b%s.step" % TAG, "B-%s.step" % name))
        if bad:
            key.append("BAD")
            name = "%s-%d-%s" % (TAG, it, op)
            os.system("cp %s %s/tb/A-%s.step; cp %s %s/tb/B-%s.step" % (pa, S, name, pb, S, name))
            open(S + "/tb/%s.in" % name, "w").write(prog.replace("a%s.step" % TAG, "A-%s.step" % name).replace("b%s.step" % TAG, "B-%s.step" % name))
            print(name, kind, op, bad, flush=True)
        bump(tuple(key))
for k, v in sorted(stats.items(), key=lambda x: -x[1]): print(v, k)
