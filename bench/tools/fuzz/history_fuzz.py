# Usage: python3 history_fuzz.py <bzk-run> <histories> <seed> [steps]
# Random modelling histories as someone draws them in a CAD app: a sketch extruded or turned, then
# bosses, pockets, holes, hole patterns, rounds, chamfers, walls, mirrored halves, moved and
# tilted faces, on faces and edges picked from the solid as it stands, with round numbers (so that
# faces fall together and rounds touch, as they do in real parts). Every step is made by both
# kernels from the start of the history and compared: volume, validity. A step that either kernel
# cannot make or that they disagree on is reported and left out; the history goes on without it.
# FUZZ_ROUND=1: more bars, holes and stubs through their round faces, and blends on the rims. OCCT
# fits those fillets loosely: a volume within 2 % of what the step changes counts as "close".
# FUZZ_OWN=1: the history goes on with bzk's own valid solid also where OCCT has none or another, so
# that it gets to parts OCCT cannot make; steps that neither makes are reported and kept as well.
# Programs of reported steps are kept in $FUZZ_DIR (default /tmp/bzk-fuzz)/h.
import math, os, random, subprocess, sys, collections
HERE = os.path.dirname(os.path.abspath(__file__)); BENCH = os.path.join(HERE, "../..")
DIR = os.environ.get("FUZZ_DIR", "/tmp/bzk-fuzz") + "/h"; os.makedirs(DIR, exist_ok=True)
BZK, N, SEED = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); STEPS = int(sys.argv[4]) if len(sys.argv) > 4 else 10
OCCT = BENCH + "/occt-native/runner"; T = BENCH + "/tools/"
SHM = "/dev/shm/hist%d" % os.getpid()
rnd = random.Random(SEED)
env = dict(os.environ, BZK_APP="1"); ROUND = os.environ.get("FUZZ_ROUND") == "1"
OWN = os.environ.get("FUZZ_OWN") == "1"

def num(x): return "%.17g" % x
def vec(p): return " ".join(num(x) for x in p)
def add(a, b, t=1.0): return [a[i] + t * b[i] for i in range(3)]
def cross(a, b): return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
def dot(a, b): return sum(x*y for x, y in zip(a, b))
def unit(a): l = math.sqrt(dot(a, a)); return [x / l for x in a]
def grid(x, s=0.5): return round(x / s) * s

def call(cmd, inp=None, timeout=60):
    try: return subprocess.run(cmd, input=inp, capture_output=True, text=True, timeout=timeout, env=env).stdout.strip()
    except subprocess.TimeoutExpired: return "timeout"

def make(kernel, steps):
    out = SHM + (".o" if kernel == OCCT else ".b") + ".brep"
    r = call([kernel, BENCH + "/../corpus", out], "1 1e12 %d %d\n%s\n" % (len(steps) - 1, len(steps), "\n".join(steps)))
    last = r.split("\n")[-1] if r else "crash"
    if not last.startswith("ok"): return None, last, 0
    ms = float(last.split()[1])
    v = call([T + "tightvol", out], timeout=120).split()
    ok = call([T + "brepcheck", out], timeout=120).split("\n")[0] == "valid 1"
    try: v = float(v[0])
    except Exception: v = float("nan")
    return (out, v, ok), last, ms

# Sketch loops in the plane, counter-clockwise, about (cx, cy).
def lines(ps): return ["l %s %s %s %s" % (num(a[0]), num(a[1]), num(b[0]), num(b[1])) for a, b in zip(ps, ps[1:] + ps[:1])]
def rect(cx, cy, w, h): return lines([(cx-w/2, cy-h/2), (cx+w/2, cy-h/2), (cx+w/2, cy+h/2), (cx-w/2, cy+h/2)])
def circle(cx, cy, r): return ["c %s %s %s" % (num(cx), num(cy), num(r))]
def arc(c, r, a0, a1):
    p = lambda a: (c[0] + r * math.cos(a), c[1] + r * math.sin(a))
    return "a " + " ".join(num(x) for a in (a0, (a0 + a1) / 2, a1) for x in p(a))
def rrect(cx, cy, w, h, r):
    x0, x1, y0, y1 = cx-w/2, cx+w/2, cy-h/2, cy+h/2; q = math.pi / 2; l = lambda a, b, c, d: "l %s %s %s %s" % (num(a), num(b), num(c), num(d))
    return [l(x0+r, y0, x1-r, y0), arc((x1-r, y0+r), r, -q, 0), l(x1, y0+r, x1, y1-r), arc((x1-r, y1-r), r, 0, q),
            l(x1-r, y1, x0+r, y1), arc((x0+r, y1-r), r, q, 2*q), l(x0, y1-r, x0, y0+r), arc((x0+r, y0+r), r, 2*q, 3*q)]
def slot(cx, cy, w, r):
    q = math.pi / 2; l = lambda a, b, c, d: "l %s %s %s %s" % (num(a), num(b), num(c), num(d))
    return [l(cx-w/2, cy-r, cx+w/2, cy-r), arc((cx+w/2, cy), r, -q, q), l(cx+w/2, cy+r, cx-w/2, cy+r), arc((cx-w/2, cy), r, q, 3*q)]
def ngon(cx, cy, r, n): return lines([(cx + r * math.cos(2*math.pi*k/n), cy + r * math.sin(2*math.pi*k/n)) for k in range(n)])
def ell(cx, cy, w, h, t): return lines([(cx-w/2+x, cy-h/2+y) for x, y in [(0, 0), (w, 0), (w, t), (t, t), (t, h), (0, h)]])
def tee(cx, cy, w, h, t): return lines([(cx-w/2+x, cy-h/2+y) for x, y in [(0, 0), (w, 0), (w, t), ((w+t)/2, t), ((w+t)/2, h), ((w-t)/2, h), ((w-t)/2, t), (0, t)]])
def ewe(cx, cy, w, h, t): return lines([(cx-w/2+x, cy-h/2+y) for x, y in [(0, 0), (w, 0), (w, h), (w-t, h), (w-t, t), (t, t), (t, h), (0, h)]])

def shape(cx, cy, w, h):
    k = rnd.random(); m = min(w, h)
    if k < .28: return rect(cx, cy, w, h)
    if k < .45: return circle(cx, cy, m / 2)
    if k < .60: return rrect(cx, cy, w, h, max(0.5, grid(m * rnd.choice([.1, .2, .25]))))
    if k < .70 and w > h: return slot(cx, cy, w - h, h / 2)
    if k < .78: return ngon(cx, cy, m / 2, rnd.choice([3, 6, 8]))
    t = max(1, grid(m * .3, 1))
    return rnd.choice([ell, tee, ewe])(cx, cy, w, h, t)
def profile(o, n, x, loops): return "P %s %s %s %d %s" % (vec(o), vec(n), vec(x), len(loops), " ".join("%d %s" % (len(l), " ".join(l)) for l in loops))

def base():
    if ROUND and rnd.random() < .6:
        r = float(rnd.choice([5, 8, 10, 15, 20])); ax = rnd.choice([[0,0,1], [1,0,0], [0,1,0]])
        return "cylinder 0 0 0 %s %s %s" % (vec(ax), num(r), num(rnd.choice([20, 30, 40, 60])))
    n, x = rnd.choice([([0,0,1],[1,0,0]), ([0,-1,0],[1,0,0]), ([1,0,0],[0,1,0])])
    if rnd.random() < .15:
        # A turned part: steps of a shaft.
        ps, z = [(0.0, 0.0)], 0.0
        for _ in range(rnd.randint(2, 4)):
            r = float(rnd.choice([5, 8, 10, 12, 15, 20])); h = float(rnd.choice([4, 5, 10, 15]))
            if len(ps) > 1 and ps[-1][0] == r: r += 2
            ps += [(r, z), (r, z + h)]; z += h
        ps.append((0.0, z)); y = cross(n, x)
        return "revolve %s %s %s %s 0" % (profile([0,0,0], n, x, [lines(ps)]), vec([0,0,0]), vec(y), num(2 * math.pi))
    w, h = float(rnd.choice([20, 30, 40, 50, 60, 80, 100])), float(rnd.choice([20, 30, 40, 50, 60]))
    return "extrude %s %s 0" % (profile([0,0,0], n, x, [shape(0, 0, w, h)]), num(rnd.choice([5, 8, 10, 15, 20, 30, 40])))

def picks(brep):
    es, fs = [], []
    for l in call([T + "picks", brep]).split("\n"):
        w = l.split()
        if w and w[0] == "E": es.append(dict(p=[float(x) for x in w[1:4]], len=float(w[4]), kind=int(w[5]), turn=float(w[6])))
        if w and w[0] == "F": fs.append(dict(p=[float(x) for x in w[1:4]], n=[float(x) for x in w[4:7]], area=float(w[7]), kind=int(w[8]), room=float(w[9])))
    return es, fs

def near(ps): return "%d %s" % (len(ps), " ".join(vec(p) for p in ps))

def feature(steps, cur, es, fs):
    """Name, the new steps, and the index of the resulting solid."""
    i = len(steps); planes = [f for f in fs if f["kind"] == 0 and f["room"] > 1.0]
    barrel = [f for f in fs if f["kind"] == 1 and f["room"] > 1.0]
    if ROUND and barrel and rnd.random() < .3:
        f = rnd.choices(barrel, [p["area"] for p in barrel])[0]; n = f["n"]; d = max(1.0, grid(f["room"] * rnd.choice([.3, .5, .8, 1, 1.2]), 1.0))
        if rnd.random() < .3: n = unit(add(n, unit([rnd.choice([-1, 0, 1]), rnd.choice([-1, 0, 1]), .5]), .4))
        if rnd.random() < .6: return "cross-hole", ["cylinder %s %s %s %s" % (vec(add(f["p"], n, 50)), vec([-t for t in n]), num(d / 2), num(rnd.choice([52, 55, 200]))), "cut %d %d" % (cur, i)], i + 1
        return "stub", ["cylinder %s %s %s %s" % (vec(add(f["p"], n, -d)), vec(n), num(d / 2), num(d + rnd.choice([5, 10, 20]))), "fuse %d %d" % (cur, i)], i + 1
    curved = [e for e in es if e["kind"] > 1 and abs(e["turn"]) > 5 and e["len"] > .5]
    if ROUND and curved and rnd.random() < .4:
        op = rnd.choice(["fillet", "fillet", "chamfer"])
        return "rim-" + op, ["%s %d %s %s" % (op, cur, num(rnd.choice([.3, .5, .5, 1, 1, 2])), near([rnd.choice(curved)["p"]]))], i
    k = rnd.random()
    if k < .47 and planes:
        # Sketch on a face, its origin on the drawing grid.
        f = rnd.choices(planes, [p["area"] for p in planes])[0]; n = [0.0 if abs(x) < 1e-9 else x for x in f["n"]]
        ax = [j for j in range(3) if abs(n[j]) < 1e-9]
        o = f["p"]
        if len(ax) == 2: o = [grid(o[j], 1.0) if j in ax else o[j] for j in range(3)]; n = [float(round(x)) for x in n]
        x = unit(cross([0,0,1] if abs(n[2]) < .9 else [0,1,0], n)); x = [0.0 if abs(t) < 1e-12 else t for t in x]
        r = f["room"]; w = max(2.0, grid(r * rnd.choice([.5, .8, 1, 1, 1.5, 2, 3]), 1.0)); h = max(2.0, grid(w * rnd.choice([.5, .7, 1, 1, 1.5]), 1.0))
        if k < .16:
            return "boss", [ "extrude %s %s %s" % (profile(o, n, x, [shape(0, 0, w, h)]), num(rnd.choice([2, 3, 5, 10, 15, 20])), num(rnd.choice([0,0,0,0,0,3,5]))), "fuse %d %d" % (cur, i)], i + 1
        m = [-t for t in n]
        if k < .30:
            return "pocket", ["extrude %s %s %s" % (profile(o, m, x, [shape(0, 0, w, h)]), num(rnd.choice([1, 2, 3, 5, 10, 200])), "0"), "cut %d %d" % (cur, i)], i + 1
        d = float(rnd.choice([2, 3, 4, 5, 6, 8, 10])); depth = float(rnd.choice([5, 10, 200, 200]))
        if k < .38:
            return "hole", ["cylinder %s %s %s %s" % (vec(o), vec(m), num(d / 2), num(depth)), "cut %d %d" % (cur, i)], i + 1
        # Holes in a row, a field or a circle.
        y = cross(n, x); s = d * rnd.choice([1.5, 2, 2.5]); nx, ny = rnd.choice([(2, 1), (3, 1), (2, 2), (3, 2), (4, 3)])
        at = [add(add(o, x, (a - (nx-1)/2) * s), y, (b - (ny-1)/2) * s) for a in range(nx) for b in range(ny)]
        if rnd.random() < .3: q = rnd.choice([4, 6, 8]); at = [add(add(o, x, s * math.cos(2*math.pi*a/q)), y, s * math.sin(2*math.pi*a/q)) for a in range(q)]
        return "holes", ["cylinder %s %s %s %s" % (vec(p), vec(m), num(d / 2), num(depth)) for p in at] + ["cutMany %d %d %s" % (cur, len(at), " ".join(str(i + j) for j in range(len(at))))], i + len(at)
    sharp = [e for e in es if abs(e["turn"]) > 5 and e["len"] > .5]
    if k < .74 and sharp:
        n = rnd.choice([1, 1, 1, 2, 3, 4]); first = rnd.choice(sharp)
        if rnd.random() < .5: pick = [first] + rnd.sample(sharp, min(n - 1, len(sharp)))
        else:
            # Edges alike: as long, and turning as much.
            pick = [e for e in sharp if abs(e["len"] - first["len"]) < 1e-3 and abs(e["turn"] - first["turn"]) < .5][:max(n, rnd.choice([2, 4, 8]))]
        r = rnd.choice([.5, 1, 1, 2, 2, 3, 4, 5]); ps = [e["p"] for e in pick]; ps = [p for j, p in enumerate(ps) if p not in ps[:j]]
        op = "fillet" if k < .64 else "chamfer"
        return op, ["%s %d %s %s" % (op, cur, num(r), near(ps))], i
    if k < .82 and planes:
        fs2 = sorted(planes, key=lambda f: -f["area"])[:4]; pick = rnd.sample(fs2, min(len(fs2), rnd.choice([1, 1, 1, 2])))
        return "shell", ["shell %d %s %s" % (cur, num(rnd.choice([1, 1, 1.5, 2, 3])), near([f["p"] for f in pick]))], i
    if k < .86 and planes:
        f = rnd.choice(planes); return "mirror", ["mirror %d %s %s" % (cur, vec(f["p"]), vec(f["n"])), "fuse %d %d" % (cur, i)], i + 1
    if k < .93 and fs:
        f = rnd.choice([f for f in fs if f["kind"] in (0, 1)] or fs)
        return "move-face", ["offsetFaces %d %s %s" % (cur, num(rnd.choice([-2, -1, -.5, .5, 1, 2, 5])), near([f["p"]]))], i
    if k < .97 and len(planes) > 1:
        a = rnd.choice(planes); side = [f for f in planes if abs(dot(f["n"], a["n"])) < 1e-6]
        if side: return "draft", ["draft %d %s %s %s %s" % (cur, num(math.radians(rnd.choice([1, 2, 3, 5]))), vec(a["n"]), vec(a["p"]), near([rnd.choice(side)["p"]]))], i
    round_ = [f for f in fs if f["kind"] in (1, 4)]
    if round_: return "remove-face", ["removeFaces %d %s" % (cur, near([rnd.choice(round_)["p"]]))], i
    return feature(steps, cur, es, fs)

tally = collections.Counter(); by = collections.defaultdict(collections.Counter); tb = to = 0.0; ratio = []
for h in range(N):
    steps = [base()]; cur = 0
    o, _, _ = make(OCCT, steps); b, why, _ = make(BZK, steps)
    if not o: continue
    if not b or not b[2] or abs(b[1] - o[1]) > 1e-6 * abs(o[1]):
        print("%d.%d base: %s %s" % (SEED, h, why, steps[0])); by["base"]["bad"] += 1; continue
    by["base"]["same"] += 1
    for q in range(STEPS):
        es, fs = picks(o[0]); vol = o[1]
        name, new, res = feature(steps, cur, es, fs)
        o2, wo, mo = make(OCCT, steps + new); b2, wb, mb = make(BZK, steps + new)
        good = o2 is not None and o2[2] and o2[1] == o2[1] and 0 < o2[1] < 50 * vol
        # A face pushed out adds at most its way times the surface, and never takes away.
        if good and name == "move-face":
            d = float(new[0].split()[2]); grown = (o2[1] - vol) * math.copysign(1, d)
            good = -1e-9 * vol <= grown <= 2 * abs(d) * sum(f["area"] for f in fs)
        if good and abs(o2[1] - vol) < 1e-9 * vol and b2 is None: kind = "nothing"     # a step that does nothing: refusing it is fine
        elif good and b2 and b2[2] and abs(b2[1] - o2[1]) <= 1e-6 * abs(o2[1]): kind = "same"
        elif good and b2 is None: kind = "REFUSED"
        elif good and not b2[2]: kind = "INVALID"
        elif good and ROUND and abs(b2[1] - o2[1]) <= .02 * abs(o2[1] - vol): kind = "close"
        elif good: kind = "DIFFERS"
        elif b2 and b2[2]: kind = "only bzk"
        elif b2: kind = "BOTH BAD"
        else: kind = "neither"
        if OWN and b2 and not b2[2]: kind = "INVALID"
        by[name][kind] += 1
        if kind == "same": tb += mb; to += mo; ratio.append(mo / max(mb, 1e-3)); steps += new; cur = res; o = o2; b = b2; continue
        if kind in ("REFUSED", "INVALID", "DIFFERS", "BOTH BAD") or OWN and kind == "neither":
            f = "%s/%d.%d.%d-%s.in" % (DIR, SEED, h, q, name); p = steps + new
            open(f, "w").write("1 1e12 %d %d\n%s\n" % (len(p) - 1, len(p), "\n".join(p)))
            print("%d.%d.%d %s %s: %s | bzk %s occt %s | %s" % (SEED, h, q, name, kind, wb[:90], b2 and "%.9g" % b2[1], o2 and "%.9g" % o2[1], new[-1][:80]), flush=True)
        if OWN and b2 and b2[2] and 0 < b2[1] < 50 * vol: steps += new; cur = res; o = b2; continue
        o, _, _ = make(BZK if OWN else OCCT, steps)
kinds = ["same", "close", "nothing", "REFUSED", "INVALID", "DIFFERS", "BOTH BAD", "only bzk", "neither", "bad"]
print("%-12s" % "" + "".join("%10s" % k for k in kinds))
for name in sorted(by): print("%-12s" % name + "".join("%10d" % by[name][k] for k in kinds))
if ratio: print("time of steps both make: bzk %.0f ms, occt %.0f ms; geometric mean of the factor %.1f" % (tb, to, math.exp(sum(math.log(r) for r in ratio) / len(ratio))))
