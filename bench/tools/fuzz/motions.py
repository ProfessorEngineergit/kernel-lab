# Usage: python3 motions.py <bzk-run> <program>...
# A solid does not change when it is made elsewhere: every program is run as it is, turned and moved, and
# larger and smaller, all its numbers worked out anew. Status, validity and volume have to agree. What does
# not is a fault of the kernel whichever of them is right; no other kernel is needed to tell.
# Prints one line for each program that differs, and a count.
import math, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); BENCH = os.path.join(HERE, "../..")
BZK = sys.argv[1]
env = dict(os.environ, BZK_APP="1", BZK_PRINT_VOL="1")

def turn(ax, t):
    l = math.sqrt(sum(a * a for a in ax)); x, y, z = (a / l for a in ax); c, s, d = math.cos(t), math.sin(t), 1 - math.cos(t)
    return [[c + x*x*d, x*y*d - z*s, x*z*d + y*s], [y*x*d + z*s, c + y*y*d, y*z*d - x*s], [z*x*d - y*s, z*y*d + x*s, c + z*z*d]]
ID = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
WAYS = {"as it is": (ID, [0, 0, 0], 1.0), "turned": (turn([.3, .5, .8], 1.1), [3.3, -7.7, 12.1], 1.0), "quarter": ([[0, 0, 1], [1, 0, 0], [0, 1, 0]], [10, 20, 30], 1.0),
        "far": (turn([-.7, .2, .4], 2.3), [410.3, -233.7, 150.9], 1.0), "small": (ID, [0, 0, 0], 0.1), "large": (ID, [0, 0, 0], 25.4)}

class Skip(Exception): pass

def moved(text, way):
    m, v, k = way
    head, *steps = text.strip().split("\n"); out = [head]
    for line in steps:
        t = line.split(); i = 0
        def word():
            nonlocal i; i += 1; return t[i - 1]
        num = lambda: float(word())
        vec = lambda p: [sum(m[a][b] * p[b] for b in range(3)) for a in range(3)]
        show = lambda p: " ".join("%.17g" % x for x in p)
        def direction(): return show(vec([num(), num(), num()]))
        def place(p=None): q = vec(p or [num(), num(), num()]); return show([k * q[a] + v[a] for a in range(3)])
        length = lambda: "%.17g" % (k * num())
        many = lambda f: (lambda n: " ".join([str(n)] + [f() for _ in range(n)]))(int(word()))
        def segment():
            s = word(); n = {"l": 4, "a": 6, "c": 3}.get(s)
            if s == "s": c = int(word()); return " ".join([s, str(c)] + [length() for _ in range(2 * c)])
            if n is None: raise Skip(s)
            return " ".join([s] + [length() for _ in range(n)])
        def profile():
            if word() != "P": raise Skip("profile")
            return " ".join(["P", place(), direction(), direction(), many(lambda: many(segment))])
        op = word()
        if op == "box":
            a = [num() for _ in range(3)]; b = [num() for _ in range(3)]; w, d, h = (k * (b[j] - a[j]) for j in range(3))
            r = "extrude P %s %s %s 1 4 l 0 0 %.17g 0 l %.17g 0 %.17g %.17g l %.17g %.17g 0 %.17g l 0 %.17g 0 0 %.17g 0" % (place(a), show(vec([0, 0, 1])), show(vec([1, 0, 0])), w, w, w, d, w, d, d, d, h)
        elif op == "cylinder": r = " ".join([op, place(), direction(), length(), length()])
        elif op == "extrude": r = " ".join([op, profile(), length()])
        elif op == "revolve":
            r = " ".join([op, profile(), place(), direction(), word()])
            if i < len(t): r += " " + length()  # the rise of a thread
        elif op in ("fuse", "cut", "intersect", "cutMany"): r = op
        elif op in ("fillet", "chamfer", "shell", "offsetFaces"): r = " ".join([op, word(), length(), many(place)])
        elif op == "removeFaces": r = " ".join([op, word(), many(place)])
        elif op == "draft": r = " ".join([op, word(), word(), direction(), place(), many(place)])
        elif op in ("mirror", "split"): r = " ".join([op, word(), place(), direction()])
        elif op == "translate": r = " ".join([op, word(), show([k * x for x in vec([num(), num(), num()])])])
        elif op == "rotate": r = " ".join([op, word(), place(), direction()])
        else: raise Skip(op)
        out.append(" ".join([r] + t[i:]))
    return "\n".join(out) + "\n"

def vol(w, k):
    v = float(w[0])
    if v != v: raise ValueError("no volume")
    return v / k ** 3

def along_edges(f, k):
    try: return float(subprocess.run([BENCH + "/tools/edgevol", f], capture_output=True, text=True, timeout=60).stdout.split()[0]) / k ** 3
    except (subprocess.TimeoutExpired, ValueError, IndexError): return None

def run(name, text, k, edges=False):
    f = "/dev/shm/mot%d-%s.brep" % (os.getpid(), re.sub(r"\W+", "-", name))
    try:
        p = subprocess.run([BZK, BENCH + "/../corpus", f], input=text, capture_output=True, text=True, timeout=60, env=env, cwd=BENCH)
        last = (p.stdout.strip().split("\n") or [""])[-1]
        if not last.startswith("ok"): return (last.replace("unsupported ", "")[:60] or "crash", None, None, None)
        q = subprocess.run([BENCH + "/tools/brepcheck", f], capture_output=True, text=True, timeout=60).stdout
        w = subprocess.run([BENCH + "/tools/tightvol", f], capture_output=True, text=True, timeout=60).stdout.split()
        own = re.findall(r"gmass volume Some\(\(([-+.\de]+)", p.stderr)
        return ("ok" if q.startswith("valid 1") else "INVALID", vol(w, k), along_edges(f, k) if edges else None, float(own[-1]) / k ** 3 if own else None)
    except subprocess.TimeoutExpired: return ("timeout", None, None, None)
    except (ValueError, IndexError) as e: return ("? %s" % e, None, None, None)
    finally:
        if os.path.exists(f): os.remove(f)

def one(path):
    go = lambda ways, edges=False: {w: run(os.path.basename(path) + w, moved(open(path).read(), WAYS[w]), WAYS[w][2], edges) for w in ways}
    try: rs = go(WAYS)
    except Skip as e: return path, None, str(e)
    vs = [r[1] for r in rs.values() if r[1] is not None]
    apart = lambda v: len(v) > 1 and max(v) - min(v) > 1e-6 * max(map(abs, v))
    # Integrated over the faces one of them can be off by more: the kernel's own closed form, else the
    # outermost two along their edges.
    es = []
    own = [r[3] for r in rs.values() if r[1] is not None]
    if apart(vs) and None not in own and not apart(own):
        es = [0.0, 0.0]
    elif apart(vs):
        by = sorted((w for w in rs if rs[w][1] is not None), key=lambda w: rs[w][1])
        es = [r[2] for r in go([by[0], by[-1]], True).values() if r[2] is not None]
    kind = "INVALID" if any(r[0] == "INVALID" for r in rs.values()) else "volume" if apart(vs) and (apart(es) or len(es) < 2) else "status" if len({r[0] == "ok" for r in rs.values()}) > 1 else "same"
    return path, kind, rs

count = {}
with ThreadPoolExecutor(int(os.environ.get("JOBS", "3"))) as ex:
    for path, kind, rs in ex.map(one, sys.argv[2:]):
        count[kind or "skipped"] = count.get(kind or "skipped", 0) + 1
        if kind in ("INVALID", "volume", "status"):
            print(kind, os.path.basename(path), " | ".join("%s: %s" % (w, "%.10g" % r[1] + ("" if r[0] == "ok" else " " + r[0]) if r[1] is not None else r[0]) for w, r in rs.items()), flush=True)
print(count)
