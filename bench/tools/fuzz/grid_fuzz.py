# Usage: python3 grid_fuzz.py <bzk-run> <chains> <seed>
# Part histories as people model them: boxes, polygon prisms, slots and cylinders with whole and half
# dimensions on a grid, fused, cut and intersected one after another, so vertices, edges and faces
# of the operands coincide all the time. Every step runs in both kernels from the same program.
# Checked: BRepCheck, the volume against the exact point set (sampled, for gross errors), the balance
# of volumes (cut + intersect = first solid, fuse + intersect = both), and against OCCT. A volume
# other than OCCT's counts as DIFFERS where the balance cannot decide, as "occt off" where it holds.
import math, os, random, subprocess, sys
import numpy as np
D = os.environ.get("FUZZ_DIR", "/tmp/bzk-fuzz"); os.makedirs(D, exist_ok=True)
BZK, N, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
here = os.path.dirname(os.path.abspath(__file__)) + "/../../"
OCCT, TV, BC = here + "occt-native/runner", here + "tools/tightvol", here + "tools/brepcheck"
rnd = random.Random(seed); T = "/dev/shm/gf%d" % seed
AX = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
num = lambda x: "%.17g" % x
pts = np.random.default_rng(7).random((200000, 3)) * 14 - 3
def cell(lo, hi): return rnd.randint(lo * 2, hi * 2) / 2 if rnd.random() < 0.25 else float(rnd.randint(lo, hi))
def prim():
    """The program line and the exact point set."""
    k = rnd.choice(["box", "box", "poly", "poly", "slot", "cyl", "cyl"])
    if k == "box":
        a = [cell(0, 5) for _ in range(3)]; b = [a[i] + max(0.5, cell(1, 5)) for i in range(3)]
        return "box %s %s" % (" ".join(map(num, a)), " ".join(map(num, b))), lambda p: np.all((p > a) & (p < b), axis=1)
    i = rnd.randrange(3); n = AX[i]; x = AX[(i + 1) % 3]; y = AX[(i + 2) % 3]
    z0 = cell(0, 4); h = max(0.5, cell(1, 6))
    if k == "cyl":
        c = [cell(1, 7), cell(1, 7)]; r = rnd.choice([0.5, 1, 1, 1.5, 2, 2, 3])
        b = [0.0] * 3; b[i] = z0; b[(i + 1) % 3] = c[0]; b[(i + 2) % 3] = c[1]
        return "cylinder %s %s %s %s" % (" ".join(map(num, b)), " ".join(map(num, n)), num(r), num(h)), lambda p: (p[:, i] > z0) & (p[:, i] < z0 + h) & ((p[:, (i + 1) % 3] - c[0]) ** 2 + (p[:, (i + 2) % 3] - c[1]) ** 2 < r * r)
    o = [0.0] * 3; o[i] = z0
    if k == "slot":
        r = rnd.choice([0.5, 1, 1, 1.5, 2]); l = max(1.0, cell(1, 4)); cx, cy = cell(1, 5), cell(1, 6)
        seg = "4 l %s a %s l %s a %s" % tuple(" ".join(map(num, q)) for q in ((cx, cy - r, cx + l, cy - r), (cx + l, cy - r, cx + l + r, cy, cx + l, cy + r), (cx + l, cy + r, cx, cy + r), (cx, cy + r, cx - r, cy, cx, cy - r)))
        ins = lambda u, v: (np.hypot(u - np.clip(u, cx, cx + l), v - cy) < r)
    else:
        while True:
            m = rnd.choice([3, 3, 4, 5]); q = [(cell(0, 8), cell(0, 8)) for _ in range(m)]
            c = (sum(a for a, _ in q) / m, sum(b for _, b in q) / m)
            q.sort(key=lambda a: math.atan2(a[1] - c[1], a[0] - c[0]))
            ar = sum(q[j][0] * q[(j + 1) % m][1] - q[(j + 1) % m][0] * q[j][1] for j in range(m)) / 2
            cr = [(q[(j + 1) % m][0] - q[j][0]) * (q[(j + 2) % m][1] - q[(j + 1) % m][1]) - (q[(j + 1) % m][1] - q[j][1]) * (q[(j + 2) % m][0] - q[(j + 1) % m][0]) for j in range(m)]
            ang = [math.atan2(a[1] - c[1], a[0] - c[0]) for a in q]
            if len(set(q)) == m and ar > 2 and all(abs(z) > 0.2 for z in cr) and all(ang[j + 1] - ang[j] > 0.05 for j in range(m - 1)): break
        seg = "%d " % m + " ".join("l %s %s %s %s" % (*map(num, q[j]), *map(num, q[(j + 1) % m])) for j in range(m))
        def ins(u, v):
            r = np.zeros(len(u), bool)
            for j in range(m):
                (x0, y0), (x1, y1) = q[j], q[(j + 1) % m]
                if y0 != y1: r ^= ((y0 > v) != (y1 > v)) & (u < (x1 - x0) * (v - y0) / (y1 - y0) + x0)
            return r
    return "extrude P %s %s %s 1 %s %s 0" % (" ".join(map(num, o)), " ".join(map(num, n)), " ".join(map(num, x)), seg, num(h)), lambda p: (p[:, i] > z0) & (p[:, i] < z0 + h) & ins(p[:, (i + 1) % 3], p[:, (i + 2) % 3])
def out(cmd, **kw): return subprocess.run(cmd, capture_output=True, text=True, timeout=120, **kw).stdout.strip()
def run(exe, lines, tag):
    f = "%s_%s" % (T, tag)
    if os.path.exists(f): os.remove(f)
    try: r = out([exe, D, f] + (["/dev/null"] if exe == OCCT else []), input="1 1e12 %d %d\n%s\n" % (len(lines) - 1, len(lines), "\n".join(lines)))
    except subprocess.TimeoutExpired: return "timeout", None, None
    if not r.startswith("ok"): return r.replace("\n", " ")[:110], None, None
    try: v = float(out([TV, f]).split()[0])
    except Exception: v = 0.0
    if v != v: v = 0.0  # nothing left
    return "ok", v, v == 0.0 or out([BC, f]).startswith("valid 1")
stats = {}; msgs = {}
for it in range(N):
    l, cur = prim(); lines = [l]; val = cur(pts); last = 0; vcur = run(BZK, lines, "b")[1]
    for step in range(rnd.randint(2, 6)):
        l, s = prim(); op = rnd.choice(["fuse", "fuse", "cut", "cut", "cut", "intersect"]); sv = s(pts)
        nv = {"fuse": val | sv, "cut": val & ~sv, "intersect": val & sv}[op]
        if nv.sum() < 300 or not (val & sv).any(): continue
        lines += [l, "%s %d %d" % (op, last, len(lines))]
        # Indices: every line makes one shape.
        lines[-1] = "%s %d %d" % (op, last, len(lines) - 2)
        b, vb, okb = run(BZK, lines, "b"); o, vo, oko = run(OCCT, lines, "o")
        truth = nv.sum() / len(pts) * 14 ** 3; sig = 14 ** 3 * math.sqrt(max(nv.mean() * (1 - nv.mean()), 1e-9) / len(pts))
        wrong = lambda v: abs(v - truth) > 6 * sig
        good = o == "ok" and oko and not wrong(vo)
        if b != "ok": res = "refused"; msgs[b] = msgs.get(b, 0) + 1
        elif not okb: res = "INVALID"
        elif wrong(vb): res = "WRONG"
        else:
            c, vc, okc = run(BZK, lines[:-1] + ["%s %d %d" % ("cut" if op == "intersect" else "intersect", last, len(lines) - 2)], "c")
            vs = run(BZK, [l], "s")[1]; near = lambda a, z: abs(a - z) <= 1e-7 * max(z, 1)
            if c != "ok" or not okc: held = None
            else: held = near(vb + vc, vcur + (vs if op == "fuse" else 0))
            if held is None: msgs["(other part) " + c] = msgs.get("(other part) " + c, 0) + 1
            if held is False: res = "UNBALANCED"
            elif good and not near(vb, vo): res = "DIFFERS" if held is None else "ok, occt off"
            else: res = "ok"
        k = (op, res, "occt ok" if good else "occt bad"); stats[k] = stats.get(k, 0) + 1
        if not res.startswith("ok"):
            name = "%s/g%d-%d-%d" % (D, seed, it, step)
            open(name + ".in", "w").write("1 1e12 %d %d\n%s\n" % (len(lines) - 1, len(lines), "\n".join(lines)))
            print(os.path.basename(name), op, res, b if b != "ok" else "", "bzk", vb, "occt", o, vo, oko, "sampled %.2f+-%.2f" % (truth, sig), flush=True)
            break
        val = nv; last = len(lines) - 1; vcur = vb
for k, v in sorted(stats.items(), key=lambda x: -x[1]): print(v, *k)
for k, v in sorted(msgs.items(), key=lambda x: -x[1]): print("  refused", v, k)
