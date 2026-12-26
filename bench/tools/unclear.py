#!/usr/bin/env python3
"""Models whose volume is no clear number: OCCT's own import, integrated over its faces (tightvol) and from its edges
(edgevol), gives two volumes. Where edges do not lie on their faces the two differ, and with them every reference that
is derived from the volume. Our results play no part in this. From bench/:

    python3 -I tools/unclear.py corpus dev2 dev3 dev4 holdout   ->  results/unclear.json: model -> relative difference
"""
import json, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

SAID = "results/unclear.json"

def number(cmd):
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, timeout=100).stdout.strip()
    except subprocess.TimeoutExpired:
        return None
    m = re.match(r"-?\d+\.?\d*(e[-+]?\d+)?", out.split("\n")[-1].strip()) if out else None
    return float(m.group()) if m else None

def one(job):
    k, model = job
    f = f"/dev/shm/unclear{os.getpid()}-{k}.brep"
    try:
        subprocess.run(["occt-native/runner", "../corpus", f], input=f"1 1e12 0 1\nimport {model}\n", capture_output=True, text=True, timeout=100)
        a, b = number(["tools/tightvol", f]), number(["tools/edgevol", f])
    except subprocess.TimeoutExpired:
        a = b = None
    if os.path.exists(f):
        os.remove(f)
    return model, abs(a - b) / abs(a) if a and b else None

models = []
for s in sys.argv[1:]:
    text = json.dumps(json.load(open(f"cases/{s}.json")))
    models += sorted(set(re.findall(r'"([\w./-]+\.(?:step|stp))"', text)))
old = json.load(open(SAID)) if os.path.exists(SAID) else {}
with ThreadPoolExecutor(int(os.environ.get("JOBS", "3"))) as pool:
    for model, d in pool.map(one, enumerate(m for m in models if m not in old)):
        old[model] = d
        json.dump(dict(sorted(old.items())), open(SAID, "w"), indent=0)
clear = [d for d in old.values() if d is not None]
print(len(old), "models,", len(old) - len(clear), "without an answer,", sum(d > 1e-6 for d in clear), "differ by more than 1e-6")
