#!/usr/bin/env python3
"""Fetch the public part of the benchmark corpus.

Writes corpus/nist/*.stp and corpus/abc/*.step (both git-ignored) and checks them against
corpus/manifest.json, which is committed: source, licence and sha256 of every file. With
--write-manifest the manifest is (re)written from what was fetched.

Sources
- NIST MBE PMI CAD test models, "AP203 geometry only" STEP files (11 parts).
  https://www.nist.gov/ctl/smart-connected-systems-division/smart-connected-manufacturing-systems-group/mbe-pmi-0
  Licence: "The test cases, CAD models, and STEP files can be used without any restrictions"
  (NIST disclaimer on that page; US government work).
- ABC dataset (Koch et al., CVPR 2019), chunk 0000 of the STEP files, a deterministic sample.
  https://deep-geometry.github.io/abc-dataset/
  Licence: copyright of the CAD models is owned by their creators; see Onshape Terms of Use
  1.g.ii (public Onshape documents). Not redistributed here: the script fetches them.

Sample rule for ABC (fixed, independent of any kernel's behaviour): files in the chunk sorted by
name; keep those with exactly one MANIFOLD_SOLID_BREP, no other *_BREP / shell-based model
entities, and size between 5 kB and 1.5 MB; take every 25th of those, up to --abc-count.

Holdout (--holdout): the same rule with offset 12 (every 25th starting at the 13th eligible file),
so no model is in both sets. Written to corpus/holdout/ and corpus/holdout-manifest.json, ids
"holdout/<id>". Kernel development never looks at these models; they are only run for the report.
Second development set (--dev2): the same rule with offset 5, in neither of the other two. Written to
corpus/dev2/ and corpus/dev2-manifest.json, ids "dev2/<id>". Free to look at and to debug.
Third development set (--dev3): the same rule with offset 18, in none of the others; likewise.
Fourth development set (--dev4): the same rule with offset 9, in none of the others; likewise.

Requires: curl, 7z (p7zip-full).
"""
import argparse
import hashlib
import io
import json
import os
import re
import subprocess
import sys
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "_cache")
MANIFEST = os.path.join(HERE, "manifest.json")
HOLDOUT_MANIFEST = os.path.join(HERE, "holdout-manifest.json")
DEV2_MANIFEST = os.path.join(HERE, "dev2-manifest.json")
DEV3_MANIFEST = os.path.join(HERE, "dev3-manifest.json")
DEV4_MANIFEST = os.path.join(HERE, "dev4-manifest.json")

NIST_URL = "https://www.nist.gov/document/nist-pmi-step-files"
NIST_PAGE = ("https://www.nist.gov/ctl/smart-connected-systems-division/"
             "smart-connected-manufacturing-systems-group/mbe-pmi-0")
NIST_LICENCE = ("NIST: 'can be used without any restrictions' (US government work), see " + NIST_PAGE)

ABC_URL = "https://archive.nyu.edu/rest/bitstreams/88598/retrieve"
ABC_MD5 = "695388be7a278c7798c8c8ae239772ac"
ABC_LICENCE = ("ABC dataset (Koch et al. 2019): copyright of the models is owned by their creators, "
               "Onshape Terms of Use 1.g.ii; https://deep-geometry.github.io/abc-dataset/")


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def download(url: str, path: str) -> None:
    if os.path.exists(path):
        return
    os.makedirs(os.path.dirname(path), exist_ok=True)
    print(f"downloading {url}", file=sys.stderr)
    subprocess.run(["curl", "-s", "-L", "--fail", "-o", path + ".part", url], check=True)
    os.rename(path + ".part", path)


def md5_file(path: str) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def fetch_nist(entries: list) -> None:
    zpath = os.path.join(CACHE, "NIST-PMI-STEP-Files.zip")
    download(NIST_URL, zpath)
    out = os.path.join(HERE, "nist")
    os.makedirs(out, exist_ok=True)
    with zipfile.ZipFile(zpath) as z:
        for name in sorted(z.namelist()):
            if "/AP203 geometry only/" in name and name.endswith(".stp"):
                data = z.read(name)
                base = os.path.basename(name)
                with open(os.path.join(out, base), "wb") as f:
                    f.write(data)
                entries.append({
                    "id": "nist/" + base[:-4],
                    "file": "nist/" + base,
                    "source": NIST_URL + " :: " + name,
                    "licence": NIST_LICENCE,
                    "bytes": len(data),
                    "sha256": sha256(data),
                })


SOLID_RE = re.compile(rb"MANIFOLD_SOLID_BREP")
OTHER_RE = re.compile(rb"BREP_WITH_VOIDS|FACETED_BREP|SHELL_BASED_SURFACE_MODEL")


def fetch_abc(entries: list, count: int, offset: int = 0, prefix: str = "abc") -> None:
    apath = os.path.join(CACHE, "abc_0000_step_v00.7z")
    download(ABC_URL, apath)
    if md5_file(apath) != ABC_MD5:
        sys.exit("ABC chunk md5 mismatch; delete corpus/_cache/abc_0000_step_v00.7z and retry")
    listing = subprocess.run(["7z", "l", "-slt", apath], check=True, capture_output=True,
                             text=True).stdout
    files = []
    cur = {}
    for line in listing.splitlines():
        if line.startswith("Path = "):
            cur = {"path": line[7:]}
        elif line.startswith("Size = ") and cur:
            cur["size"] = int(line[7:])
            files.append(cur)
            cur = {}
    files = sorted((f for f in files if f["path"].endswith(".step")), key=lambda f: f["path"])
    by_size = [f for f in files if 5_000 <= f["size"] <= 1_500_000]
    extract_dir = os.path.join(CACHE, "abc_extract")
    os.makedirs(extract_dir, exist_ok=True)
    names = [f["path"] for f in by_size]
    missing = [n for n in names if not os.path.exists(os.path.join(extract_dir, n))]
    if missing:
        listfile = os.path.join(CACHE, "abc_list.txt")
        with open(listfile, "w") as f:
            f.write("\n".join(missing))
        print(f"extracting {len(missing)} files", file=sys.stderr)
        subprocess.run(["7z", "x", "-y", "-o" + extract_dir, apath, "@" + listfile], check=True,
                       capture_output=True)
    eligible = []
    for n in names:
        data = open(os.path.join(extract_dir, n), "rb").read()
        if len(SOLID_RE.findall(data)) == 1 and not OTHER_RE.search(data):
            eligible.append((n, data))
    out = os.path.join(HERE, prefix)
    os.makedirs(out, exist_ok=True)
    picked = eligible[offset::25][:count]
    print(f"abc: {len(files)} step files, {len(by_size)} by size, {len(eligible)} single-solid, "
          f"{len(picked)} picked", file=sys.stderr)
    for n, data in picked:
        model_id = os.path.basename(os.path.dirname(n)) or os.path.basename(n).split("_")[0]
        base = model_id + ".step"
        with open(os.path.join(out, base), "wb") as f:
            f.write(data)
        entries.append({
            "id": prefix + "/" + model_id,
            "file": prefix + "/" + base,
            "source": ABC_URL + " (abc_0000_step_v00.7z) :: " + n,
            "licence": ABC_LICENCE,
            "bytes": len(data),
            "sha256": sha256(data),
        })


def present(manifest: str, no_abc: bool) -> bool:
    """Whether every file of the manifest is there already, with its sha256: then nothing is fetched."""
    for m in json.load(open(manifest))["models"]:
        if no_abc and not m["id"].startswith("nist/"):
            continue
        path = os.path.join(HERE, m["file"])
        if not os.path.exists(path) or sha256(open(path, "rb").read()) != m["sha256"]:
            return False
    return True


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--abc-count", type=int, default=100)
    ap.add_argument("--no-abc", action="store_true")
    ap.add_argument("--write-manifest", action="store_true")
    ap.add_argument("--holdout", action="store_true", help="fetch the held-out ABC set instead")
    ap.add_argument("--dev2", action="store_true", help="fetch the second development ABC set instead")
    ap.add_argument("--dev3", action="store_true", help="fetch the third development ABC set instead")
    ap.add_argument("--dev4", action="store_true", help="fetch the fourth development ABC set instead")
    args = ap.parse_args()
    entries: list = []
    manifest = (HOLDOUT_MANIFEST if args.holdout else DEV2_MANIFEST if args.dev2 else DEV3_MANIFEST if args.dev3
                else DEV4_MANIFEST if args.dev4 else MANIFEST)
    if not args.write_manifest and present(manifest, args.no_abc):
        print("corpus is there and matches manifest", file=sys.stderr)
        return
    if args.holdout:
        manifest = HOLDOUT_MANIFEST
        fetch_abc(entries, args.abc_count, offset=12, prefix="holdout")
    elif args.dev2:
        manifest = DEV2_MANIFEST
        fetch_abc(entries, args.abc_count, offset=5, prefix="dev2")
    elif args.dev3:
        manifest = DEV3_MANIFEST
        fetch_abc(entries, args.abc_count, offset=18, prefix="dev3")
    elif args.dev4:
        manifest = DEV4_MANIFEST
        fetch_abc(entries, args.abc_count, offset=9, prefix="dev4")
    else:
        fetch_nist(entries)
        if not args.no_abc:
            fetch_abc(entries, args.abc_count)
    if args.write_manifest:
        with open(manifest, "w") as f:
            json.dump({"note": "Written by corpus/fetch.py --write-manifest. Files are fetched, "
                               "not committed.", "models": entries}, f, indent=1)
        print(f"wrote {manifest}: {len(entries)} models", file=sys.stderr)
        return
    want = {m["id"]: m for m in json.load(open(manifest))["models"]}
    bad = [e["id"] for e in entries if e["id"] in want and want[e["id"]]["sha256"] != e["sha256"]]
    got = {e["id"] for e in entries}
    lost = [i for i in want if i not in got]
    if bad or lost:
        sys.exit(f"corpus differs from manifest: changed {bad}, missing {lost}")
    print(f"corpus matches manifest: {len(entries)} models", file=sys.stderr)


if __name__ == "__main__":
    main()
