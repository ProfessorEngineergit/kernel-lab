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

Second source (--mirror, and by itself when the NYU archive does not answer): step_abc.zip of the CADFS
dataset, ABC's STEP files packed again, at a fixed revision. It holds only a part of the chunk (244 of
the 500 models of the five sets), so the sample cannot be drawn from it: the models the manifest names are read
one by one out of the archive (range requests, not its 10 GB) and must have the manifest's sha256. What it
lacks is reported as missing, never replaced, and the exit code is 1. The cases whose models are all there are listed
in corpus/_cache/<set>-cases.txt, for `node src/run.ts --ids`: without it cases of missing models count as failed.
  https://huggingface.co/datasets/VladPyatov/CADFS (CC BY 4.0; the models' own copyright as above)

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
import time
import urllib.request
import zipfile
import zlib
from concurrent.futures import ThreadPoolExecutor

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
MIRROR_URL = ("https://huggingface.co/datasets/VladPyatov/CADFS/resolve/"
              "dd76a9b891a6921815fd13c0452afb2d61e5f833/cadfs/raw/step_abc.zip")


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


class RemoteFile(io.RawIOBase):
    """A file on a web server, read in ranges."""

    def __init__(self, url: str, size: int = 0) -> None:
        self.url, self.pos = url, 0
        self.size = size or int(self._get(0, 0).headers["Content-Range"].split("/")[1])

    def _get(self, first: int, last: int):
        req = urllib.request.Request(self.url, headers={"User-Agent": "corpus-fetch",
                                                        "Range": f"bytes={first}-{last}"})
        res = urllib.request.urlopen(req, timeout=60)
        if res.status != 206:
            raise OSError(f"no range requests: {self.url}")
        return res

    def readable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return True

    def tell(self) -> int:
        return self.pos

    def seek(self, offset: int, whence: int = 0) -> int:
        self.pos = offset + (0, self.pos, self.size)[whence]
        return self.pos

    def readinto(self, buf) -> int:
        end = min(self.size, self.pos + len(buf))
        if end <= self.pos:
            return 0
        for attempt in range(4):
            try:
                data = self._get(self.pos, end - 1).read()
                break
            except OSError:
                if attempt == 3:
                    raise
                time.sleep(2 << attempt)
        buf[:len(data)] = data
        self.pos += len(data)
        return len(data)


def fetch_mirror(entries: list, manifest: str, prefix: str) -> None:
    """The manifest's ABC models from the second source, only those with the manifest's sha256."""
    want = [m for m in json.load(open(manifest))["models"] if m["id"].startswith(prefix + "/")]
    remote = RemoteFile(MIRROR_URL)
    with zipfile.ZipFile(io.BufferedReader(remote, 1 << 20)) as z:
        infos = {os.path.basename(i.filename): i for i in z.infolist()}
    out = os.path.join(HERE, prefix)
    os.makedirs(out, exist_ok=True)

    def one(m: dict):
        info = infos.get(os.path.basename(m["file"]))
        if info is None:
            return None
        # Its own reader: zipfile's are not made for threads.
        f = io.BufferedReader(RemoteFile(MIRROR_URL, remote.size), info.compress_size + 1024)
        with f:
            f.seek(info.header_offset)
            head = f.read(30)
            f.seek(int.from_bytes(head[26:28], "little") + int.from_bytes(head[28:30], "little"), 1)
            data = f.read(info.compress_size)
        if info.compress_type == zipfile.ZIP_DEFLATED:
            data = zlib.decompress(data, -15)
        if sha256(data) != m["sha256"]:
            return None
        with open(os.path.join(out, os.path.basename(m["file"])), "wb") as g:
            g.write(data)
        return m

    with ThreadPoolExecutor(8) as pool:
        got = [m for m in pool.map(one, want) if m]
    entries.extend(got)
    print(f"{prefix}: {len(got)} of {len(want)} models from the second source, sha256 as in the manifest",
          file=sys.stderr)


def list_cases(set_name: str) -> None:
    """Ids of the generated cases whose models are here, for `node src/run.ts --ids`."""
    path = os.path.join(HERE, "..", "bench", "cases", set_name + ".json")
    if not os.path.exists(path):
        return
    cases = json.load(open(path))
    ids = [c["id"] for c in cases
           if all(os.path.exists(os.path.join(HERE, f)) for f in re.findall(r'"file": "([^"]+)"', json.dumps(c)))]
    out = os.path.join(CACHE, set_name + "-cases.txt")
    os.makedirs(CACHE, exist_ok=True)
    with open(out, "w") as f:
        f.write("\n".join(ids) + "\n")
    print(f"{len(ids)} of {len(cases)} cases can run: {out}", file=sys.stderr)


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
    ap.add_argument("--mirror", action="store_true", help="read the ABC models from the second source")
    args = ap.parse_args()
    if args.mirror and args.write_manifest:
        ap.error("the second source is checked against the manifest, it cannot write one")
    entries: list = []
    manifest, prefix, offset = MANIFEST, "abc", 0
    if args.holdout:
        manifest, prefix, offset = HOLDOUT_MANIFEST, "holdout", 12
    elif args.dev2:
        manifest, prefix, offset = DEV2_MANIFEST, "dev2", 5
    elif args.dev3:
        manifest, prefix, offset = DEV3_MANIFEST, "dev3", 18
    elif args.dev4:
        manifest, prefix, offset = DEV4_MANIFEST, "dev4", 9
    if not args.write_manifest and present(manifest, args.no_abc):
        print("corpus is there and matches manifest", file=sys.stderr)
        return
    if prefix == "abc":
        fetch_nist(entries)
    if prefix != "abc" or not args.no_abc:
        mirror = args.mirror
        if not mirror:
            try:
                download(ABC_URL, os.path.join(CACHE, "abc_0000_step_v00.7z"))
            except subprocess.CalledProcessError as e:
                if args.write_manifest:
                    raise
                print(f"{ABC_URL} does not answer (curl {e.returncode}): second source", file=sys.stderr)
                mirror = True
        if mirror:
            fetch_mirror(entries, manifest, prefix)
        else:
            fetch_abc(entries, args.abc_count, offset=offset, prefix=prefix)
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
    list_cases("corpus" if prefix == "abc" else prefix)
    if bad or lost:
        if prefix == "holdout":
            lost = [f"{len(lost)} models"]
        sys.exit(f"corpus differs from manifest: changed {bad}, missing {lost}")
    print(f"corpus matches manifest: {len(entries)} models", file=sys.stderr)


if __name__ == "__main__":
    main()
