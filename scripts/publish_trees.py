"""Publish the reviewer trees listed in reference-data/published_trees.tsv to mycoview.com.

For each tree: export it (scripts/export_tree_review.py --content-id, alignment inside the file), ask the website which
revision of that series is newest, and upload a new revision only if the content changed. Reviewers keep using the same
link (/explorer/tree/?id=<series>); it opens the newest revision, and their answers carry forward by tip.

Run by GitHub after every change on main (.github/workflows/publish-trees.yml), or by hand:

  python scripts/publish_trees.py --dry-run              # export and say what would be published, upload nothing
  python scripts/publish_trees.py                        # publish (needs the publish token, below)
  python scripts/publish_trees.py --only pluteus         # one tree

The website accepts uploads here only from the publish token: a Cloudflare Access service token whose Client ID is the
website's PUBLISHER_CLIENT_ID. It can add tree revisions and read which revision is newest, nothing else (it cannot
read answers, withdraw trees or touch jobs). Give it as environment variables MYCOVIEW_PUBLISH_CLIENT_ID and
MYCOVIEW_PUBLISH_CLIENT_SECRET (GitHub: repository secrets of the same names). MYCOVIEW_URL defaults to
https://mycoview.com.

To add a tree: add a row to reference-data/published_trees.tsv (series = its permanent name; data, folder and tree_dir
say where it is; current_names yes shows curated names; title optional). To stop publishing one, delete its row (the
website keeps what was published).
"""
from __future__ import annotations

import argparse
import base64
import csv
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mycoview_placement import __version__  # noqa: E402
from mycoview_placement.treepublish import upload_meta  # noqa: E402

LIST = ROOT / "reference-data" / "published_trees.tsv"


def read_list(path: Path = LIST) -> list[dict]:
    with path.open(newline="") as f:
        rows = [r for r in csv.DictReader(f, delimiter="\t") if r["series"] and not r["series"].startswith("#")]
    seen = set()
    for r in rows:
        if r["series"] in seen:
            raise SystemExit(f"{path.name}: series {r['series']} is listed twice")
        seen.add(r["series"])
    return rows


def export(row: dict, out_dir: Path) -> Path:
    out = out_dir / f"{row['series']}.json"
    cmd = [sys.executable, str(ROOT / "scripts" / "export_tree_review.py"), "--data", str(ROOT / row["data"]),
           "--genus", row["folder"], "--tree-dir", row.get("tree_dir") or "tree", "--series", row["series"],
           "--content-id", "--out", str(out)]
    if (row.get("current_names") or "").strip().lower() == "yes":
        cmd.append("--current-names")
    if (row.get("title") or "").strip():
        cmd += ["--title", row["title"].strip()]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(f"export failed:\n{r.stdout}{r.stderr}")
    return out


class Site:
    def __init__(self, base: str, cid: str, secret: str):
        self.base = base.rstrip("/") + "/api/explorer/publish"
        self.h = {"CF-Access-Client-Id": cid, "CF-Access-Client-Secret": secret,
                  "User-Agent": f"mycoview-tree-publisher/{__version__}"}

    def call(self, method: str, path: str, data: bytes | None = None, headers: dict | None = None):
        req = urllib.request.Request(self.base + path, data=data, method=method, headers={**self.h, **(headers or {})})
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.status, json.loads(r.read() or b"null")
        except urllib.error.HTTPError as e:
            body = e.read()
            try:
                return e.code, json.loads(body)
            except ValueError:
                return e.code, {"error": body[:300].decode(errors="replace")}

    def newest(self, series: str):
        st, b = self.call("GET", f"/trees/{series}")
        if st == 404:
            return None
        if st != 200:
            raise RuntimeError(f"could not ask the website about {series}: HTTP {st} {b}")
        return b.get("newest")

    def upload(self, data: bytes, meta: dict):
        hdr = {"content-type": "application/octet-stream",
               "X-Tree-Meta": base64.b64encode(json.dumps(meta).encode()).decode()}
        return self.call("PUT", "/trees", data, hdr)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dry-run", action="store_true", help="export and report; upload nothing")
    ap.add_argument("--only", action="append", help="publish only this series (repeatable)")
    ap.add_argument("--keep", type=Path, help="also keep the exported files in this folder")
    a = ap.parse_args(argv)

    rows = [r for r in read_list() if not a.only or r["series"] in a.only]
    if a.only and len(rows) != len(set(a.only)):
        raise SystemExit(f"not in {LIST.name}: {sorted(set(a.only) - {r['series'] for r in rows})}")
    site = None
    if not a.dry_run:
        cid, secret = os.environ.get("MYCOVIEW_PUBLISH_CLIENT_ID"), os.environ.get("MYCOVIEW_PUBLISH_CLIENT_SECRET")
        if not cid or not secret:
            raise SystemExit("MYCOVIEW_PUBLISH_CLIENT_ID and MYCOVIEW_PUBLISH_CLIENT_SECRET are not set; "
                             "use --dry-run to export without publishing")
        site = Site(os.environ.get("MYCOVIEW_URL", "https://mycoview.com"), cid, secret)

    problems = 0
    with tempfile.TemporaryDirectory() as tmp:
        out_dir = a.keep or Path(tmp)
        out_dir.mkdir(parents=True, exist_ok=True)
        for row in rows:
            s = row["series"]
            try:
                f = export(row, out_dir)
                data = f.read_bytes()
                bundle = json.loads(data)
                meta = upload_meta(bundle, hashlib.sha256(data).hexdigest())
                line = f"{s}: {bundle['id']} ({len(data) / 1048576:.1f} MB, {meta['tips']} tips, {meta['needs_review']} to review)"
                if site is None:
                    print(f"{line}: would publish if the website's newest {s} has different content")
                    continue
                newest = site.newest(s)
                # Same content: the same fingerprint, or the same content id (a revision uploaded by hand from the same
                # export, before the website stored fingerprints).
                if newest and (newest.get("content_sha256") == bundle["content_sha256"] or newest.get("id") == bundle["id"]):
                    print(f"{s}: unchanged (the website's newest is {newest['id']})")
                    continue
                st, b = site.upload(data, meta)
                if st == 201:
                    print(f"{line}: PUBLISHED" + (f", replacing {newest['id']} as the newest" if newest else ", first revision"))
                elif st == 409:
                    print(f"{s}: unchanged ({b.get('error')})")
                else:
                    problems += 1
                    print(f"{s}: NOT published: HTTP {st} {b.get('error')} {b.get('detail') or ''}")
            except Exception as e:      # one tree's problem must not stop the others
                problems += 1
                print(f"{s}: NOT published: {e}")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
