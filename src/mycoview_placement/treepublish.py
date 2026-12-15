"""Publishing reviewer trees to mycoview.com without hand steps (scripts/publish_trees.py, .github/workflows/publish-trees.yml).

A tree on the website belongs to a SERIES: one permanent name per tree ("pluteus", "camarophyllopsis-va01"). Each
publish adds a new REVISION to the series; the link /explorer/tree/?id=<series> always opens the newest one, and
reviewers' answers follow the tips from one revision to the next.

A revision's id is "<series>-<build date>-<first 8 hex of its content fingerprint>". The content fingerprint is the
SHA-256 of the tree file with the parts that change on every export but say nothing about the tree left out (the
export time, the exporter's version, the id itself and the alignment file's name). So exporting the same data twice
gives the same id, and the publisher can tell "nothing changed" from "new revision" without asking anyone.
"""
from __future__ import annotations

import copy
import hashlib
import json

# Left out of the content fingerprint: they change on every export, or follow from the id.
VOLATILE = ("id", "exported", "exporter", "content_sha256")
ID_RE = r"^[a-z0-9][a-z0-9-]{2,63}$"


def content_sha256(bundle: dict) -> str:
    b = copy.deepcopy(bundle)
    for k in VOLATILE:
        b.pop(k, None)
    if isinstance(b.get("alignment"), dict):
        b["alignment"].pop("file", None)
    text = json.dumps(b, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(text.encode()).hexdigest()


def revision_id(series: str, built: str, content: str) -> str:
    return f"{series}-{built[:10]}-{content[:8]}"


def upload_meta(bundle: dict, file_sha256: str) -> dict:
    """The summary the website stores with the tree (the same fields the set-up page sends, plus the series and the
    content fingerprint). The website parses the tree file only when tip_records is set (multi-locus trees, which are
    small), to read each specimen's other records; otherwise never (Workers have little CPU per request)."""
    meta = dict(contract=bundle["contract"], id=bundle["id"], genus=bundle["genus"], title=bundle["title"],
                sha256=file_sha256, tree_sha256=bundle["tree_sha256"], tips=len(bundle["tips"]),
                needs_review=len(bundle["review"]), built=bundle.get("built"), exporter=bundle.get("exporter"),
                source=bundle.get("source"), counts=bundle.get("counts"), series=bundle.get("series"),
                content_sha256=bundle.get("content_sha256"))
    if bundle.get("tip_records"):
        meta["tip_records"] = True     # the site reads the specimen's other records from the file, as aliases
    a = bundle.get("alignment")
    if isinstance(a, dict) and a.get("data_gz_base64"):
        meta["alignment"] = dict(embedded=True, sha256=a["sha256"], sequences=a["sequences"], columns=a["columns"])
    return meta
