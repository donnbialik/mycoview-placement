"""Publishing reviewer trees without hand steps: permanent series names, content ids, the alignment inside the tree
file, and the publisher that uploads only what changed (scripts/publish_trees.py, src/mycoview_placement/treepublish.py)."""
import base64
import gzip
import hashlib
import json
import subprocess
import sys
import threading
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from mycoview_placement.treepublish import content_sha256, revision_id, upload_meta  # noqa: E402


def _export(out_dir, *extra, genus="megacollybia"):
    out = out_dir / f"{genus}.json"
    r = subprocess.run([sys.executable, str(ROOT / "scripts" / "export_tree_review.py"), "--genus", genus,
                        "--out", str(out), *extra], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return json.loads(out.read_text())


def test_content_id_is_stable_and_ignores_export_time(tmp_path):
    (tmp_path / "a").mkdir(); (tmp_path / "b").mkdir()
    b1 = _export(tmp_path / "a", "--content-id")
    b2 = _export(tmp_path / "b", "--content-id")
    assert b1["series"] == "megacollybia"
    assert b1["content_sha256"] == b2["content_sha256"] == content_sha256(b1)
    assert b1["id"] == b2["id"] == revision_id("megacollybia", b1["built"], b1["content_sha256"])
    assert b1["id"].startswith("megacollybia-2026-12-08-")
    # the export time, exporter version and id do not count; the tree's content does
    b3 = dict(b1, exported="1999-01-01T00:00:00Z", exporter="other", id="x-y-z")
    assert content_sha256(b3) == b1["content_sha256"]
    b4 = json.loads(json.dumps(b1)); b4["review"][next(iter(b4["review"]))]["concern"] += " (changed)"
    assert content_sha256(b4) != b1["content_sha256"]
    assert (tmp_path / "a" / f"{b1['id']}.alignment.fasta.gz").exists()


def test_alignment_travels_inside_the_tree_file(tmp_path):
    b = _export(tmp_path)
    a = b["alignment"]
    gz = base64.b64decode(a["data_gz_base64"])
    assert hashlib.sha256(gz).hexdigest() == a["sha256"]
    raw = (ROOT / "reference-data" / "megacollybia" / "tree" / "alignment.fasta").read_bytes()
    assert gzip.decompress(gz) == raw
    (tmp_path / "plain").mkdir()
    assert "data_gz_base64" not in _export(tmp_path / "plain", "--no-embed-alignment")["alignment"]


def test_series_default_and_override(tmp_path):
    assert _export(tmp_path, "--series", "megacollybia-test", "--content-id")["id"].startswith("megacollybia-test-2026-12-08-")


def test_upload_meta_summarises_without_the_server_parsing(tmp_path):
    b = _export(tmp_path, "--content-id")
    m = upload_meta(b, "ab" * 32)
    assert m["series"] == "megacollybia" and m["content_sha256"] == b["content_sha256"]
    assert m["tips"] == len(b["tips"]) and m["needs_review"] == len(b["review"])
    assert m["alignment"] == dict(embedded=True, sha256=b["alignment"]["sha256"], sequences=b["alignment"]["sequences"],
                                  columns=b["alignment"]["columns"])


def test_published_list_is_valid_and_every_tree_exports(tmp_path):
    import publish_trees as P
    rows = P.read_list()
    assert {r["series"] for r in rows} >= {"pluteus", "clitocybula", "megacollybia", "panaeolus", "camarophyllopsis-va01"}
    for r in rows:
        assert (ROOT / r["data"] / r["folder"] / (r["tree_dir"] or "tree") / "tree.treefile").exists(), r["series"]
    b = json.loads(P.export(next(r for r in rows if r["series"] == "camarophyllopsis-va01"), tmp_path).read_text())
    assert b["series"] == "camarophyllopsis-va01" and b["id"].startswith("camarophyllopsis-va01-2026-12-14-")
    assert b["title"].startswith("Camarophyllopsis genus check")


class _FakeSite(BaseHTTPRequestHandler):
    newest = {}          # series -> {id, content_sha256}
    uploads = []

    def log_message(self, *a):
        pass

    def _send(self, code, body):
        data = json.dumps(body).encode()
        self.send_response(code); self.send_header("content-type", "application/json"); self.end_headers()
        self.wfile.write(data)

    def _authorised(self):
        return self.headers.get("CF-Access-Client-Id") == "pub.access" and self.headers.get("CF-Access-Client-Secret") == "s3cret"

    def do_GET(self):
        if not self._authorised():
            return self._send(403, {"error": "no"})
        series = self.path.rsplit("/", 1)[1]
        if series not in self.newest:
            return self._send(404, {"error": "no such series"})
        return self._send(200, {"series": series, "newest": self.newest[series]})

    def do_PUT(self):
        if not self._authorised():
            return self._send(403, {"error": "no"})
        data = self.rfile.read(int(self.headers["content-length"]))
        meta = json.loads(base64.b64decode(self.headers["X-Tree-Meta"]))
        assert hashlib.sha256(data).hexdigest() == meta["sha256"]
        assert json.loads(data)["id"] == meta["id"]
        type(self).uploads.append(meta)
        type(self).newest[meta["series"]] = {"id": meta["id"], "content_sha256": meta["content_sha256"]}
        return self._send(201, {"added": True, "id": meta["id"]})


def test_publisher_uploads_only_what_changed(tmp_path, monkeypatch, capsys):
    import publish_trees as P
    srv = HTTPServer(("127.0.0.1", 0), _FakeSite)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        monkeypatch.setenv("MYCOVIEW_URL", f"http://127.0.0.1:{srv.server_port}")
        monkeypatch.setenv("MYCOVIEW_PUBLISH_CLIENT_ID", "pub.access")
        monkeypatch.setenv("MYCOVIEW_PUBLISH_CLIENT_SECRET", "s3cret")
        _FakeSite.newest, _FakeSite.uploads = {"clitocybula": {"id": "clitocybula-old", "content_sha256": "0" * 64}}, []
        assert P.main(["--only", "clitocybula", "--only", "megacollybia"]) == 0
        out = capsys.readouterr().out
        assert "replacing clitocybula-old" in out and "first revision" in out
        assert {m["series"] for m in _FakeSite.uploads} == {"clitocybula", "megacollybia"}
        # second run: nothing changed, nothing uploaded
        assert P.main(["--only", "clitocybula", "--only", "megacollybia"]) == 0
        assert len(_FakeSite.uploads) == 2 and capsys.readouterr().out.count("unchanged") == 2
        # a wrong token is reported, and the run fails so GitHub shows it
        monkeypatch.setenv("MYCOVIEW_PUBLISH_CLIENT_SECRET", "wrong")
        assert P.main(["--only", "megacollybia"]) == 1
        assert "NOT published" in capsys.readouterr().out
    finally:
        srv.shutdown()


def test_publisher_needs_the_token_unless_dry_run(monkeypatch):
    import publish_trees as P
    monkeypatch.delenv("MYCOVIEW_PUBLISH_CLIENT_ID", raising=False)
    import pytest
    with pytest.raises(SystemExit):
        P.main(["--only", "megacollybia"])
    assert P.main(["--only", "megacollybia", "--dry-run"]) == 0


def test_upload_meta_flags_tip_records():
    from mycoview_placement.treepublish import upload_meta
    b = dict(contract="mv-tree-review/1", id="x-2026-12-01", genus="X", title="t", tree_sha256="a" * 64, tips=[["a"]] * 3,
             review={}, series="x", content_sha256="b" * 64)
    assert "tip_records" not in upload_meta(b, "c" * 64)
    assert upload_meta({**b, "tip_records": {"a": [["ITS", "a", "https://x"]]}}, "c" * 64)["tip_records"] is True
