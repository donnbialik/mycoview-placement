"""The job runner's answer (mv-placement-result/1) and the worker's conversation with the website.

The full run needs the phylogenetics programs and is tested only where they are installed
(test_full_run_with_programs); the website end of the conversation is tested for real by
tests/e2e_website/run_e2e.mjs.
"""
import json
import shutil
import threading
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path

import pytest

from mycoview_placement import result as R
from mycoview_placement import run as RUN
from mycoview_placement import worker as W

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = json.loads((ROOT / "examples" / "worker_demo" / "result.json").read_text())


# ----------------------------------------------------------------------------- verdict words

@pytest.mark.parametrize("leaning,code", [
    ("Same as Clitocybula lacerata: mPTP and ASAP both group it with documented Clitocybula lacerata", "matches_known"),
    ("Same as Megacollybia rodmanii or Megacollybia subfurfuracea (a pair ITS can't split): ...", "matches_known"),
    ("Same as provisional Clitocybula sp. 'IN01': mPTP and ASAP agree", "merge_with_provisional"),
    ("Sister but distinct: mPTP and ASAP both keep it on its own (an exploratory reading: on ITS alone not evidence of a new species)", "new_candidate"),
    ("Not Clitocybula: lands among Gerronema strombodes", "unresolved"),
    ("Unresolved: fits nowhere well in this tree", "unresolved"),
    ("", "unresolved"),
])
def test_verdict_code(leaning, code):
    assert R.verdict_code(leaning) == code


def test_provenance_words_match_the_website():
    assert R.contract_provenance("type") == "type_material"
    assert R.contract_provenance("pipeline_override") == "sequence_derived"
    assert R.contract_provenance("something new") == "unknown"
    assert set(R.CONTRACT_PROVENANCE.values()) == {"type_material", "published", "expert_vouchered",
                                                  "expert_unvouchered", "sequence_derived", "unknown"}


def test_neighbours_and_undocumented_names_never_count():
    det = dict(leaning="Not Clitocybula", nearest=[
        dict(seq_id="genbank:A1", name="Gerronema x", provenance="published", role="neighbour_not_clitocybula"),
        dict(seq_id="genbank:A2", name="Clitocybula y", provenance="unknown", role="ingroup"),
        dict(seq_id="genbank:A3", name="Clitocybula z", provenance="type", role="ingroup"),
        dict(seq_id="inat:9", name="Clitocybula w", provenance="pipeline_override", role="ingroup"),
    ], best_documented_per_name={})
    got = {n["accession"]: n["counts_as_support"] for n in R.nearest(det)}
    assert got == {"A1": False, "A2": False, "A3": True, "inat:9": False}


def test_closest_documented_species_always_named():
    """Rules 0.16.0 (Pluteus 'plautus-PNW09'): the nearest records are all provisional or undocumented, so the
    closest documented species is added to the closest references and to the reason."""
    near = [dict(seq_id=f"genbank:KR02201{i}.1", name="Pluteus sp. AJ-2015l", provenance="unknown", role="ingroup",
                 identity=1.0, query_covered=1.0) for i in range(6)]
    docs = [dict(seq_id="genbank:ON006965.1", name="Pluteus longistriatus", provenance="expert_unvouchered",
                 role="ingroup", identity=0.9641, query_covered=0.98),
            dict(seq_id="genbank:PP516619.1", name="Pluteus spaniophyllus", provenance="type",
                 role="ingroup", identity=0.9547, query_covered=1.0)]
    lean = ("Unresolved: its closest described species is Pluteus plautus 100.0%, but no documented "
            "Pluteus plautus reference is left in its group to anchor the name")
    det = dict(leaning=lean, nearest=near, best_documented_per_name={}, closest_documented=docs)
    got = R.nearest(det)
    assert [n["accession"] for n in got][-2:] == ["ON006965.1", "PP516619.1"]
    assert got[-1]["why_listed"] == "closest documented species" and got[-1]["counts_as_support"]
    note = R.closest_documented_note(lean, det)
    assert "Pluteus longistriatus 96.4% (ON006965.1)" in note and "Pluteus spaniophyllus 95.5% (PP516619.1, type)" in note
    assert R._with_note(lean, note).startswith(lean + ". Closest documented species")
    # not when the verdict already rests on a described species, or already names the closest one
    assert R.closest_documented_note("Same as Pluteus longistriatus: ...", det) == ""
    assert R.closest_documented_note("Sister but distinct: ... Pluteus longistriatus 96.4%", det) == ""
    assert R.closest_documented_note(lean, dict(det, closest_documented=[])) == ""


# ----------------------------------------------------------------------------- the website's own checks

def job_for(result):
    return dict(contract=R.JOB_CONTRACT, genus="Clitocybula",
                queries=[dict(label=q["label"], sequence="ACGT" * 30) for q in result["queries"]])


def test_example_result_passes_the_website_checks():
    assert R.check_result(EXAMPLE, job_for(EXAMPLE)) == []
    for q in EXAMPLE["queries"]:
        assert q["evidence"] and all(e["explanation_url"].startswith("https://") for e in q["evidence"])
    names = {m["name"] for m in EXAMPLE["methods"]}
    assert {"MAFFT", "trimAl", "RAxML-NG", "EPA-ng", "gappa", "mPTP", "ASAP", "IQ-TREE", "edlib"} <= names


def test_check_result_refuses_what_the_website_refuses():
    bad = json.loads(json.dumps(EXAMPLE))
    bad["queries"][0]["nearest"][0].update(provenance="unknown", counts_as_support=True)
    bad["queries"][1]["evidence"] = []
    bad["methods"][0]["citation"] = ""
    msgs = " | ".join(R.check_result(bad, job_for(EXAMPLE)))
    assert "cannot count as support" in msgs and "must show its evidence" in msgs and "citation" in msgs
    assert any("expected a result for each" in m for m in R.check_result(bad, job_for(EXAMPLE) | {"queries": []}))


def test_explanation_anchors_exist():
    doc = (ROOT / "docs" / "reading-a-result.md").read_text().lower()
    anchors = {e["explanation_url"].split("#")[1] for q in EXAMPLE["queries"] for e in q["evidence"]}
    for a in anchors:
        assert f"## {a.replace('-', ' ')}" in doc, a


# ----------------------------------------------------------------------------- jobs

def test_unknown_genus_is_a_plain_reason():
    with pytest.raises(RUN.JobError, match="no reference tree for Hydropus yet; built genera: Clitocybula, Megacollybia, Panaeolus, Pluteus"):
        RUN.genus_slug("Hydropus")
    assert RUN.genus_slug("clitocybula") == "clitocybula"


def test_check_job():
    good = dict(contract=R.JOB_CONTRACT, genus="Clitocybula", queries=[dict(label="a", sequence="ACGTN" * 30)],
                options=dict(learn_mode=False))
    RUN.check_job(good)
    for broken, msg in ((good | {"contract": "x"}, "not an"), (good | {"queries": []}, "no sequences"),
                        (good | {"queries": [dict(label="a", sequence="ACGT")] * 2}, "twice"),
                        (good | {"queries": [dict(label="a", sequence="ACGTX")]}, "not DNA"),
                        (good | {"options": {"turbo": True}}, "unknown options")):
        with pytest.raises(RUN.JobError, match=msg):
            RUN.check_job(broken)


def test_job_from_fasta(tmp_path):
    f = tmp_path / "q.fasta"
    f.write_text(">one desc\nacgu\nACGT\n>two\nAC-GT\n")
    job = RUN.job_from_fasta(f, "Clitocybula", {})
    assert [q["label"] for q in job["queries"]] == ["one", "two"]
    assert job["queries"][0]["sequence"] == "ACGTACGT" and job["queries"][1]["sequence"] == "ACGT"


@pytest.mark.skipif(not all(shutil.which(p) for p in RUN.PROGRAMS + ("asap",)), reason="programs not installed")
def test_full_run_with_programs(tmp_path):
    res = RUN.run_job(RUN.job_from_fasta(ROOT / "tests" / "data" / "worker_demo.fasta", "Clitocybula", {}), tmp_path)
    assert [q["verdict"] for q in res["queries"]] == ["matches_known", "matches_known", "unresolved"]
    assert [q["verdict"] for q in res["queries"]] == [q["verdict"] for q in EXAMPLE["queries"]]


# ----------------------------------------------------------------------------- the worker, against a stand-in website

class FakeSite:
    """Answers the worker endpoints the way explorer/server/placementjobs.js does, and records the calls."""

    def __init__(self, claim, result_status=201, rebuild=None, tree=b""):
        self.claim, self.result_status, self.calls = claim, result_status, []
        self.rebuild, self.tree = rebuild, tree      # rebuild: None = a website without rebuilds (404)
        site = self

        class H(BaseHTTPRequestHandler):
            def log_message(self, *a):
                pass

            def _reply(self, status, body=None):
                self.send_response(status)
                self.send_header("content-type", "application/json")
                self.end_headers()
                if body is not None:
                    self.wfile.write(json.dumps(body).encode())

            def do_GET(self):
                site.calls.append(("GET", self.path, None, dict(self.headers)))
                if site.rebuild and self.path.endswith(f"/trees/{site.rebuild['job']['tree']['id']}/file"):
                    self.send_response(200)
                    self.end_headers()
                    return self.wfile.write(site.tree)
                self._reply(404, {"error": "no such endpoint"})

            def do_POST(self):
                body = json.loads(self.rfile.read(int(self.headers["content-length"])) or b"null")
                site.calls.append(("POST", self.path, body, dict(self.headers)))
                p = self.path.removeprefix("/api/explorer/worker")
                if p == "/jobs/claim":
                    c, site.claim = site.claim, None
                    return self._reply(200, c) if c else self._reply(204)
                if p == "/rebuilds/claim":
                    if site.rebuild is None:
                        return self._reply(404, {"error": "no such endpoint"})
                    c, site.rebuild_claimed = site.rebuild, True
                    return self._reply(204) if getattr(site, "handed", False) else (setattr(site, "handed", True), self._reply(200, c))[1]
                if p.endswith("/result"):
                    return self._reply(site.result_status, {"stored": True} if site.result_status == 201 else
                                       {"error": "the result was refused", "detail": ["queries[0]: verdict must be one of ..."]})
                return self._reply(200, {"ok": True})

        self.server = HTTPServer(("127.0.0.1", 0), H)
        threading.Thread(target=self.server.serve_forever, daemon=True).start()
        self.url = f"http://127.0.0.1:{self.server.server_port}"

    def paths(self):
        return [(m, p.removeprefix("/api/explorer/worker")) for m, p, _b, _h in self.calls]


def settings(site, tmp_path):
    return dict(CF_ACCESS_CLIENT_ID="id.access", CF_ACCESS_CLIENT_SECRET="secret", MYCOVIEW_URL=site.url,
                MYCOVIEW_THREADS="1", MYCOVIEW_JOBS=str(tmp_path / "jobs"), MYCOVIEW_POLL_SECONDS="60")


CLAIM = dict(id=7, sha256="x", job=job_for(EXAMPLE) | {"options": {}}, sources=[])


def test_worker_runs_a_job_and_posts_the_result(tmp_path, monkeypatch):
    site = FakeSite(CLAIM)
    seen = {}

    def fake_run(job, folder, **kw):
        seen.update(job=job, kw=kw)
        kw["progress"]("placing on the Clitocybula tree")
        return EXAMPLE
    monkeypatch.setattr(W, "run_job", fake_run)
    s = settings(site, tmp_path)
    assert W.claim_once(W.Http(s), s) == "done"
    assert site.paths() == [("POST", "/jobs/claim"), ("POST", "/jobs/7/running"), ("POST", "/jobs/7/running"),
                            ("POST", "/jobs/7/result")]
    assert site.calls[-1][2] == EXAMPLE
    h = {k.lower(): v for k, v in site.calls[0][3].items()}          # header names are case-insensitive
    assert h["cf-access-client-id"] == "id.access" and h["cf-access-client-secret"] == "secret"
    assert site.calls[0][2] == {"engine": f"mycoview-placement {W.__version__}"}
    assert not (tmp_path / "jobs" / "current.json").exists()
    http = W.Http(s)
    assert W.claim_once(http, s) == "idle"          # 204: nothing waiting; this website has no rebuilds (404) ...
    assert site.paths()[-2:] == [("POST", "/jobs/claim"), ("POST", "/rebuilds/claim")]
    assert W.claim_once(http, s) == "idle"          # ... so it is not asked again until the worker restarts
    assert site.paths()[-1] == ("POST", "/jobs/claim")


def test_worker_reports_failures_in_plain_words(tmp_path, monkeypatch):
    site = FakeSite(CLAIM)
    monkeypatch.setattr(W, "run_job", lambda *a, **k: (_ for _ in ()).throw(RUN.JobError("ASAP not found")))
    s = settings(site, tmp_path)
    assert W.claim_once(W.Http(s), s) == "failed"
    assert site.calls[-1][1].endswith("/jobs/7/failed") and site.calls[-1][2] == {"reason": "ASAP not found"}

    site = FakeSite(CLAIM, result_status=400)        # the website refuses the result: the job fails, with why
    monkeypatch.setattr(W, "run_job", lambda *a, **k: EXAMPLE)
    s = settings(site, tmp_path)
    assert W.claim_once(W.Http(s), s) == "failed"
    assert "verdict must be one of" in site.calls[-1][2]["reason"]

    site = FakeSite(CLAIM)                           # an unexpected crash still ends the job
    monkeypatch.setattr(W, "run_job", lambda *a, **k: 1 / 0)
    s = settings(site, tmp_path)
    assert W.claim_once(W.Http(s), s) == "failed"
    assert "ZeroDivisionError" in site.calls[-1][2]["reason"]
    assert (tmp_path / "jobs" / "job-7" / "error.txt").exists()


def test_worker_check_proves_sign_in_without_taking_a_job(tmp_path, capsys, monkeypatch):
    site = FakeSite(CLAIM)
    monkeypatch.setattr(RUN, "find_tools", lambda *a: ("", "/x/asap"))
    s = settings(site, tmp_path)
    assert W.check(W.Http(s), s) == 0
    assert "ok: the service token gets through" in capsys.readouterr().out
    assert site.paths() == [("GET", "/ping")]


def test_explain_access_refusals():
    assert "did not let the service token through" in W.explain(302, None)
    assert "did not let the service token through" in W.explain(403, None)
    assert "WORKER_CLIENT_ID" in W.explain(503, {"error": "the analysis computer is not set up (WORKER_CLIENT_ID)"})
    assert "must equal" in W.explain(403, {"error": "only the analysis computer can use these endpoints"})


def test_settings_file(tmp_path, monkeypatch):
    for k in ("CF_ACCESS_CLIENT_ID", "CF_ACCESS_CLIENT_SECRET", "MYCOVIEW_URL"):
        monkeypatch.delenv(k, raising=False)
    f = tmp_path / "worker.env"
    f.write_text("# comment\nCF_ACCESS_CLIENT_ID=abc.access\nCF_ACCESS_CLIENT_SECRET='s3'\nMYCOVIEW_URL=https://x.org/\n")
    f.chmod(0o600)
    s = W.load_settings(f)
    assert s["CF_ACCESS_CLIENT_ID"] == "abc.access" and s["CF_ACCESS_CLIENT_SECRET"] == "s3"
    assert s["MYCOVIEW_URL"] == "https://x.org" and s["MYCOVIEW_POLL_SECONDS"] == "60"


def test_same_record_is_recognised_by_its_number():
    from mycoview_placement.genus import load_genus
    G = load_genus("clitocybula")
    its, k = {}, None
    for line in open(G.path("tree", "its.fasta")):
        line = line.strip()
        if line.startswith(">"):
            k = line[1:]
            its[k] = ""
        else:
            its[k] += line
    seq = its["inat_393963430"]
    job = dict(contract=R.JOB_CONTRACT, genus="Clitocybula", title="iNat: 393963430",
               queries=[dict(label="query_1", sequence=seq)])
    assert RUN.same_records(job, G) == {"query_1": ("inat_393963430", "iNaturalist 393963430")}
    # the title counts only for a one-sequence job; a wrong sequence never hides a reference
    job2 = dict(job, queries=[dict(label="query_1", sequence=seq), dict(label="b", sequence=seq)])
    assert RUN.same_records(job2, G) == {}
    job3 = dict(job, queries=[dict(label="query_1", sequence=its["EU623761.1"])])
    assert RUN.same_records(job3, G) == {}
    job4 = dict(job, title="", queries=[dict(label="EU623761.1_holotype", sequence=its["EU623761.1"])])
    assert RUN.same_records(job4, G) == {"EU623761.1_holotype": ("EU623761.1", "accession EU623761")}


def test_same_record_found_among_identical_copies():
    """A submitted record that shares a tip as an identical copy is found too (rules 0.10.0), by its copy's
    label, so place_queries --hide takes it off that tip's copies instead of letting it lend the tip evidence."""
    from mycoview_placement.genus import load_genus
    G = load_genus("pluteus")
    import csv
    tips = {r["tip_label"] for r in csv.DictReader(open(G.path("tree", "tips.tsv")), delimiter="\t")}
    its, k = {}, None
    for line in open(G.path("tree", "its.fasta")):
        line = line.strip()
        if line.startswith(">"):
            k = line[1:]
            its[k] = ""
        else:
            its[k] += line
    job = dict(contract=R.JOB_CONTRACT, genus="Pluteus", title="",
               queries=[dict(label="HM562037.1", sequence=its["HM562036.1"])])
    assert RUN.same_records(job, G) == {"HM562037.1": ("HM562037.1", "accession HM562037")}
    assert "HM562037.1" not in tips          # a copy, not a tip of its own


def test_tree_position_check_matches_the_website_contract():
    from mycoview_placement.result import check_tree_position
    p = dict(side_tips=["A", "B"], edge_length=0.04, side_distance=0.01, pendant_length=0.003, lwr=0.92,
             tree_sha256="a" * 64, alignment_sha256="e" * 64, aligned_sequence="ACGT-ACGTT", absent_tips=[])
    assert check_tree_position(p, "q") == []
    assert any("longer than the branch" in e for e in check_tree_position({**p, "side_distance": 0.5}, "q"))
    assert any("lwr" in e for e in check_tree_position({**p, "lwr": 1.5}, "q"))
    assert any("side_tips" in e for e in check_tree_position({**p, "side_tips": ["bad tip!"]}, "q"))
    assert any("alignment_sha256" in e for e in check_tree_position({**p, "alignment_sha256": ""}, "q"))


def test_run_attaches_tree_positions_by_label(tmp_path):
    import json as _json
    d = tmp_path / "placement"
    d.mkdir()
    (d / "tree_positions.json").write_text(_json.dumps({"Q_2": {"side_tips": ["A"]}}))
    (d / "results.tsv").write_text("set\tquery\tseq_id\nA\tQ_2\tquery:2\nB\tL_x\tgenbank:X\n")
    assert RUN.tree_positions([d, tmp_path / "missing"], ["first", "second"]) == {"second": {"side_tips": ["A"]}}


def test_worker_runs_a_rebuild_after_the_placement_queue(tmp_path, monkeypatch):
    import hashlib
    tree = json.dumps({"id": "t-1", "tips": []}).encode()
    rb = dict(id=3, sha256="y", job=dict(contract="mv-rebuild-job/1", tree=dict(id="t-1", sha256=hashlib.sha256(tree).hexdigest()),
                                         version=dict(id=1, name="mine", state_sha256="s"), drop=["A"], outgroup=[]))
    site = FakeSite(None, rebuild=rb, tree=tree)
    seen = {}

    def fake_rebuild(job, bundle, folder, **kw):
        seen.update(job=job, bundle=bundle)
        kw["progress"]("IQ-TREE started")
        return {"tips": 4, "model": "K2P", "seconds": 1.0, "contract": "mv-rebuild-result/1"}
    monkeypatch.setattr(W, "run_rebuild", fake_rebuild)
    s = settings(site, tmp_path)
    assert W.claim_once(W.Http(s), s) == "done"
    assert site.paths() == [("POST", "/jobs/claim"), ("POST", "/rebuilds/claim"), ("POST", "/rebuilds/3/running"),
                            ("GET", "/trees/t-1/file"), ("POST", "/rebuilds/3/running"), ("POST", "/rebuilds/3/result")]
    assert seen["bundle"] == {"id": "t-1", "tips": []}
    assert not (tmp_path / "jobs" / "current.json").exists()

    site = FakeSite(None, rebuild=rb, tree=b"not the file")       # the wrong file: the rebuild fails, with why
    s = settings(site, tmp_path)
    assert W.claim_once(W.Http(s), s) == "failed"
    assert site.calls[-1][1].endswith("/rebuilds/3/failed") and "fingerprint" in site.calls[-1][2]["reason"]
