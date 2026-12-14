"""On-the-fly reference sets, the orientation margin and the tree excerpt (rules 0.6.0), without the network."""
import random

import pytest

from mycoview_placement import excerpt, ondemand, orient


def _seq(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def test_candidate_genera_and_skip():
    o = dict(best_identity=0.955, near=[dict(genus="Agrocybe"), dict(genus="Hebeloma"), dict(genus="Agrocybe")])
    assert ondemand.candidate_genera(o) == ["Agrocybe", "Hebeloma"]
    with pytest.raises(ondemand.Skip):
        ondemand.candidate_genera(dict(best_identity=0.80, near=[dict(genus="X")]))


def test_no_fetch_switch(monkeypatch, tmp_path):
    monkeypatch.setenv("MYCOVIEW_NO_FETCH", "1")
    with pytest.raises(ondemand.Skip, match="switched off"):
        ondemand.build(["ACGT"], dict(best_identity=0.99), tmp_path)


def test_select_keeps_types_and_nearest_once():
    q = _seq(500, 1)
    rows = []
    for i in range(30):
        s = list(q)
        for j in range(i):
            s[j * 13] = "A" if s[j * 13] != "A" else "C"
        rows.append(dict(seq_id=f"genbank:X{i}", name=("Agrocybe a" if i % 2 else "Hebeloma b"),
                         provenance="type" if i == 29 else "unknown", sequence="".join(s)))
    rows.append(dict(rows[0], seq_id="genbank:dup"))           # identical sequence: one place, both records kept
    keep, st = ondemand.select(rows, [q], ["Agrocybe", "Hebeloma"])
    ids = [k["seq_id"] for k in keep]
    assert "genbank:X29" in ids and "genbank:dup" in ids and "genbank:X0" in ids
    assert st["distinct_sequences"] == len(keep) - 1 and st["sharing_a_sequence"] == 1
    assert st["types"] == 1 and st["nearest"] >= st["farthest"]


def test_select_places_go_to_distinct_sequences(monkeypatch):
    """Copies of one sequence (also with different flanks, and under another name) take one place between them,
    and none is dropped: the places left go to other sequences (rules 0.10.0)."""
    monkeypatch.setattr(ondemand, "MAX_REFS", 5)
    monkeypatch.setattr(ondemand, "MIN_PER_GENUS", 0)
    q = _seq(500, 7)
    rows = [dict(seq_id=f"inat:{i}", name="Ramaria sp. 'PNW10'", provenance="sequence_derived",
                 sequence=_seq(40, 100 + i) + q + _seq(30, 200 + i)) for i in range(6)]     # 6 copies, other flanks
    rows.append(dict(seq_id="genbank:OTHER", name="Ramaria rubella", provenance="unknown", sequence=q))
    for i in range(10):
        s = list(q)
        for j in range(i + 1):
            s[7 + j * 31] = "A" if s[7 + j * 31] != "A" else "G"
        rows.append(dict(seq_id=f"genbank:D{i}", name="Ramaria x", provenance="unknown", sequence="".join(s)))
    keep, st = ondemand.select(rows, [q], ["Ramaria"])
    ids = {k["seq_id"] for k in keep}
    assert {f"inat:{i}" for i in range(6)} | {"genbank:OTHER"} <= ids       # every copy kept
    assert st["distinct_sequences"] == 5 and {f"genbank:D{i}" for i in range(4)} <= ids
    assert "genbank:D4" not in ids


def test_select_adds_missing_documented_lineages(monkeypatch):
    monkeypatch.setattr(ondemand, "MAX_REFS", 3)
    monkeypatch.setattr(ondemand, "MIN_PER_GENUS", 0)
    q = _seq(500, 9)

    def mut(n, seed):
        import random as _r
        r, s = _r.Random(seed), list(q)
        for j in r.sample(range(len(q)), n):
            s[j] = "A" if s[j] != "A" else "C"
        return "".join(s)
    rows = [dict(seq_id=f"genbank:N{i}", name="Ramaria sp.", provenance="unknown", sequence=mut(i + 1, i)) for i in range(5)]
    rows += [dict(seq_id="genbank:FAR1", name="Ramaria botrytis", provenance="published", sequence=mut(60, 50)),
             dict(seq_id="genbank:FAR2", name="Ramaria botrytis", provenance="published", sequence=mut(61, 51)),
             dict(seq_id="genbank:FAR3", name="Ramaria flava", provenance="unknown", sequence=mut(62, 52))]
    keep, st = ondemand.select(rows, [q], ["Ramaria"])
    ids = {k["seq_id"] for k in keep}
    assert "genbank:FAR1" in ids and "genbank:FAR2" not in ids      # one per documented species
    assert "genbank:FAR3" not in ids                                # undocumented names don't earn a place
    assert st["lineages_added"] == 1


def test_margin_blocks_a_close_rival():
    hits = [dict(genus="Agrocybe", family="Strophariaceae", order="Agaricales", identity=0.955),
            dict(genus="Hebeloma", family="Hymenogastraceae", order="Agaricales", identity=0.942)]
    rival = next(h for h in hits if h["genus"] != "Agrocybe")
    assert hits[0]["identity"] - rival["identity"] < orient.MARGIN


def test_excerpt_draws_query_with_support_and_identical_records():
    grafted = "(OG:0.3,((A:0.01,(B:0.01,Q_1_x:0.01):0.01):0.05,(C:0.02,D:0.02):0.04):0.1);"
    ref = "(OG:0.3,((A:0.01,B:0.01)97/99:0.05,(C:0.02,D:0.02)80/88:0.04)90/95:0.1);"
    info = {t: dict(name=f"Sp {t}", seq_id=f"genbank:{t}1.1", provenance="type" if t == "A" else "unknown",
                    role="outgroup" if t == "OG" else "ingroup") for t in ("OG", "A", "B", "C", "D")}
    s = _seq(300, 2)
    d = excerpt.draw(grafted, ref, "Q_1_x", info, {"A": s, "B": s, "C": _seq(300, 3), "D": _seq(300, 4)}, "this sequence")
    t = d["text"]
    assert "◀ this sequence" in t and "┤ 99" in t and "[type]" in t
    assert "= Sp B" in t or "= Sp A" in t or "Sp B" in t


class _FakeNet:
    """Answers the iNat and E-utilities calls of fetch_inat / fetch_genbank from made-up pages."""
    def __init__(self, n_inat=0, n_gb=0):
        self.n_inat, self.n_gb, self.urls = n_inat, n_gb, []

    def get(self, url):
        import json
        import urllib.parse
        self.urls.append(url)
        q = dict(urllib.parse.parse_qsl(urllib.parse.urlparse(url).query))
        if "observations" in url:
            above = int(q["id_above"])
            ids = [i for i in range(1, self.n_inat + 1) if i > above][:int(q["per_page"])]
            return json.dumps({"total_results": self.n_inat, "results": [dict(
                id=i, taxon=dict(name="Ramaria sp.", rank="species"), quality_grade="needs_id",
                ofvs=[dict(name="DNA Barcode ITS", value=_seq(300, i))]) for i in ids]}).encode()
        if "esearch" in url:
            if "sequence_from_type" in q["term"]:
                return json.dumps({"esearchresult": {"idlist": ["1"], "count": "1"}}).encode()
            return json.dumps({"esearchresult": {"idlist": [], "count": str(self.n_gb),
                                                 "webenv": "W", "querykey": "1"}}).encode()
        if "efetch" in url:
            if "id" in q:
                accs = [f"T{x}.1" for x in q["id"].split(",")]
            else:
                start = int(q["retstart"])
                accs = [f"A{i}.1" for i in range(start, min(start + int(q["retmax"]), self.n_gb))]
                accs = ["T1.1" if a == "A0.1" else a for a in accs]   # the type record comes back again
            body = "".join(f"<GBSeq><GBSeq_accession-version>{a}</GBSeq_accession-version>"
                           f"<GBSeq_sequence>{_seq(300, 7)}</GBSeq_sequence></GBSeq>" for a in accs)
            return f"<GBSet>{body}</GBSet>".encode()
        raise AssertionError(url)


def test_fetch_inat_reads_every_page():
    """Engine 0.8.0: the old stop after ~1,000 iNat records missed every newer one (Ramaria sp. 'PNW10')."""
    rep = {}
    out = ondemand.fetch_inat(48707, _FakeNet(n_inat=2355), report=rep)
    assert len(out) == 2355 and out[-1]["id"] == 2355
    assert rep == dict(total=2355, fetched=2355, complete=True)


def test_fetch_inat_ceiling_is_reported(monkeypatch):
    monkeypatch.setattr(ondemand, "MAX_INAT_PER_GENUS", 400)
    rep = {}
    out = ondemand.fetch_inat(48707, _FakeNet(n_inat=1000), report=rep)
    assert len(out) == 400 and rep == dict(total=1000, fetched=400, complete=False)


def test_fetch_genbank_pages_past_esearch_and_keeps_types_once():
    rep = {}
    out = ondemand.fetch_genbank("Ramaria", _FakeNet(n_gb=450), rep)
    accs = [g["acc"] for g in out]
    assert accs[0] == "T1.1" and accs.count("T1.1") == 1 and len(accs) == 450
    assert rep["complete"] and rep["total"] == 450


def test_coverage_text_says_when_records_were_left_out():
    from mycoview_placement import run
    full = dict(coverage={"Ramaria": dict(genbank=dict(total=10, fetched=10, complete=True),
                                          inat=dict(total=20, fetched=20, complete=True))})
    assert run._fetch_coverage_text(full) == "every record found was read"
    short = dict(coverage={"Ramaria": dict(genbank=dict(total=10, fetched=10, complete=True),
                                           inat=dict(total=30000, fetched=25000, complete=False))})
    assert "only 25000 of 30000 iNaturalist records of Ramaria" in run._fetch_coverage_text(short)
