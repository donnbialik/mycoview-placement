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


def test_excerpt_climbs_to_show_neighbouring_species():
    """Rules 0.15.0: a query inside a big species (8 records of Sp alpha) still sees two sister species."""
    a = [f"A{i}" for i in range(8)]
    inner = "(" + ",".join(f"{t}:0.01" for t in a[:4]) + ",Q_1_x:0.01):0.01"
    big = f"({inner}," + ",".join(f"{t}:0.01" for t in a[4:]) + "):0.02"
    grafted = f"(OG:0.3,(({big},(B1:0.01,B2:0.01):0.02):0.03,(C1:0.01,C2:0.01):0.04):0.1);"
    ref = grafted.replace(",Q_1_x:0.01", "")
    names = {t: "Lact alpha" for t in a} | {"B1": "Lact beta", "B2": "Lact beta", "C1": "Lact gamma",
                                            "C2": "Lact gamma var. x", "OG": "Other og"}
    info = {t: dict(name=n, seq_id=f"genbank:{t}.1", provenance="unknown",
                    role="outgroup" if t == "OG" else "ingroup") for t, n in names.items()}
    seqs = {t: _seq(300, i + 10) for i, t in enumerate(names)}
    t = excerpt.draw(grafted, ref, "Q_1_x", info, seqs, "this sequence")["text"]
    assert "Lact beta" in t and "Lact gamma" in t and "Other og" not in t
    assert excerpt.species_of(info, "C2") == "Lact gamma"


def test_excerpt_climbs_to_a_documented_species():
    """Rules 0.16.0 (Pluteus 'plautus-PNW09'): the two other names next to the query are undocumented records, so
    the excerpt keeps climbing until a documented species is in view."""
    p = [f"P{i}" for i in range(6)]
    e = [f"E{i}" for i in range(8)]
    grafted = ("(OG:0.3,((((" + ",".join(f"{t}:0.01" for t in p) + ",Q_1_x:0.01):0.01,(U1:0.01,U2:0.01):0.01):0.02,"
               "(D1:0.01,D2:0.01):0.03):0.03,(" + ",".join(f"{t}:0.01" for t in e) + "):0.04):0.1);")
    ref = grafted.replace(",Q_1_x:0.01", "")
    names = ({t: "Plu sp. 'PNW09'" for t in p} | {"U1": "Plu plautus", "U2": "Plu romellii",
             "D1": "Plu longistriatus", "D2": "Plu longistriatus", "OG": "Vol og"} | {t: "Plu far" for t in e})
    prov = {"D1": "type", "E1": "published"}
    info = {t: dict(name=n, seq_id=f"genbank:{t}.1", provenance=prov.get(t, "unknown"),
                    role="outgroup" if t == "OG" else "ingroup") for t, n in names.items()}
    seqs = {t: _seq(300, i + 20) for i, t in enumerate(names)}
    t = excerpt.draw(grafted, ref, "Q_1_x", info, seqs, "this sequence")["text"]
    assert "Plu plautus" in t and "Plu longistriatus" in t and "Plu far" not in t
    # with no documented species anywhere, the 0.15.0 rule stands (two other species, no further)
    info2 = {t: dict(v, provenance="unknown") for t, v in info.items()}
    t2 = excerpt.draw(grafted, ref, "Q_1_x", info2, seqs, "this sequence")["text"]
    assert "Plu plautus" in t2 and "Plu longistriatus" not in t2


def test_excerpt_shows_closest_relatives_first():
    """Rules 0.17.0 (Umbelopsis iNat 416486756): EPA-ng's best spot was beside a record 5 differences away, with an
    unsupported branch to a far species as the nearest neighbour, while the records identical to the query sat one
    fork off. The query is drawn with its identical records, the unsupported branch is merged into the fork above,
    and every record carries its differences from the query."""
    base = _seq(300, 40)
    near5 = "".join(("A" if c != "A" else "C") if i in (50, 70, 90, 110, 130) else c for i, c in enumerate(base))
    far = _seq(300, 41)
    grafted = "(OG:0.3,(((Q_1_x:0.01,P:0.01):0.01,F:0.2):0.01,(I1:0.0,I2:0.0,T:0.0):0.01):0.1);"
    ref = "(OG:0.3,((P:0.01,F:0.2)20/30:0.01,(I1:0.0,I2:0.0,T:0.0)90/95:0.01)99/100:0.1);"
    names = {"OG": "Out og", "P": "Umb ram", "F": "Umb far", "I1": "Umb ram", "I2": "Umb isa", "T": "Umb mac"}
    info = {t: dict(name=n, seq_id=f"genbank:{t}.1", provenance="type" if t in ("T", "F") else "unknown",
                    role="outgroup" if t == "OG" else "ingroup") for t, n in names.items()}
    seqs = {"OG": _seq(300, 42), "P": near5, "F": far, "I1": base, "I2": base, "T": base}
    d = excerpt.draw(grafted, ref, "Q_1_x", info, seqs, "this sequence", query_seq=base)
    t = d["text"]
    lines = t.splitlines()
    qi = next(i for i, ln in enumerate(lines) if "◀ this sequence" in ln)
    # the identical records hang under the query, the type first
    assert all("= " in lines[qi + k] and "0 diffs" in lines[qi + k] for k in (1, 2, 3))
    assert "Umb mac · T.1 [type] · 0 diffs" in lines[qi + 1]
    assert "Umb ram · P.1 · 5 diffs" in t
    assert d["moved_from"] == ["P"] and d["identical_refs"] == 3
    # the 20% branch joining P and F is gone: P is no longer drawn as F's sister
    assert d["collapsed"] >= 1
    assert t.index("P.1") < t.index("F.1")                     # closest first
    cap = excerpt.caption(tree_kind="t", placement_weight=0.4, rooted_on="OG", rules="0.17.0",
                          moved_from="beside Umb ram P.1", drawn_with=3, differences=True)
    assert "drawn with the 3 references identical to it" in cap and "diffs" in cap
    # without the query's sequence the excerpt keeps EPA-ng's spot (but still merges unsupported branches)
    t2 = excerpt.draw(grafted, ref, "Q_1_x", info, seqs, "this sequence")["text"]
    assert "diffs" not in t2


def test_excerpt_folds_a_wide_fork_and_names_documented_species():
    """A fork with more than MAX_KIDS branches shows the closest ones and folds the rest, naming the closest
    documented species among them."""
    base = _seq(300, 50)
    k = excerpt.MAX_KIDS + 5
    tips = [f"R{i}" for i in range(k)]
    seqs = {t: "".join(("G" if c != "G" else "T") if j % 15 == 7 and j < 15 * (i + 1) else c for j, c in enumerate(base))
            for i, t in enumerate(tips)}
    grafted = "(OG:0.3,(Q_1_x:0.01," + ",".join(f"{t}:0.01" for t in tips) + "):0.1);"
    ref = "(OG:0.3,(" + ",".join(f"{t}:0.01" for t in tips) + ")99/100:0.1);"
    info = {t: dict(name=f"Gen sp{i}", seq_id=f"genbank:{t}.1", provenance="type" if t == tips[-1] else "unknown",
                    role="ingroup") for i, t in enumerate(tips)}
    info["OG"] = dict(name="Out og", seq_id="genbank:OG.1", provenance="unknown", role="outgroup")
    seqs["OG"] = _seq(300, 51)
    t = excerpt.draw(grafted, ref, "Q_1_x", info, seqs, "this sequence", query_seq=base)["text"]
    assert "R0.1 · 1 diff" in t and "R14.1" not in t
    assert "more records" in t and f"closest documented: Gen sp{k - 1}" in t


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


# ----------------------------------------------------------------------------- more leads (rules 0.9.0)

def test_filed_genus_from_website_labels():
    assert ondemand.filed_genus("iNat_375587948_Camarophyllopsis_sp._'VA01'") == "Camarophyllopsis"
    assert ondemand.filed_genus("OR238881.1_Clitocybula_fuscostriata") == "Clitocybula"
    assert ondemand.filed_genus("query_1") == ""
    assert ondemand.filed_genus("iNat_1234567_Agaricales") == ""        # an order, not a genus
    assert ondemand.filed_genus("iNat_1234567_uncultured_fungus") == ""


class _FakeBlastNet:
    """Answers the three NCBI BLAST URL API calls (Put, SearchInfo, Get JSON2_S)."""
    def __init__(self, hits, waits=1, status="READY"):
        self.hits, self.waits, self.status, self.urls = hits, waits, status, []

    def get(self, url):
        import json
        import urllib.parse
        self.urls.append(url)
        q = dict(urllib.parse.parse_qsl(urllib.parse.urlparse(url).query))
        if q["CMD"] == "Put":
            assert q["DATABASE"] == "core_nt" and q["ENTREZ_QUERY"] == "Fungi[Organism]"
            return b"<!--QBlastInfoBegin\n    RID = TESTRID\n    RTOE = 20\nQBlastInfoEnd-->"
        if q.get("FORMAT_OBJECT") == "SearchInfo":
            self.waits -= 1
            return f"Status={'WAITING' if self.waits > 0 else self.status}".encode()
        return json.dumps({"BlastOutput2": [{"report": {"results": {"search": {"query_len": 600, "hits": [
            dict(description=[dict(accession=a, sciname=n)],
                 hsps=[dict(identity=round(i * 600), align_len=600, query_from=1, query_to=round(c * 600))])
            for a, n, i, c in self.hits]}}}}]}).encode()


_CAMAROPHYLLOPSIS = [("PP831658", "Camarophyllopsis sp.", 1.0, 1.0), ("DQ421293", "uncultured fungus", 0.886, 0.99),
                     ("PZ847024", "Camarophyllopsis sp.", 0.88, 0.99), ("PZ847744", "Hygrocybe atro-olivacea", 0.87, 0.98),
                     ("KY462680", "Clavariaceae sp.", 0.854, 0.95), ("X1", "Hygrocybe sp.", 0.99, 0.30)]
# the RefSeq orientation of iNat 375587948 (job 11): 80% to Clavariaceae, no Camarophyllopsis record
_O80 = dict(best_identity=0.801, near=[dict(genus="Hodophilus", family="Clavariaceae", identity=0.801, query_covered=1.0)],
            top_all=[dict(genus="Clavulinopsis", family="Clavariaceae", identity=0.806, query_covered=1.0, accession="NR_176720.1"),
                     dict(genus="Hodophilus", family="Clavariaceae", identity=0.801, query_covered=1.0, accession="NR_166351.1")])


def test_blast_hits_polls_and_parses():
    slept = []
    net = _FakeBlastNet(_CAMAROPHYLLOPSIS, waits=3)
    out = ondemand.blast_hits("ACGT" * 150, net, sleep=slept.append)
    assert out["rid"] == "TESTRID" and out["database"] == "core_nt"
    assert slept == [20, 60, 60]                       # the estimate first, then once a minute
    assert out["hits"][0]["genus"] == "Camarophyllopsis" and out["hits"][0]["identity"] == 1.0
    assert out["hits"][-1]["cover"] < 0.6 or any(h["cover"] < 0.6 for h in out["hits"])


def test_stalled_blast_is_sent_again():
    """14 Dec 2026: two searches stayed WAITING at NCBI for over 30 minutes; the same search sent again was READY."""
    class Net(_FakeBlastNet):
        puts = 0
        def get(self, url):
            if "CMD=Put" in url:
                self.puts += 1
                return f"RID = R{self.puts}\n RTOE = 20".encode()
            if "SearchInfo" in url:
                return b"Status=WAITING" if "RID=R1" in url else b"Status=READY"
            return super().get(url)
    net = Net(_CAMAROPHYLLOPSIS)
    out = ondemand.blast_hits("A" * 600, net, sleep=lambda s: None, max_wait=120)
    assert out["rid"] == "R2" and out["tries"] == 2 and net.puts == 2
    always = _FakeBlastNet([], waits=10 ** 6)
    with pytest.raises(ondemand.BlastError, match="TESTRID, TESTRID"):
        ondemand.blast_hits("A", always, sleep=lambda s: None, max_wait=120)


def test_blast_failure_is_an_error():
    with pytest.raises(ondemand.BlastError, match="FAILED"):
        ondemand.blast_hits("ACGT", _FakeBlastNet([], waits=1, status="FAILED"), sleep=lambda s: None)


def test_camarophyllopsis_gets_a_genus_set_from_blast(monkeypatch):
    """iNat 375587948: RefSeq 80% (no Camarophyllopsis there) used to skip the on-the-fly set; BLAST finds it."""
    monkeypatch.delenv("MYCOVIEW_NO_FETCH", raising=False)
    hits = ondemand.blast_hits("A" * 600, _FakeBlastNet(_CAMAROPHYLLOPSIS), sleep=lambda s: None)
    c = ondemand.choose_candidates(_O80, "A" * 600, "query_1", blast=lambda q: hits)
    assert c["genera"] == ["Camarophyllopsis"]          # uncultured, -aceae and the 30%-cover hit don't count
    assert "PP831658" in c["text"] and "not counted as support" in c["text"]
    assert c["blast"]["rid"] == "TESTRID"


def test_filed_name_is_fetched_even_without_blast(monkeypatch):
    monkeypatch.delenv("MYCOVIEW_NO_FETCH", raising=False)
    def broken(q):
        raise ondemand.BlastError("timed out")
    c = ondemand.choose_candidates(_O80, "A", "iNat_375587948_Camarophyllopsis_sp._'VA01'", blast=broken)
    assert c["genera"] == ["Camarophyllopsis"] and "timed out" in c["text"]
    with pytest.raises(ondemand.Skip, match="family threshold.*timed out"):
        ondemand.choose_candidates(_O80, "A", "query_1", blast=broken)


def test_named_genus_keeps_the_old_rule(monkeypatch):
    """At or above the genus threshold, RefSeq alone chooses, and BLAST is not asked."""
    monkeypatch.delenv("MYCOVIEW_NO_FETCH", raising=False)
    o = dict(best_identity=0.955, near=[dict(genus="Agrocybe"), dict(genus="Hebeloma")])
    def never(q):
        raise AssertionError("BLAST should not run")
    assert ondemand.choose_candidates(o, "A", "iNat_1_Pholiota_x", blast=never)["genera"] == ["Agrocybe", "Hebeloma"]


def test_no_fetch_never_blasts():
    def never(q):
        raise AssertionError("BLAST should not run")
    with pytest.raises(ondemand.Skip):
        ondemand.choose_candidates(_O80, "A", "query_1", blast=never)


def test_outgroup_leaves_the_family_of_a_genus_missing_from_refseq():
    class DB:
        meta = [dict(accession="NR_1", name="Clavulinopsis trigonospora", genus="Clavulinopsis", family="Clavariaceae",
                     order="Agaricales", type_material="yes", title="t"),
                dict(accession="NR_2", name="Hygrocybe x", genus="Hygrocybe", family="Hygrophoraceae",
                     order="Agaricales", type_material="yes", title="t")]
        seqs = ["ACGT", "ACGA"]
    o = dict(near=[], top_all=[dict(accession="NR_1", identity=0.806, type_material=True, genus="Clavulinopsis",
                                    family="Clavariaceae"),
                               dict(accession="NR_2", identity=0.78, type_material=True, genus="Hygrocybe",
                                    family="Hygrophoraceae")])
    assert ondemand.choose_outgroup(o, ["Camarophyllopsis"], DB())["name"] == "Clavulinopsis trigonospora"
    og = ondemand.choose_outgroup(o, ["Camarophyllopsis"], DB(), {"Clavariaceae"})
    assert og["name"] == "Hygrocybe x" and "family" in og["curator"]


def test_genus_comes_from_the_fetch_when_the_name_is_old_or_a_section():
    """Job 8 (14 Dec 2026): [Cortinarius] names, a section (Vibratiles) and Phlegmacium sp. 'NC01' were fetched
    under Thaxterogaster but counted as other genera, so a sequence identical to Thaxterogaster records came out
    "between Thaxterogaster and its neighbours"."""
    q = _seq(400, 11)
    rows = [dict(seq_id="genbank:A1", name="Thaxterogaster riederi", provenance="unknown", sequence=q),
            dict(seq_id="genbank:A2", name="Cortinarius riederi", provenance="unknown", sequence=q),
            dict(seq_id="inat:5/2", name="Vibratiles", provenance="unknown", sequence=q),
            dict(seq_id="genbank:C1", name="Cortinarius alboviolaceus", provenance="unknown", sequence=_seq(400, 12))]
    home = {"genbank:A1": ["Thaxterogaster"], "genbank:A2": ["Thaxterogaster"], "inat:5": ["Thaxterogaster"],
            "genbank:C1": ["Cortinarius"]}
    keep, _ = ondemand.select(rows, [q], ["Thaxterogaster", "Cortinarius"], home)
    g = {k["seq_id"]: k["_genus"] for k in keep}
    assert g["genbank:A2"] == g["inat:5/2"] == "Thaxterogaster"


def test_copies_past_the_cap_are_listed_not_built(monkeypatch, tmp_path):
    monkeypatch.setattr(ondemand, "MAX_COPIES", 2)
    q = _seq(400, 13)
    rows = [dict(seq_id=f"genbank:B{i}", name="Botrytis cinerea", provenance="unknown", sequence=q) for i in range(5)]
    keep, st = ondemand.select(rows, [q], ["Botrytis"])
    over = [k for k in keep if k.get("_copy_of")]
    assert len(over) == 3 and st["copies_listed_not_built"] == 3 and {k["_copy_of"] for k in over} == {"genbank:B0"}
    # after the tree: B0 is a tip, B1 its copy; the three kept back are listed as copies of B0's tip
    (tmp_path / "tips.tsv").write_text("tip_label\tseq_id\nB0\tgenbank:B0\n")
    (tmp_path / "identical_copies.tsv").write_text(
        "tip_label\tseq_id\tname\tprovenance\tspecimen\tsource_url\tcopy_of_tip\nB1\tgenbank:B1\tBotrytis cinerea\tunknown\t\t\tB0\n")
    assert ondemand.add_overflow_copies(tmp_path, over) == 3
    lines = (tmp_path / "identical_copies.tsv").read_text().strip().splitlines()
    assert len(lines) == 5 and all(l.endswith("\tB0") for l in lines[1:])


# --- rate limits (16 Dec 2026, job 21: one iNaturalist "normal_throttling" reply ended a Russula tree) ---------

class _ThrottlingNet(ondemand.Net):
    """Answers HTTP 429 (or another error) for the first replies, then the body."""
    def __init__(self, errors, retry_after=None):
        self.slept = []
        super().__init__(gap={"api.inaturalist.org": 0}, sleep=self.slept.append)
        self.errors, self.retry_after, self.calls = list(errors), retry_after, 0

    def _open(self, req):
        import io, urllib.error
        from email.message import Message
        self.calls += 1
        if self.errors:
            code = self.errors.pop(0)
            h = Message()
            if self.retry_after is not None:
                h["Retry-After"] = self.retry_after
            raise urllib.error.HTTPError(req.full_url, code, "normal_throttling", h, io.BytesIO(b"{}"))
        return io.BytesIO(b"ok")


def test_throttling_is_waited_out_not_fatal():
    net = _ThrottlingNet([429, 429, 429])
    assert net.get("https://api.inaturalist.org/v1/observations") == b"ok"
    assert net.slept == [30, 60, 120] and net.throttled == 3


def test_retry_after_is_honoured_and_capped():
    net = _ThrottlingNet([429], retry_after="45")
    assert net.get("https://api.inaturalist.org/v1/x") == b"ok" and net.slept == [45]
    net = _ThrottlingNet([503], retry_after="99999")
    assert net.get("https://api.inaturalist.org/v1/x") == b"ok" and net.slept == [ondemand.Net.MAX_RETRY_AFTER]


def test_throttling_gives_up_after_the_last_wait():
    import urllib.error
    net = _ThrottlingNet([429] * 6)
    with pytest.raises(urllib.error.HTTPError):
        net.get("https://api.inaturalist.org/v1/x")
    assert net.slept == list(ondemand.Net.THROTTLE_WAITS)


def test_other_errors_keep_the_short_retries():
    import urllib.error
    net = _ThrottlingNet([500, 500, 500, 500])
    with pytest.raises(urllib.error.HTTPError):
        net.get("https://api.inaturalist.org/v1/x")
    assert net.slept == [2, 4, 6] and net.calls == 4


# ----------------------------------------------------------------------------- saved copies (engine 0.17.2)

class _ChangingNet:
    """A genus whose records change between jobs: GenBank accessions -> (version, modified day), iNat ids ->
    (updated day, has a usable ITS). Answers full and since-filtered reads and counts."""
    def __init__(self):
        self.gb = {f"A{i}": (1, "2026/12/01") for i in range(500)}
        self.inat = {i: ("2026-12-01", True) for i in range(1, 451)}
        self.urls = []

    def get(self, url):
        import json
        import urllib.parse
        self.urls.append(url)
        q = dict(urllib.parse.parse_qsl(urllib.parse.urlparse(url).query))
        if "taxa?" in url:
            return json.dumps({"results": [{"name": "Russula", "id": 47}]}).encode()
        if "observations" in url:
            since = q.get("updated_since", "")
            pool = sorted(i for i, (d, _u) in self.inat.items() if d >= since)
            if q["per_page"] == "0":
                return json.dumps({"total_results": len(self.inat), "results": []}).encode()
            ids = [i for i in pool if i > int(q["id_above"])][:int(q["per_page"])]
            return json.dumps({"total_results": len(pool), "results": [dict(
                id=i, taxon=dict(name="Russula sp.", rank="species"),
                ofvs=[dict(name="DNA Barcode ITS", value=_seq(300, i) if self.inat[i][1] else "see notes")])
                for i in ids]}).encode()
        if "esearch" in url:
            if "sequence_from_type" in q["term"]:
                return json.dumps({"esearchresult": {"idlist": [], "count": "0"}}).encode()
            since = q["term"].split(" AND ")[-1].split(":")[0] if "[MDAT]" in q["term"] else ""
            self.pool = sorted(a for a, (_v, d) in self.gb.items() if d >= since)
            return json.dumps({"esearchresult": {"idlist": [], "count": str(len(self.pool)), "webenv": "W",
                                                 "querykey": "1"}}).encode()
        if "efetch" in url:
            start = int(q["retstart"])
            accs = self.pool[start:start + int(q["retmax"])]
            body = "".join(f"<GBSeq><GBSeq_accession-version>{a}.{self.gb[a][0]}</GBSeq_accession-version>"
                           f"<GBSeq_sequence>{_seq(300, 7)}</GBSeq_sequence></GBSeq>" for a in accs)
            return f"<GBSet>{body}</GBSet>".encode()
        raise AssertionError(url)


def test_saved_copy_is_refreshed_with_changes_only(tmp_path):
    from datetime import datetime, timezone
    net = _ChangingNet()
    cov = {}
    gb, tid, ina = ondemand.fetch_genus("Russula", net, cov, now=datetime(2026, 12, 10, tzinfo=timezone.utc),
                                        where=tmp_path)
    assert len(gb) == 500 and len(ina) == 450 and cov["genbank"]["mode"] == "full"
    # between jobs: one record re-versioned, one added; one iNat record gains an ITS, one loses it, one is new
    net.gb["A3"] = (2, "2026/12/12")
    net.gb["A900"] = (1, "2026/12/12")
    net.inat[460] = ("2026-12-12", True)
    net.inat[5] = ("2026-12-12", False)
    net.urls.clear()
    cov = {}
    gb, tid, ina = ondemand.fetch_genus("Russula", net, cov, now=datetime(2026, 12, 14, tzinfo=timezone.utc),
                                        where=tmp_path)
    accs = {g["acc"] for g in gb}
    assert len(gb) == 501 and "A3.2" in accs and "A3.1" not in accs and "A900.1" in accs
    assert {o["id"] for o in ina} == set(range(1, 451)) - {5} | {460}
    assert cov["genbank"]["mode"] == "saved copy" and cov["genbank"]["saved"].startswith("2026-12-10")
    assert sum("efetch" in u for u in net.urls) == 1          # 2 changed records, not 3 batches of 200
    from mycoview_placement import run
    assert "saved copy (first downloaded 2026-12-10)" in run._fetch_coverage_text(dict(coverage={"Russula": cov}))


def test_saved_copy_is_dropped_when_counts_do_not_add_up(tmp_path):
    from datetime import datetime, timezone
    net = _ChangingNet()
    ondemand.fetch_genus("Russula", net, {}, now=datetime(2026, 12, 10, tzinfo=timezone.utc), where=tmp_path)
    del net.gb["A7"]                                  # withdrawn: only a full read can notice
    cov = {}
    gb, _t, _i = ondemand.fetch_genus("Russula", net, cov, now=datetime(2026, 12, 11, tzinfo=timezone.utc),
                                      where=tmp_path)
    assert cov["genbank"]["mode"] == "full" and len(gb) == 499


def test_old_saved_copy_is_not_used(tmp_path):
    from datetime import datetime, timezone
    net = _ChangingNet()
    ondemand.fetch_genus("Russula", net, {}, now=datetime(2026, 11, 1, tzinfo=timezone.utc), where=tmp_path)
    cov = {}
    ondemand.fetch_genus("Russula", net, cov, now=datetime(2026, 12, 1, tzinfo=timezone.utc), where=tmp_path)
    assert cov["genbank"]["mode"] == "full"


def test_itsx_results_are_reused_per_sequence(tmp_path, monkeypatch):
    """build_tree --itsx-cache: only sequences not seen before go to ITSx (a stand-in here that counts them)."""
    import argparse
    import importlib.util
    import os
    from pathlib import Path
    spec = importlib.util.spec_from_file_location("bt", Path(ondemand.ROOT) / "scripts" / "build_tree.py")
    bt = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bt)
    fake = tmp_path / "bin" / "ITSx"
    fake.parent.mkdir()
    fake.write_text("#!/bin/sh\nif [ \"$1\" = --help ]; then echo 'Version: 9.9'; exit 0; fi\n"
                    "cp \"$2\" \"$4.full_and_partial.fasta\"; cp \"$2\" \"$4.full.fasta\"; "
                    "grep -c '>' \"$2\" >> " + str(tmp_path / "count") + "\n")
    fake.chmod(0o755)
    monkeypatch.setenv("PATH", f"{fake.parent}{os.pathsep}{os.environ['PATH']}")
    a = argparse.Namespace(itsx_cache=str(tmp_path / "cache"), threads="1")
    work = tmp_path / "w"
    work.mkdir()
    log = open(work / "log", "w")
    rows = {f"S{i}": dict(sequence=_seq(200, i)) for i in range(5)}
    its, full = bt.itsx_cut(rows, work / "input.fasta", work, ["-t", "F"], a, log)
    assert set(its) == set(rows)
    rows["S9"] = dict(sequence=_seq(200, 9))
    its2, _ = bt.itsx_cut(rows, work / "input.fasta", work, ["-t", "F"], a, log)
    assert its2["S3"] == its["S3"] and "S9" in its2
    assert (tmp_path / "count").read_text().split() == ["5", "1"]       # the second run sent only S9
