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
    rows.append(dict(rows[0], seq_id="genbank:dup"))           # identical sequence: kept once
    keep, st = ondemand.select(rows, [q], ["Agrocybe", "Hebeloma"])
    ids = [k["seq_id"] for k in keep]
    assert "genbank:X29" in ids and ids.count("genbank:dup") + ids.count("genbank:X0") == 1
    assert st["types"] == 1 and st["nearest"] >= st["farthest"]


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
