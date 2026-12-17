"""Checks for the small tree and verdict helpers in scripts/place_queries.py."""
import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("place", ROOT / "scripts" / "place_queries.py")
place = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(place)


def test_parse_keeps_support_and_edge_numbers():
    root = place.parse_newick("((A:0.1{0},B:0.2{1})90/99:0.3{2},C:0.4{3}){4};")
    inner = root.children[0]
    assert inner.label == "90/99" and inner.edge == 2
    assert sorted(root.tips()) == ["A", "B", "C"]


def test_prune_joins_branches():
    root = place.parse_newick("((A:0.1,B:0.2):0.3,C:0.4);")
    root = place.prune_tip(root, "A")
    assert place.to_newick(root) == "(B:0.5,C:0.4)"


def test_edge_clades_point_away_from_outgroup():
    ec = place.edge_clades("((A:1{0},B:1{1}):1{2},OUT:1{3}){4};", "OUT")
    assert ec[2] == frozenset({"A", "B"})
    assert ec[3] == frozenset({"A", "B"})      # the outgroup's edge: the other side


def _info():
    def t(name, prov, role="ingroup"):
        return dict(name=name, provenance=prov, role=role, specimen="")
    return {"a1": t("Clitocybula oculus", "published"), "a2": t("Clitocybula oculus", "unknown"),
            "b1": t("Clitocybula abundans", "published"), "p1": t("Clitocybula sp. 'NSW01'", "sequence_derived"),
            "z1": t("Clitocybula azurea", "unknown")}


ROW = dict(far_from_references="no", lands_among="Clitocybula")


def test_same_as_needs_both_methods():
    info = _info()
    assert place.leaning(ROW, ["a1", "a2"], ["a1"], info).startswith("Same as Clitocybula oculus")
    assert place.leaning(ROW, ["a1"], [], info).startswith("Unresolved")


def test_two_documented_names_is_unresolved():
    assert place.leaning(ROW, ["a1", "b1"], ["a1", "b1"], _info()).startswith(
        "Unresolved: its group holds more than one documented species")


def test_undocumented_name_never_counts():
    assert "no Clitocybula azurea reference has independent evidence" in place.leaning(ROW, ["z1"], ["z1"], _info())


def test_alone_in_both_is_sister_but_distinct():
    assert place.leaning(ROW, [], [], _info()).startswith("Sister but distinct")


def test_provisional_merge():
    assert place.leaning(ROW, ["p1"], ["p1"], _info()).startswith("Same as provisional Clitocybula sp. 'NSW01'")


def test_documented_name_with_competing_undocumented_name_is_unresolved():
    info = _info()
    info["c1"] = dict(name="Clitocybula abundans", provenance="unknown", role="ingroup", specimen="")
    out = place.leaning(ROW, ["a1", "c1"], ["a1", "c1"], info)
    assert out.startswith("Unresolved: mPTP and ASAP group it with documented Clitocybula oculus")


def _ident(doc, anyp=None):
    return dict(doc=doc, any=anyp or dict(doc))


def test_identity_resolves_a_lumped_group():
    info = _info()
    info["c1"] = dict(name="Clitocybula abundans", provenance="unknown", role="ingroup", specimen="")
    ident = _ident({"Clitocybula oculus": 0.999}, {"Clitocybula oculus": 0.999, "Clitocybula abundans": 0.97})
    out = place.leaning(ROW, ["a1", "c1"], ["a1", "c1"], info, ident, 0.986)
    assert out.startswith("Same as Clitocybula oculus")


def test_identity_below_range_blocks_same_as():
    ident = _ident({"Clitocybula oculus": 0.95})
    out = place.leaning(ROW, ["a1"], ["a1"], _info(), ident, 0.986)
    assert out.startswith("Unresolved") and "below the calibrated range" in out


def test_close_to_two_species_is_unresolved():
    ident = _ident({"Clitocybula oculus": 0.995, "Clitocybula abundans": 0.99})
    out = place.leaning(ROW, ["a1", "b1"], ["a1", "b1"], _info(), ident, 0.986)
    assert out.startswith("Unresolved: within the calibrated identity range of more than one species")


def test_alone_but_close_to_documented_is_unresolved():
    out = place.leaning(ROW, [], [], _info(), _ident({"Clitocybula oculus": 0.995}), 0.986)
    assert out.startswith("Unresolved")
    out = place.leaning(ROW, [], [], _info(), _ident({"Clitocybula oculus": 0.95}), 0.986)
    assert out.startswith("Sister but distinct")


def test_partial_query_close_to_a_species_outside_its_group_is_unresolved():
    ident = _ident({"Clitocybula abundans": 1.0}, {"Clitocybula abundans": 1.0, "Clitocybula lacerata": 0.989})
    full = place.leaning(ROW, ["b1"], ["b1"], _info(), ident, 0.986)
    assert full.startswith("Same as Clitocybula abundans")
    short = place.leaning(ROW, ["b1"], ["b1"], _info(), ident, 0.986, partial=(230, 620))
    assert short.startswith("Unresolved: it covers only part of ITS") and "Clitocybula lacerata 98.9%" in short


def test_provisional_sister_inside_range_blocks_same_as():
    info = _info()
    info["i1"] = dict(name="Clitocybula sp. 'lacerata-IN01'", provenance="sequence_derived", role="ingroup", specimen="")
    ident = _ident({"Clitocybula oculus": 0.987},
                   {"Clitocybula oculus": 0.987, "Clitocybula sp. 'lacerata-IN01'": 1.0})
    out = place.leaning(ROW, ["a1", "i1"], ["a1", "i1"], info, ident, 0.986)
    assert out.startswith("Unresolved: within the calibrated identity range of more than one species")
    assert "lacerata-IN01" in out
    # far from the provisional: the documented name stands
    ident = _ident({"Clitocybula oculus": 0.999},
                   {"Clitocybula oculus": 0.999, "Clitocybula sp. 'lacerata-IN01'": 0.95})
    assert place.leaning(ROW, ["a1", "i1"], ["a1", "i1"], info, ident, 0.986).startswith("Same as Clitocybula oculus")


def test_provisional_only_group_still_same_as_provisional():
    ident = _ident({}, {"Clitocybula sp. 'NSW01'": 1.0})
    assert place.leaning(ROW, ["p1"], ["p1"], _info(), ident, 0.986).startswith("Same as provisional")


def test_provisional_inside_range_with_documented_sisters_below_range():
    """Donn, 2026-12-08: the methods lump IN01 with intervenosa and fuscostriata; identity decides."""
    info = _info()
    info["i1"] = dict(name="Clitocybula sp. 'lacerata-IN01'", provenance="sequence_derived", role="ingroup", specimen="")
    group = ["a1", "i1"]
    ident = _ident({"Clitocybula oculus": 0.975},
                   {"Clitocybula oculus": 0.975, "Clitocybula sp. 'lacerata-IN01'": 0.998})
    out = place.leaning(ROW, group, group, info, ident, 0.986)
    assert out.startswith("Same as provisional Clitocybula sp. 'lacerata-IN01'"), out
    assert "documented Clitocybula oculus (97.5%), below the range" in out
    # a provisional below the range too: still unresolved, as before
    ident = _ident({"Clitocybula oculus": 0.975},
                   {"Clitocybula oculus": 0.975, "Clitocybula sp. 'lacerata-IN01'": 0.97})
    assert place.leaning(ROW, group, group, info, ident, 0.986).startswith("Unresolved: mPTP and ASAP group it with documented")
    # two provisionals inside the range: unresolved, naming both
    info["n2"] = dict(name="Clitocybula sp. 'NSW01'", provenance="sequence_derived", role="ingroup", specimen="")
    ident = _ident({"Clitocybula oculus": 0.975}, {"Clitocybula oculus": 0.975, "Clitocybula sp. 'lacerata-IN01'": 0.998,
                                                    "Clitocybula sp. 'NSW01'": 0.99})
    out = place.leaning(ROW, group + ["n2"], group + ["n2"], info, ident, 0.986)
    assert out.startswith("Unresolved: within the calibrated identity range of more than one provisional species")
    # a partial query also near a described species elsewhere: unresolved
    ident = _ident({"Clitocybula oculus": 0.975}, {"Clitocybula oculus": 0.975, "Clitocybula sp. 'lacerata-IN01'": 0.998,
                                                    "Clitocybula abundans": 0.99})
    out = place.leaning(ROW, group, group, info, ident, 0.986, partial=(250, 600))
    assert out.startswith("Unresolved: it covers only part of ITS")


def test_one_provisional_written_two_ways_is_one_species():
    info = _info()
    info["q1"] = dict(name="Clitocybula sp. 'QUE01'", provenance="sequence_derived", role="ingroup", specimen="")
    info["q2"] = dict(name="Clitocybula sp. QUE01", provenance="sequence_derived", role="ingroup", specimen="")
    ident = _ident({}, {"Clitocybula sp. 'QUE01'": 1.0, "Clitocybula sp. QUE01": 0.998})
    out = place.leaning(ROW, ["q1", "q2", "a1"], ["q2", "a1"], info, _ident({"Clitocybula oculus": 0.95},
                        {"Clitocybula sp. 'QUE01'": 1.0, "Clitocybula sp. QUE01": 0.998, "Clitocybula oculus": 0.95}), 0.986)
    assert out.startswith("Same as provisional Clitocybula sp. 'QUE01'"), out


def test_two_provisionals_in_range_name_the_closest():
    """Rules 0.8.0 (iNat 417378280): PNW10 1 difference, AZ02 8, both above the general 98.41%."""
    info = _info()
    info["x1"] = dict(name="Ramaria sp. 'PNW10'", provenance="sequence_derived", role="ingroup", specimen="")
    info["y1"] = dict(name="Ramaria sp. 'AZ02'", provenance="sequence_derived", role="ingroup", specimen="")
    ident = dict(doc={}, any={"Ramaria sp. 'PNW10'": 0.9983, "Ramaria sp. 'AZ02'": 0.9898},
                 diffs={"Ramaria sp. 'PNW10'": (1, 592), "Ramaria sp. 'AZ02'": (6, 590)})
    out = place.leaning(ROW, ["x1", "y1"], ["x1", "y1"], info, ident, 0.9841)
    assert out.startswith("Unresolved: within the calibrated identity range of more than one provisional species")
    assert "Closest is Ramaria sp. 'PNW10': 1 adjusted difference over 592 compared bases" in out
    assert "Ramaria sp. 'AZ02' 6" in out
    # without difference counts (older callers) the reading is as before
    ident.pop("diffs")
    assert "Closest is" not in place.leaning(ROW, ["x1", "y1"], ["x1", "y1"], info, ident, 0.9841)


def test_wide_mixed_group_gets_a_note_but_keeps_its_verdict():
    info = _info()
    group = ["p1"]
    for i in range(9):
        info[f"m{i}"] = dict(name=f"Clitocybula species{i}", provenance="published" if i < 3 else "unknown",
                             role="ingroup", specimen="")
        group.append(f"m{i}")
    ident = _ident({f"Clitocybula species{i}": 0.90 for i in range(3)},
                   {**{f"Clitocybula species{i}": 0.90 for i in range(9)}, "Clitocybula sp. 'NSW01'": 0.995})
    out = place.leaning(ROW, group, group, info, ident, 0.9841)
    assert out.startswith("Same as provisional Clitocybula sp. 'NSW01'"), out
    assert "Note: mPTP's and ASAP's groups each hold 10 references under 10 names (3 documented species)" in out
    other = place.leaning(ROW, group, ["p1"], info, ident, 0.9841)
    assert "Note: mPTP's group holds 10 references under 10 names" in other and "ASAP" not in other.split("Note:")[1]
    # a small group: no note
    assert "Note:" not in place.leaning(ROW, ["p1"], ["p1"], info, _ident({}, {"Clitocybula sp. 'NSW01'": 0.995}), 0.9841)



def test_raxml_evaluate_runs_again_on_one_thread(tmp_path):
    """14 Dec 2026 (Mac, load 54 on 12 cores): raxml-ng stopped with "CPU core oversubscription detected"."""
    import sys
    script = tmp_path / "fake_raxml.py"
    script.write_text("import sys\n"
                      "t = sys.argv[sys.argv.index('--threads') + 1]\n"
                      "if t != '1':\n"
                      "    print('ERROR: CPU core oversubscription detected!', file=sys.stderr); sys.exit(1)\n"
                      "print('ok on', t)\n")
    with open(tmp_path / "log.txt", "w") as log:
        place.run_raxml_evaluate([sys.executable, script, "--evaluate"], log, 8)
    text = (tmp_path / "log.txt").read_text()
    assert "oversubscription" in text and "running it again on 1 thread" in text and "ok on 1" in text


def test_a_failed_step_names_the_program_and_its_error(tmp_path):
    import sys
    import pytest
    script = tmp_path / "boom.py"
    script.write_text("import sys; print('something went wrong', file=sys.stderr); sys.exit(3)\n")
    with open(tmp_path / "log.txt", "w") as log:
        with pytest.raises(place.StepFailed, match=r"stopped \(exit 3\): something went wrong"):
            place.run([sys.executable, script], log)


def test_weight_on_identical_references_is_summed(monkeypatch):
    """EPA-ng splits the weight among references with identical ITS; the summed share is reported."""
    from types import SimpleNamespace
    monkeypatch.setattr(place, "G", SimpleNamespace(name="Ramaria", neighbour_role="neighbour_not_genus"), raising=False)
    s, o = "ACGT" * 100, "TTGA" * 100
    monkeypatch.setattr(place, "ITS_SEQS", {"A": s, "B": s, "C": s, "D": o, "OUT": o})
    jtree = "((((A:0{0},B:0{1}):0{2},C:0{3}):0.1{4},D:0.2{5}):0.1{6},OUT:0.5{7}){8};"
    ec = place.edge_clades(jtree, "OUT")
    ref = place.RefTree("((((A:0,B:0):0,C:0)99/100:0.1,D:0.2)99/100:0.1,OUT:0.5);")
    info = {t: dict(name=f"Sp {t}", provenance="unknown", role="outgroup" if t == "OUT" else "ingroup", specimen="")
            for t in "A B C D OUT".split()}
    pq = dict(p=[[0, -1, 0.3, 0, 0.01], [1, -1, 0.25, 0, 0.01], [3, -1, 0.2, 0, 0.01], [2, -1, 0.15, 0, 0.01],
                 [4, -1, 0.05, 0, 0.01], [5, -1, 0.05, 0, 0.01]])
    row = place.placement_summary(pq, ec, ref, info)
    assert row["best_lwr"] == 0.3 and row["identical_refs"] == 3
    assert abs(row["identical_refs_weight"] - 0.95) < 1e-9    # edges 0-3 and the stem of A-C (4); not D (5)


def test_alone_but_inside_range_of_an_undocumented_record_is_unresolved():
    """Job 10 (14 Dec 2026): 99.6% to Rutstroemia sp. MK213356, mPTP and ASAP alone: not 'Sister but distinct'."""
    ident = dict(doc={"Rutstroemia punicae": 0.935}, any={"Rutstroemia punicae": 0.935, "Rutstroemia sp.": 0.9958},
                 diffs={}, tips={"Rutstroemia sp.": "MK213356.1"})
    info = dict(_info(), **{"MK213356.1": dict(name="Rutstroemia sp.", provenance="unknown", role="ingroup",
                                               specimen="", seq_id="genbank:MK213356.1")})
    out = place.leaning_with_identity([], [], info, ident, 0.9841)
    assert "Rutstroemia sp. (MK213356.1)" in out
    assert out.startswith("Unresolved") and "Rutstroemia sp." in out and "99.6%" in out
    ident["any"]["Rutstroemia sp."] = 0.97
    assert place.leaning_with_identity([], [], _info(), ident, 0.9841).startswith("Sister but distinct")


def test_weight_at_a_tip_on_a_zero_length_branch_is_summed(monkeypatch):
    """417378280 beside the one PNW10 tip: the weight was split over the three edges meeting at it."""
    from types import SimpleNamespace
    monkeypatch.setattr(place, "G", SimpleNamespace(name="Ramaria", neighbour_role="neighbour_not_genus"), raising=False)
    monkeypatch.setattr(place, "ITS_SEQS", {"P": "ACGT" * 50, "C": "TTGA" * 50, "D": "GGCA" * 50, "OUT": "CATG" * 50})
    jtree = "(((P:0.000001{0},C:0.05{1}):0.04{2},D:0.2{3}):0.1{4},OUT:0.5{5}){6};"   # IQ-TREE's minimum, not 0
    ec = place.edge_clades(jtree, "OUT")
    ref = place.RefTree("(((P:0.000001,C:0.05)99/100:0.04,D:0.2)99/100:0.1,OUT:0.5);")
    info = {t: dict(name=f"Sp {t}", provenance="unknown", role="outgroup" if t == "OUT" else "ingroup", specimen="")
            for t in "P C D OUT".split()}
    # edge, logL, lwr, distal, pendant: P's edge; C's edge at its top end (0.05 from C); the edge above (P,C) at its
    # lower end; and C's edge halfway (not at P's point)
    pq = dict(p=[[0, -1, 0.34, 0, 0.01], [1, -1, 0.33, 0.05, 0.01], [2, -1, 0.30, 0.0, 0.01], [1, -1, 0.03, 0.025, 0.01]])
    row = place.placement_summary(pq, ec, ref, info, place.tip_spots(jtree))
    assert row["identical_refs"] == 1 and abs(row["identical_refs_weight"] - 0.97) < 1e-9


def _pan_info():
    def t(name, prov):
        return dict(name=name, provenance=prov, role="ingroup", specimen="")
    return {"p1": t("Panaeolus papilionaceus", "published"), "v1": t("Panaeolus parvisporus", "type"),
            "r1": t("Panaeolus retirugis", "published"), "x1": t("Panaeolus xiaolanii", "published")}


def test_group_verdict_separates_members_below_the_range():
    """Rules 0.12.0: a group member below the range is not described as 'within range' (PP447501 smoke test)."""
    place.set_genus("panaeolus")
    try:
        ident = _ident({"Panaeolus papilionaceus": 1.0, "Panaeolus xiaolanii": 1.0,
                        "Panaeolus parvisporus": 0.992, "Panaeolus retirugis": 0.992})
        mates = ["p1", "v1", "r1", "x1"]
        out = place.leaning(ROW | dict(lands_among="Panaeolus"), mates, mates, _pan_info(), ident, 0.9966)
        assert out.startswith("Same as Panaeolus papilionaceus or Panaeolus parvisporus or Panaeolus retirugis "
                              "or Panaeolus xiaolanii (a group ITS can't split)")
        assert "within range of Panaeolus xiaolanii 100.0%" in out
        assert "Panaeolus parvisporus 99.2%, Panaeolus retirugis 99.2% are below the range here but in the same group" in out
    finally:
        place.set_genus("clitocybula")


def test_doubtful_record_is_not_a_rival_but_is_named():
    """Rules 0.12.0: a record in doubtful_names.tsv neither blocks nor supports, and the verdict lists it."""
    info = _info()
    info["c1"] = dict(name="Clitocybula abundans", provenance="unknown", role="ingroup", specimen="",
                      name_doubtful=True)
    hits = [(0.999, 1.0, "a1", None), (1.0, 1.0, "c1", None)]
    ident = place.name_identity(hits, info)
    assert "Clitocybula abundans" not in ident["any"] and ident["doubtful"] == {"c1": ("Clitocybula abundans", 1.0)}
    out = place.leaning(ROW, ["a1", "c1"], ["a1", "c1"], info, ident, 0.986)
    assert out.startswith("Same as Clitocybula oculus")
    note = place.doubtful_note(ident, 0.986)
    assert "Not counted as rivals: c1 filed as Clitocybula abundans (100.0%)" in note
    assert place.doubtful_note(ident, 1.01) == ""


def test_six_locus_tree_names_a_separated_species(monkeypatch, tmp_path):
    """Rules 0.12.0: Unresolved by ITS, inside a separated species' supported six-locus clade and in range -> Same as."""
    import sys
    sys.path.insert(0, str(ROOT / "scripts"))
    import place_multilocus as PM
    place.set_genus("panaeolus")
    try:
        x = "Panaeolus acuminatus"
        assert x in place.separated_species()
        reading = dict(status="placed", names=[x], documented_in_clade=9, clade_size=9, sh_alrt=97.0)
        monkeypatch.setattr(PM, "place", lambda *a, **k: dict(reading))
        unres = "Unresolved: within the calibrated identity range of more than one species (A, B)"
        ident = _ident({x: 0.998, "Panaeolus rickenii": 0.998})
        out = place.six_locus_verdict(unres, "ACGT", ident, 0.9966, tmp_path)
        assert out.startswith(f"Same as {x}: by ITS alone it is unresolved (within the calibrated")
        assert "SH-aLRT 97" in out and "species_on_tree.tsv" in out
        # guard: ITS not in range of a documented acuminatus -> stays Unresolved
        assert place.six_locus_verdict(unres, "ACGT", _ident({x: 0.99}), 0.9966, tmp_path) == unres
        # weak clade, or a species the tree does not separate -> stays Unresolved
        monkeypatch.setattr(PM, "place", lambda *a, **k: dict(reading, sh_alrt=60.0))
        assert place.six_locus_verdict(unres, "ACGT", ident, 0.9966, tmp_path) == unres
        monkeypatch.setattr(PM, "place", lambda *a, **k: dict(reading, names=["Panaeolus papilionaceus"]))
        assert place.six_locus_verdict(unres, "ACGT", _ident({"Panaeolus papilionaceus": 1.0}), 0.9966, tmp_path) == unres
        # a verdict that is not Unresolved is never touched
        assert place.six_locus_verdict("Same as Y: z", "ACGT", ident, 0.9966, tmp_path) == "Same as Y: z"
    finally:
        place.set_genus("clitocybula")


def test_tree_position_names_the_branch_by_its_smaller_side():
    # EPA-ng's jplace: fields and tree with edge numbers; the query's best spot (weight 0.7) is edge 2, above (A,B).
    jp = {"fields": ["edge_num", "likelihood", "like_weight_ratio", "distal_length", "pendant_length"],
          "tree": "((A:1{0},B:1{1}):0.4{2},(C:1{3},(D:1{4},E:1{5}):1{6}):1{7}){8};"}
    by_name = {"Q_1": {"p": [[7, -10, 0.3, 0.5, 0.2], [2, -9, 0.7, 0.1, 0.05]]}}
    pos = place.tree_positions(jp, by_name, ["Q_1", "Q_missing"], ["A", "B", "C", "D", "E", "F"], "a" * 64, "b" * 64,
                               {"Q_1": "ACG-T"})
    p = pos["Q_1"]
    assert p["side_tips"] == ["A", "B"] and p["edge_length"] == 0.4
    assert p["side_distance"] == 0.1          # distal_length is measured from the lower (A,B) end
    assert p["pendant_length"] == 0.05 and p["lwr"] == 0.7
    assert p["absent_tips"] == ["F"]          # in tree.treefile but not in the placement tree (left out with --hide)
    assert p["aligned_sequence"] == "ACG-T"
    assert "Q_missing" not in pos
    # When the lower side is the bigger one, the branch is named from the other side and the distance flips.
    by_name = {"Q_1": {"p": [[6, -9, 1.0, 0.25, 0.0]]}}
    jp2 = {**jp, "tree": "(A:1{0},(B:1{1},(C:1{2},(D:1{3},E:1{4}):1{5}):1{6}):1{7}){8};"}
    p2 = place.tree_positions(jp2, by_name, ["Q_1"], ["A", "B", "C", "D", "E"], "a" * 64, "b" * 64, {})["Q_1"]
    assert p2["side_tips"] == ["A", "B"] and p2["side_distance"] == 0.75


def _mutate(seq, positions):
    swap = {"A": "C", "C": "G", "G": "T", "T": "A"}
    s = list(seq)
    for i in positions:
        s[i] = swap[s[i]]
    return "".join(s)


def _gap_case(monkeypatch, rival_copies_x=False):
    """Rules 0.15.0 (iNat 395630179, Lactarius): the query is identical to a documented X; X's references differ
    from each other by at most 1 base in 600, and the rival R (inside the 98.41% threshold) is 8 bases away."""
    import random
    rnd = random.Random(7)
    base = "".join(rnd.choice("ACGT") for _ in range(600))
    seqs = {"x1": base, "x2": _mutate(base, [10]), "x3": _mutate(base, [20]), "x4": _mutate(base, [20, 30]),
            "r1": _mutate(base, range(100, 580, 60)), "r2": _mutate(base, list(range(100, 580, 60)) + [5])}
    if rival_copies_x:
        seqs["r3"] = seqs["x2"]                 # a record filed under R with an X sequence (a mislabel)
    monkeypatch.setattr(place, "ITS_SEQS", seqs)
    monkeypatch.setattr(place, "GAP_CHECK", True)
    place._dist.__defaults__[0].clear()
    info = {t: dict(name="Lactarius cinereus" if t.startswith("x") else "Lactarius blennius",
                    provenance="published", role="ingroup", specimen="") for t in seqs}
    hits = sorted(((place.align_and_score(base, s).identity, 1.0, t, None) for t, s in seqs.items()), reverse=True)
    ident = place.name_identity(hits, info)
    mates = sorted(seqs)
    return place.leaning_with_identity(mates, mates, info, ident, 0.9841)


def test_clear_gap_names_the_species_on_the_fly(monkeypatch):
    out = _gap_case(monkeypatch)
    assert out.startswith("Same as Lactarius cinereus:"), out
    assert "clear gap separates them" in out and "Lactarius blennius" in out


def test_no_gap_when_a_rival_record_matches_the_species(monkeypatch):
    out = _gap_case(monkeypatch, rival_copies_x=True)
    assert out.startswith("Unresolved:") and "No clear gap" in out, out


def test_gap_check_is_off_for_curated_genera(monkeypatch):
    real = place.leaning_with_identity
    out = _gap_case(monkeypatch)
    assert out.startswith("Same as")          # _gap_case switches it on; now check the switch itself
    monkeypatch.setattr(place, "GAP_CHECK", False)
    seqs = place.ITS_SEQS
    info = {t: dict(name="Lactarius cinereus" if t.startswith("x") else "Lactarius blennius",
                    provenance="published", role="ingroup", specimen="") for t in seqs}
    hits = sorted(((place.align_and_score(seqs["x1"], s).identity, 1.0, t, None) for t, s in seqs.items()),
                  reverse=True)
    out = real(sorted(seqs), sorted(seqs), info, place.name_identity(hits, info), 0.9841)
    assert out.startswith("Unresolved:") and "No clear gap" not in out


def test_name_only_from_an_undocumented_record_says_so():
    """Rules 0.16.1 (Pluteus 'plautus-PNW09'): 100% to KF306033 filed as P. plautus without evidence for the name;
    the documented P. plautus is 89.9%. The reason says the name comes from that record, not 'described species'."""
    info = {"U1": dict(name="Pluteus plautus", provenance="unknown", role="ingroup", specimen="",
                       seq_id="genbank:KF306033.1"),
            "P1": dict(name="Pluteus sp. 'PNW09'", provenance="sequence_derived", role="ingroup", specimen="",
                       seq_id="genbank:PV469500.1"),
            "D1": dict(name="Pluteus plautus", provenance="published", role="ingroup", specimen="",
                       seq_id="genbank:FJ774076.1")}
    ident = dict(doc={"Pluteus plautus": 0.899}, any={"Pluteus plautus": 1.0, "Pluteus sp. 'PNW09'": 1.0},
                 diffs={}, tips={"Pluteus plautus": "U1", "Pluteus sp. 'PNW09'": "P1"})
    out = place.leaning_with_identity(["U1", "P1"], ["U1", "P1"], info, ident, 0.9841)
    assert out.startswith("Unresolved")
    assert "closest described species" not in out
    assert "record filed as Pluteus plautus without independent evidence for the name (KF306033.1)" in out
    assert "closest documented Pluteus plautus is 89.9%, outside its group" in out
