"""Turn one placement run into an mv-placement-result/1 object, the answer the website stores.

The contract is defined by the website (mycoview-website, explorer/contract/placement.js). The
website refuses a result unless every verdict shows its evidence, every nearest reference says
where its name comes from, names with no independent evidence are never counted as support, and
every method and program is credited with its version and citation. This module builds exactly
that from the files scripts/place_queries.py writes (results.tsv, query_details.json,
run_info.json), plus the genus check from scripts/find_genus.py.

Every evidence item links to a plain-language explanation for learners
(docs/reading-a-result.md), one section per number.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
from pathlib import Path

from . import RULES_VERSION, __version__
from .provenance import Provenance, counts_as_support

RESULT_CONTRACT = "mv-placement-result/1"
JOB_CONTRACT = "mv-placement-job/1"
ENGINE_NAME = "mycoview-placement"
DOCS_BASE = "https://github.com/donnbialik/mycoview-placement/blob/{ref}/docs/reading-a-result.md"

# Shown with every result (decision of 7 Dec 2026, Atlas design, docs/atlas/DESIGN.md in mycoview-website):
# ASAP and mPTP propose partitions of the data. They can find population structure as readily as species, so their
# groupings are exploratory readings, not species delimitation, and a verdict never renames or merges anything.
EXPLORATORY_NOTE = ("The verdict is an exploratory reading. ASAP and mPTP propose groupings of the sequences; such "
                    "methods can split populations as readily as species, so a grouping is not a species "
                    "delimitation. Treat \"matches\", \"same as\" and \"possibly new\" as leads to check with "
                    "specimens, morphology and other evidence, not as conclusions.")

# the website's verdict words (VERDICTS in placement.js)
VERDICTS = ("matches_known", "merge_with_provisional", "new_candidate", "unresolved")
# the website's provenance words (PROVENANCE in placement.js)
CONTRACT_PROVENANCE = {
    "type": "type_material",
    "published": "published",
    "expert_vouchered": "expert_vouchered",
    "expert_unvouchered": "expert_unvouchered",
    # no word of its own on the website yet: shown as expert_unvouchered with provenance_detail
    "specialist_unvouchered": "expert_unvouchered",
    "sequence_derived": "sequence_derived",
    "pipeline_override": "sequence_derived",   # written by an automated tool: never support either way
    "unknown": "unknown",
}


def verdict_code(leaning: str) -> str:
    """The website's verdict for one of place_queries.py's leanings.

    The leanings follow the spec's verdict table and always start with one of these phrases:
      "Same as provisional ..."           -> merge_with_provisional
      "Same as X ..." / "Same as A or B"  -> matches_known (a pair or group ITS can't split names all)
      "Sister but distinct ..."           -> new_candidate
      "Not <genus> ..."                   -> unresolved (it is not this genus; the reason says so)
      "Unresolved ..." or anything else   -> unresolved
    """
    s = (leaning or "").strip()
    if s.startswith("Same as provisional"):
        return "merge_with_provisional"
    if s.startswith("Same as "):
        return "matches_known"
    if s.startswith("Sister but distinct"):
        return "new_candidate"
    return "unresolved"


def contract_provenance(p: str) -> str:
    return CONTRACT_PROVENANCE.get(p, "unknown")


def accession(seq_id: str) -> str:
    """genbank:EU623761.1 -> EU623761.1; unite:UDB... -> UDB...; others (inat:123) kept whole."""
    return seq_id.split(":", 1)[1] if seq_id.startswith(("genbank:", "unite:")) else seq_id


def _support(p: str, role: str) -> bool:
    if role != "ingroup":          # outgroup and labelled neighbours never count as support
        return False
    try:
        return counts_as_support(Provenance(p))
    except ValueError:
        return False


def _pct(x) -> str:
    return "" if x is None or x == "" else f"{100 * float(x):.2f}%"


def _identical_where(row) -> str:
    n = str(row.get("identical_refs") or "")
    return (f"next to the {n} references with identical ITS" if n.isdigit() and int(n) > 1
            else "touching the nearest reference")


def _spots(row) -> str:
    n, w = row.get("placements_for_95pct", "?"), row.get("weight_in_spots")
    try:
        if w not in (None, "") and float(w) < 0.95:
            return f"the {n} spot(s) EPA-ng kept hold only {_pct(w)} (the rest is spread over spots it dropped)"
    except ValueError:
        pass
    return f"{n} spot(s) hold 95%"


def sha16(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()[:16]


# ----------------------------------------------------------------------------- credits

CITATIONS = {
    "adjusted identity": ("Adjusted identity as in MycoBLAST (Stephen Russell, Mycota Lab), computed as in "
                          "J. Walker's adjusted-identity package (https://github.com/joshuaowalker/adjusted-identity); "
                          "MycoView reimplementation, docs/identity-parity.md"),
    "edlib": "Šošić M., Šikić M. 2017. Edlib. Bioinformatics 33: 1394-1395. doi:10.1093/bioinformatics/btw753",
    "MAFFT": "Katoh K., Standley D.M. 2013. MAFFT version 7. Mol. Biol. Evol. 30: 772-780. doi:10.1093/molbev/mst010",
    "trimAl": ("Capella-Gutiérrez S., Silla-Martínez J.M., Gabaldón T. 2009. trimAl. Bioinformatics 25: 1972-1973. "
               "doi:10.1093/bioinformatics/btp348"),
    "RAxML-NG": "Kozlov A.M. et al. 2019. RAxML-NG. Bioinformatics 35: 4453-4455. doi:10.1093/bioinformatics/btz305",
    "EPA-ng": "Barbera P. et al. 2019. EPA-ng. Syst. Biol. 68: 365-369. doi:10.1093/sysbio/syy054",
    "gappa": "Czech L., Barbera P., Stamatakis A. 2020. Genesis and Gappa. Bioinformatics 36: 3263-3265. doi:10.1093/bioinformatics/btaa070",
    "mPTP": "Kapli P. et al. 2017. Multi-rate Poisson tree processes. Bioinformatics 33: 1630-1638. doi:10.1093/bioinformatics/btx025",
    "EPA-PTP approach": ("Zhang J., Kapli P., Pavlidis P., Stamatakis A. 2013. A general species delimitation method "
                         "with applications to phylogenetic placements. Bioinformatics 29: 2869-2876. doi:10.1093/bioinformatics/btt499"),
    "ASAP": ("Puillandre N., Brouillet S., Achaz G. 2021. ASAP: assemble species by automatic partitioning. "
             "Mol. Ecol. Resour. 21: 609-620. doi:10.1111/1755-0998.13281; includes BIONJ (Gascuel O. 1997. "
             "Mol. Biol. Evol. 14: 685-695. doi:10.1093/oxfordjournals.molbev.a025808)"),
    "IQ-TREE": ("Wong T.K.F. et al. 2026. IQ-TREE 3. Mol. Biol. Evol. msag117. doi:10.1093/molbev/msag117; with "
                "ModelFinder (Kalyaanamoorthy S. et al. 2017. Nat. Methods 14: 587-589. doi:10.1038/nmeth.4285), "
                "UFBoot2 (Hoang D.T. et al. 2018. Mol. Biol. Evol. 35: 518-522. doi:10.1093/molbev/msx281) and "
                "SH-aLRT (Guindon S. et al. 2010. Syst. Biol. 59: 307-321. doi:10.1093/sysbio/syq010)"),
    "ITSx": ("Bengtsson-Palme J. et al. 2013. ITSx. Methods Ecol. Evol. 4: 914-919. doi:10.1111/2041-210X.12073; "
             "uses HMMER (Eddy S.R. 2011. PLoS Comput. Biol. 7: e1002195. doi:10.1371/journal.pcbi.1002195)"),
    "NCBI RefSeq fungal ITS": ("Schoch C.L. et al. 2014. Finding needles in haystacks: linking scientific names, "
                               "reference specimens and molecular data for Fungi. Database 2014: bau061. "
                               "doi:10.1093/database/bau061 (NCBI RefSeq Targeted Loci, BioProject PRJNA177353)"),
    "NCBI BLAST": ("Johnson M. et al. 2008. NCBI BLAST: a better web interface. Nucleic Acids Res. 36: W5-W9. "
                   "doi:10.1093/nar/gkn201; megablast: Zhang Z., Schwartz S., Wagner L., Miller W. 2000. A greedy "
                   "algorithm for aligning DNA sequences. J. Comput. Biol. 7: 203-214. doi:10.1089/10665270050081478"),
    "rank thresholds": ("Vu D. et al. 2019. Large-scale generation and analysis of filamentous fungal DNA barcodes "
                        "boosts coverage for kingdom fungi and reveals thresholds for fungal species and higher taxon "
                        "delimitation. Stud. Mycol. 92: 135-154. doi:10.1016/j.simyco.2018.05.001"),
    "MycoView type supplement": ("MycoView's own type sequences for names NCBI's curated set lacks, from the curated "
                                 "reference sets (scripts/build_type_supplement.py; NCBI curated-set review, 15 Dec 2026)"),
    "genus reliability table": ("NCBI curated-set review, 15 Dec 2026 (scripts/refseq_review): every record of NCBI's "
                                "set tested with its own species left out, using the tool's own rules"),
    "per-family genus cut-offs": ("Vu D., Nilsson R.H., Verkley G.J.M. 2022. dnabarcoder: an open-source software "
                                  "package for analysing and predicting DNA sequence similarity cutoffs for fungal "
                                  "sequence identification. Mol. Ecol. Resour. 22: 2793-2809. doi:10.1111/1755-0998.13651 "
                                  "(their method; MycoView's own simpler implementation, scripts/refseq_review/family_cutoffs.py)"),
    ENGINE_NAME: "MycoView placement engine, https://github.com/donnbialik/mycoview-placement (BSD 3-Clause)",
}
ASAP_SOURCE = "command-line C source, iTaxoTools ASAPy commit 7cd38ba"


def _version(text: str, fallback: str = "") -> str:
    m = re.search(r"v?(\d+\.\d+(?:\.\d+)?(?:\.rev\d+)?)", text or "")
    return m.group(1) if m else (fallback or "unknown")


def methods(run_info: dict, build_info: dict, edlib_version: str) -> list[dict]:
    """Every method and program behind the verdict, with versions read from this run's own records:
    run_info.json for the placement step, the tree's build_info.json for how the reference tree was made."""
    prog = run_info.get("programs", {})
    bprog = build_info.get("programs", {})
    rows = [
        (ENGINE_NAME, f"{__version__} (rules {RULES_VERSION})", "this engine: verdict rules and evidence summary"),
        ("adjusted identity", f"MycoView identity rules {RULES_VERSION}", "identity to every reference"),
        ("edlib", edlib_version, "identity alignment"),
        ("MAFFT", _version(prog.get("MAFFT", "")), "fitting the query into the reference alignment (--addfragments)"),
        ("trimAl", _version(prog.get("trimAl", "")), "keeping the same alignment columns as the tree"),
        ("RAxML-NG", _version(prog.get("RAxML_NG", "")), "model parameters for placement"),
        ("EPA-ng", _version(prog.get("EPA_ng", "")), "placement on the reference tree"),
        ("gappa", _version(prog.get("gappa", "")), "grafting the placement onto the tree; EDPL"),
        ("mPTP", _version(prog.get("mPTP", "")), "species groups from the tree"),
        ("EPA-PTP approach", "2013", "placement followed by PTP species delimitation"),
    ]
    if isinstance(run_info.get("asap"), dict):
        rows.append(("ASAP", ASAP_SOURCE, "species groups from distances"))
    rows += [
        ("IQ-TREE", _version(bprog.get("IQ-TREE", "")), f"building the reference tree ({build_info.get('built', '?')[:10]})"),
        ("ITSx", _version(bprog.get("ITSx", "")), "cutting out the ITS region of the references"),
    ]
    if "MAFFT" in bprog:
        rows.append(("MAFFT", _version(bprog["MAFFT"]) + " (L-INS-i, reference alignment)", "aligning the references"))
    out = []
    for name, ver, use in rows:
        out.append(dict(name=name, version=str(ver) or "unknown", citation=CITATIONS[name], used_for=use))
    return out


# ----------------------------------------------------------------------------- evidence

def _link(ref: str, anchor: str) -> str:
    return DOCS_BASE.format(ref=ref) + "#" + anchor


def evidence(row: dict, det: dict, screen_row: dict | None, calibration: dict, genus: str, ref: str,
             identity_options: dict) -> list[dict]:
    ev = []
    if screen_row:
        ev.append(dict(
            method="Genus check: adjusted identity to every genus the tool has built",
            result=(f"Closest genus: {screen_row['candidate_genus']}. Best per genus: {screen_row['by_genus'] or 'none'}. "
                    f"Closest single reference: {screen_row['closest_reference']}."),
            explanation_url=_link(ref, "genus-check")))
    partial = det.get("partial")
    ev.append(dict(
        method="Query sequence",
        result=(f"{row.get('aligned_bases', '?')} bases fitted into the reference alignment"
                + ("; it was read in reverse and turned around" if row.get("reversed") == "yes" else "")
                + (f"; it covers only part of ITS ({partial['query_bases']} of about "
                   f"{partial['median_reference_bases']} bases), so the stricter partial-sequence rule applies"
                   if partial else "; full length")),
        explanation_url=_link(ref, "query-sequence")))
    ev.append(dict(
        method="Placement on the reference tree (EPA-ng)",
        result=(f"Lands {row.get('landing', '?')}; among {row.get('lands_among', '?')}. "
                f"Best spot holds {_pct(row.get('best_lwr'))} of the placement weight"
                + (f"; the spots {_identical_where(row)} hold {_pct(row['identical_refs_weight'])} together "
                   f"(EPA-ng splits the weight among spots that meet at one point, such as the branches around "
                   f"a reference on a branch of length zero, or among identical references; this is the share "
                   f"that points at that sequence)"
                   if row.get("identical_refs_weight") not in (None, "") else "")
                + "; "
                f"{_spots(row)}. EDPL {_num(row.get('edpl'))}. "
                f"Pendant length {row.get('pendant_length', '?')}; above {det.get('pendant_cutoff')} it would "
                f"count as fitting nowhere well. "
                f"Smallest well-supported group holding every likely spot: {row.get('home_clade', '?')}"
                + (f" (support SH-aLRT/UFBoot {row['home_clade_support']})" if row.get("home_clade_support") else "")
                + "."),
        explanation_url=_link(ref, "placement")))
    if row.get("genus_check_text"):
        ev.append(dict(
            method="Is it this genus? (the tree's other genera)",
            result=row["genus_check_text"],
            explanation_url=_link(ref, "genus-membership")))
    ev.append(dict(
        method="Species groups from the tree (mPTP on the tree with the query grafted in)",
        result=_group_text(row.get("mptp_group"), row.get("mptp_group_size")),
        explanation_url=_link(ref, "mptp")))
    ev.append(dict(
        method="Species groups from distances (ASAP, best-scoring grouping decides)",
        result=(_group_text(row.get("asap_group"), row.get("asap_group_size"))
                + (f" Second-best grouping: {_group_text(row.get('asap_second_best_group'), row.get('asap_second_best_group_size'))}"
                   if row.get("asap_second_best_group") else "")),
        explanation_url=_link(ref, "asap")))
    cut = det.get("identity_range_lower_bound")
    near = det.get("nearest", [])[:3]
    near_text = "; ".join(f"{_pct(n['identity'])} {n['name']} {accession(n['seq_id'])} [{n['provenance']}]" for n in near)
    boundary = ("Substitutions between two repeats are counted (option on; the identity range was calibrated "
                "with it off). " if identity_options.get("count_boundary_substitutions") else "")
    ev.append(dict(
        method="Adjusted identity (MycoBLAST rules) to every reference",
        result=(boundary + f"Closest: {near_text or 'none'}. "
                + ((f"General fungal species threshold (Vu et al. 2019): {_pct(cut)} or more; not calibrated for this group."
                    if calibration.get("source") == "general" else f"{genus}'s calibrated same-species range is {_pct(cut)} or more.")
                   if cut else "No calibration for this genus: identity shown, not used in the verdict.")),
        explanation_url=_link(ref, "identity")))
    acc = calibration.get("accuracy_by_verdict", {})
    if acc:
        parts = []
        for k, v in acc.items():
            if k == "Unresolved":
                parts.append(f"{v.get('n', 0)} test(s) ended Unresolved")
                continue
            ci = v.get("right_pct_95ci")
            parts.append(f"{k}: {v.get('right', 0)} right, {v.get('wrong', 0)} wrong, {v.get('unresolved', 0)} "
                         f"unresolved of {v.get('n', 0)}" + (f" (right {ci[0]}-{ci[1]}%, 95% interval)" if ci else ""))
        ev.append(dict(
            method=f"How often the tool was right on {genus} (benchmark: hide a known sequence, put it back)",
            result="; ".join(parts) + ".",
            explanation_url=_link(ref, "benchmark")))
    return ev


def _num(x) -> str:
    try:
        f = float(x)
    except (TypeError, ValueError):
        return "not available"
    return "not available" if f != f else f"{f:.4g}"


def _group_text(group, size) -> str:
    if not group:
        return "not run"
    if str(group).startswith("not run"):
        return str(group)
    if str(group).startswith("alone"):
        return "Keeps it on its own (its own species group)."
    return f"Groups it with {int(size) - 1 if str(size).isdigit() else '?'} references: {group}."


# ----------------------------------------------------------------------------- nearest

def nearest(det: dict, k: int = 5) -> list[dict]:
    """The closest references by identity, plus the best documented reference of each name the verdict
    rests on. Every one says where its name comes from and whether it counts as support."""
    picked, seen = [], set()

    def add(n, why):
        if n["seq_id"] in seen:
            return
        seen.add(n["seq_id"])
        p = n["provenance"]
        role = n.get("role", "ingroup")
        picked.append(dict(
            name=n["name"], accession=accession(n["seq_id"]), provenance=contract_provenance(p),
            counts_as_support=_support(p, role),
            identity=n.get("identity"), query_covered=n.get("query_covered"),
            role=role, specimen=n.get("specimen", ""), source_url=n.get("source_url", ""),
            name_as_filed=n.get("name_as_filed", n["name"]), why_listed=why,
            **({"provenance_detail": p} if contract_provenance(p) != p else {}),
            **({"identical_copies": [accession(c["seq_id"]) for c in n["identical_copies"]]}
               if n.get("identical_copies") else {})))

    for n in det.get("nearest", [])[:k]:
        add(n, "closest by identity")
    for n in det.get("closest_documented", []):     # rules 0.16.0: always, whatever the verdict
        add(n, "closest documented species")
    lean = det.get("leaning", "")
    for name, n in det.get("best_documented_per_name", {}).items():
        if name in lean:
            add(n, "closest documented reference of a name in the verdict")
    return picked


# ----------------------------------------------------------------------------- learn mode

def closest_documented_note(leaning: str, det: dict) -> str:
    """Rules 0.16.0: the closest species anchored by a documented record (type, publication, expert), added to
    the reason when the verdict does not already rest on it. A reading crowded by provisional or undocumented
    records (Pluteus 'plautus-PNW09': its closest names were two misfiled records and many provisionals) then
    still says which described species it is nearest to, and how far away."""
    docs = det.get("closest_documented") or []
    if not docs or verdict_code(leaning) == "matches_known" or docs[0]["name"] in leaning:
        return ""
    tag = {"type": ", type", "type_material": ", type"}
    listed = ", ".join(f"{d['name']} {100 * float(d.get('identity') or 0):.1f}% ({d['seq_id'].split(':', 1)[-1]}"
                       f"{tag.get(d['provenance'], '')})" for d in docs)
    return (f" Closest documented species (a type, publication or expert identification backs the name): {listed}.")


def _with_note(text: str, note: str) -> str:
    if not note:
        return text
    t = (text or "").rstrip()
    return t + ("" if t.endswith(".") else ".") + note


def walkthrough(q: dict) -> list[dict]:
    """Learn mode: the same evidence as a short guided walk, a question before each answer."""
    by = {e["method"].split(" (")[0].split(":")[0]: e for e in q["evidence"]}
    steps = [
        ("Which genus is it closest to?", by.get("Genus check")),
        ("Is the sequence long enough to judge?", by.get("Query sequence")),
        ("Where does it land on the tree?", by.get("Placement on the reference tree")),
        ("Which species group does the tree put it in?", by.get("Species groups from the tree")),
        ("Do DNA distances group it the same way?", by.get("Species groups from distances")),
        ("How close is it to named references, and are those names documented?", by.get("Adjusted identity")),
    ]
    out = [dict(question=qq, answer=e["result"], explanation_url=e.get("explanation_url"))
           for qq, e in steps if e]
    out.append(dict(question="Putting it together, what do these exploratory readings suggest?", answer=q["verdict_reason"]))
    return out


# ----------------------------------------------------------------------------- the whole result

def build_result(job: dict, labels: list[str], results_rows: list[dict], details: list[dict], run_info: dict,
                 build_info: dict, calibration: dict, genus_dir: Path, screen_rows: dict, edlib_version: str,
                 commit: str = "", paper_files: list[dict] | None = None, notes: list[str] | None = None,
                 hidden: dict | None = None) -> dict:
    """labels[i] is the label the person gave query i+1 (submitted to place_queries.py as ">i+1", which
    names it Q_<n>_<i+1>). hidden: label -> (tip, how) for sequences that are themselves references."""
    hidden = hidden or {}
    ref = commit or "main"
    genus = run_info.get("genus", "")
    det_by_query = {d["query"]: d for d in details}
    learn = bool((job.get("options") or {}).get("learn_mode"))
    identity_options = run_info.get("identity_options", {})
    queries = []
    for row in results_rows:
        n = int(row["query"].split("_", 2)[2])
        label = labels[n - 1]
        det = det_by_query[row["query"]]
        ev = evidence(row, det, screen_rows.get(label), calibration, genus, ref, identity_options)
        if label in hidden:
            tip, how = hidden[label]
            ev.insert(0, dict(
                method="Same record as a reference",
                result=(f"This sequence ({how}) is already reference {tip} in the {genus} tree. That reference was "
                        f"left out of the tree, the alignment and the identity comparison for this sequence, as the "
                        f"benchmark does, so it is judged against the other references and not against itself."),
                explanation_url=_link(ref, "same-record-as-a-reference")))
        q = dict(
            label=label,
            verdict=verdict_code(row["leaning"]),
            verdict_reason=_with_note(row["leaning"], closest_documented_note(row["leaning"], det)),
            evidence=ev,
            nearest=nearest(det),
        )
        if learn:
            q["walkthrough"] = walkthrough(q)
        queries.append(q)
    files = {f: sha16(genus_dir / f) for f in ("refset.tsv", "tree/tree.treefile", "tree/tips.tsv",
                                                 "name_corrections.tsv", "provenance_corrections.tsv", "doubtful_names.tsv",
                                                 "multilocus/species_on_tree.tsv", "benchmark/calibration.json") if (genus_dir / f).exists()}
    result = dict(
        contract=RESULT_CONTRACT,
        engine=dict(name=ENGINE_NAME, version=__version__, rules_version=RULES_VERSION,
                    **({"commit": commit} if commit else {})),
        reference_set=dict(
            genus=genus,
            version=(f"{genus_dir.name} tree {files.get('tree/tree.treefile', '?')}, refset {files.get('refset.tsv', '?')}, "
                     f"calibration {files.get('benchmark/calibration.json', 'none')}, rules {RULES_VERSION}"),
            tips=build_info.get("tips"), tree_built=build_info.get("built"), files_sha256_16=files),
        methods=methods(run_info, build_info, edlib_version),
        options=dict(job.get("options") or {}),
        queries=queries,
        run=dict(started=run_info.get("built"), seed=run_info.get("seed"),
                 placement_model=run_info.get("placement_model"), mptp_minbr=run_info.get("mptp_minbr"),
                 calibration=run_info.get("calibration")),
    )
    if paper_files is not None:
        result["paper_files"] = paper_files
    result["notes"] = [EXPLORATORY_NOTE] + list(notes or [])
    return result


def merge_results(job: dict, parts: list[dict], queries: list[dict], orient_version: str, edlib_version: str,
                  commit: str = "", paper_files: list[dict] | None = None, notes: list[str] | None = None,
                  auto: bool = False) -> dict:
    """One result from the per-tree results of a job (one per genus tree used), plus the sequences no tree
    fitted. queries is already in the job's order."""
    seen, ms = set(), []
    for part in parts:
        for m in part["methods"]:
            key = (m["name"], m["version"], m.get("used_for"))
            if key not in seen:
                seen.add(key)
                ms.append(m)
    if not parts:
        ms = [dict(name=n, version=str(v), citation=CITATIONS[n], used_for=u) for n, v, u in (
            (ENGINE_NAME, f"{__version__} (rules {RULES_VERSION})", "this engine: choosing where to look"),
            ("adjusted identity", f"MycoView identity rules {RULES_VERSION}", "identity to every reference"),
            ("edlib", edlib_version, "identity alignment"))]
    if orient_version:
        ms += [dict(name="NCBI RefSeq fungal ITS", version=orient_version.split("; +")[0][:100], citation=CITATIONS["NCBI RefSeq fungal ITS"],
                    used_for="finding the family and genus (orientation)"),
               dict(name="rank thresholds", version="Vu et al. 2019 (genus 94.3%, family 88.5%, order 81.2%)",
                    citation=CITATIONS["rank thresholds"], used_for="naming a rank only when the best match reaches it"),
               dict(name="genus reliability table", version="2026-12-15", citation=CITATIONS["genus reliability table"],
                    used_for="saying how often a genus call at that identity is right")]
        if "MycoView type supplement" in orient_version:
            ms.append(dict(name="MycoView type supplement", version=orient_version.split("MycoView type supplement, ")[-1][:80],
                           citation=CITATIONS["MycoView type supplement"],
                           used_for="finding the family and genus, beside NCBI's set (always labelled as ours)"))
        if os.environ.get("MYCOVIEW_GENUS_CUTOFFS") == "per_family":
            ms.append(dict(name="per-family genus cut-offs", version="option on (genus_cutoffs_by_family.tsv)",
                           citation=CITATIONS["per-family genus cut-offs"],
                           used_for="the genus cut-off for the leading family, in place of 94.3%"))
    if len(parts) == 1:
        rs = dict(parts[0]["reference_set"])
    elif parts:
        rs = dict(genus=" + ".join(p["reference_set"]["genus"] for p in parts),
                  version=("; ".join(f"{p['reference_set']['genus']} tree "
                                     f"{p['reference_set'].get('files_sha256_16', {}).get('tree/tree.treefile', '?')}"
                                     for p in parts) + f"; rules {RULES_VERSION}")[:200],
                  trees=[p["reference_set"] for p in parts])
    else:
        rs = dict(genus="none (no curated tree fits)", version=(orient_version or "none")[:200])
    rs["mode"] = "automatic" if auto else "chosen genus"
    if orient_version:
        rs["orientation"] = orient_version
    result = dict(
        contract=RESULT_CONTRACT,
        engine=dict(name=ENGINE_NAME, version=__version__, rules_version=RULES_VERSION, **({"commit": commit} if commit else {})),
        reference_set=rs,
        methods=ms,
        options=dict(job.get("options") or {}),
        queries=queries,
        run=(parts[0]["run"] if len(parts) == 1 else {p["reference_set"]["genus"]: p["run"] for p in parts}),
    )
    if paper_files is not None:
        result["paper_files"] = paper_files
    result["notes"] = [EXPLORATORY_NOTE] + list(notes or [])
    return result


def check_result(result: dict, job: dict) -> list[str]:
    """The website's own checks (validateResult in explorer/contract/placement.js), so a result that
    would be refused is caught on the Mac with the same words. Keep in step with that file."""
    e = []

    def s(x, mx=2000):
        return isinstance(x, str) and x.strip() != "" and len(x) <= mx
    if result.get("contract") != RESULT_CONTRACT:
        e.append(f"contract must be {RESULT_CONTRACT}")
    eng = result.get("engine") or {}
    if not (s(eng.get("name"), 200) and s(eng.get("version"), 100)):
        e.append("engine.name and engine.version are required")
    rs = result.get("reference_set") or {}
    if not (s(rs.get("genus"), 100) and s(rs.get("version"), 200)):
        e.append("reference_set.genus and reference_set.version are required")
    ms = result.get("methods")
    if not isinstance(ms, list) or not ms:
        e.append("methods must credit every method and program used")
    else:
        for i, m in enumerate(ms):
            if not (s(m.get("name"), 200) and s(m.get("version"), 100) and s(m.get("citation"), 2000)):
                e.append(f"methods[{i}] needs a name, version and citation")
    qs = result.get("queries")
    if not isinstance(qs, list):
        return e + ["queries must be a list"]
    labels = {q["label"] for q in job.get("queries", [])}
    if len(qs) != len(labels):
        e.append(f"expected a result for each of the {len(labels)} sequences")
    for i, q in enumerate(qs):
        at = f"queries[{i}]"
        if q.get("label") not in labels:
            e.append(f"{at}: label {q.get('label')} is not in the job")
        if q.get("verdict") not in VERDICTS:
            e.append(f"{at}: verdict must be one of {', '.join(VERDICTS)}")
        if not s(q.get("verdict_reason"), 4000):
            e.append(f"{at}: say in plain words why (verdict_reason)")
        evs = q.get("evidence")
        if not isinstance(evs, list) or not evs:
            e.append(f"{at}: every verdict must show its evidence")
        else:
            for j, x in enumerate(evs):
                if not (s(x.get("method"), 200) and s(x.get("result"), 4000)):
                    e.append(f"{at}.evidence[{j}] needs a method and a result")
                u = x.get("explanation_url")
                if u is not None and not re.match(r"^(https://|/)", str(u)):
                    e.append(f"{at}.evidence[{j}].explanation_url must be a link")
        if q.get("tree_position") is not None:
            e += check_tree_position(q["tree_position"], f"{at}.tree_position")
        ns = q.get("nearest")
        if not isinstance(ns, list):
            e.append(f"{at}: nearest must be a list (it may be empty)")
            continue
        for j, n in enumerate(ns):
            if not (s(n.get("name"), 300) and s(n.get("accession"), 100)):
                e.append(f"{at}.nearest[{j}] needs a name and an accession")
            if n.get("provenance") not in CONTRACT_PROVENANCE.values():
                e.append(f"{at}.nearest[{j}]: provenance must be one of {', '.join(sorted(set(CONTRACT_PROVENANCE.values())))}")
            if not isinstance(n.get("counts_as_support"), bool):
                e.append(f"{at}.nearest[{j}]: say whether the name counts as support (counts_as_support)")
            if n.get("counts_as_support") and n.get("provenance") in ("sequence_derived", "unknown"):
                e.append(f"{at}.nearest[{j}]: a name with no independent evidence ({n['provenance']}) cannot count as support")
    return e


_TIP = re.compile(r"^[A-Za-z0-9_.'-]{1,80}$")
_HEX = re.compile(r"^[0-9a-f]{64}$")


def check_tree_position(p, at: str) -> list[str]:
    """Python copy of validateTreePosition (mycoview-website explorer/contract/treeposition.js)."""
    if not isinstance(p, dict):
        return [f"{at} must be an object"]
    e = []
    st = p.get("side_tips")
    if not isinstance(st, list) or not st or len(st) > 20000 or any(not _TIP.match(str(t)) for t in st):
        e.append(f"{at}.side_tips must list the tips on one side of the branch")
    num = lambda x: isinstance(x, (int, float)) and not isinstance(x, bool) and x == x and x >= 0 and x != float("inf")
    for k in ("edge_length", "side_distance", "pendant_length"):
        if not num(p.get(k)):
            e.append(f"{at}.{k} must be a number, 0 or more")
    if num(p.get("edge_length")) and num(p.get("side_distance")) and p["side_distance"] > p["edge_length"] * 1.0001 + 1e-9:
        e.append(f"{at}.side_distance cannot be longer than the branch")
    if not (num(p.get("lwr")) and p["lwr"] <= 1):
        e.append(f"{at}.lwr must be between 0 and 1")
    if "absent_tips" in p and (not isinstance(p["absent_tips"], list) or any(not _TIP.match(str(t)) for t in p["absent_tips"])):
        e.append(f"{at}.absent_tips must be a list of tips")
    if not _HEX.match(str(p.get("tree_sha256") or "")):
        e.append(f"{at}.tree_sha256 must be the SHA-256 of the tree file")
    if "aligned_sequence" in p:
        a = p["aligned_sequence"]
        if not isinstance(a, str) or len(a) > 200000 or not re.match(r"^[A-Za-z.-]*$", a):
            e.append(f"{at}.aligned_sequence must be an aligned DNA sequence")
        if not _HEX.match(str(p.get("alignment_sha256") or "")):
            e.append(f"{at}.alignment_sha256 must be the SHA-256 of the alignment it is aligned to")
    return e


def dumps(result: dict) -> str:
    return json.dumps(result, indent=1, ensure_ascii=False) + "\n"
