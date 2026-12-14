"""Per-genus settings, read from reference-data/<genus>/genus.json.

Every pipeline step (build_refset, assign_provenance, build_tree, place_queries,
score_benchmark) takes --genus and reads what differs between genera from here,
so adding a genus means writing one genus.json and fetching its data, not editing code.

genus.json keys (all but "genus" optional):
  genus                 the genus name as written, e.g. "Megacollybia"
  outgroup              seq_ids to root the tree on; they must be rows of outgroup_candidates.tsv
  outgroup_decided_by   who chose the outgroup and when (shown in the README and run records)
  neighbours_decided_by who chose the neighbours and when
  neighbour_files       refset-format TSVs of other genera kept in the tree as labelled
                        neighbours (never support); default ["neighbour_lineages.tsv"] if present
  outside_file          rows of this genus's own data that a curator says are not this genus
  placement_model       RAxML-NG model string for EPA-ng; default: converted from the tree's
                        IQ-TREE best-fit model (tree/build_info.json)
  provenance_rules_date date written on rule-based provenance (default: the run date)
  pilot_extra_species   described species to hide and put back in the pilot (not the benchmark)
  pilot_neighbours      neighbour names to hide and put back in the pilot
  known_misfits         {tip: pendant length} of known faulty sequences, recorded in calibration.json
  raw_snapshot          raw/sources_<date>.json.gz to build from (default: the newest one)
  inseparable_pairs     [{"names": [A, B], "decided_by": "..."}]: described species the curator
                        says ITS can't tell apart (two or more names). When a sequence fits several of them, the
                        verdict names them ("Same as A or B", "a group ITS can't split" for 3+)
                        instead of staying unresolved. No name is merged: each record keeps its own.
  share_identical_tips  true: sequences with the same name and identical ITS share one tree tip
                        (the best-documented one); the rest are listed in tree/identical_copies.tsv
                        and named as copies in results. For big genera (Pluteus, Donn 2026-12-08).
  tree_model            IQ-TREE model to use instead of ModelFinder, e.g. "GTR+G" (Pluteus, following
                        Justo et al. 2011, whose RAxML analyses used GTR); default: ModelFinder (MFP)
  root_with_outside     true: rows of the outside file marked root=yes (records of the outgroup's genus filed under
                        this genus) root the tree together with the outgroup (Panaeolus: Staktophyllus records)
  multilocus            settings for scripts/build_multilocus.py (the multi-locus check tree; Panaeolus first):
                        loci (e.g. ["ITS","LSU","SSU","tef1","rpb1","rpb2"]), min_length {locus: bp},
                        outgroup (accessions of outgroup specimens), root (the subset to root on),
                        exclude_organisms, exclude_records [{"accession", "reason"}], link_tables
                        (files in reference-data/published_tables/ whose rows join records of one specimen),
                        decided_by. Not used by placement.
  mafft_strategy        "localpair" (MAFFT L-INS-i, default) or "auto" (MAFFT chooses by data
                        size; for thousands of sequences, where L-INS-i is too slow)
"""
from __future__ import annotations

import json
import os
import re
from dataclasses import dataclass, field
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA_ROOT = ROOT / "reference-data"


def data_root() -> Path:
    """Where genus folders are read from: reference-data/, or MYCOVIEW_DATA_ROOT for a job's on-the-fly
    reference set (src/mycoview_placement/ondemand.py), which lives in the job's own folder."""
    env = os.environ.get("MYCOVIEW_DATA_ROOT")
    return Path(env) if env else DATA_ROOT


@dataclass
class Genus:
    name: str
    slug: str
    dir: Path
    outgroup: list[str] = field(default_factory=list)
    outgroup_decided_by: str = ""
    neighbours_decided_by: str = ""
    neighbour_files: list[str] = field(default_factory=list)
    outside_file: str = ""
    placement_model: str = ""
    provenance_rules_date: str = ""
    pilot_extra_species: list[str] = field(default_factory=list)
    pilot_neighbours: list[str] = field(default_factory=list)
    known_misfits: dict = field(default_factory=dict)
    raw_snapshot: str = ""
    inseparable_pairs: list = field(default_factory=list)
    share_identical_tips: bool = False
    mafft_strategy: str = "localpair"
    tree_model: str = ""
    multilocus: dict = field(default_factory=dict)
    root_with_outside: bool = False
    notes: dict = field(default_factory=dict)
    mptp_mode: str = "multi"     # "multi" (curated genera, benchmarked), "single", or "auto": the mode whose
                                 # reference-only groups agree best with the tree's documented names (on-the-fly sets)

    def pair_for(self, names) -> dict | None:
        """The curator's inseparable pair that holds every one of these names, if any."""
        names = set(names)
        for p in self.inseparable_pairs:
            if len(names) > 1 and names <= set(p["names"]):
                return p
        return None

    # ---- derived names, kept identical to the Clitocybula pilot's outputs
    @property
    def neighbour_role(self) -> str:
        """Role written in tips.tsv for other-genus tips: neighbour_not_<slug>."""
        return f"neighbour_not_{self.slug}"

    @property
    def tip_tag(self) -> str:
        """Prefix for other-genus tips in the readable tree, e.g. NOT_CLITOCYBULA_."""
        return f"NOT_{self.slug.upper()}_"

    @property
    def outgroup_labels(self) -> list[str]:
        return [tip_label(o) for o in self.outgroup]

    def path(self, *parts: str) -> Path:
        return self.dir.joinpath(*parts)

    def raw_path(self) -> Path:
        if self.raw_snapshot:
            return self.path(self.raw_snapshot)
        snaps = sorted(self.path("raw").glob("sources_*.json.gz"))
        if not snaps:
            raise FileNotFoundError(f"no raw snapshot in {self.path('raw')}")
        return snaps[-1]

    def neighbour_paths(self) -> list[Path]:
        return [self.path(f) for f in self.neighbour_files if self.path(f).exists()]


def tip_label(seq_id: str) -> str:
    """Tip label safe for Newick and every program: genbank:AB123.1 -> AB123.1."""
    s = seq_id.split(":", 1)[1] if seq_id.startswith(("genbank:", "unite:")) else seq_id
    return re.sub(r"[^A-Za-z0-9._-]", "_", s)


def load_genus(slug: str, root: Path | None = None) -> Genus:
    slug = slug.lower()
    d = Path(root or data_root()) / slug
    cfg_path = d / "genus.json"
    if not cfg_path.exists():
        raise FileNotFoundError(f"{cfg_path} not found: add a genus.json (see src/mycoview_placement/genus.py)")
    cfg = json.loads(cfg_path.read_text())
    cfg.pop("_comment", None)
    if "neighbour_files" not in cfg:
        cfg["neighbour_files"] = ["neighbour_lineages.tsv"] if (d / "neighbour_lineages.tsv").exists() else []
    # keys ending in _note or _decided_by are records for people (who decided, and why); kept in notes
    known = {f for f in Genus.__dataclass_fields__} - {"name", "slug", "dir", "notes"}
    notes = {k: cfg.pop(k) for k in list(cfg) if k not in known and k.endswith(("_note", "_decided_by"))}
    return Genus(slug=slug, dir=d, name=cfg.pop("genus"), notes=notes, **cfg)


def list_genera() -> list[str]:
    return sorted(p.parent.name for p in DATA_ROOT.glob("*/genus.json"))


# IQ-TREE model names -> RAxML-NG model names (for EPA-ng, which reads RAxML-NG models).
# IQ-TREE: suffix e = equal base frequencies, u = unequal; RAxML-NG: ef = equal, uf = unequal.
_IQ2RAXML = {
    "JC": "JC", "JC69": "JC", "F81": "F81", "K2P": "K80", "K80": "K80", "HKY": "HKY", "HKY85": "HKY",
    "TNE": "TN93ef", "TN": "TN93", "TN93": "TN93", "K3P": "K81", "K81": "K81", "K3PU": "K81uf",
    "K81U": "K81uf", "TPM2": "TPM2", "TPM2U": "TPM2uf", "TPM3": "TPM3", "TPM3U": "TPM3uf",
    "TIME": "TIM1", "TIM": "TIM1uf", "TIM2E": "TIM2", "TIM2": "TIM2uf", "TIM3E": "TIM3", "TIM3": "TIM3uf",
    "TVME": "TVMef", "TVM": "TVM", "SYM": "SYM", "GTR": "GTR",
}


def iqtree_to_raxml(model: str) -> str:
    """Convert an IQ-TREE best-fit DNA model (e.g. TPM2u+F+I+R3) to RAxML-NG syntax (TPM2uf+IO+R3).

    +F is implied by the unequal-frequency model name; +I becomes +IO (proportion estimated
    by maximum likelihood); +G/+G4 becomes +G4; +Rk stays. Raises ValueError for anything else,
    so a model is never guessed silently."""
    parts = model.split("+")
    base = _IQ2RAXML.get(parts[0].upper())
    if base is None:
        raise ValueError(f"no RAxML-NG equivalent known for IQ-TREE model {model!r}")
    out = [base]
    for p in parts[1:]:
        if p in ("F", "FO", "FQ") or p.startswith("F"):
            if p == "FQ":
                raise ValueError(f"equal-frequency +FQ not converted: {model!r}")
            continue
        if p == "I":
            out.append("IO")
        elif re.fullmatch(r"G\d*", p):
            out.append("G4" if p == "G" else p)
        elif re.fullmatch(r"R\d+", p):
            out.append(p)
        else:
            raise ValueError(f"model part +{p} not converted: {model!r}")
    return "+".join(out)
