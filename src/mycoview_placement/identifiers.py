"""The identifier registry: who the people named as identifiers on sequence records are,
and how far their identifications are trusted.

Asked for by Donn Bialik on 2026-12-08: "compile this data around published authors, their
area of expertise, amateurs who are strong in certain genus studies ... and create a way to
allow that information to be updated as we know more about those people and their judgment."

The registry lives in reference-data/identifiers/ (plain-language guide: README.md there):

  people.tsv    one row per person (or organisation): their trust level, background, the
                genera they have published on, who decided and when
  evidence.tsv  the sources behind each row: publications, roles, Donn's own statements
  changes.tsv   every change ever made, oldest first; nothing is overwritten silently

Update it with scripts/identifiers.py (add, set, evidence, check, todo), which keeps the
change log; never edit people.tsv by hand without adding a changes.tsv row.

Trust levels (LEVELS) decide what a record identified by the person can count as:

  expert            counts everywhere. Professional mycologists, and published amateurs
                    (Donn, 2026-12-08: "a published amateur should be weighted pretty close to
                    the same as an expert, especially in the Genera in which they have
                    published"). "Published" means papers describing or revising species;
                    a field guide alone does not count.
  field_identifier  a strong identifier of described species by eye, not trusted where DNA
                    is needed (Donn on John Plischke, 2026-12-08). Counts only for a species
                    outside the genus's look-alike groups (reference-data/<genus>/
                    lookalike_groups.tsv). With no look-alike list for the genus yet, it does
                    not count, because we cannot tell which species are safe.
  not_expert        never counts (serious amateurs, collectors, sequencing programs).

On top of the level, a person can be a genus specialist (specialist_in) for one or more
genera (Donn, 2026-12-13; Alfredo Justo for Pluteus). Every record they identified in that
genus says so. They must be experts, with evidence naming the genus.

A person not in the registry does not count either, until Donn confirms them (2026-12-08:
"I would not automatically assume they are experts").
"""
from __future__ import annotations

import csv
import re
import unicodedata
from dataclasses import dataclass, field
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REGISTRY_DIR = ROOT / "reference-data" / "identifiers"

PEOPLE_COLUMNS = ["person_id", "name", "surname", "names_seen", "level", "background", "published_on", "specialist_in",
                  "status", "decided_by", "date", "summary"]
EVIDENCE_COLUMNS = ["person_id", "kind", "genera", "statement", "source", "added_by", "date"]
CHANGES_COLUMNS = ["date", "person_id", "field", "old", "new", "by", "reason"]
LOOKALIKE_COLUMNS = ["group_id", "name", "source", "note"]

# Plain-language explanations, shown to learners wherever a level appears.
LEVELS: dict[str, str] = {
    "expert": "Trusted to identify specimens in any genus: a professional mycologist or a published "
              "amateur (someone who has described or revised species in a paper).",
    "field_identifier": "A very strong identifier of described species by eye, but not trusted to separate "
                        "look-alike species that need DNA. Counts only for species outside the genus's "
                        "look-alike groups.",
    "not_expert": "Not counted as an expert identification (for example a serious amateur, a collector, "
                  "or a sequencing program rather than a person).",
}
BACKGROUNDS: dict[str, str] = {
    "professional": "works or worked as a mycologist (university, museum, herbarium)",
    "published_amateur": "not a professional, but has published papers describing or revising species",
    "amateur": "amateur without species descriptions or revisions in papers",
    "organisation": "a program, lab or society rather than a person",
    "collector": "collected the specimen; not the person who identified it",
    "unknown": "background not yet researched",
}
STATUSES: dict[str, str] = {
    "confirmed": "Donn decided this",
    "pending_review": "Claude researched this; waiting for Donn's review",
}
# A person who specializes in one genus (Donn, 2026-12-13: "a special designation for a person who
# specializes in a given Genus", e.g. Alfredo Justo for Pluteus). Per genus, on top of the level.
SPECIALIST_LABEL = "genus specialist"
SPECIALIST_EXPLANATION = ("A recognised specialist in this genus: someone whose published work defines how its "
                          "species are told apart (for example its monographer). Their identifications in this "
                          "genus are the reference others are checked against.")

KINDS = ["publication", "role", "donn_statement", "profile", "record", "other"]


@dataclass
class Person:
    person_id: str
    name: str
    surname: str
    names_seen: list[str]
    level: str
    background: str = "unknown"
    published_on: list[str] = field(default_factory=list)
    status: str = "pending_review"
    decided_by: str = ""
    date: str = ""
    summary: str = ""
    specialist_in: list[str] = field(default_factory=list)  # genera they are a genus specialist for

    def row(self) -> dict:
        return dict(person_id=self.person_id, name=self.name, surname=self.surname,
                    names_seen="; ".join(self.names_seen), level=self.level, background=self.background,
                    published_on="; ".join(self.published_on), specialist_in="; ".join(self.specialist_in),
                    status=self.status,
                    decided_by=self.decided_by, date=self.date, summary=self.summary)

    @classmethod
    def from_row(cls, r: dict) -> "Person":
        split = lambda s: [x.strip() for x in (s or "").split(";") if x.strip()]  # noqa: E731
        return cls(person_id=r["person_id"], name=r["name"], surname=r["surname"],
                   names_seen=split(r["names_seen"]), level=r["level"], background=r["background"] or "unknown",
                   published_on=split(r["published_on"]), specialist_in=split(r.get("specialist_in", "")),
                   status=r["status"], decided_by=r["decided_by"],
                   date=r["date"], summary=r["summary"])

    @property
    def decision(self) -> str:
        """Who decided the level and when, as written in record notes."""
        return f"{self.decided_by} ({self.date})"

    def published_in(self, genus: str) -> bool:
        return genus in self.published_on

    def specialist_for(self, genus: str) -> bool:
        return genus in self.specialist_in


def slugify(name: str) -> str:
    s = re.sub(r"[^a-z0-9]+", "-", name.lower()).strip("-")
    return s or "person"


def first_initial(name: str, surname: str) -> str:
    """First letter of the given name: 'Russell, Stephen D' -> 's'; 'D. Jean Lodge' -> 'd'."""
    if "," in name:
        rest = name.split(",", 1)[1].strip()
    else:
        rest = re.sub(rf"\b{re.escape(surname)}\b", "", name, flags=re.I).strip()
    m = re.search(r"[A-Za-z]", rest)
    return m.group(0).lower() if m else ""


def fold(s: str) -> str:
    """Without accents, so 'Ševčíková' on one record matches 'Sevcikova' on another."""
    return "".join(c for c in unicodedata.normalize("NFKD", s) if not unicodedata.combining(c))


def name_matches(identifier: str, surname: str, known_as: str) -> bool:
    """Surname as a whole word, and, when both names give one, the same first initial.

    'Stephen Russell' matches 'Stephen D. Russell', but 'Penny Cooper' does not match 'J.A. Cooper'
    (added 2026-12-08, when Pluteus brought a second Cooper)."""
    identifier, surname, known_as = fold(identifier), fold(surname), fold(known_as)
    if not surname or not re.search(rf"\b{re.escape(surname)}\b", identifier, re.I):
        return False
    a, b = first_initial(identifier, surname), first_initial(known_as, surname)
    return not (a and b and a != b)


def read_tsv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, columns: list[str], rows: list[dict]) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=columns, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


@dataclass
class Registry:
    people: list[Person]
    evidence: list[dict]
    changes: list[dict]
    dir: Path = REGISTRY_DIR

    def match_all(self, identifier: str) -> list[Person]:
        """Everyone the identifier string could be: more than one means the registry is ambiguous."""
        out = []
        for p in self.people:
            if any(name_matches(identifier, p.surname, seen) for seen in (p.names_seen or [p.name])):
                out.append(p)
        return out

    def match(self, identifier: str) -> Person | None:
        """The person named by an identifier string as written on a record (first in file order), or None."""
        m = self.match_all(identifier)
        return m[0] if m else None

    def get(self, key: str) -> Person | None:
        """A person by id, exact name, or name as seen on records."""
        k = fold(key.strip()).lower()
        for p in self.people:
            if k in (p.person_id, fold(p.name).lower()) or k in (fold(s).lower() for s in p.names_seen):
                return p
        return self.match(key)

    def evidence_for(self, person_id: str) -> list[dict]:
        return [e for e in self.evidence if e["person_id"] == person_id]

    def save(self) -> None:
        self.dir.mkdir(parents=True, exist_ok=True)
        write_tsv(self.dir / "people.tsv", PEOPLE_COLUMNS, [p.row() for p in self.people])
        write_tsv(self.dir / "evidence.tsv", EVIDENCE_COLUMNS, self.evidence)
        write_tsv(self.dir / "changes.tsv", CHANGES_COLUMNS, self.changes)

    def problems(self) -> list[str]:
        """What is wrong with the registry; empty when it is consistent."""
        out, ids = [], set()
        for p in self.people:
            at = f"{p.person_id} ({p.name})"
            if p.person_id in ids:
                out.append(f"{at}: person_id used twice")
            ids.add(p.person_id)
            if p.level not in LEVELS:
                out.append(f"{at}: level {p.level!r} is not one of {', '.join(LEVELS)}")
            if p.background not in BACKGROUNDS:
                out.append(f"{at}: background {p.background!r} is not one of {', '.join(BACKGROUNDS)}")
            if p.status not in STATUSES:
                out.append(f"{at}: status {p.status!r} is not one of {', '.join(STATUSES)}")
            if not p.decided_by or not re.fullmatch(r"\d{4}-\d{2}-\d{2}", p.date or ""):
                out.append(f"{at}: needs decided_by and a YYYY-MM-DD date")
            for seen in p.names_seen or [p.name]:
                hits = self.match_all(seen)
                if p not in hits:
                    out.append(f"{at}: name as seen {seen!r} does not match this person (check surname)")
                others = [h.person_id for h in hits if h is not p]
                if others:
                    out.append(f"{at}: name as seen {seen!r} also matches {', '.join(others)}")
            for g in p.specialist_in:
                if p.level != "expert":
                    out.append(f"{at}: {SPECIALIST_LABEL} for {g} but level is {p.level!r} (must be expert)")
                if not any(g in (e["genera"] or "") for e in self.evidence_for(p.person_id)):
                    out.append(f"{at}: {SPECIALIST_LABEL} for {g} but no evidence row names {g}")
            if p.published_on and p.background == "amateur":
                out.append(f"{at}: published on {', '.join(p.published_on)} but background is 'amateur' "
                           "(use published_amateur)")
            if not self.evidence_for(p.person_id) and not p.summary:
                out.append(f"{at}: no evidence and no summary")
        for e in self.evidence:
            if e["person_id"] not in ids:
                out.append(f"evidence row for unknown person_id {e['person_id']!r}")
            if e["kind"] not in KINDS:
                out.append(f"evidence for {e['person_id']}: kind {e['kind']!r} is not one of {', '.join(KINDS)}")
        return out


def load_registry(directory: Path | None = None) -> Registry:
    d = Path(directory) if directory else REGISTRY_DIR
    return Registry(people=[Person.from_row(r) for r in read_tsv(d / "people.tsv")],
                    evidence=read_tsv(d / "evidence.tsv"), changes=read_tsv(d / "changes.tsv"), dir=d)


def lookalike_groups(genus_dir: Path) -> dict[str, list[dict]] | None:
    """{name: [group rows]} from <genus>/lookalike_groups.tsv, or None when the genus has no list yet."""
    path = Path(genus_dir) / "lookalike_groups.tsv"
    if not path.exists():
        return None
    out: dict[str, list[dict]] = {}
    for r in read_tsv(path):
        out.setdefault(r["name"].strip(), []).append(r)
    return out


def field_identifier_counts(name: str, genus_dir: Path) -> tuple[bool, str]:
    """Whether a field identifier's ID of `name` counts, and why, in plain words."""
    groups = lookalike_groups(genus_dir)
    if groups is None:
        return False, ("no look-alike list for this genus yet, so we can't tell whether the species is "
                       "safe to name by eye")
    if name in groups:
        g = groups[name][0]
        return False, (f"{name} is in look-alike group {g['group_id']}"
                       + (f" ({g['source']})" if g.get("source") else "") + ", where DNA is needed")
    return True, f"{name} is not in any look-alike group of this genus"
