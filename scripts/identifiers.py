"""Look up and update the identifier registry (reference-data/identifiers/).

Every change is written to changes.tsv with who made it and why, so the registry keeps
its own history as we learn more about people and their judgment. Plain-language guide:
reference-data/identifiers/README.md.

  python scripts/identifiers.py show Plischke
  python scripts/identifiers.py list [--level expert] [--status pending_review]
  python scripts/identifiers.py add "Sigrid Jakob" --level expert --background published_amateur \\
        --by "Donn Bialik" --reason "accomplished, published amateur"
  python scripts/identifiers.py set Plischke level=field_identifier --by "Donn Bialik" --reason "..."
  python scripts/identifiers.py evidence Jakob --kind publication --genera Inocybe \\
        --statement "co-author, Six newly described Inocybaceae from North America" \\
        --source https://doi.org/10.1080/... --by Claude
  python scripts/identifiers.py check            # consistency; exits 1 on a problem
  python scripts/identifiers.py todo --genus pluteus   # who to research next

After a change that affects records, re-run: python scripts/assign_provenance.py --genus <genus>
"""
from __future__ import annotations

import argparse
import os
import gzip
import json
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mycoview_placement.identifiers import (  # noqa: E402
    BACKGROUNDS, KINDS, LEVELS, SPECIALIST_LABEL, PEOPLE_COLUMNS, STATUSES, Person, Registry, load_registry, slugify)

SETTABLE = [c for c in PEOPLE_COLUMNS if c != "person_id"]


def today() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%d")


def log(reg: Registry, pid: str, fieldname: str, old: str, new: str, by: str, reason: str, date: str) -> None:
    reg.changes.append(dict(date=date, person_id=pid, field=fieldname, old=old, new=new, by=by, reason=reason))


def find(reg: Registry, key: str) -> Person:
    p = reg.get(key)
    if not p:
        sys.exit(f"no one in the registry matches {key!r}; add them with: identifiers.py add")
    return p


def show(reg: Registry, p: Person) -> str:
    lines = [f"{p.name}  [{p.person_id}]",
             f"  level:        {p.level} - {LEVELS.get(p.level, '?')}",
             f"  background:   {p.background} - {BACKGROUNDS.get(p.background, '?')}",
             f"  published on: {', '.join(p.published_on) or '-'}",
             f"  {SPECIALIST_LABEL}: {', '.join(p.specialist_in) or '-'}",
             f"  status:       {p.status} - {STATUSES.get(p.status, '?')}",
             f"  decided by:   {p.decision}",
             f"  on records:   {'; '.join(p.names_seen)}",
             f"  summary:      {p.summary}"]
    ev = reg.evidence_for(p.person_id)
    lines.append(f"  evidence ({len(ev)}):")
    for e in ev:
        lines.append(f"    - [{e['kind']}{', ' + e['genera'] if e['genera'] else ''}] {e['statement']}"
                     f"{' <' + e['source'] + '>' if e['source'] else ''} ({e['added_by']}, {e['date']})")
    hist = [c for c in reg.changes if c["person_id"] == p.person_id]
    lines.append(f"  history ({len(hist)}):")
    for c in hist:
        lines.append(f"    - {c['date']} {c['field']}: {c['old'] or '-'} -> {c['new']} ({c['by']}: {c['reason']})")
    return "\n".join(lines)


def identifiers_in(genus: str) -> Counter:
    """How many records of a genus name each identifier, from its raw snapshot."""
    from mycoview_placement.genus import load_genus
    g = load_genus(genus)
    d = json.loads(gzip.decompress(g.raw_path().read_bytes()))
    return Counter(r["identified_by"].strip() for r in d.get("genbank", []) if (r.get("identified_by") or "").strip())


def main(argv: list[str] | None = None, registry_dir: Path | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("show", help="everything known about a person")
    s.add_argument("who")
    s = sub.add_parser("list", help="one line per person")
    s.add_argument("--level", choices=list(LEVELS))
    s.add_argument("--status", choices=list(STATUSES))
    s = sub.add_parser("add", help="add a person")
    s.add_argument("name")
    s.add_argument("--surname", help="surname used to find them on records (default: last word of name)")
    s.add_argument("--seen", action="append", default=[], help="name as written on records (repeatable)")
    s.add_argument("--level", required=True, choices=list(LEVELS))
    s.add_argument("--background", default="unknown", choices=list(BACKGROUNDS))
    s.add_argument("--published-on", default="", help="genera they have published on, ';'-separated")
    s.add_argument("--specialist-in", default="", help="genera they are a genus specialist for, ';'-separated")
    s.add_argument("--status", choices=list(STATUSES), help="default: confirmed if --by is Donn, else pending_review")
    s.add_argument("--summary", default="")
    s = sub.add_parser("set", help="change fields of a person, e.g. level=field_identifier")
    s.add_argument("who")
    s.add_argument("changes", nargs="+", metavar="FIELD=VALUE")
    s = sub.add_parser("evidence", help="add a source behind a person's entry")
    s.add_argument("who")
    s.add_argument("--kind", required=True, choices=KINDS)
    s.add_argument("--statement", required=True)
    s.add_argument("--source", default="", help="DOI, URL or citation")
    s.add_argument("--genera", default="")
    sub.add_parser("check", help="check the registry is consistent")
    s = sub.add_parser("todo", help="who still needs research or Donn's review")
    s.add_argument("--genus", help="also list identifiers on this genus's records who are not in the registry")
    for name in ("add", "set", "evidence"):
        p = sub.choices[name]
        p.add_argument("--by", required=True, help="who decided or found this, e.g. 'Donn Bialik' or 'Claude'")
        p.add_argument("--reason", default="", help="why (Donn's words where possible)")
        p.add_argument("--date", default="", help="YYYY-MM-DD (default: today, UTC)")
    a = ap.parse_args(argv)
    reg = load_registry(registry_dir or os.environ.get("MYCOVIEW_IDENTIFIERS_DIR") or None)

    if a.cmd == "show":
        print(show(reg, find(reg, a.who)))
        return 0
    if a.cmd == "list":
        for p in reg.people:
            if (a.level and p.level != a.level) or (a.status and p.status != a.status):
                continue
            spec = f" [{SPECIALIST_LABEL}: {', '.join(p.specialist_in)}]" if p.specialist_in else ""
            print(f"{p.name:32s} {p.level:17s} {p.background:18s} {p.status:15s} {', '.join(p.published_on)}{spec}")
        return 0
    if a.cmd == "check":
        probs = reg.problems()
        for x in probs:
            print("PROBLEM:", x)
        print(f"{len(reg.people)} people, {len(reg.evidence)} evidence rows, {len(reg.changes)} changes; "
              f"{len(probs)} problem(s)")
        return 1 if probs else 0
    if a.cmd == "todo":
        for p in reg.people:
            gaps = []
            if p.status == "pending_review":
                gaps.append("waiting for Donn's review")
            if p.background == "unknown":
                looked = bool(reg.evidence_for(p.person_id))
                gaps.append("background still unclear after research" if looked else "background not researched")
            pubs = [e for e in reg.evidence_for(p.person_id) if e["kind"] == "publication" and e["source"]]
            if p.published_on and not pubs:
                gaps.append(f"published on {', '.join(p.published_on)} but no citation recorded")
            if gaps:
                print(f"{p.name}: {'; '.join(gaps)}")
        if a.genus:
            print(f"\nIdentifiers on {a.genus} records who are not in the registry (records):")
            for ident, n in identifiers_in(a.genus).most_common():
                if not reg.match(ident):
                    print(f"  {n:4d}  {ident}")
        return 0

    date = a.date or today()
    if a.cmd == "add":
        surname = a.surname or a.name.split()[-1]
        seen = a.seen or [a.name]
        pid = slugify(a.name)
        if any(p.person_id == pid for p in reg.people):
            sys.exit(f"{a.name} is already in the registry ({pid}); use set")
        status = a.status or ("confirmed" if a.by.lower().startswith("donn") else "pending_review")
        p = Person(pid, a.name, surname, seen, a.level, a.background,
                   [x.strip() for x in a.published_on.split(";") if x.strip()], status, a.by, date,
                   a.summary or a.reason, [x.strip() for x in a.specialist_in.split(";") if x.strip()])
        reg.people.append(p)
        log(reg, pid, "(all)", "", f"level={a.level}", a.by, a.reason or "added", date)
    elif a.cmd == "set":
        p = find(reg, a.who)
        for kv in a.changes:
            k, _, v = kv.partition("=")
            if k not in SETTABLE:
                sys.exit(f"can't set {k!r}; fields: {', '.join(SETTABLE)}")
            row = p.row()
            if row[k] == v:
                continue
            new = Person.from_row({**row, k: v})
            log(reg, p.person_id, k, row[k], v, a.by, a.reason, date)
            for f_ in SETTABLE:
                setattr(p, f_, getattr(new, f_))
        # a decision about the person's level or status is the new decision on record
        if any(kv.split("=")[0] in ("level", "status") for kv in a.changes):
            p.decided_by, p.date = a.by, date
            if a.by.lower().startswith("donn") and not any(kv.startswith("status=") for kv in a.changes):
                p.status = "confirmed"
    elif a.cmd == "evidence":
        p = find(reg, a.who)
        reg.evidence.append(dict(person_id=p.person_id, kind=a.kind, genera=a.genera, statement=a.statement,
                                 source=a.source, added_by=a.by, date=date))
        log(reg, p.person_id, "evidence", "", f"[{a.kind}] {a.statement}"[:200], a.by, a.reason or "evidence added",
            date)
    probs = reg.problems()
    if probs:
        for x in probs:
            print("PROBLEM:", x)
        sys.exit("not saved: fix the problems above")
    reg.save()
    print(show(reg, find(reg, a.who if a.cmd != "add" else a.name)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
