# Who identified it? The identifier registry

Many reference sequences say who identified the mushroom they came from ("identified by
Alfredo Justo"). Whether that name should be trusted depends on the person. This folder is
where MycoView keeps what we know about those people, with the sources behind it, so the
tool can decide in the same way every time and anyone can see why.

Started 2026-12-08 at Donn Bialik's request: "compile this data around published authors,
their area of expertise, amateurs who are strong in certain genus studies ... and create a
way to allow that information to be updated as we know more about those people and their
judgment."

## What each level means

| Level | Who | What their identifications count as |
|---|---|---|
| `expert` | Professional mycologists, and **published amateurs**: people who have described or revised species in a paper. A field guide alone does not make someone published. | Expert identification, in every genus. If they have published on the genus, the record says so. |
| `field_identifier` | Very strong at naming described species by eye, but not trusted where DNA is needed to tell species apart (for example John Plischke, Donn 2026-12-08). | Expert identification **only for a species outside the genus's look-alike groups** (`reference-data/<genus>/lookalike_groups.tsv`). Until a genus has that list, it does not count. |
| `not_expert` | Serious amateurs, collectors, sequencing programs. | Not counted: the name on the record is shown but does not support anything. |
| *(not listed)* | Anyone we have not looked at yet. | Not counted until Donn confirms them (Donn, 2026-12-08: "I would not automatically assume they are experts"). |

**Genus specialist** (Donn, 2026-12-13): on top of their level, an expert can be named a
specialist in a genus: someone whose published work defines how that genus's species are
told apart, such as its monographer. Alfredo Justo is the genus specialist for *Pluteus*
(he is writing the monograph). Every record a specialist identified in that genus says so.
It is listed per genus in `specialist_in`; it needs evidence naming the genus, and the person
must be an expert. In other genera they are an ordinary expert.

The registry applies to every genus, including ones added later: it is one shared list,
and `scripts/assign_provenance.py` reads it for whichever genus it runs on.

Why a published amateur counts like a professional: Donn, 2026-12-08, "a published amateur
should be weighted pretty close to the same as an expert, especially in the Genera in which
they have published."

What "counts" means in numbers: a counted identification on a kept specimen
(`expert_vouchered`) carries the same weight as a type or a published study (1.0); without a
kept specimen (`expert_unvouchered`) it carries half (0.5). A genus specialist's
identification in their own genus counts fully even without a kept specimen
(`specialist_unvouchered`, 1.0; Donn, 2026-12-13). See `src/mycoview_placement/provenance.py`.
In practice a counted identification always counts as support; the weight decides which
record stands for a species when several could (stronger evidence first).

## The files

- `people.tsv`: one row per person. `level`, `background` (professional, published_amateur,
  amateur, organisation, collector, unknown), `published_on` (genera, `;`-separated),
  `status` (`confirmed` = Donn decided; `pending_review` = Claude researched it and Donn has
  not reviewed it yet), who decided and when. `surname` and `names_seen` are how the person
  is found on records: the surname as a whole word, plus the first initial when both names
  give one, so "Penny Cooper" is not taken for "J.A. Cooper".
- `evidence.tsv`: the sources behind each row (publications with DOI or link, roles, Donn's
  own statements).
- `changes.tsv`: every change ever made, with who and why. Nothing is overwritten silently.

## Updating it

Use the command, not a text editor, so the change log stays complete:

```
python scripts/identifiers.py show Plischke
python scripts/identifiers.py add "Jane Doe" --level expert --background published_amateur \
    --published-on "Pluteus" --by "Donn Bialik" --reason "described two Pluteus species"
python scripts/identifiers.py set Plischke level=field_identifier --by "Donn Bialik" --reason "..."
python scripts/identifiers.py set Justo specialist_in=Pluteus --by "Donn Bialik" --reason "writing the monograph"
python scripts/identifiers.py evidence Jakob --kind publication --genera Inocybe \
    --statement "co-author, Six newly described Inocybaceae from North America" --source <DOI> --by Claude
python scripts/identifiers.py todo --genus pluteus   # who still needs research or review
python scripts/identifiers.py check                  # consistency check (also run by the tests)
```

Then re-run `python scripts/assign_provenance.py --genus <genus>` for each genus, so the
records pick up the change (it is logged in that genus's `provenance_log.tsv`).

## Look-alike lists (for field identifiers)

`reference-data/<genus>/lookalike_groups.tsv`, columns `group_id`, `name`, `source`, `note`:
one row per species name in a group of species that look alike and need DNA (or a
microscope and expertise) to separate. `source` is the paper that shows it, for example
"Justo et al. 2014".
