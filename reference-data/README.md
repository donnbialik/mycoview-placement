# Reference trees: the permanent home

Every reference tree the Workbench uses lives here, in this folder of this repository,
together with everything needed to **use it**, **check it**, and **rebuild or update it**.
Nothing about a tree should live only on one computer, in a chat, or in a project folder.
If it is not committed here, treat it as lost.

**Start with [`CATALOGUE.tsv`](CATALOGUE.tsv).** It is one table, one row per tree: where
its files are, when it was built, how many tips it has, the model, the root, the program
versions, and how it did in its benchmark. It is made by a script from the files each
build writes (`python scripts/tree_catalogue.py`), so it is never typed by hand, and a test
fails if it falls out of date.

## The trees today (2026-12-10)

| Genus | Tree | Tips | Built | Benchmark (right / wrong / unresolved) | Where it is |
| --- | --- | --- | --- | --- | --- |
| *Clitocybula* (pilot) | `clitocybula/tree/` | 303 | 2026-12-06 | 77 / 0 / 1 | on `main` |
| *Clitocybula* | `clitocybula/tree-roottest/` (3 outgroups, for checking the root only) | 305 | 2026-12-06 | not used for verdicts | on `main` |
| *Clitocybula* | `clitocybula/published/antonin2019/` (our rebuild of Antonín et al. 2019, Fig. 1; reference only) | 103 | 2026-12-08 (ML), 2026-12-09 (bootstrap) | not used for verdicts | on `main`; MrBayes still running on the Mac Studio |
| *Megacollybia* | `megacollybia/tree/` | 376 | 2026-12-08 | 125 / 0 / 20 | on `main` |
| *Pluteus* | `pluteus/tree/` | 4,037 | 2026-12-08 (Mac Studio) | 417 / 2 / 544 (rerun 2026-12-14 after the curator answers) | on `main` |
| *Camarophyllopsis* genus check (iNat 375587948, 'VA01') | `genus-checks/camarophyllopsis-va01/tree/` (Clavariaceae ITS tree + AU test; one question, not used for verdicts) | 127 | 2026-12-14 | none (not a reference tree) | on `main` |

Copies elsewhere are only copies. For example, `workbench-pages/clitocybula-reference-tree-TEST.nwk`
in the project's shared files is byte-for-byte `clitocybula/tree/tree.named.treefile`.

## What each genus folder holds, and why

Using *Megacollybia* as the example:

| File | What it is | Why we keep it |
| --- | --- | --- |
| `raw/sources_2026-12-06.json.gz` | The exact download from GenBank, iNaturalist and UNITE on that date (iNat logins and coordinates removed) | Databases change every day. This is the only way to rebuild the same tree, or see what changed since. |
| `genus.json` | Settings and decisions: the root (outgroup), neighbour genera, name pairs ITS can't split, and who decided each | So a rebuild makes the same choices, and every choice has a name and date on it. |
| `refset.tsv` | One row per sequence: name, source, specimen, and what the name rests on (provenance) | The reference set the tree is made from. |
| `provenance_log.tsv`, `name_corrections.tsv`, `neighbour_lineages.tsv`, `outgroup_candidates.tsv` | Why each provenance was set, names we corrected (with evidence), neighbours borrowed, root candidates | Every verdict must show its evidence. |
| `tree/` | `its.fasta` (sequences used) → `alignment.fasta` (MAFFT) → `alignment.trimmed.fasta` (trimAl) → `tree.treefile` (IQ-TREE) and `tree.named.treefile` (same tree with readable names); `tips.tsv` (what each tip is), `tree.iqtree` (full IQ-TREE report), `build.log` (every command), `build_info.json` (date, counts, model, program versions) | The tree itself, plus every step that made it, so anyone can check or repeat it. |
| `benchmark/` | Leave-one-out test: each well-documented sequence is hidden and placed back on the tree; `scores.tsv` says if it came back right; `calibration.json` holds the cut-offs learned from it; `run_info.json` records which tree it ran on | Tells us how far to trust verdicts on this tree, and sets the cut-offs the verdicts use. |
| `README.md` | Plain-language story of this genus: choices, problems, open questions | For learners and for the next person (or Claude) who picks it up. |

**Genus checks** (`genus-checks/<check>/`): one-off trees that answer "is this sequence in genus X?" for a single
sequence. They use the same file names as a genus folder (so the catalogue and the reviewer export read them), but sit
one level deeper so the placement tool never loads them as a genus. Each has its own README with the question, the
answer and the caveats. Export one for the viewer with
`python scripts/export_tree_review.py --data reference-data/genus-checks --genus <check> --title "..."`.

Shared across genera: `identifiers/`, the identifier registry (who counts as an expert identifier and why; see its README).

## How to use a tree ("draw from it")

- **Look at it:** open `<genus>/tree/tree.named.treefile` in FigTree or paste it into iTOL.
- **Place new sequences on it:** `mycoview-placement run my.fasta --genus Megacollybia --out results/run1`,
  or `python scripts/find_genus.py my.fasta --out results/run1 --asap <asap>` if you don't
  know the genus. Every result records which tree it used (`reference_set` holds the first
  16 characters of the SHA-256 of `tree/tree.treefile`; the same code is in the catalogue's
  `tree_sha256_16` column), so any verdict can be traced to the exact tree version.

## Sending a tree to expert reviewers

The website's Explorer has a tree review page (`/explorer/tree/`). It draws a tree and marks in red the
GenBank sequences the tool cannot decide on: records whose name rests on nothing independent
(provenance `unknown`). A reviewer clicks a red tip, reads why it was flagged, what the tree shows around
it and links to check it, and answers: use it, the name is wrong (and what it is), or don't use it.

**Trees listed in `published_trees.tsv` publish themselves** (docs/publishing-trees.md): when a change reaches `main`,
GitHub exports them and uploads each one whose content changed as a new revision. Send reviewers the permanent link
`/explorer/tree/?id=<series>` (e.g. `?id=pluteus`; add `&tip=<tip label>` to open one tip). It always opens the newest
revision, and answers given on older revisions carry forward by tip. The tree's alignment travels inside the file.

For a tree that is not in the list, by hand:

1. Export it: `python scripts/export_tree_review.py --genus pluteus --out pluteus-tree-review.json`
   (contract `mv-tree-review/1`; it holds only what is already public in this folder). The tree's `alignment.fasta`
   (MAFFT, before trimAl) goes inside the file, gzip-compressed with a fixed timestamp, and is also written beside it
   as `<id>.alignment.fasta.gz`.
2. Upload the file on the Explorer's set-up page (owner only), section "Reviewer trees".
3. Send the reviewer the link `/explorer/tree/?id=<series>`.
4. Download the answers from the same section (contract `mv-tree-answers/1`) to bring decisions back here.

Tips the tree strongly agrees with (only documented name nearby is their own, at least 2 documented sequences of it, nearest within 0.01 substitutions per site) are shown light green: a hint so reviewers can confirm them in batches, never support (Donn decided 2026-12-11). Records GenBank still calls unpublished are counted as published when their reference title matches a paper listed in `published_titles.tsv` (checked by hand, with link), or when a paper's sequence table in `published_tables/` used them under the same name; a different name in the paper is shown to the reviewer as a suggestion. Documented records (not types) whose name the tree disagrees with are also sent for review (Donn, 2026-12-11: review published data only when errors or newer names are caught). The export uses the current provenance in refset.tsv, not the copy frozen in tree/tips.tsv. By hand, when re-exporting the same build with new notes, pass `--revision 2` (3, ...) or `--content-id` so the id changes; the website refuses a second upload under the same id.

Each answer records the revision and the tree file's SHA-256 it was given on. A newer revision of the same series
shows it as that reviewer's current answer for the same tip (marked *moved* if the tip changed place), until they
answer again or take it back.

### Reading aids in the viewer, and the files behind them

- **Paper links on blue tips.** `paper_dois.tsv` maps each paper a GenBank record cites to its DOI. DOIs were looked up on
  Crossref and kept only when Crossref's title is the start of GenBank's citation (a few checked by hand; the `match`
  column says how). A paper with no DOI found still shows its citation. Types also link to Index Fungorum for the name.
  Add rows when new papers appear; re-export to pick them up.
- **Colour sections.** `<genus>/sections.tsv` lists each section with indicator species from a published classification
  (Pluteus: Justo et al. 2011). The viewer shades the clade holding that section's documented indicator sequences. A genus
  without the file gets its well-supported major clades instead.
- **Approximate ages.** Tree distance divided by an ITS rate (Ryberg & Matheny 2012: 1.42-5.84 substitutions per site per
  billion years in six Agaricales lineages, median 3.1). A rough guide only; the exporter's `CLOCK` holds the wording.
- **Curator questions.** Open rows in `<genus>/curator_questions.tsv` (e.g. the benchmark's wrong calls checked against
  papers) put that record up for review, red, with the question's evidence and recommendation, whatever its provenance.
- **Support advice.** Uses SH-aLRT/UFBoot thresholds from the IQ-TREE documentation (80/95), the branch length, and the
  per-tip sequence length and ambiguous-base count the exporter now writes (`bp`, `ambiguous`).

## How to update a tree

1. **New data:** fetch again with `scripts/fetch/fetch_sources.js` (built-in browser), then
   `python scripts/add_genus.py --genus <genus> ...` (see the top of that script). It writes a
   new dated `raw/sources_<date>.json.gz` and rebuilds refset → provenance → tree → benchmark.
   Keep the old snapshot; it is the record of the previous version.
2. **Same data, new decision** (new root, a name correction, a confirmed expert): edit
   `genus.json` or the `.tsv` file, then re-run from the step it affects, for example
   `python scripts/add_genus.py --genus <genus> --from provenance` or `--from tree`.
3. Big genera (thousands of tips, like *Pluteus*) run on the Mac Studio.
4. Run `python scripts/tree_catalogue.py`, commit everything on a branch, open a pull request.
   If the catalogue says "run on an older tree: rerun the benchmark", the benchmark is stale.

**Old versions are never lost:** git keeps every committed version. To see a tree's history:
`git log --oneline -- reference-data/<genus>/tree/tree.treefile`; to get an old one:
`git show <commit>:reference-data/<genus>/tree/tree.named.treefile`.

Note: the committed *Clitocybula* tree was built before MAFFT was set to one thread, so a
rebuild gives a very slightly different alignment and cannot match it byte for byte. Every
build since runs MAFFT's refinement on one thread (`--threadit 0`), so the same input gives the same alignment.

## Rules for this folder

- **Commit it or lose it.** Results made on the Mac Studio are copied here as soon as a run
  ends. The Mac cannot push to GitHub, so a Claude session copies the files off it and commits
  them from the cloud.
- **Backed up in four places** (GitHub, the Mac Studio, Google Drive, Zenodo), checked every
  month: see [`docs/backups.md`](../docs/backups.md). The backups copy only what is committed.
- **This repository is public.** No iNaturalist logins, no coordinates, no private notes.
- **Credit every program.** `build_info.json` and `run_info.json` record program versions;
  `docs/methods.md` cites them.
