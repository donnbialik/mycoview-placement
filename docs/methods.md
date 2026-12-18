# Methods (rules 0.5.0, draft)

This page is written for people learning the process as much as for reviewers.
Every result records the rules version, reference-set version and program versions.

## Identity

Default: MycoBLAST-style adjusted identity (Stephen Russell, Mycota Lab), computed by
our own code and identical to Josh Walker's adjusted-identity 0.2.11 on our shared test
set (21 Ramaria pairs plus 300 random variants, checked for the default and four options). How each rules 0.1 difference was
found and closed: `docs/identity-parity.md`.

1. Align with edlib (unit-cost edit distance), two-pass semi-global, as adjusted-identity does.
2. Score only the overlap; terminal overhangs are not differences.
3. Same base, or an ambiguity code sharing a base with the other symbol (N included), is a match.
4. Adjacent non-matching columns form one variant range.
5. Bases that only lengthen the neighbouring repeat (homopolymer or two-base repeat) are
   peeled off and not counted. This includes a substitution between two homopolymers of
   its two bases (`CC|T` vs `C|TT`), which MycoBLAST reads as two repeat-length shifts.
   Results label these ranges `repeat_boundary` and report what the identity would be
   if they were counted (see below).
6. What remains counts: one edit per differing base plus one per length difference.
7. Identity = 1 − edits / scored positions.

Always shown beside it: raw identity (identical columns / overlap columns), coverage,
substituted bases, indel events, repeat-length differences forgiven, substitutions
between repeats forgiven with the identity they would give if counted
(`identity_boundary_counted`), and every variant range with a plain-language note on
how it was scored.

Options, off by default: `platform="sanger"` (no repeat forgiveness), `indel_cost="length"`
(every gapped base counts), `repeat_motif_max` (1 = homopolymers only), `ambiguity`,
`n_policy="ignore"`, `aligner="affine"`, `hp_max_len`, `count_boundary_substitutions`
(a substitution between two repeats counts as one difference instead of being forgiven;
added in rules 0.3.0 at Donn Bialik's request so learners can see when a match depends
on that forgiveness).

Deliberate differences from adjusted-identity (inputs it would mishandle and off-by-default
options only) are listed in `docs/identity-parity.md`.

## Finding the group (orientation, rules 0.5.0)

`src/mycoview_placement/orient.py`; explained for learners in `docs/reading-a-result.md#finding-the-group`.
Lets the tool start from nothing but a sequence.

- Reference: NCBI RefSeq Targeted Loci, fungal ITS (BioProject PRJNA177353; Schoch et al. 2014,
  Database 2014: bau061), with NCBI taxonomy, built by `scripts/build_orientation_db.py` into
  `reference-data/orientation/` (date, record count and SHA-256 in `build_info.json`; every result
  records the version used). Records from type material are flagged from NCBI's title.
- Prefilter: the 300 records sharing the most 8-base words with the query (either strand).
- Identity: adjusted identity, the same MycoBLAST rules as everywhere else.
- Pool: matches covering at least 60% of the query within 1 percentage point of the best; type material
  counts twice.
- A rank is named when at least 70% of the pool agrees and the best identity reaches the rank's
  threshold from Vu et al. 2019 (Stud. Mycol. 92: 135-154): genus 94.3%, family 88.5%, order 81.2%.
- Tree choice in automatic mode (`run.choose_tree`): a named genus with a tree; else, if the named genus
  has no tree and its match beats every built tree, no tree (logged as wanted on the analysis computer,
  `~/mycoview/wanted_genera.tsv`); else the closest built tree from the genus check (85% floor); else none.
- RefSeq copies: `refseq_sources.tsv.gz` maps each RefSeq record (NR_...) to the GenBank record(s) NCBI says it is
  identical to or derived from (from each record's REFSEQ comment). The check that leaves a submitted record out of
  its own comparison (`run.same_records`) treats the two numbers as one record, in both directions.
- The orientation never names a species and never decides a verdict. With a chosen genus it is shown
  as evidence and the result says when it disagrees with the chosen tree.

Not yet: UNITE species hypotheses as a second orientation source (needs its release download and
licence note), and a benchmark of the orientation step itself.

## ITS region first, and a tree for every sequence (rules 0.7.0)

- **ITS cut out first** (`src/mycoview_placement/trim.py`): every submitted sequence goes through ITSx
  (`-t F --partial 50`, the settings `build_tree.py` uses for references) and, where the region is found
  (at least 150 bases, a plain stretch of the submission), ITS1 through ITS2 is what the orientation, genus
  check, identity and placement use. SSU and LSU flanks are left out and the evidence says how many bases.
  Why: on 12 Dec 2026 a 913-base Helotiales sequence (job 9) carried 398 bases of SSU with an insertion
  (likely a group I intron). Whole, its best RefSeq match was 85.4%, below the family threshold, so no tree
  was attempted. Its ITS region alone matched at 93.9% (*Neometulocladosporiella seifertii*, type).
- **GenBank length filter for on-the-fly sets**: `AND 100:10000[SLEN]` in the search, and records outside
  that length dropped. The ITS term also matched *Botrytis* genome and chromosome records; one sequence
  field over 131,072 characters stopped `assign_provenance.py`, so the same job also lost its on-the-fly tree.
- **Broad tree as last resort** (`ondemand.build_broad`): when no curated tree fits and the on-the-fly set is
  skipped or fails, a tree is built from NCBI's curated set alone (local, nothing fetched). It holds the 60
  nearest records by adjusted identity (records covering under 60% of the query only if fewer than 6 do), at
  most 3 per genus, identical sequences once. It is rooted on the nearest type record whose order (else
  class, else phylum) is *named* and differs from the one 70% of the nearest 10 share. A record with that rank
  blank is never taken as outside, because it may sit inside. The tree is built with `build_tree.py` and
  placed on with `place_queries.py`, as for any tree. The verdict is set to *unresolved* whatever mPTP and
  ASAP say, because with a few records per genus their groups say nothing about species. Their reading is
  quoted only as a pointer. `reference_mode` is `"broad"`. If the tree programs are missing or a step fails,
  the orientation-only result remains, naming every reason.

## On-the-fly reference sets and tree excerpts (rules 0.6.0)

- **Orientation margin.** A rank is named only if the closest record of any other name at that rank is at least
  2 points further away; otherwise the result says the two are too close to separate. The 12 Dec 2026 test
  (iNat 362549098: 95.6% to one *Agrocybe*, 94.2% to *Hebeloma*) had been called "genus *Agrocybe*, 100% agree".
  A name resting on one record says "1 record", not a percentage.
- **On-the-fly set** (`src/mycoview_placement/ondemand.py`): candidate genera within 3 points of the best
  RefSeq match (at most 3); GenBank (esearch/efetch, every type record, then every other record through the
  E-utilities history server) and iNaturalist (every observation with DNA Barcode ITS, read to the last page);
  UNITE not fetched. Until engine 0.8.0 these stopped at 3,000 and ~1,000 records per genus (see rules 0.8.0
  below). Then the curated
  pipeline unchanged: `build_refset.py`, `assign_provenance.py`, selection of the 150 nearest + up to 40 type
  records (at least 10 per genus where available; since rules 0.10.0 counted by distinct sequence, see below), outgroup = nearest RefSeq type of
  another family, `build_tree.py`, `place_queries.py`. Calibration: identity 98.41% (Vu et al. 2019), pendant
  cutoff 0.15, marked "not benchmarked". Nothing is written to `reference-data/`.
- **One genus is the ingroup.** The genus of the record nearest the sequence is the ingroup; the other candidate
  genera stay on the tree as labelled neighbours, as on a curated tree, so mPTP and ASAP delimit species inside
  one genus. A sequence that really belongs to a neighbour lands among the neighbours and the result says so.
- **mPTP mode chosen per tree** (`mptp_mode: "auto"` in genus.json). Both modes run on the reference tree alone;
  the one whose groups agree best with the documented names (pairs of type, published or expert records: same
  name together, different names apart) is used, and the result reports both scores. Why: on the first test
  (141 *Agrocybe* records, 12 Dec 2026) multi made 1 group (12% of documented pairs right) and single 20 groups
  (93%). On the curated genera the same rule picks multi, the mode their benchmarks used: *Clitocybula* multi
  94.9% vs single 94.3%; *Megacollybia* 87.2% vs 86.9%. Curated genera keep `"multi"` fixed.
- **Tree excerpt** (`src/mycoview_placement/excerpt.py`): from the grafted tree; smallest clade round the query
  with ≥ 6 references, plus one level if that adds ≤ 6; zero-length branches drawn as one fork; UFBoot ≥ 70
  shown; the EPA-ng fork carries no support; groups away from the query with > 3 records folded; "=" when
  adjusted identity is 100% over the overlap. Drawn independently of Synnemata's code; the format credits theirs.

## More leads for choosing genera (rules 0.9.0)

- **Why.** NCBI's curated fungal ITS set (RefSeq) holds mostly type-derived records, so a genus can be absent
  from it. iNat 375587948 (*Camarophyllopsis* sp. 'VA01', 13 Dec 2026, job 11) was 80.1% to its best RefSeq
  record, below the family threshold, so no on-the-fly set was attempted and only the broad tree was built.
  RefSeq holds no *Camarophyllopsis*; GenBank holds 75 ITS records of the genus, two of them 99.7-100% to the
  sequence (PP831658, PZ847180; NCBI BLAST 14 Dec 2026), and iNaturalist 24 observations with DNA.
- **Rule** (`ondemand.choose_candidates`). Only when the best RefSeq match is below the genus threshold (94.3%):
  pool, per genus, the best identity from (a) RefSeq hits covering ≥ 60% of the query, (b) an NCBI BLAST
  search (URL API, blastn megablast, `core_nt`, `Fungi[Organism]`, 100 hits; hits covering ≥ 60% of the
  query; BLAST identity = identities / alignment length of the first HSP) and (c) the genus of the filed name
  in the label (`iNat_<n>_<Genus>...` or `<accession>_<Genus>...`, as the website writes them). Genera within 3
  points of the best lead (at most 3) are fetched, if that best lead reaches the family threshold (88.5%); the
  filed genus is always fetched. Words that are not genera (Uncultured, Fungal, names ending -aceae, -ales,
  -mycetes ...) are ignored. If BLAST fails or gives no answer (two searches of 5 minutes each), the result says so and the other leads
  are used. A search still waiting after 5 minutes is dropped and sent once more (two searches from the Mac
  stalled at NCBI for over 30 minutes on 14 Dec 2026; the same search sent again answered in 1.3 minutes).
  When RefSeq reaches the genus threshold nothing changes.
- **Outgroup.** For a candidate genus with no RefSeq record, its family is read from NCBI Taxonomy, so the
  outgroup is a RefSeq type record of another family (*Camarophyllopsis*: Clavariaceae, not *Clavulinopsis*).
- **Polling.** One BLAST request at most every 10 s, the result polled no sooner than NCBI's estimate and then
  once a minute, as NCBI's usage guidelines ask. One search per distinct sequence in a job.
- These leads choose what to fetch only. Support still comes only from the tree, the identity to each record
  and the documented names (type, published, expert), as before.

## Reference trees

Built by `scripts/build_tree.py --genus clitocybula`. Each step is explained for learners in
`reference-data/clitocybula/tree/README.md`.

1. Cut out ITS1 + 5.8S + ITS2 with ITSx (fungal profiles, partial regions of at least 50 bp accepted).
2. Drop sequences that cover less than 80% of the region (the median complete ITS length) or
   have more than 1% ambiguous bases.
3. Keep one sequence per specimen: strongest provenance first, then the longest.
4. Leave out rows in `tree_exclusions.tsv`. Mark rows in `outside_clitocybula.tsv`, and
   neighbour genera from `neighbour_lineages.tsv`, as "not *Clitocybula*": they stay in the
   tree so that look-alike samples have somewhere to land, but never count as support.
5. Align with MAFFT L-INS-i, trim with trimAl `-gappyout`, and infer the tree with IQ-TREE
   (ModelFinder by BIC, 1,000 SH-aLRT and 1,000 UFBoot replicates, fixed seed).
6. Root on the named outgroup (*Clitocybula*: *Megacollybia rodmanii* holotype EU623761.1).
   A root test is built with every outgroup candidate included.

## Placement and species boundaries

Run by `scripts/place_queries.py --genus clitocybula`; explained for learners, with the first
results, in `reference-data/clitocybula/placement/README.md`.

1. Fit the query into the reference alignment with MAFFT `--addfragments --keeplength
   --adjustdirection`, then keep trimAl's columns (column map re-derived and checked).
2. Re-fit the tree's model (TPM2uf+I+R3) with RAxML-NG `--evaluate`, and place the query
   with EPA-ng, keeping every spot up to 99.9% of the weight (`--filter-acc-lwr 0.999
   --filter-max 10000`; EPA-ng's default keeps only 7, which is too few
   when a query matches dozens of identical references; changed in 0.5.2). Report the best branch's likelihood weight ratio, how many branches hold 95%
   of the weight, EDPL (gappa), pendant length, and the smallest supported clade
   (SH-aLRT ≥ 80, UFBoot ≥ 95) holding all of them. Pendant length > 0.15 is flagged as
   "fits nowhere well" (calibrated by the benchmark, below).
3. Graft the best placement onto the tree (gappa `examine graft`) and run mPTP (ML,
   multi-rate, minimum branch length from `--minbr_auto`) on the *Clitocybula* part of the
   tree. Neighbours are removed for this step, because one tip per species breaks mPTP's
   model; *Clitocybula* groups are the same with or without them.
4. ASAP (Jukes-Cantor distances, default settings) on the *Clitocybula* sequences plus the
   query. The best-scoring grouping decides; the second best is shown.
   ASAP's statistical test uses random numbers seeded from the clock. Its `-x` (seed) option
   does not work in this build (iTaxoTools ASAPy 7cd38ba: `x` is missing from the option list,
   and the code would fall through into `-u`), so two runs can differ slightly. Measured
   2026-12-08 on *Megacollybia* (145 tests, identical code and data): 1 best grouping and about
   20 second-best groupings changed between runs; no verdict changed. If ASAP is asked for and
   exits with an error, the run now stops instead of carrying on without it.
5. Adjusted identity to every reference, shown with provenance. With a calibration file
   (`benchmark/calibration.json`) it takes part in the verdict.
6. Leaning, following the spec's verdict table: Same as *X* (both methods group it with
   documented *X*, identity to a documented *X* is inside the calibrated range, and no other
   named species, and no provisional species, in its group is inside the range; provisional
   names never count as support but do compete, as decided for the close sisters *C. intervenosa*,
   *C. fuscostriata* and 'lacerata-IN01'), Same as provisional (both methods group it with a provisional species, identity to that provisional's references is inside the range, and no named species in its group is inside the range; documented species in the group below the range don't block it, because the methods lump close sisters such as 'lacerata-IN01' with *C. intervenosa* and *C. fuscostriata*: rules 0.4.0, decided by Donn Bialik 2026-12-08), Sister but distinct
   (both keep it alone and identity to every documented reference is below the range), Not
   *Clitocybula*, or Unresolved with the reason. A query shorter than 60% of the median
   reference ITS is "partial": any other named species inside the range, in its group or
   not, blocks "Same as", because the range was set on full-length ITS and short stretches
   can make two species look closer (*C. abundans* and *C. lacerata*: at most 98.5% on full
   ITS, up to 99.5% on ITS2 alone).

Curator decisions are kept apart from the source data: `name_corrections.tsv` (names) and
`provenance_corrections.tsv` (evidence; applied by `scripts/assign_provenance.py`,
logged in `provenance_log.tsv`).

### Who identified it

A record's named identifier counts only as the identifier registry allows
(`reference-data/identifiers/`, explained in its README; updated with
`scripts/identifiers.py`, every change logged). Experts (professionals and published
amateurs, Donn 2026-12-08) count everywhere; field identifiers count only for species
outside the genus's look-alike groups (`lookalike_groups.tsv`); anyone else, or anyone not
yet reviewed, does not count. The record's note says which applied. The registry is shared
by every genus, including ones added later. An expert can also be a **genus specialist** for
a genus (Donn, 2026-12-13; Alfredo Justo for *Pluteus*); their records in that genus say so,
and there an identification with no kept specimen counts as fully as one on a kept specimen
(`specialist_unvouchered`).

### Benchmark and calibration

`--benchmark` hides each truth-set sequence in turn (every documented *Clitocybula*
reference in the tree, and every neighbour), removes it from tree and alignment, re-fits the
model and places it back. `scripts/score_benchmark.py` scores the outcomes and
writes `benchmark/calibration.json`:

- Pendant cut-off = longest pendant seen for a sequence that belongs in the tree, plus 25%,
  rounded up (0.15).
- Identity range lower bound = halfway between the lowest same-species and the highest
  other-species identity among documented references, rounded down to 0.1% (98.6%); if the
  two overlap, the single cut-off with the best accuracy.
- Accuracy per verdict with Wilson 95% intervals. Results and caveats:
  `reference-data/clitocybula/benchmark/README.md` and `reference-data/megacollybia/README.md`.

Each genus is calibrated on its own: Clitocybula's range is >= 98.6%, Megacollybia's
>= 99.53% (its species are much closer in ITS).

### Pairs ITS can't split

A curator can list two described species that ITS can't tell apart (`inseparable_pairs` in
the genus's `genus.json`, with who decided). When every species inside the identity range
belongs to that pair and one of them has a documented reference there, the verdict is
"Same as A or B (a pair ITS can't split)" with the evidence, instead of Unresolved. The
benchmark counts it right when the pair includes the true species. First pair:
*Megacollybia rodmanii* and *M. subfurfuracea* (Donn Bialik, 2026-12-07).

### Finding the genus

`scripts/find_genus.py` screens a query by adjusted identity against the references of every
built genus, including their labelled neighbours. The genus with the closest own reference
is chosen, and the query is placed on that genus's tree, which gives the verdict. Below 85%
to everything, it reports that no tree covers the group yet. If the closest reference is a
labelled neighbour, it says so and still places the query, so the tree decides.

### Running jobs

A submitted sequence that is itself a reference of the tree (its GenBank/UNITE accession or iNaturalist
number in its name, or in the title of a one-sequence job, and at least 99% identical) is judged with that
reference left out (`place_queries.py --hide`), as in the benchmark, so it is never compared with itself.

`mycoview-placement run` (src/mycoview_placement/run.py) runs the genus check and the placement
for a FASTA file or an `mv-placement-job/1` from the website, and writes the answer as
`mv-placement-result/1` (src/mycoview_placement/result.py), checked with the website's own rules
first. Verdict words: "Same as X" and "Same as A or B" = matches_known; "Same as provisional" =
merge_with_provisional; "Sister but distinct" = new_candidate; "Not *Genus*" and "Unresolved" =
unresolved (the reason says which). Every evidence item links to
[reading-a-result.md](reading-a-result.md). `mycoview-placement worker` collects jobs from
mycoview.com with a Cloudflare Access service token and posts the results ([worker.md](worker.md)).

## Software (versions pinned in docker/)

| Program | Version | Use |
| --- | --- | --- |
| IQ-TREE | 3.1.4 | reference trees, with ModelFinder (Kalyaanamoorthy et al. 2017), UFBoot2 (Hoang et al. 2018) and SH-aLRT (Guindon et al. 2010); Wong et al. 2026. A genus can fix the model instead (genus.json `tree_model`; Pluteus uses GTR+G as Justo et al. 2011 did) |
| MAFFT | 7.526 | alignment, L-INS-i (Katoh & Standley 2013); `--auto` (FFT-NS-2) for genera of thousands of sequences (genus.json `mafft_strategy`; Pluteus) |
| ITSx | 1.1.3 | ITS extraction (Bengtsson-Palme et al. 2013), with HMMER 3.4 |
| trimAl | 1.5.1 | alignment trimming (Capella-Gutiérrez et al. 2009) |
| edlib | 1.3.9 | identity alignment (Šošić & Šikić 2017) |
| adjusted-identity | 0.2.11 (tests only) | reference for identity parity (Walker 2025) |
| RAxML-NG | 2.0.4 | model parameters for placement (Kozlov et al. 2019) |
| EPA-ng | 0.3.8 | placement (Barbera et al. 2019) |
| gappa | 0.9.0 | grafting, EDPL (Czech et al. 2020) |
| mPTP | 0.2.4 | species boundaries from the tree (Kapli et al. 2017); placement + PTP as in EPA-PTP (Zhang et al. 2013) |
| ASAP | command-line C source, iTaxoTools ASAPy commit 7cd38ba | species boundaries from distances (Puillandre et al. 2021); includes BIONJ (Gascuel 1997) |
| BLAST+ | to pin | see spec |

## Rules 0.8.0 (engine 0.8.0): read every record, say which in-range name is closest

Prompted by iNat 417378280 (13 Dec 2026). The Placement Check said "groups with provisional *Ramaria* sp. 'AZ02'
(98.6%, 91% coverage)"; Synnemata said *Ramaria* sp. 'PNW10' (99.8%, 100% coverage). Synnemata was right: over
ITS the sequence differs from the PNW10 record (iNat 329926759) by 1 base and from AZ02 by 8 substitutions.

- **Every record is fetched.** The on-the-fly iNat fetch read oldest first and stopped after ~1,000 usable
  records. *Ramaria* had 2,355 iNat records with ITS; the job read 1,188 and never saw the newest 1,167, PNW10
  among them. Both fetches now read to the end (safety ceiling 25,000 per source and genus; a fetch that reaches
  it says in the result how many records were left out). The result says "every record found was read".
- **Identity over the same stretch of DNA** was fixed separately in rules 0.7.0 ("ITS region first",
  above): the submitted sequence is now cut to ITS before anything is compared. On 417378280 that turns
  98.65% at 91% coverage (whole sequence vs ITS-only references, with alignment-edge artefacts) into 98.98%
  ITS to ITS at 100% coverage.
- **Which in-range name is closest.** When more than one species is inside the identity range, the result now
  names the closest and gives the adjusted differences to each (417378280: PNW10 1 difference over 591 bases,
  AZ02 6). The verdict stays Unresolved: on an uncalibrated on-the-fly tree the general 98.41% range can't
  separate two provisionals ~1% apart, so a curator judges.
- **Wide groups are flagged.** When an mPTP or ASAP group holds 3 or more documented species or 8 or more names,
  the result adds a note that the group is wider than one species, so sharing it is weak evidence on its own
  (417378280's mPTP group: 65 records under ~26 names). Wording only; verdicts are unchanged.

Rerun of 417378280 with the missed records added and these rules: placement next to PNW10 (weight 1.0), identity
PNW10 99.8% and AZ02 99.0% at 100% coverage, "Unresolved ... Closest is *Ramaria* sp. 'PNW10'".


## Rules 0.15.0 (engine 0.18.0): a clear gap can name the species on an on-the-fly tree

On-the-fly sets have no benchmark, so a name is "within range" at the general 98.41% (Vu et al. 2019), and
close sister species often are. Until 0.15.0 any second name inside it blocked "Same as". Donn Bialik chose
(17 Dec 2026, after iNat 395630179: 100% to *Lactarius cinereus*, Unresolved because *L. blennius* was 98.6%) to
name the species when a clear gap separates it. `place_queries.gap_check`, on on-the-fly sets only (calibration
source "general") and only for full-length queries:

- X is the closest name, a documented name both mPTP and ASAP put in the query's group, strictly closer than
  every other name inside the threshold, with at least 3 references holding ITS.
- X's spread: the largest distance (1 − adjusted identity, same scoring as the identity column) from any X
  reference to its nearest fellow X reference, over up to 60 X references nearest the query.
- For each other name R inside the threshold: R is separated if the smallest X-to-R reference distance is larger
  than X's spread and the query's distance to R is larger than X's spread.
- The query must be no farther from X than X's spread. Then the verdict is "Same as X" with the numbers; else it
  stays Unresolved and says which test failed.

This is the barcode gap of Meyer & Paulay (2005, *PLoS Biol* 3:e422), taken between nearest neighbours (as in
Meier, Shiyang, Vaidya & Ng 2006, *Syst Biol* 55:715). On iNat 395630179: X spread 0.5% (49 references), nearest
*L. blennius* 1.2% from an *L. cinereus*, *L.* sp. 'SE102' 1.5%. A strict max-intra vs min-inter gap over every
pair would fail here (the farthest two *L. cinereus* records differ by 1.4%), so the nearest-neighbour form is a
choice, made because a species' records need only be closer to each other than to another species'.

**Species Name Override** (`build_refset.inat_label`, on-the-fly sets only): an iNat reference is named by its
Species Name Override when it has one with genus and epithet; the community taxon goes in the note. The override is
"sequence_derived" (assign_provenance.py), so it is never support; it only stops a record checked against its
sequence from standing as a rival under an older photo-based name (iNat 239839799: taxon *L. griseus*, override
*L. cinereus*, ITS identical to *L. cinereus* records; it alone blocked the gap above). Curated genera keep the
names they were built with.

## Rules 0.10.0 (engine 0.10.0): one tip per distinct sequence on on-the-fly trees

Prompted by Donn's question (14 Dec 2026) whether adding more iNat records would raise support values. More
records help when they cover lineages the tree lacks; many near-identical copies don't, because on ITS support is
limited by how few sites differ, and copies sit on zero-length branches that EPA-ng splits the placement weight
over (417378280 on engine 0.8.0: 14% on the best spot, spread over identical *Ramaria* sp. 'PNW10' records).

- **Places go to distinct sequences, not records** (`ondemand.select`). Records whose stretch matching the
  submitted sequence is the same, base for base, count as one sequence (so copies of one ITS with different
  SSU/LSU flanks are one). The 150 nearest, the 40 types and the 10 per genus are counted in distinct sequences.
  Every record carrying a chosen sequence comes along, whatever its name. Before 0.10.0 a second record with the
  very same sequence was dropped, so it was missing from the closest references; now none is dropped.
- **Same name + identical ITS share one tip** (`share_identical_tips`, as Pluteus since 2026-12-08). The tip is
  the best-documented record; the others are listed in `tree/identical_copies.tsv`, named under that tip in the
  closest references ("+N identical copies"), and the tip rests on the strongest evidence among them. Records with
  identical ITS but **different names keep their own tips**, so the disagreement stays visible to mPTP, ASAP and
  the reader. Neighbour records now share tips too (with each other only), on every genus that uses the setting.
- **Near-identical sequences are not merged.** Merging sequences that differ by a base or two would change the
  identity numbers shown and hide real differences from mPTP and ASAP; distinct sequences keep their own tips.
- **Named lineages the tree would lack are added**: one record (the nearest) of each documented species
  (type, published or expert) of the candidate genera not yet on the tree, up to 40. More tips spread across the
  genus give the sequence correct neighbours further out and break up long branches; they are chosen by evidence,
  so they also anchor names. Provisional and undocumented names don't earn such a place.
- **Weight on identical references** (`place_queries.placement_summary`): when the nearest reference has
  identical-ITS partners on the tree (different names, or a curated tree without shared tips), the result also
  gives the weight summed over all spots next to them (`identical_refs_weight`), the share that points at that
  sequence. Wording only.
- **The submitted record as an identical copy**: the check that leaves a submitted record out now also finds it
  when it shares a tip as a copy (`run.same_records`); it is then taken off that tip's copies
  (`place_queries --hide`), so it never lends the tip its own evidence.
- **Fixes after the Mac reruns of past on-the-fly jobs (14 Dec 2026):**
  - *Identical allows compatible ambiguity codes* (`identity.same_sequence`): same length, every position agreeing,
    a code agreeing with the bases it allows (Y with C or T), as adjusted identity scores it. Job 7's three PNW10
    records differ only at Y/C and had stayed three tips, so the weight was still split (14% over 7 spots). Used
    for shared tips (best-documented, then least ambiguous, becomes the tip) and the summed weight.
  - *A record's genus is the genus it was fetched under* (`ondemand._genus_of`), not the first word of its name.
    Job 8 (*Thaxterogaster*): records filed as [*Cortinarius*] names, the section "Vibratiles" and *Phlegmacium* sp.
    'NC01' were fetched under *Thaxterogaster* but counted as neighbours, so a sequence 100% identical to
    *Thaxterogaster* records was called "between *Thaxterogaster* and its neighbours" and mPTP/ASAP never ran.
  - *At most 10 records of one name on one sequence go to the tree builder* (`MAX_COPIES`); the rest are listed
    as identical copies of their namesake's tip (`add_overflow_copies`), identical over the stretch the submitted
    sequence covers. Job 10 (*Botrytis*): keeping every record had sent 2,223 records (mostly *B. cinerea*) to the
    builder, 639 tips, ~57 minutes.

- **Second round of Mac reruns (14 Dec 2026):**
  - *Weight at the nearest reference* (`place_queries.tip_spots`): a tip on a zero-length branch sits on the node
    above it, so EPA-ng splits the weight over every edge meeting there. Job 7, beside the one PNW10 tip: 34% on
    the best edge, about a third on each of three. The summed weight now also counts edges whose end touches that
    point (within 0.001 substitutions/site; a branch of 1e-5 or less counts as zero, since IQ-TREE writes its
    minimum of 1e-6 rather than 0). Wording only. The verdict for job 10 names the record's accession.
  - *Alone, but inside the range of an undocumented record → Unresolved* (`leaning_with_identity`). Job 10 was
    "Sister but distinct" though it is 99.6% identical to *Rutstroemia* sp. MK213356, with all the placement
    weight beside it, because the closest *documented* reference was 93.5%. Undocumented and provisional names
    still never count as support; they now stop a "distinct" call, and the result names the record.

## Rules 0.11.0 (engine 0.11.0): test the genus; unmarked types; records under the wrong genus

From the *Camarophyllopsis* check of iNat 375587948 (Donn Bialik asked for all three, 2026-12-14).

- **Unmarked types** (`reference-data/hidden_types.tsv`, `src/mycoview_placement/hidden_types.py`). A record the
  protologue names as a holotype (or another name-bearing type) counts as type material even when GenBank does
  not mark it, and is shown and counted under the protologue's name (a curator's `name_corrections.tsv` wins).
  Each row cites the paper and who read it. First entry: MK894564, holotype of *Camarophyllopsis olivaceogrisea*
  (Zhang, Wang & Li 2019, MycoKeys 57: 85-100, doi:10.3897/mycokeys.57.36416). A specimen the paper only
  examined (MK894563) takes the name, not type status. `assign_provenance.py` flags published records filed
  under a placeholder whose paper's title says it describes new taxa (`possible_hidden_types.tsv`); they are not
  counted as types until a person (or Claude reading the paper) lists them.
- **Neighbouring genera's types on on-the-fly trees** (`ondemand.neighbour_types`): up to 3 NCBI RefSeq type
  records of each other genus in the ingroup's family, nearest to the query first (adjusted identity, cover at
  least 60%), 30 at most; from the same order when the family has fewer than 2 other genera. They are labelled
  neighbours, so mPTP and ASAP leave them out as for a curated tree.
- **Is it this genus?** (`place_queries.genus_check`): the smallest well-supported group (SH-aLRT >= 80, UFBoot >= 95;
  Guindon et al. 2010, Hoang et al. 2018 as in the IQ-TREE documentation) above the likely spots that holds a
  documented record of the genus or a record of another genus decides: confirmed, not confirmed, not that genus,
  or not tested. Shown as its own evidence line and in results.tsv (`genus_check`, `genus_check_text`).
- **Records under the wrong genus** (`ondemand.misfits`): after the tree is built, a record filed under the
  ingroup is retagged as a neighbour when it sits in the largest well-supported group, climbing from the group that
  one other genus's type sequences (at least 2) form, that holds no type of any other genus or of the ingroup and at
  most half of the ingroup's records. (The types' own group can be weakly supported: on the Mac rerun of iNat
  375587948 the 3 *Hodophilus* types formed an 84.7/55 group, inside a 100/100 group of 19 with 16 records filed as
  *Camarophyllopsis*.) Documented ingroup records inside do not block it. Listed in `misfits.tsv` and in the result.
  On the *Camarophyllopsis* genus-check tree this takes out exactly the 17 records in the *Hodophilus* clade; on the Mac rerun of the on-the-fly tree, the 16 in its 100/100 *Hodophilus* group.

Curated trees are unchanged: no curated genus holds a listed record, and the genus check only adds an evidence
line; no verdict depends on it.


## Rules 0.16.0 (engine 0.19.0): every reading names its closest documented species

Donn Bialik (17 Dec 2026), on a *Pluteus* reading: "our placement check got bogged down with the provisionals
and failed to include closest anchored type species." The query (*Pluteus* sp. 'plautus-PNW09') was 100%
identical to about twenty records, every one provisional or undocumented, including two misfiled ones
(KF306033 "*P. plautus*", KF306034 "*P. romellii*"). The closest-references list showed only those, the tree
excerpt counted those two misfiled names as its "two other species", and nothing said which species anchored by
a type, a publication or an expert was nearest. Three changes, wording and display only (verdicts unchanged):

- **Closest documented species.** `place_queries.detail` records the 3 closest described species names
  (genus + epithet, no provisional or aff./cf./sp. names, not set aside in doubtful_names.tsv) that have at least
  one ingroup record that counts as support, each with its best record and adjusted identity
  (`closest_documented`). They are always added to the result's closest references (`why_listed`: "closest
  documented species").
- **In the reason.** Unless the verdict is "Same as" a described species, or already names the closest documented
  species, the reason ends "Closest documented species (a type, publication or expert identification backs the
  name): …" (`result.closest_documented_note`).
- **In the tree excerpt.** After climbing until two other species are shown (rules 0.15.0), the excerpt keeps
  climbing until at least one of the species shown besides the query's own is documented
  (`excerpt.NEIGHBOUR_DOCUMENTED`), still never past a clade of 200 references.

On the curated *Pluteus* tree, with KC147677 (PNW09) as the query: closest documented species *P. longistriatus*
96.4% (ON006965), *P. heteromarginatus* 96.1% (HM562058), *P. minor* 95.7% (MN738655); the excerpt now shows
PNW09's sister group on the tree (folded: *P. velutinus*, *P. readiarum*; *P. longistriatus*,
*P. heteromarginatus*). A wider name hunt outside the tree found *P. svetlanae* (Malysheva 2025, holotype
PV037629) at 96.6%; it is not in the *Pluteus* reference set built on 8 Dec 2026, so the tool cannot name it
until the set is refreshed.

## Tree excerpt shows the closest relatives (rules 0.17.0)

Donn Bialik (18 Dec 2026), on *Umbelopsis* iNat 416486756 (Mac job 30): "Shouldn't things be arranged in such a
way to communicate closest relative?" The excerpt drew the sequence on EPA-ng's single best spot, beside
PX928741 ("*U. ramanniana*", about 5 adjusted differences away) with 40% of the placement weight, and showed
*U. satunensis* (type OP856533, 26 adjusted differences away) as the next branch out, through a branch with UFBoot 3.
The 13 records with 0 adjusted differences, the *U. macrospora* ex-holotype among them, sat one fork further off.
Three changes, display only (verdicts unchanged):

- **Drawn with its identical records.** When references have adjusted identity 100% to the query (the "="
  test), the query is taken off EPA-ng's fork, which has no support of its own, and drawn at the fork holding
  most of them (a fork of nothing but identical records is opened into the one above it; on a tie, the fork with
  a documented record). Those records are listed under it as "=" lines. If EPA-ng's best spot was elsewhere, the
  caption says where. Without identical references the EPA-ng fork stays, as before.
- **Unsupported branches merged.** Every branch whose reference clade has UFBoot below 70
  (`excerpt.COLLAPSE_BELOW`) is merged into the fork above it, so no record looks closer to the query than the
  tree search supports. Supports are read from the reference tree with references left out of placement
  (`--hide`, e.g. the submitted record itself) dropped from each clade first; without that, a clade holding the
  hidden record was never matched, and its weak support never applied.
- **Differences on every record.** Each record carries its adjusted differences from the query (`· 3 diffs`, the
  numerator of adjusted identity, so homopolymer-length differences are forgiven as in the identity figures; the
  overlap is added when the query is less than 80% covered). Branches at a fork are listed closest first; a fork
  with more than 10 branches (`excerpt.MAX_KIDS`) folds the farthest into one line that gives their range of
  differences and names up to 3 closest documented species among them. Folded groups give their range too.
- **Climbing.** Merging makes wide forks, so the fork above the 0.15.0/0.16.0 climb can exceed 200 references
  while no documented neighbour is in view. The excerpt then takes that one fork anyway; its far branches fold.

On job 30 the excerpt now opens with the query and its 14 identical records (*U. macrospora* type KM017730,
"*U. isabellina*" JN943033, "*U. ramanniana*" AB193533 and others), then the 1-2 difference records, with
PX928741 at 5 differences further down; the caption names EPA-ng's best spot. Lactarius jobs 27 and 28 and the
*Pluteus* 'plautus-PNW09' job 29 were redrawn to check the layout.


## Rules 0.18.0 (engine 0.21.0): the gap check runs on curated genera too

Donn Bialik chose (18 Dec 2026, decision card "Gap check on curated trees") to extend the rules 0.15.0
nearest-neighbour barcode gap from on-the-fly sets to curated genera, rather than letting only documented names
block a verdict. Same test as 0.15.0, inside the curated genus's own benchmark range (e.g. *Pluteus* ≥ 99.84%):
the closest name must be documented, in both the mPTP and ASAP groups, strictly closest, with ≥ 3 references;
every other name inside the range must be separated by a gap. Undocumented and provisional names still never count
as support. Benchmarks before and after are in the pull request.
