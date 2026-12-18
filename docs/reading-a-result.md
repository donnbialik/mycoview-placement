# Reading a result

Every verdict the tool gives comes with the evidence behind it. This page explains each piece in
plain words, one section per number, so you can check the verdict yourself. The website's "what
this means" links point here.

First the tool finds out where your sequence belongs (family and genus) and picks the reference
tree for it. Then it asks three independent questions, and reads the answers together:

1. **Where does it sit on the tree of known sequences?** (placement)
2. **Which species group does it fall into?** (two methods: mPTP from the tree, ASAP from DNA distances)
3. **How similar is it to named sequences, and do those names rest on real evidence?** (identity and provenance)

## The verdict

Every verdict is an **exploratory reading**, not a species delimitation. ASAP and mPTP propose
groupings of the sequences; methods like these can split populations, or geographic forms of one
species, as readily as species, and two species that share ITS will be lumped. So a verdict is a
lead to check with specimens, morphology and other evidence. It never renames, merges or
describes anything.

| Verdict | What it means |
| --- | --- |
| Groups with a known species ("Same as X") | Both species-group methods put it with documented *X*, and it is inside the identity range that, for this genus, separates same-species pairs from different-species pairs. "Same as A or B" means a pair the curator says ITS can't tell apart. |
| Groups with another provisional ("Same as provisional") | Both methods group it with a provisional (not yet described) species, it is inside the identity range of that provisional's references, and no named species in its group is inside the range. Documented species in the same group but below the range don't block it: the methods can lump close sisters (*C. intervenosa*, *C. fuscostriata* and 'lacerata-IN01' form one group) and identity tells them apart (decided 2026-12-08). Provisional names never count as support. A curator may want to compare them; an ITS grouping alone is no reason to merge. |
| Stands apart ("Sister but distinct") | Both methods keep it on its own, and it is outside the identity range of every documented species. On ITS alone this is not evidence of a new species: the closest species may be unsampled, or the group may vary more than the references show. |
| Cannot tell yet ("Unresolved") | The evidence is missing, weak or conflicting. The reason always says which. "Not *Genus*" also shows as Unresolved: the sequence lands among the neighbouring genera kept in the tree for that purpose, so this genus's tree can't judge it. |

Names count as support only when they rest on independent evidence: a type specimen, a published
study, or a specialist's identification. Names that come only from a DNA match (sequence-derived)
or from nowhere we know (unknown) are shown but never counted, so a name can't support itself.

## Preparing the sequence

Before anything is compared, the tool cuts out the ITS region (ITS1, 5.8S and ITS2) with ITSx, the same
program and settings used to build every reference tree (rules 0.7.0). Many submitted sequences also carry
part of the neighbouring genes, SSU before ITS1 and LSU after ITS2. Those stretches are left out because
the references usually lack them, and they can hold insertions the references don't have. In many
Leotiomycetes, for example, the end of the SSU carries an intron a few hundred bases long. Compared whole, one
such 913-base sequence matched its nearest relative at 85.4%. Its ITS region alone matched at 94%. The
result lists the regions ITSx found and how many bases were left out. If ITSx finds no ITS region, or the
region is shorter than 150 bases, the sequence is used as submitted, and the result says so.

## Finding the group

You don't need to know the genus. Before anything else, the tool compares your sequence with
NCBI's curated set of fungal ITS sequences (RefSeq, about 20,000 records, many of them from type
specimens) using adjusted identity (below). It then asks which **family and genus the closest
matches agree on**, not just what the single best match is called, because one mislabelled record
should not decide where a sequence goes.

- The pool is every match within 1 percentage point of the best one that covers at least 60% of
  your sequence. A match from a type specimen counts twice.
- A rank is named only when at least 70% of the pool agrees on it **and** the best match is close
  enough for that rank: 94.3% for genus, 88.5% for family, 81.2% for order. These thresholds come
  from a study of about 9,000 fungal barcodes (Vu et al. 2019, *Studies in Mycology* 92).
- If the pool is split, the result says between which names. If the best match is too far, it says
  that rank can't be named yet.

This step never names a species and never decides a verdict. It only says where to look.

**How much to trust a genus call.** NCBI's set is rarely wrong, but it is far from complete: many
species, and some whole genera, have no record in it. So "genus not named" means "don't know", never
"not this genus". Each result says how often, in NCBI's own set, the closest record at your
sequence's identity was in the right genus. For example: at 94.3% to 96%, 81% of the time for all
fungi and 92% for mushrooms (Agaricales). The full table is
reference-data/orientation/genus_reliability.tsv, and docs/ncbi-curated-set.md explains how it was
measured.

**Our own type sequences.** Where NCBI's set lacks a species whose type sequence is in one of our
curated reference sets, the tool adds that sequence to this step (about 60 of them, mostly Pluteus
and Panaeolus). Each one is labelled "MycoView type supplement" in the result, never passed off as NCBI's.

**Records that don't vote.** A few NCBI records look mislabelled. For example, two types filed in
different families are 99.1% identical. These are on reference-data/orientation/caution_list.tsv.
They never count towards the family or genus, and the result names any that came close.

**Per-family cut-offs (off unless asked for).** 94.3% is one number for all fungi. As an option, the
tool can use a genus cut-off worked out for the leading family from NCBI's set itself, following the
method of Vu, Nilsson & Verkley 2022 (dnabarcoder). The result says which cut-off was used.

## Choosing the tree

The tool judges species only on a genus it has built (a curated reference tree with a benchmark).
If you leave the genus empty, it chooses for each sequence:

1. If NCBI's set names a genus that has a tree, that tree.
2. If NCBI's set names a genus with no tree, and that match is closer than anything in the built
   trees, no tree: the result says where the sequence belongs, lists the nearest named records and
   where their names come from, and the genus is logged as wanted. That list decides which genus is
   built next.
3. Otherwise, the built tree whose references are closest (see the genus check), because those
   trees also hold the neighbouring genera, so they can tell whether a sequence belongs or not;
   but only if the membership check ("Is it this genus at all?", below) finds nothing that puts the
   sequence outside that genus.
4. If no built tree fits, a tree is built for the job: the on-the-fly reference set (below), or,
   when even that can't be had, the broad tree (below). Every sequence ends up on some tree.

If you choose a genus, that tree is used, unless the membership check says the sequence is not in that
genus. Then it is not placed there (the result opens with "Not <genus>" and the reasons) and the tool
looks for where it belongs, as above.
A job can hold sequences from different genera; each goes to its own tree.

## On-the-fly reference set

When no curated tree fits the sequence, the tool builds one for the job (rules 0.6.0). It takes every genus
among NCBI's curated records within 3 points of the best match (at most 3, so a sequence sitting between
*Agrocybe* and *Hebeloma* is judged on a tree holding both), fetches their ITS records from GenBank and
iNaturalist, keeps the 150 nearest distinct sequences plus every type record (up to 40) and one record of each
documented species the tree would otherwise lack (up to 40), roots the tree on the nearest type
record of another family, and then runs the same steps as on a curated tree. Three things are weaker than on
a curated tree, and every such result says so: the names are as filed, not checked by a curator; there is
no benchmark; and the identity range is the general fungal threshold (98.41%, Vu et al. 2019), not one
measured for these genera. Close sister species often fall inside that general threshold, so when they do,
the closest documented name is still given if a clear gap separates it from every other name inside the
threshold (rules 0.15.0, below). iNaturalist references are named by their Species Name Override when they have
one (the community taxon is noted); an override is never support. Records with the same name and the same ITS sequence share one tip on the tree
(listed as identical copies under it, never dropped), so a common sequence filed many times doesn't crowd the
tree or split the placement weight. Treat the verdict as a lead to check. The reference list, alignment and tree are
kept with the job on the analysis computer.

**A clear gap on an on-the-fly tree** (rules 0.15.0). Example: iNat 395630179 is 100% identical to
*Lactarius cinereus*, but *L. blennius* (98.6%) and *L.* sp. 'SE102' (98.4%) are inside the general 98.41%
too. A barcode gap means the records of one species are closer to each other than to any record of the other.
Here no *L. cinereus* reference is more than 0.5% from its nearest fellow *L. cinereus*, while the nearest
*L. blennius* reference is 1.2% from any *L. cinereus*, and the query (0.0% from *L. cinereus*) lies 1.4% from
*L. blennius*. So the verdict is "Same as *L. cinereus*", and the result shows these numbers. If any record
filed under another name sits as close to the species as its own records do (a mislabel, or a species ITS
can't split), there is no gap and the verdict stays Unresolved, saying which name failed the test. The check
needs at least 3 references of the closest name, is not used on partial sequences, and is not used on curated
genera, whose range comes from their own benchmark.

**The tree excerpt shows neighbouring species** (rules 0.15.0). The excerpt used to be the smallest group
round the sequence holding 6 references, which inside a big species showed only that species. It now climbs
until it also holds two other species (up to 200 references), and folds a group of one species into one line
("▸ 36 records: *Lactarius cinereus* (36)"), so sister species are in view.

**Closest documented species** (rules 0.16.0). Every reading names the three closest described species whose
names are backed by a type, a publication or an expert identification, even when the nearest records are all
provisional or undocumented. Example: a *Pluteus* sp. 'plautus-PNW09' sequence is 100% identical to about twenty
provisional and misfiled records, and the reading now adds "Closest documented species: *P. longistriatus* 96.4%,
*P. heteromarginatus* 96.1%, *P. minor* 95.7%". A gap like that (about 4% from any documented species) is a hint
that the provisional may be a species of its own, not a verdict. The tree excerpt likewise climbs until at least
one documented species besides the sequence's own is in view.

**When NCBI's curated set can't name the genus** (rules 0.9.0). NCBI's curated set holds mostly records from
type specimens, so a whole genus can be missing from it. *Camarophyllopsis* is: iNat 375587948
(*Camarophyllopsis* sp. 'VA01') was about 80% to everything in that set, yet 100% to two GenBank records.
So when the best match there is below the genus threshold (94.3%), the tool looks in two more places before
choosing which genera to fetch:

- **NCBI BLAST** of GenBank's fungal records (megablast, the core_nt database). This is the same kind of
  search as MycoBLAST or the BLAST page on NCBI's website.
- **The name filed with the record.** When you give an iNaturalist number or a GenBank accession, the record's
  genus is always fetched as well. A pasted sequence has no filed name.

The leads are pooled by identity, and the genera within 3 points of the best go on the tree. The result says
which lead chose each genus. These names only decide which records to fetch. They never count as support for
a verdict: the tree and the identity to each record do that.

**Testing the genus, not only the species** (rules 0.11.0). An on-the-fly tree also carries the type sequences
of the genera next to the ingroup: up to 3 from each other genus of its family in NCBI's curated set, nearest
first, 30 at most (from the order when the family has fewer than 2 other genera). So the tree can say whether
the sequence is in that genus at all, which the line "Is it this genus?" reports (see Genus membership below). The
*Camarophyllopsis* tree for iNat 375587948 had no *Hodophilus* or *Clavaria* on it, so it could not say.

**Records filed under the wrong genus.** GenBank keeps old names: every "*Camarophyllopsis phaeophylla*" is
*Hodophilus phaeophyllus*, and a fetch of *Camarophyllopsis* brings them in. A record filed under the ingroup
that sits in the largest well-supported group around another genus's type sequences (at least 2 of them, no type
of any other genus or of the ingroup in it, and at most half the ingroup's records) is shown as that genus and
never counted as support, even when it cites a paper: those GenBank records cite the paper that calls them
*Hodophilus*. The result lists them.

## Broad tree

The last resort, so that every sequence gets a tree (rules 0.7.0). It is used when no curated tree fits and
no on-the-fly set can be built. That happens when the best match in NCBI's set and in GenBank (NCBI BLAST)
is below the family threshold and the record has no filed genus (too far from any named record to choose
genera to fetch), when fetching is switched off or
fails, or when too few records turn up. The tool then builds a tree from NCBI's curated set alone. That set
is on the analysis computer, so nothing is fetched. The tree holds the 60 records nearest the sequence, at
most 3 per genus so it spans the neighbourhood rather than one crowded genus. It is rooted on the nearest
type record of a different named order (or class) from the one the nearest records share.

Read it for the **lineage**: which named genera and families the sequence sits beside, and how well
supported that group is. Don't read it for the species. With only a few records per genus, the species
groups that mPTP and ASAP draw on it mean little. So the verdict on a broad tree is always *unresolved*,
whatever they say, and the result shows what they said only as a pointer. The useful next step is a
proper tree for the genera the sequence lands beside.

## Tree excerpt

The part of the tree around your sequence, drawn in text, the same idea as the excerpts Synnemata (Harte
Singer and Joshua Walker) posts with its identifications. Read it from your sequence (◀) outwards: the records
on the fork next to it are its closest relatives on the tree. Numbers are UFBoot support (out of 100) for the
branch to their right; branches with less than 70 are merged into the fork above them, so a fork can hold many
records at once: the tree cannot tell which of them is closest. Your sequence was added after the tree was built
(EPA-ng), so its own fork has no number: its placement weight is in the caption. When references are identical
to your sequence, it is drawn with them and they are listed under it with "="; "=" also joins other records
identical where they overlap. Every record shows its differences from your sequence ("· 3 diffs", counted as in
the identity figures), and records at a fork are listed closest first. ▸ folds a group further away into one
line, with its range of differences and the closest documented species in it. [type], [published] and [expert] mark names backed by
independent evidence. Branch lengths are not drawn. "Copy for iNaturalist" puts the verdict, the closest
references, the excerpt and this caption into a comment you can paste on the observation.

## Genus check

Before placing, the tool compares your sequence with every reference in every genus it has built,
using adjusted identity (below). The genus with the closest reference of its own is the
candidate. Below 85% to everything, the tool has no tree for that group yet. References a genus's
membership check found to be misfiled (below) are left out.

## Is it this genus at all?

Placement always puts a sequence somewhere: give EPA-ng any tree and it finds the branch that fits best,
even if nothing fits well. mPTP and ASAP then group the sequence with whatever is nearest. So a verdict on a
genus's tree only means something if the sequence is in that genus. Since rules 0.13.0 the tool checks
that first.

**Why it was added.** On 15 December 2026 a *Russula* sequence (Synnemata: *Russula* sp. 'PA13', 99% to
five iNaturalist records) came back "Cannot tell yet" on the *Megacollybia* tree. The *Megacollybia*
references included MZ159693.1, filed in GenBank as "*Megacollybia platyphylla*" but identical to the
type sequence of *Russula recondita* (NR_147635.1). The *Russula* was 86.5% to it, above the genus check's
85%, so the tool went to the *Megacollybia* tree and never searched wider.

**What each built genus carries** (reference-data/&lt;genus&gt;/tree/membership.json, made by
scripts/build_membership.py). Every reference of the genus is run through the same "Finding the group"
step a submitted sequence gets:

- **Its family.** The family NCBI's curated set gives the genus's references (*Megacollybia* and
  *Clitocybula*: Porotheleaceae). Where the set can name a family for fewer than half of them, the order
  is used instead. Family corrections (below) come first: *Panaeolus* is in Galeropsidaceae.
- **Misfiled references.** References the set puts in another family (or order): a record filed under
  the wrong name. They are left out of the genus check and listed for a curator. Found so far:
  MZ159693.1 in *Megacollybia* (a *Russula*), GU222309.1 in *Clitocybula* (identical to the type of
  *Clitocybe brunneocaperata*), 5 in *Panaeolus* (among them MZ781515.1, a *Stereum*, and PV595915.1, 98.6% to a *Psathyrella* type), and 10 in *Pluteus* (among them
  sequences identical to *Cladosporium*, *Penicillium* and *Amanita* types).
- **Its known range.** For each reference, the adjusted identity to its closest reference filed under
  another name. The lowest of these is how far the most isolated known species sits from its nearest
  other species (*Megacollybia*: 95.2%; *Clitocybula*: 86.8%; *Panaeolus*: 83.4%; *Pluteus*: 74.3%, set by
  one doubtful iNaturalist record, so in *Pluteus* the family rule does the work).

**Why not one cutoff, such as 94%?** Published genus cutoffs for ITS differ a lot between groups. Vu et al.
2019 (*Studies in Mycology* 92) found 94.3% the best single figure across about 9,000 fungal barcodes, but it
sorted strains into the right genus only moderately well (F-measure 0.64). Vu, Nilsson & Verkley 2022
(*Molecular Ecology Resources* 22: 2793-2809) worked out cutoffs group by group and found genus cutoffs from
83% to 99% (median 93.5%); they say one fixed cutoff is unrealistic across fungi. Our own trees agree:
*Megacollybia* species are all within 95.2% of a neighbouring species, while *Clitocybula*'s are as far as
86.8% apart, so 94% would have thrown real *Clitocybula* out. The tool therefore uses each genus's own range,
plus the family, and keeps the 94.3% figure for what it was measured for: naming a genus from NCBI's
curated set. The genus check's 85% is now only a coarse first filter.

**The check.** A sequence is *not* in the genus if any of these holds:

1. NCBI's curated set puts it in another family (or order) than the genus's.
2. NCBI's curated set names another genus, and that match is closer than any reference of the genus.
3. It is further from every reference of the genus than the most isolated known species is from its
   nearest other species, and NCBI's set names neither the genus nor its family. (If the set does put
   it in the family, it may be an undescribed species of the genus, so it stays on the tree, where the
   neighbouring genera are there to judge it.)

**What NCBI's curated set can and can't say** (rules 0.14.0, from a review of the whole set):

- If the set names no genus, that means "don't know", never "not this genus". Real *Clitocybula oculus*
  sequences are 93.6–94.2% to their closest record, often just under the 94.3% needed to name a genus.
- Some genera were split or renamed, and the set files their types under the new names. These count as
  one genus here: *Cortinarius* with *Calonarius*, *Phlegmacium*, *Thaxterogaster* and *Aureonarius*;
  *Psathyrella* with *Candolleomyces*; *Mycena* with *Prunulus*; *Laccaria* with *Hydnangium*;
  *Psilocybe* with *Deconica*; *Leucoagaricus* with *Leucocoprinus*; *Entoloma* with *Nolanea*.
- Two family corrections: *Panaeolus* is in Galeropsidaceae (the set gives it no family), and *Hydropus*
  is in Porotheleaceae (the set has Mycenaceae).

The list is in reference-data/orientation/genus_rules.tsv, each line with who decided it.

The line shows what was tested and, for "not", each reason with its numbers. The *Russula* above now
reads: not *Megacollybia*, because NCBI's curated set places it in Russulaceae (94.7%) and *Megacollybia*
is in Porotheleaceae; the tool then searches for where it belongs.

## Query sequence

How many bases of your sequence fitted into the reference alignment, whether it had to be turned
around (it was read from the other strand), and whether it is **partial**: shorter than 60% of a
typical full ITS for the genus. A partial sequence gets a stricter rule. The identity range was
measured on full-length ITS, and on a short stretch two species can look closer than they are
(*Clitocybula abundans* and *C. lacerata*: at most 98.5% on full ITS, up to 99.5% on ITS2 alone).
So a partial sequence can't be called "Same as" if any other named species is also inside the range.

## Same record as a reference

If the sequence you submit is already one of the tool's references (recognised by its GenBank or UNITE
accession, or its iNaturalist number, in the sequence's name, or in the title of a one-sequence job),
that reference is left out while your sequence is judged, exactly as the benchmark hides a sequence
before putting it back. Otherwise it would match itself at 100% and the verdict would lean on its own
name. The result says when this happened. The same holds when your record shares a tip as an identical
copy of another reference: it is taken off that tip's copies, so the tip doesn't borrow your record's own evidence.

## Placement

EPA-ng tries your sequence on every branch of the reference tree and scores how well it fits.

- **Lands next to / on the branch below**: the single best spot.
- **Share of the placement weight**: how much of the total fit the best spot holds. 100% means
  one clear spot; a low share means several nearby spots fit almost as well, which is normal
  inside a species where references are nearly identical.
- **Weight next to references with identical ITS**: references with exactly the same ITS sit on
  branches of length zero, and EPA-ng splits the weight among them, so the best spot alone can look weak
  (14% when four identical records shared it). When the nearest reference has identical partners, the
  result adds the weight on all their spots together: that is the share pointing at that sequence. The same is
  done for a reference on a branch of length zero, where the weight is split over the branches meeting at it.
- **Spots that hold 95%**: how many branches you need to cover 95% of the weight. When your
  sequence matches dozens of identical references this can be large (50 or more), each with a
  small share; that is expected. Results from version 0.5.1 and earlier counted only the 7 spots
  EPA-ng keeps by default, so for such sequences "7 spots hold 95%" there was wrong.
- **EDPL** (expected distance between placement locations): how far apart those likely spots are
  on the tree. Near 0 means they are all in one small neighbourhood, so the uncertainty doesn't matter.
- **Pendant length**: the length of the new branch your sequence sits on, roughly how different it
  is from everything at that spot. Above the genus's cut-off (Clitocybula 0.15, Megacollybia 0.34;
  set by the benchmark) it "fits nowhere well": maybe not this genus, or a faulty sequence.
- **Smallest well-supported group**: the smallest group on the tree, with strong support
  (SH-aLRT at least 80 and UFBoot at least 95), that holds every likely spot. Its names are listed
  with how many references of each are documented.

### Seeing it on the reviewer tree

Sequences added from the website's tree viewer (*+ Add sequences*) run through the same placement. The result then
also says where EPA-ng's best spot is (`tree_position`): the branch, named by the reference tips on its smaller side,
how far along it the sequence joins, the pendant length and the share of the placement weight on that spot. The viewer
draws the sequence there as a magenta ★ tip. That spot is only the single best branch: when the weight is spread over
several branches (common among identical references) the drawing shows one of them, and the evidence above gives the
summed share. The sequence is also returned aligned onto every column of the tree's alignment (MAFFT `--addfragments
--keeplength`), so the alignment view shows its bases next to the references'. Neither changes the verdict.

## Genus membership

The line "Is it this genus?" (rules 0.11.0). The tool walks up from the sequence's likely spots through the well-supported groups (SH-aLRT at
least 80, UFBoot at least 95) until one holds a documented record of the genus (a type, a published record or an
expert's) or a record of another genus.

- **Confirmed**: that group holds documented records of the genus and nothing of the other genera on the tree.
  The line names the support, the documented records (type sequences first) and the other genera that were
  on the tree to test against.
- **Not confirmed**: the group also holds another genus, or no well-supported group holds documented records of
  the genus.
- **Not that genus**: the sequence lands among the other genera.
- **Not tested**: the tree holds no genus beside it except the root (older on-the-fly trees, or a curated tree
  without neighbours).

This is about the genus only. The species verdict comes from mPTP, ASAP and identity.

**Type sequences GenBank doesn't mark.** Many holotype sequences were deposited before their species was named,
under a placeholder, and never updated. MK894564, filed as "Camarophyllopsis sp. MZ-2019a", is the holotype of
*C. olivaceogrisea* (Zhang et al. 2019, MycoKeys 57: 85-100). The tool keeps a checked list of such records
(reference-data/hidden_types.tsv): each counts as a type under the name its paper gives. A record filed under a
placeholder whose paper describes new taxa is flagged as a possible type for a person to check; it is not
counted as a type until listed.

## mPTP

mPTP reads the reference tree, with your sequence grafted in at its best spot, and splits it into
species groups. It works from branch lengths: inside a species, branches are short and bushy; between
species, longer. "Keeps it on its own" means mPTP thinks it is a separate species. Only this genus's
part of the tree is used (neighbours are removed for this step).

## ASAP

ASAP works from pairwise DNA distances instead of the tree. It looks for the gap between
"within a species" and "between species" distances and proposes groupings, ranked by score. The
best-scoring grouping decides; the second best is shown so you can see how stable the answer is.

## Identity

Adjusted identity is the share of matching bases after forgiving differences that usually come from
sequencing, not biology (mainly a base repeated one time more or less, like CCC versus CCCC). It
follows the MycoBLAST rules, and by default gives exactly the same numbers as J. Walker's
adjusted-identity package. Details: [identity-parity.md](identity-parity.md).

The **calibrated range** is the identity above which two sequences of this genus have been the same
species in every documented test (Clitocybula 98.6% or more, Megacollybia 99.53% or more). It is set
halfway between the lowest same-species and the highest different-species identity seen in the
benchmark.

Each nearest reference lists **where its name comes from** (type material, published study,
specialist with or without a kept specimen, sequence-derived, unknown) and whether it **counts as
support**.

If the option "count substitutions between repeats" was on, a substitution sitting between two
repeats is counted as a difference instead of forgiven. The range was calibrated with it off.

## Benchmark

How often the tool gave the right answer for this genus when a known sequence was hidden and put
back (leave one out), per verdict, with a 95% interval. A verdict type with few tests has a wide
interval: treat it with more caution. Details per genus: `reference-data/<genus>/benchmark/README.md`.

## Paper files

Files from published studies (trees, alignments, specimen tables) stored in the website's library.
The analysis computer downloads and checks them for the job's genus. This version of the engine
does not use them in the verdict yet; the result lists them as received, not used.

## Programs and credits

Every result lists each method and program with its version and citation, under "Methods and
programs used". The full list and what each does: [methods.md](methods.md#software-versions-pinned-in-docker).
