# Placing test sequences on the Clitocybula tree (pilot, updated 2026-12-06)

This folder holds the first run of the placement step: we take a sequence, find where
it fits on the reference tree (`../tree/`), and ask two species-boundary methods, ASAP
and mPTP, whether it belongs to a species already in the tree. It is made by
`scripts/place_queries.py --genus clitocybula`. This page explains each step in plain language.

The results are a test of the method, **not** verdicts anyone should publish. Identity now
takes part in each verdict, using the range the first benchmark set (`../benchmark/`): "same
species" needs at least 98.6% adjusted identity to a documented sequence of that species.

## In short

- **Hide one and put it back: 21 of 21 came back to where they were.** We removed
  21 well-known sequences from the tree one at a time and placed them again. All 21
  landed back on the right side of the tree, and both methods put each one back in the
  same species group it had been in before. (The full benchmark, with 77 sequences, is in
  `../benchmark/`.)
- **28 sequences that are not in the tree** (too short, partial, or too many uncertain
  bases):
  - 3 fit nowhere well. Two may not be *Clitocybula* at all (iNat 101267044, GU053825).
    The third, ON543660.1, is only about 75% identical to anything, including the other
    sequence from its own specimen (KA12-0435). It is probably a faulty record.
  - 2 land among the *Gerronema* neighbours. One of them, MT366682.1, is filed as
    "*Clitocybula* sp." but is 98.5% identical to *Gerronema brunneosquamulosum*.
  - 8 get a clear "Same as": *C. flavoaurantia*, *C. ellipsospora*, *C. familia*, two
    *C. oculus*, two *C. lacerata* (Poland and China), and one unnamed sequence that comes
    out as *C. fuscostriata* (OQ147063.1, 99.0%).
  - 15 stay Unresolved, each with its reason spelled out.
- ***C. abundans* type sequences.** PZ349605–07 are sequences from Peck's *C. abundans*
  type collections from New York (confirmed by Donn Bialik, 2026-12-06), now marked as type
  material. They cover only ITS2 (about 305 bases), so they are not in the tree and can't yet
  anchor the name for other sequences. All three come out Unresolved. On ITS2 alone they
  are 98.9% identical to documented *C. lacerata*, inside the range, while they are 100%
  identical to the western *C. abundans* sequences. See
  [Short ITS2 reads](#short-its2-reads-and-c-abundans-vs-c-lacerata).
- **Problems that keep sequences Unresolved.** These are questions for a curator. The tool
  is not failing here: it is showing where the reference set is thin or disagrees with
  itself.
  1. **No documented *C. abundans* in the tree yet.** Everything named *C. abundans* in the
     tree rests on iNat or sequence evidence only. Until a documented full-length sequence is
     added, nothing can come out "Same as *C. abundans*".
  2. **The provisional *C.* sp. 'lacerata-IN01' shares its group** with the type
     sequences of *C. fuscostriata* and *C. intervenosa*, and is 98.7–99.6% identical to
     them. ASAP's second-best answer separates them; its best answer and mPTP do not.
     Donn Bialik settled this on 2026-12-06: *C. intervenosa* and *C. fuscostriata* are
     distinct sister species, and 'lacerata-IN01' is a third, closely related species. The
     genus-wide range can't tell them apart (they are 98.7–99.6% identical), so a provisional
     species in a query's group that is also inside the range now blocks "Same as", like a
     second described species would. Provisional names still never count as support. Example:
     PX108791.1 ('lacerata-IN01') is 100% to 'lacerata-IN01' and 98.7% to the
     *C. intervenosa* type, so it is Unresolved, not "Same as *C. intervenosa*".
  3. ***C. azurea* and *C. familia*** have no documented reference left once one is hidden,
     so their queries can't be anchored.
- **Places where ASAP and mPTP disagree** (all Unresolved, as the spec requires):
  - 'NSW01' and 'NSW02' are 95.7% identical. mPTP calls them one species and ASAP calls them two.
  - The two 'sp. 02' sequences from Ecuador are 93.2% identical. mPTP says one species, ASAP says two.
  - 'TN01', *C. ellipsospora* and *C. xizangensis*: ASAP's best answer lumps all three,
    while mPTP keeps them apart. ASAP's second-best answer agrees with mPTP.
- **One candidate new species:** 'AL01' lands next to six unnamed UNITE sequences, and both
  methods keep it on its own. Its closest documented sequence is 92.3% identical, far below
  the range.

## What we tested, and why

The spec does not yet say which sequences to use for testing, so we chose two sets
(`queries.tsv`).

**Set A, "new sequences" (28).** Every reference row that could not go into the tree:
partial reads, short reads, and reads with too many uncertain bases, plus the one row a
curator left out (iNat 101267044). They are like what users will bring, and they are
not in the tree, so we can place them directly.

**Set B, "hide one and put it back" (21).** This is the spec's benchmark idea, done by
hand for a few cases. We chose one sequence of each type, each provisional name, the
better-documented described species, and two neighbours. Each was removed from the tree
and its alignment, the tree was re-fitted, and the sequence was placed back. If the
method works, it should come back to its own kind.

## How it works, step by step

### 1. Line the new sequence up with the tree's alignment (MAFFT)

The tree was built from an alignment in which each column holds bases that share an
origin. A new sequence has to be fitted into those same columns. MAFFT's
`--addfragments --keeplength` does this without moving the existing columns.
`--adjustdirection` turns round any sequence submitted back to front. Then we keep only
the 584 columns that trimAl kept for the tree. We re-derive that column list and check
it reproduces the committed trimmed alignment exactly.

*How this can mislead:* bases in a new sequence that have no column in the tree are
dropped. A sequence with long stretches unlike anything in the tree loses those
stretches. That is one reason ON543660.1 looks so odd.

### 2. Find where it fits (EPA-ng)

EPA-ng tries the sequence on every branch of the tree and works out how likely the
data are with the sequence attached there. EPA-ng reads model settings in RAxML-NG's
format, so we first let RAxML-NG re-fit the same kind of model that IQ-TREE chose
(TPM2uf+I+R3) on the reference tree (`raxml-ng --evaluate`).

Each sequence gets a short list of likely branches. Each branch carries a share of the
weight, called the **likelihood weight ratio** (LWR). The shares add up to 1.

- **LWR of the best branch.** 1.0 means every bit of the weight is on one branch.
- **Branches needed for 95% of the weight** (`placements_for_95pct`). 1 is a pinpoint
  placement. 7 (the most EPA-ng keeps) means the weight is spread out.
- **EDPL** (from gappa) is how far apart those likely branches are on the tree. Small
  means they are all in one neighbourhood, even if there are several.
- **Pendant length** is how long a branch the sequence needs to reach the tree. Short
  means it closely matches something already there. We flag anything over 0.15
  substitutions per site as "fits nowhere well". The benchmark set that cut-off
  (`../benchmark/README.md`).

*Why a low LWR is often fine:* inside a species, many sequences are identical or nearly
so, and the tree has many tiny branches between them. A new sequence of that species
fits equally well on all of them, so the weight is shared and the best LWR is low. The
median best LWR in set B is 0.26, yet every one came back to its own group. So we also
report the **home group**: the smallest well-supported group (SH-aLRT ≥ 80 and
UFBoot ≥ 95, the spec's rule) that holds every branch in the 95% list.

### 3. Graft it onto the tree (gappa)

`gappa examine graft` adds the sequence to the tree as a new tip on its best branch.
This gives a tree that mPTP can read. The same idea was used for EPA-PTP (Zhang et al.
2013).

### 4. Species boundaries from the tree (mPTP)

mPTP looks at branch lengths. Inside a species, branches are short and many: they reflect
individuals. Between species, branches are longer: they reflect time since the species
split. mPTP finds the cut that best separates the two patterns, and each group below the
cut is one proposed species.

- **We run mPTP on *Clitocybula* only.** The *Gerronema*, *Trogia*, *C. dusenii*-group and
  'FL01'/'GA01' neighbours are removed first, as is any query that landed among them.
  Here is why. With one tip per species, the neighbours look to mPTP like one species
  with fast-changing DNA. In a trial with them left in, mPTP lumped all 23 of them into a
  single "species", and lumped *Hydropus* 'FL01' with *C. flavoaurantia*. Removing them
  changes no *Clitocybula* group: we checked, and all 270 *Clitocybula* sequences have the
  same group-mates either way.
  Their delimitation is not this tool's question.
- Smallest branch length that counts: 0.0017, worked out by mPTP from the alignment
  (`--minbr_auto`).
- Without queries, mPTP finds **21 species groups** in the reference tree
  (`mptp_reference_groups.tsv`).
- *How this can mislead:* mPTP needs several sequences per species. A species known from
  one sequence is easily merged with a neighbour or split off. Recently split species with
  little ITS difference get merged.

### 5. Species boundaries from distances (ASAP)

ASAP works from how different each pair of sequences is, without using the tree. It
groups sequences at many distance cut-offs and scores each grouping by how cleanly it
separates "close" from "far" pairs. A big jump between the two is called a barcode gap.
Its best-scoring grouping is the default answer.

- Run on the 270 *Clitocybula* sequences plus one query at a time (so queries cannot group
  with each other, and so a partial ITS1 read never meets a partial ITS2 read with no
  overlap, which stops ASAP). Distances are Jukes-Cantor, ASAP's default.
- Without queries, ASAP's best grouping has **28 groups** at a cut-off of 3.9%. Its second
  best has 38 groups at 1.7% (`asap_reference_groups.tsv`, `asap_reference_only.log`). We
  use the best one and also report the second best, because ASAP's authors say the final
  cut is the user's to make.
- *How this can mislead:* one cut-off for the whole genus. Where some species differ by 2%
  and others by 5%, one cut lumps the first kind or splits the second. That is what happens
  with *C. ellipsospora* and *C. xizangensis*.
- ASAP's scores use random replicates, so the third and later decimal places of its
  p-values change between runs. The best grouping did not change in our runs.

### 6. Identity

Adjusted identity (rules 0.3.0, matching MycoBLAST/adjusted-identity) to every reference
sequence. The top three are listed with their provenance (`top_identity_hits`). For set B,
other sequences from the same specimen are left out, so a specimen cannot vouch for itself.
Identity now takes part in the verdict, with the range from the benchmark (at least 98.6%).

### 7. What the evidence points to (`leaning`)

This follows the spec's verdict table:

| Leaning | When |
| --- | --- |
| Same as *species* | Lands inside *Clitocybula*; mPTP and ASAP both group it with documented references of that species; it is at least 98.6% identical to a documented one; and it is below 98.6% to every other named species in its group |
| Same as provisional | Both group it with the same provisional name and no documented species |
| Sister but distinct | Both keep it on its own, and it is below 98.6% to every documented sequence |
| Not *Clitocybula* | Lands among the neighbours |
| Unresolved | A provisional species in its group is also inside the range (it never counts as support, but it does compete); or anything else: it fits nowhere well, the methods disagree, identity is below the range, or it is inside the range of more than one name. The reason is spelled out. |

"Documented" means the reference's name rests on independent evidence: a type, a
vouchered expert, a published study, or (counted lower) an unvouchered expert. Names that
are only sequence-derived or unknown are shown but never counted (spec, Name provenance).
So *C. azurea* queries stay Unresolved: both methods group them with *C. azurea*, but no
*azurea* reference is documented yet.

**Partial sequences.** A query shorter than 60% of the typical reference ITS counts as
partial. For a partial query, any other named species inside the range blocks "Same as",
whether or not that species is in its group. The range was set on full-length ITS, and a
short stretch can make two species look closer than they are (next section).

### Short ITS2 reads and *C. abundans* vs *C. lacerata*

Donn Bialik asked whether the short ITS2 reads of the *C. abundans* types skew the picture.
We compared every sequence two ways: full ITS, and only the ITS2 stretch the type reads
cover (alignment columns 540–966).

| Comparison | Full ITS | ITS2 only |
| --- | --- | --- |
| *C. abundans* vs *C. oculus* | 89.1–92.8% | 80.6–93.2% |
| *C. abundans* vs *C. lacerata* | 96.7–98.5% | 97.0–99.5% |
| *C. abundans* among themselves | 98.4–100% | 97.1–100% |
| Type reads (PZ349605–07) vs best documented *C. lacerata* | | 98.7–99.0% |
| Type reads vs western *C. abundans* (e.g. PQ288433.1, PV364404.1) | | 99.7–100% |

- *C. abundans* and *C. oculus* are far apart either way. Short reads don't change that,
  and the full-length Pennsylvania sequence alone places eastern *C. abundans* with the
  western ones.
- *C. abundans* and *C. lacerata* look separate on full ITS but overlap on ITS2 alone. With
  only ITS2, mPTP lumps them, and ASAP's best grouping pulls about half the *C. lacerata* in
  with *C. abundans*. So an ITS2-only sequence can't settle *abundans* vs *lacerata*; the
  partial-sequence rule above makes the tool say so.
- Among the other documented species, ITS2 alone still separates them (same species at
  least 99.6%, different species at most 98.0%), so the blur is specific to this pair.

## Names corrected by the curator

`../name_corrections.tsv` lists every name this run uses instead of the name a record was
filed under, with who decided and why. Results show both names (`name`, `name_as_filed`).
Donn Bialik's guidance (2026-12-06): *C. lacerata* is Eurasian and there is no
*C. lacerata* in the US; *C. abundans* is not western-only (its types are from New York);
and otherwise "go by what the data is telling you".

- Four European records filed as *C. abundans* are now *C. lacerata*: LT854014.1 (Czech
  Republic), LT854015.1 and LT854016.1 (Slovakia), all from Antonín et al. 2019, and
  MF627833.1 (Germany). All four sit with the *C. lacerata* neotype.
- Three US records filed as *C. lacerata* are now "*Clitocybula* sp.": KY242501.1
  (Tennessee) and the New York queries MZ955982.1 and PQ773176.1. All land in the
  'lacerata-IN01' group.
- iNat 398992328 (Pennsylvania), filed as *C. lacerata*, is now *C. abundans*: full-length
  ITS, 99.8% to the Idaho *C. abundans* and 92% to *C. oculus*.
- LT854020.1 (USA), filed as *C. abundans*, is now *C. oculus*. Donn's note was that east
  coast records labelled *abundans* are *C. oculus*; for this one the DNA agrees (100% to
  published *C. oculus*). The other eastern *abundans* records do not match *C. oculus*, so
  they keep their name.
- PQ288433.1 and PV364404.1, the provisional 'lacerata-PNW01', are now *C. abundans*. Donn's
  group sequenced the types; Peck's type sequences PZ349605–07 are now public, and these two
  are 99.7–100% identical to them. Their provenance stays "derived from sequence", so they
  still don't count as support.
- PX106858.1, filed as *C. abundans*, is now 'lacerata-IN01'. Its GenBank name was copied from
  a UNITE species hypothesis, its own iNat observation gives 'lacerata-IN01', and it is 100%
  identical to that group and sits inside it. This one follows Donn's "go by the data" and is
  marked for curator review.
- OL617417.1 and MK782548, filed as *C. lacerata*, are now "*Clitocybula* sp.". Both sit in
  the 'lacerata-IN01' / *C. fuscostriata* / *C. intervenosa* group, not with the *C. lacerata*
  neotype; MK782548 is in UNITE's *C. fuscostriata* species hypothesis and 99.4% to its
  holotype. Decided overnight on 2026-12-06 with a deliberately non-committal name, for
  curator review.
- Records named "cf." or "aff. *lacerata*" are left as they are.

Provenance is unchanged by a name correction: the evidence behind a record is the same; only
the name it supports changed. Curator decisions about evidence go in
`../provenance_corrections.tsv` instead; so far that holds the three *C. abundans* type
sequences. The reference set and tree files are not rebuilt; the next rebuild should adopt
both files.

One rule was added with the first corrections. If a sequence's group holds one documented
species and both methods also group it with a *different* named species that has no
independent evidence, the result is Unresolved, not "Same as". Undocumented names still never
count as support. But they can show that ITS fails to separate two species, and then a "Same
as" would be a guess.

## Choices confirmed by Donn (2026-12-06)

1. **mPTP runs on *Clitocybula* only** (neighbours removed). Reason in step 4.
2. **ASAP's best grouping decides; the second best is shown.**
3. **"Fits nowhere well" above a pendant length of 0.15.** Set by the benchmark (it was a
   0.2 placeholder). The three flagged sequences sit at 0.40 to 0.74.
4. **Identity decides together with the methods, from 98.6%.** Set by the benchmark.
5. Home group = smallest supported group holding 95% of the placement weight.

## Candidate learn-mode cases (proposed overnight, pending Donn's review)

The spec's four starter cases, picked from this run:

| Case | Sequence | Why it fits |
| --- | --- | --- |
| A clean match to a type | OP004322.1, *C. ellipsospora* | Both methods group it with the holotype; 100% identical to it |
| A merge between two provisionals | 'NSW01' and 'NSW02' | 95.7% identical; mPTP calls them one species, ASAP two |
| A candidate new species | 'AL01' (iNat 183002527) | Both methods keep it alone; closest documented sequence 92.3% |
| Evidence that conflicts | 'TN01', *C. ellipsospora*, *C. xizangensis* | ASAP's best answer lumps all three, mPTP keeps them apart |

## Files

| File | What it is |
| --- | --- |
| `results.tsv` | One row per query: what it is, why chosen, the leaning, where it landed, the placement numbers, the mPTP and ASAP groups (with who is in them), and the top identity hits |
| `queries.tsv` | The 49 test sequences and why each was chosen |
| `queries.raw.fasta`, `queries.aligned.fasta` | Queries as submitted, and fitted to the tree's 584 columns |
| `setA.jplace` | EPA-ng's placements for set A (open with gappa or iTOL) |
| `setA_grafted.newick` | The reference tree with all set A queries grafted on |
| `mptp_reference_only.txt`, `mptp_reference_groups.tsv` | mPTP on the reference tree alone |
| `asap_reference_only.*`, `asap_reference_groups.tsv` | ASAP on the reference sequences alone (best and second-best groupings) |
| `run_info.json` | Settings, counts, program versions |
| `run.log` | Every command that was run |

## Re-running

```
python scripts/place_queries.py --genus clitocybula --threads 4 --asap /path/to/asap
```

Needs MAFFT, trimAl, RAxML-NG, EPA-ng and gappa (we used bioconda) and mPTP (Ubuntu
package `mptp` 0.2.4) on PATH. ASAP has no package. We compiled its command-line C source
from the iTaxoTools ASAPy repository, commit `7cd38ba422513ee4ab0f4b4672a661edee89dd45`,
directory `src/asap/`:

```
gcc -O3 -o asap oldfns.c asap.c asap_common.c asap_core.c gdtosvg.c draw.c -lm
```

That copy's `wrapio.h` sends output to Python. For the command-line build we replaced it
with an empty file, so ASAP writes to the terminal as usual. No other change was made.
Takes about 4 minutes on 4 cores.

## Credits

- **EPA-ng**: Barbera P, Kozlov AM, Czech L, et al. 2019. *Systematic Biology* 68:365–369.
- **gappa**: Czech L, Barbera P, Stamatakis A. 2020. *Bioinformatics* 36:3263–3265.
- **RAxML-NG**: Kozlov AM, Darriba D, Flouri T, Morel B, Stamatakis A. 2019. *Bioinformatics* 35:4453–4455.
- **mPTP**: Kapli P, Lutteropp S, Zhang J, et al. 2017. *Bioinformatics* 33:1630–1638.
- **PTP on placed sequences (EPA-PTP)**: Zhang J, Kapli P, Pavlidis P, Stamatakis A. 2013. *Bioinformatics* 29:2869–2876.
- **ASAP**: Puillandre N, Brouillet S, Achaz G. 2021. *Molecular Ecology Resources* 21:609–620.
  Built from the iTaxoTools copy (Vences M, Miralles A, et al. 2021, *Megataxa* 6:77–92).
  ASAP includes BIONJ (Gascuel O. 1997, *Molecular Biology and Evolution* 14:685–695).
- **MAFFT** (Katoh & Standley 2013), **trimAl** (Capella-Gutiérrez et al. 2009), and adjusted
  identity (MycoBLAST approach, Stephen Russell / Mycota Lab; adjusted-identity, Josh Walker)
  as in `docs/methods.md`.
