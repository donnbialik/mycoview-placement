# Placing test sequences on the Clitocybula tree (pilot, 2026-12-06)

This folder holds the first run of the placement step: we take a sequence, find where
it fits on the reference tree (`../tree/`), and ask two species-boundary methods, ASAP
and mPTP, whether it belongs to a species already in the tree. It is made by
`scripts/place_clitocybula_queries.py`. This page explains each step in plain language.

The results are a test of the method, **not** verdicts anyone should publish. Each
verdict also needs a calibrated identity range, and that comes from the benchmark, which
we have not built yet. So identity is shown here but does not decide anything.

## In short

- **Hide one and put it back: 23 of 23 came back to where they were.** We removed
  23 well-known sequences from the tree one at a time and placed them again. All 23
  landed back on the right side of the tree, and both methods put each one back in the
  same species group it had been in before.
- **28 sequences that are not in the tree** (too short, partial, or too many uncertain
  bases):
  - 3 fit nowhere well. Two may not be *Clitocybula* at all (iNat 101267044, GU053825).
    The third, ON543660.1, is only about 75% identical to anything, including the other
    sequence from its own specimen (KA12-0435). It is probably a faulty record.
  - 2 land among the *Gerronema* neighbours. One of them, MT366682.1, is filed as
    "*Clitocybula* sp." but is 98.5% identical to *Gerronema brunneosquamulosum*.
  - 3 get a clear "same as": two *C. familia* and one *C. flavoaurantia*.
  - 20 stay Unresolved. Almost all of them hit one of the three known problems below.
- **Three known problems keep most *Clitocybula* sequences Unresolved.** These are
  questions for a curator. The tool is not failing here: it is showing where the
  reference set disagrees with itself.
  1. ***C. lacerata* and *C. abundans* fall into one group with both methods.** Donn
     Bialik settled the names on 2026-12-06: *C. lacerata* is Eurasian, *C. abundans* is a
     western US species, and there is no *C. lacerata* in the US. We applied that in
     `../name_corrections.tsv` (8 records, see [Names corrected](#names-corrected-by-the-curator)).
     The tree agrees with him. The western US sequences form their own well-supported
     branch (SH-aLRT 93.5, UFBoot 100), and the Eurasian ones, with the *C. lacerata*
     neotype, sit outside it. But at their default settings, both methods still put the
     two species in one group. So a sequence from either one now reads "Unresolved:
     groups with documented *C. lacerata*, but the group also holds *C. abundans*". That
     is better than a wrong "Same as *C. lacerata*" for a western US sample. ASAP's
     second-best answer does separate them. Two questions remain open:
     - The *C. abundans* branch also holds 3 New York sequences and 1 from Pennsylvania.
     - Three Eurasian sequences (two Russian, published as *C. lacerata*, and one
       Austrian) sit right beside that branch.
  2. **The provisional *C.* sp. 'lacerata-IN01' shares its group** with the type
     sequences of *C. fuscostriata* and *C. intervenosa*. ASAP's second-best answer
     separates them; its best answer and mPTP do not.
  3. **One published "*C. abundans*" (LT854020.1, PRM 934963, USA) sits inside the
     *C. oculus* group.** When we hide it and place it back, it comes out "Same as
     *C. oculus*", and it is 100% identical to published *C. oculus* sequences. Because it
     counts as documented, every *oculus* sequence meets two documented names and stays
     Unresolved. If it is a misidentification, every *oculus* query here would come out
     as "Same as *C. oculus*".
- **Places where ASAP and mPTP disagree** (all Unresolved, as the spec requires):
  - 'NSW01' and 'NSW02' are 95.7% identical. mPTP calls them one species and ASAP calls them two.
  - The two 'sp. 02' sequences from Ecuador are 93.2% identical. mPTP says one species, ASAP says two.
  - 'TN01', *C. ellipsospora* and *C. xizangensis*: ASAP's best answer lumps all three,
    while mPTP keeps them apart. ASAP's second-best answer agrees with mPTP.
- **One candidate new species:** 'AL01' lands next to six unnamed UNITE sequences (95%
  identical at best), and both methods keep it on its own.

## What we tested, and why

The spec does not yet say which sequences to use for testing, so we chose two sets
(`queries.tsv`).

**Set A, "new sequences" (28).** Every reference row that could not go into the tree:
partial reads, short reads, and reads with too many uncertain bases, plus the one row a
curator left out (iNat 101267044). They are like what users will bring, and they are
not in the tree, so we can place them directly.

**Set B, "hide one and put it back" (23).** This is the spec's benchmark idea, done by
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
  means it closely matches something already there. We flag anything over 0.2
  substitutions per site as "fits nowhere well". That cut-off is a provisional choice,
  not calibrated.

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
other sequences from the same specimen are left out. Identity is **shown, not used**,
until the benchmark sets *Clitocybula*'s calibrated range.

### 7. What the evidence points to (`leaning`)

This follows the spec's verdict table, without the identity range:

| Leaning | When |
| --- | --- |
| Same as *species* | Lands inside *Clitocybula*, and mPTP and ASAP both group it with references of exactly one documented species |
| Same as provisional | Both group it with the same provisional name and no documented species |
| Sister but distinct | Both keep it on its own |
| Not *Clitocybula* | Lands among the neighbours |
| Unresolved | It fits nowhere well, the two methods disagree, or its group holds more than one documented species. The reason is spelled out. |

"Documented" means the reference's name rests on independent evidence: a type, a
vouchered expert, a published study, or (counted lower) an unvouchered expert. Names that
are only sequence-derived or unknown are shown but never counted (spec, Name provenance).
So *C. azurea* queries stay Unresolved: both methods group them with *C. azurea*, but no
*azurea* reference is documented yet.

## Names corrected by the curator

`../name_corrections.tsv` lists every name this run uses instead of the name a record was
filed under, with who decided and why. Results show both names (`name`, `name_as_filed`).
The rule comes from Donn Bialik (2026-12-06): *C. lacerata* is Eurasian, *C. abundans* is
western US, and there is no *C. lacerata* in the US.

- Four European records filed as *C. abundans* are now *C. lacerata*: LT854014.1 (Czech
  Republic), LT854015.1 and LT854016.1 (Slovakia), all from Antonín et al. 2019, and
  MF627833.1 (Germany). All four sit with the *C. lacerata* neotype.
- Four US records filed as *C. lacerata* are now "*Clitocybula* sp.":
  - KY242501.1 (Tennessee) and the New York queries MZ955982.1 and PQ773176.1 land in
    the 'lacerata-IN01' group.
  - iNat 398992328 (Pennsylvania) sits on the *C. abundans* branch.
- Records named "cf." or "aff. *lacerata*" are left as they are: those names already say "not
  quite *lacerata*".

Provenance is unchanged: the evidence behind a record is the same; only the name it
supports changed. The reference set and tree files are not edited. The next rebuild should
adopt these corrections.

One rule was added with this change. If a sequence's group holds one documented species
and both methods also group it with a *different* named species that has no independent
evidence, the result is Unresolved, not "Same as". Undocumented names still never count as
support. But they can show that ITS fails to separate two species, and then a "Same as"
would be a guess.

## Choices confirmed by Donn (2026-12-06)

Donn Bialik accepted these on 2026-12-06 as working settings. The benchmark is to set
real values for 3 and 4.

1. **mPTP runs on *Clitocybula* only** (neighbours removed). Reason in step 4.
2. **ASAP's best grouping decides; the second best is shown.**
3. **"Fits nowhere well" above a pendant length of 0.2.** The three flagged sequences sit
   at 0.40 to 0.74, and the next highest is 0.11. Placeholder until the benchmark.
4. **Identity is shown but does not decide yet.** Placeholder until the benchmark.
5. Home group = smallest supported group holding 95% of the placement weight.

## Files

| File | What it is |
| --- | --- |
| `results.tsv` | One row per query: what it is, why chosen, the leaning, where it landed, the placement numbers, the mPTP and ASAP groups (with who is in them), and the top identity hits |
| `queries.tsv` | The 51 test sequences and why each was chosen |
| `queries.raw.fasta`, `queries.aligned.fasta` | Queries as submitted, and fitted to the tree's 584 columns |
| `setA.jplace` | EPA-ng's placements for set A (open with gappa or iTOL) |
| `setA_grafted.newick` | The reference tree with all set A queries grafted on |
| `mptp_reference_only.txt`, `mptp_reference_groups.tsv` | mPTP on the reference tree alone |
| `asap_reference_only.*`, `asap_reference_groups.tsv` | ASAP on the reference sequences alone (best and second-best groupings) |
| `run_info.json` | Settings, counts, program versions |
| `run.log` | Every command that was run |

## Re-running

```
python scripts/place_clitocybula_queries.py --threads 4 --asap /path/to/asap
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
