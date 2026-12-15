"""How a reference tree was made, for the reviewer tree viewer's "How this tree was made" box.

Read from what the build left behind (build_info.json and the commands in its log), never from what the
build scripts would do today, so an older tree is described as it was really built. Every step names its
program, version, settings and the paper to cite.
"""
from __future__ import annotations

import re
from pathlib import Path

REPO = "https://github.com/donnbialik/mycoview-placement/blob/main/"

CITE = {
    "ITSx": ("Bengtsson-Palme et al. 2013, Methods Ecol Evol 4:914-919", "10.1111/2041-210X.12073"),
    "MAFFT": ("Katoh & Standley 2013, Mol Biol Evol 30:772-780", "10.1093/molbev/mst010"),
    "trimAl": ("Capella-Gutiérrez et al. 2009, Bioinformatics 25:1972-1973", "10.1093/bioinformatics/btp348"),
    "IQ-TREE": ("Wong et al. 2026, Mol Biol Evol msag117 (IQ-TREE 3)", "10.1093/molbev/msag117"),
    "ModelFinder": ("Kalyaanamoorthy et al. 2017, Nat Methods 14:587-589", "10.1038/nmeth.4285"),
    "UFBoot": ("Hoang et al. 2018, Mol Biol Evol 35:518-522", "10.1093/molbev/msx281"),
    "SH-aLRT": ("Guindon et al. 2010, Syst Biol 59:307-321", "10.1093/sysbio/syq010"),
    "partitions": ("Chernomor et al. 2016, Syst Biol 65:997-1008", "10.1093/sysbio/syw037"),
    "gCF": ("Minh, Hahn & Lanfear 2020, Mol Biol Evol 37:2727-2733", "10.1093/molbev/msaa106"),
    "sCF": ("Mo et al. 2023, Bioinformatics 39:btac741", "10.1093/bioinformatics/btac741"),
}
PROGRAM = re.compile(r"^\$ (ITSx|mafft|trimal|iqtree3)\b")


def cites(*keys):
    return [{"ref": CITE[k][0], "doi": CITE[k][1]} for k in keys]


def short_command(line: str) -> str:
    """A logged command with every path cut to its file name (no home folders on the website)."""
    return " ".join(Path(w).name if "/" in w else w for w in line[2:].split())


def logged_commands(*logs: Path) -> list[str]:
    seen, out = set(), []
    for log in logs:
        if not log.exists():
            continue
        for line in log.read_text(errors="replace").splitlines():
            if PROGRAM.match(line):
                c = short_command(line)
                if c not in seen:
                    seen.add(c)
                    out.append(c)
    return out


def iqtree_command(tree_log: Path) -> str | None:
    if not tree_log.exists():
        return None
    for line in tree_log.read_text(errors="replace").splitlines()[:40]:
        if line.startswith("Command: "):
            return short_command("$ " + line[len("Command: "):])
    return None


def flag(cmds: list[str], prog: str, name: str) -> str | None:
    """The value after a flag in the first command of a program."""
    for c in cmds:
        w = c.split()
        if w and w[0] == prog and name in w:
            i = w.index(name)
            return w[i + 1] if i + 1 < len(w) else ""
    return None


def has(cmds, prog, word):
    return any(c.split()[0] == prog and word in c.split() for c in cmds if c)


def version(build, prog):
    v = (build.get("programs") or {}).get(prog, "")
    m = re.search(r"\d+\.\d+(\.\d+)?", v)
    return m.group(0) if m else v


def support_text(cmds, build):
    b, a = flag(cmds, "iqtree3", "-B"), flag(cmds, "iqtree3", "-alrt")
    if b is None and a is None and build.get("support"):
        return build["support"] + " replicates"
    parts = []
    if a:
        parts.append(f"{int(a):,} SH-aLRT")
    if b:
        parts.append(f"{int(b):,} ultrafast bootstrap (UFBoot)")
    s = " and ".join(parts) + " replicates" if parts else "no support values"
    if build.get("ufboot_converged") is False:
        s += ". UFBoot had not fully converged when the run stopped, so treat bootstrap values near the 95 cut-off with care"
    return s


def mafft_text(cmds, build):
    if has(cmds, "mafft", "--localpair") or build.get("mafft_strategy") == "localpair":
        s = "L-INS-i (--localpair --maxiterate 1000), MAFFT's most accurate setting for a few hundred sequences"
    elif has(cmds, "mafft", "--auto") or build.get("mafft_strategy") == "auto":
        s = "--auto (MAFFT picks its method by data size; used for large sets where L-INS-i is too slow)"
    else:
        s = "settings not recorded for this build"
    if has(cmds, "mafft", "--adjustdirectionaccurately"):
        s += "; reverse-complemented sequences are turned around first (--adjustdirectionaccurately)"
    return s


def its_methods(build: dict, cmds: list[str], script: str) -> list[dict]:
    model = build.get("best_model_bic", "")
    fixed = flag(cmds, "iqtree3", "-m")
    chosen = (f"fixed by the curator ({fixed})" if fixed and fixed != "MFP"
              else "chosen by ModelFinder (BIC)")
    cols = build.get("alignment_columns"), build.get("trimmed_columns")
    steps = [
        dict(title="Cut out the ITS region", program="ITSx", version=version(build, "ITSx"),
             text="ITS1 + 5.8S + ITS2 is cut out of every record, so all sequences cover the same stretch of DNA "
                  "and the bits of SSU and LSU at the ends are left out (-t F: fungal models).",
             cite=cites("ITSx")),
    ]
    if build.get("what"):
        steps.append(dict(title="Which sequences", text=build["what"], cite=[]))
    else:
        steps.append(dict(title="Choose the sequences",
                          text="Sequences that cover less than 80% of the ITS region or have more than 1% ambiguous "
                               "bases are left out; one sequence is kept per specimen; the curator's exclusions "
                               "(tree_exclusions.tsv, each with a reason) are applied."
                               + (f" {build['tips']:,} tips." if build.get("tips") else ""),
                          cite=[]))
    steps += [
        dict(title="Align", program="MAFFT", version=version(build, "MAFFT"), text=mafft_text(cmds, build)
             + (f". {cols[0]:,} columns." if cols[0] else "."), cite=cites("MAFFT")),
        dict(title="Trim", program="trimAl", version=version(build, "trimAl"),
             text="-gappyout: columns that are mostly gaps are removed, because they carry little signal and "
                  "much alignment noise." + (f" {cols[1]:,} of {cols[0]:,} columns kept." if all(cols) else ""),
             cite=cites("trimAl")),
        dict(title="Build the tree", program="IQ-TREE", version=version(build, "IQ-TREE"),
             text=f"Maximum likelihood. Model {model}, {chosen}. Support: {support_text(cmds, build)}. "
                  f"Rooted on the outgroup ({len(build.get('outgroups', []))} sequence"
                  f"{'' if len(build.get('outgroups', [])) == 1 else 's'})."
                  + (f" Random seed {build['seed']}." if build.get("seed") else ""),
             cite=cites("IQ-TREE", *(() if fixed and fixed != "MFP" else ("ModelFinder",)), "UFBoot", "SH-aLRT")),
    ]
    return steps


def multilocus_methods(build: dict, cmds: list[str], script: str) -> list[dict]:
    loci = build.get("loci", [])
    lens = build.get("alignment_lengths", {})
    return [
        dict(title="Find each locus in each record", program="ITSx", version=version(build, "ITSx"),
             text="The locus a GenBank record holds is read from its annotation. Ribosomal records are cut with "
                  "ITSx: ITS = ITS1 + 5.8S + ITS2, LSU and SSU = what lies after and before it in the same record. "
                  "tef1, rpb1 and rpb2 are used whole.", cite=cites("ITSx")),
        dict(title="Join records into specimens",
             text="A GenBank record usually holds one gene (sometimes ITS and LSU together), so the records that came from the same mushroom have to be "
                  "found and put together. Two records are one specimen when (a) they carry the same collection "
                  "number (voucher, strain, culture or isolate; spaces and dashes are ignored, and a number must have "
                  "letters and digits and at least 4 characters, so short lab codes cannot match by chance; when both "
                  "records give a herbarium or culture-collection number, only those are compared), or (b) a paper's "
                  "sequence table lists them on the same row. Records with different species names are never joined, "
                  "unless one is only '<genus> sp.'. When in doubt, records are left apart: some real pairs are "
                  "missed, but wrong ones are rare. Each specimen keeps one sequence per gene (fewest ambiguous bases, "
                  "then longest), and specimens with at least two genes are kept: "
                  f"{build.get('tips', 0):,}. A tip is named after one of its records (usually the ITS); clicking it "
                  "lists the record used for each gene. Reviewers' answers belong to the specimen: if a later build "
                  "names it after another of its records, the answers follow it.", cite=[]),
        dict(title="Align each locus", program="MAFFT", version=version(build, "MAFFT"),
             text="Each locus on its own: " + mafft_text(cmds, build) + ".", cite=cites("MAFFT")),
        dict(title="Trim each locus", program="trimAl", version=version(build, "trimAl"),
             text="-gappyout. A piece whose median p-distance to the rest of its locus is above 0.4 is dropped as "
                  "not the same region, and specimens left with one locus go too. Columns kept: "
                  + ", ".join(f"{l} {lens[l]:,}" for l in loci if l in lens) + ".", cite=cites("trimAl")),
        dict(title="Join the loci",
             text=f"The {len(loci)} loci ({', '.join(loci)}) are joined end to end, "
                  f"{sum(lens.values()):,} columns, one partition per locus. A specimen missing a locus has gaps there.",
             cite=[]),
        dict(title="Build the tree", program="IQ-TREE", version=version(build, "IQ-TREE"),
             text="Maximum likelihood with a model per partition (ModelFinder, partitions that fit the same model "
                  f"merged; branch lengths linked in proportion): {build.get('best_model_bic', '').removeprefix('partitioned: ')}. "
                  f"Support: {support_text(cmds, build)}. A tree is also built for each locus alone (ModelFinder, the "
                  "same support), for the gene concordance below.",
             cite=cites("IQ-TREE", "ModelFinder", "partitions", "UFBoot", "SH-aLRT")),
        dict(title="How many loci and sites agree", program="IQ-TREE", version=version(build, "IQ-TREE"),
             text="Gene concordance (gCF: the share of per-locus trees that have the branch) and site concordance "
                  "(sCF: the share of informative sites that support it, 100 quartets) on every branch. High "
                  "bootstrap with low gCF means only some loci support the branch.", cite=cites("gCF", "sCF")),
    ]


def tree_methods(tdir: Path, build: dict, multi: bool, source_url: str) -> dict:
    if multi:
        home = tdir.parent
        cmds = logged_commands(home / "build_all.log", home / "build.log")
        script = REPO + "scripts/build_multilocus.py"
        steps = multilocus_methods(build, cmds, script)
    else:
        cmds = logged_commands(tdir / "build.log")
        if not any(c.startswith("iqtree3") for c in cmds):
            iq = iqtree_command(tdir / "tree.log")
            if iq:
                cmds.append(iq)
        # a genus check is built by hand: its README holds the steps
        script = (source_url.replace("/tree/main/", "/blob/main/") + "/README.md") if build.get("what") \
            else REPO + "scripts/build_tree.py"
        steps = its_methods(build, cmds, script)
    return dict(steps=steps, commands=cmds, script=script, files=source_url,
                about="Read from the build's own record (build_info.json and the logged commands), so it says how "
                      "this tree was really made. Paths in the commands are cut to file names.")
