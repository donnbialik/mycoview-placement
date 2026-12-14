"""MycoView Placement: judge provisional fungal species against known taxa."""

__version__ = "0.11.0"
RULES_VERSION = "0.11.0"  # raise minor for any change that can alter a result (0.7.0: ITS cut out first; broad tree as last resort; 0.8.0: on-the-fly sets read every record, closest in-range name, wide-group note; 0.9.0: when NCBI's curated set can't name the genus, NCBI BLAST and the filed name also choose the genera to fetch; 0.10.0: on-the-fly places go to distinct sequences, identical copies share a tip, documented lineages added, weight summed over identical references; 0.11.0: records in a genus's doubtful_names.tsv are not counted as rivals, and pair/group verdicts separate members inside and below the range)
