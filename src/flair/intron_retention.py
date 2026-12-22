"""Calling intron retention: an isoform whose exon spans an intron of another
isoform of the same locus.

One rule, so that flair diffsplice's ir events (call_diffsplice_events) and
mark_intron_retention's marked BED report the same retentions of the same
isoforms.  They had a rule each: a 60 bp retained intron was an ir event and
retains_intron 0, and an exon ending 5 bp short of an intron was the reverse.
"""

# an intron shorter than this is not counted: an exon spanning it is an
# alignment difference, not intron retention
MIN_RETAINED_INTRON = 100
# how far an exon may fall short of an intron's ends and still retain it
RETAINED_INTRON_SLOP = 10


def is_retainable_intron(start, end):
    "an intron long enough that an exon spanning it is intron retention"
    return (end - start) >= MIN_RETAINED_INTRON


def exon_retains_intron(exon_start, exon_end, intron_start, intron_end):
    "whether an exon spans an intron, falling at most RETAINED_INTRON_SLOP short at each end"
    return ((exon_start < intron_start + RETAINED_INTRON_SLOP)
            and (exon_end > intron_end - RETAINED_INTRON_SLOP))
