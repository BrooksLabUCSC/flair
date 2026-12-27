"""
The preliminary fusions BED, OUTPUT.fusions.prelim.bed: one row for each locus of
each preliminary fusion, in fusion order.  flair fusion writes it, and the synthetic
fusion reference and the fusion table read it.
"""
from typing import NamedTuple
from flair.pycbio.hgdata.bed import Bed, BedReader

# BED6 with two extra columns: the distance from the fusion's 5' end to the TSS, and
# its reads again, as a BED score is capped at 1000
PRELIM_FUSION_STD_COLUMNS = 6
TSS_DIST_COLUMN = 0
READS_COLUMN = 1


class PrelimFusionLocus(NamedTuple):
    """One locus of a preliminary fusion.  fusion is the fusion's genes in fusion
    order and gene is this locus's one of them.  start and end are in genomic order
    whatever the strand.  tss_dist is the distance from the fusion's 5' end to the
    TSS of its 5' gene, -1 when no annotated start is upstream, and reads is the
    fusion's read count; every locus of a fusion repeats both."""
    gene: str
    fusion: tuple
    chrom: str
    start: int
    end: int
    strand: str
    tss_dist: int
    reads: int

    @property
    def fusion_name(self):
        "the fusion's genes joined by --, as the name column spells them"
        return '--'.join(self.fusion)


def write_prelim_fusion_locus(out, locus):
    "one locus as a row of the preliminary fusions BED"
    Bed(locus.chrom, locus.start, locus.end,
        name=locus.gene + '__' + locus.fusion_name, score=locus.reads, strand=locus.strand,
        extraCols=(str(locus.tss_dist), str(locus.reads))).write(out)


def prelim_fusion_loci(prelim_bed):
    "the loci of the preliminary fusions BED, in the order they were written"
    for bed in BedReader(prelim_bed, numStdCols=PRELIM_FUSION_STD_COLUMNS, fixScores=True):
        gene, fusion = bed.name.split('__', 1)
        yield PrelimFusionLocus(gene, tuple(fusion.split('--')), bed.chrom,
                                bed.chromStart, bed.chromEnd, bed.strand,
                                int(bed.extraCols[TSS_DIST_COLUMN]), int(bed.extraCols[READS_COLUMN]))
