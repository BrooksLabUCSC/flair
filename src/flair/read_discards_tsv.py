"""The reads a run did not use, one row each, named.  Written only when requested:
a row per discarded read of a large library is a large file, where the counts of
read_usage_tsv are a few hundred rows whatever the run.

Columns, in order:

  read    the read's name, first because this file is read with grep rather than
          joined against another
  aln     which alignment of the read this row is of: p primary, s secondary,
          S supplementary, empty where the row is of the read rather than of one
          of its alignments
  sample  the sample it was read for, empty in a run of one unnamed sample
  region  the region it was read in, chrom:start-end, empty where the stage has none
  stage   the point in the run that discarded it, named in read_usage.py
  reason  why it went no further, from the same vocabulary as the counts
  detail  what the reason rests on, named rather than given as an internal value:
          the mapping quality it was below, or the place and junction count of the
          isoform it was dropped with.  Empty where the reason is the whole of it

One row per read, the reason it ended at, so the rows of a stage and reason count the
same as that stage and reason in the counts table.  A read that several transcript
alignments were dropped for is still one row, and what became of those alignments is
in its detail: see dev/design/read-usage-accounting.md.

An intake stage is of alignments rather than reads, so it writes a row per alignment,
each naming which one in aln.  A read whose primary alignment is used still has a row
there for each secondary alignment left out.

The reasons that pass a read to the next stage rather than dropping it write no row
here: the read is counted further on.
"""
from flair.pycbio.tsv import TsvReader, TsvWriter

COLUMNS = ('read', 'aln', 'sample', 'region', 'stage', 'reason', 'detail')

TYPE_MAP = {'read': str, 'aln': str, 'sample': str, 'region': str, 'stage': str,
            'reason': str, 'detail': str}

# what aln contains, by what the alignment is
PRIMARY = 'p'
SECONDARY = 's'
SUPPLEMENTARY = 'S'


def alignment_kind(read):
    "p, s or S for a pysam alignment, by which of the read's alignments it is"
    if read.is_secondary:
        return SECONDARY
    return SUPPLEMENTARY if read.is_supplementary else PRIMARY


class ReadDiscardsReader(TsvReader):
    def __init__(self, read_discards_tsv):
        super().__init__(read_discards_tsv, typeMap=TYPE_MAP)


class ReadDiscardsWriter(TsvWriter):
    def __init__(self, read_discards_tsv, *, outFh=None, writeHeader=True):
        super().__init__(read_discards_tsv, columns=COLUMNS, typeMap=TYPE_MAP,
                         outFh=outFh, writeHeader=writeHeader)
