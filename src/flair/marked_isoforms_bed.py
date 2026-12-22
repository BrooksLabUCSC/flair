"""An isoform BED with a column recording whether the isoform retains an intron.

Columns, in order:

  the columns of the input BED, unchanged.  That is twelve for a plain BED and
  twenty five for a FLAIR BED, so the width is taken from the input rather than
  fixed here
  retains_intron   1 when this isoform has an exon spanning an intron of another
                   isoform of the locus, 0 otherwise

Coordinates are zero based and half open, as they come from a BED.

Written by mark_intron_retention.  The input columns are passed through so the
marked file stays whatever kind of BED it was given.
"""
from contextlib import contextmanager
from flair import FlairInputDataError
from flair.pycbio.sys import fileOps
from flair.pycbio.tsv import TsvReader, TsvWriter

RETAINS_INTRON_COLUMN = 'retains_intron'

# taken by both the reader and the writer, so the file is parsed as it was
# formatted; the BED columns are passed through as strings
TYPE_MAP = {RETAINS_INTRON_COLUMN: int}

def bed_columns(num_bed_columns):
    "names for the pass-through BED columns, which are addressed by position"
    return [f'col{num}' for num in range(1, num_bed_columns + 1)]

def bed_column_count(bed_rows, isoform_bed):
    "the shared width of the input rows, which the marked file keeps"
    widths = {len(row) for row in bed_rows}
    if len(widths) != 1:
        raise FlairInputDataError(
            f"{isoform_bed}: its rows have {', '.join(str(width) for width in sorted(widths))} "
            "columns; every row of a BED must have the same number of columns")
    return widths.pop()

class MarkedIsoformsReader(TsvReader):
    """The BED columns are passed through, so they are addressed by the col1, col2
    names the header gives them; only retains_intron is named for what it contains."""
    def __init__(self, marked_bed):
        super().__init__(marked_bed, defaultColType=str, typeMap=TYPE_MAP)

class MarkedIsoformsWriter(TsvWriter):
    def __init__(self, marked_bed, num_bed_columns):
        super().__init__(marked_bed, columns=bed_columns(num_bed_columns) + [RETAINS_INTRON_COLUMN],
                         defaultColType=str, typeMap=TYPE_MAP)

    def writeIsoform(self, bed_row, retains_intron):
        self.writeRow(list(bed_row) + [1 if retains_intron else 0])

@contextmanager
def marked_isoforms_writer(marked_bed, num_bed_columns):
    "write atomically; the path appears only once complete"
    fileOps.ensureFileDir(marked_bed)
    with fileOps.AtomicFileCreate(marked_bed) as tmp_bed:
        with MarkedIsoformsWriter(tmp_bed, num_bed_columns) as writer:
            yield writer
