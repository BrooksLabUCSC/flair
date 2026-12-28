"""Where each first-pass isoform stops being the same sequence as the isoforms that
contain it, so that a read must reach past that boundary to be counted for it.

Columns, in order:

  isoform_id  the isoform the boundary is of
  side        5 or 3, which end of the isoform the boundary is measured from, in the
              isoform's own direction rather than the genome's
  distance    bases from that terminal exon's splice site to the boundary

One row per boundary, and an isoform can have one at each end.  An isoform with two
boundaries on one side has a row for each; a reader takes the furthest, which is what
a read has to reach past.

Written by flair transcriptome with the first-pass isoforms, read back by it for the
reads it assigns without the realignment (direct_assignment) and by
count_sam_transcripts for the rest.
"""
from flair import FlairInputDataError
from flair.pycbio.tsv import TsvReader, TsvWriter

COLUMNS = ('isoform_id', 'side', 'distance')

# a side as the code stores it: the isoform's own 5' and 3' ends, whatever strand it
# is on.  covers_unique_bounds maps them to the genome
FIVE_PRIME = 0
THREE_PRIME = 1

# and as the file names them
_SIDE_NAMES = {FIVE_PRIME: '5', THREE_PRIME: '3'}
_SIDE_VALUES = {name: side for side, name in _SIDE_NAMES.items()}


def side_name(side):
    "5 or 3 for a side, as the file names it"
    return _SIDE_NAMES[side]


def parse_side(name, unique_bounds_tsv):
    "the side a row names, an unknown one being an error that states the file"
    side = _SIDE_VALUES.get(str(name))
    if side is None:
        raise FlairInputDataError(f"{unique_bounds_tsv}: side is {name}, which is neither "
                                  f"{_SIDE_NAMES[FIVE_PRIME]} nor {_SIDE_NAMES[THREE_PRIME]}")
    return side


TYPE_MAP = {'isoform_id': str, 'side': str, 'distance': int}


class UniqueBoundsReader(TsvReader):
    def __init__(self, unique_bounds_tsv):
        super().__init__(unique_bounds_tsv, typeMap=TYPE_MAP)


class UniqueBoundsWriter(TsvWriter):
    def __init__(self, unique_bounds_tsv, *, outFh=None, writeHeader=True):
        super().__init__(unique_bounds_tsv, columns=COLUMNS, typeMap=TYPE_MAP,
                         outFh=outFh, writeHeader=writeHeader)

    def writeBound(self, isoform_id, side, distance):  # noqa: N802  the writer interface
        self.writeRow((isoform_id, side_name(side), distance))


def read_unique_bounds(unique_bounds_tsv):
    """isoform -> {side: the furthest boundary on that side}, for every isoform the
    file names"""
    bounds = {}
    for row in UniqueBoundsReader(unique_bounds_tsv):
        side = parse_side(row.side, unique_bounds_tsv)
        iso_bounds = bounds.setdefault(row.isoform_id, {})
        iso_bounds[side] = max(iso_bounds.get(side, 0), row.distance)
    return bounds
