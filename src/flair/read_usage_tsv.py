"""Why a run used what it was given, or did not, counted per stage and reason.

Columns, in order:

  sample  the sample these rows count, empty in a run of one unnamed sample
  region  the region they were counted in, chrom:start-end, empty where the stage
          has no region, such as a stage that reads a table rather than reads
  stage   the point in the run that counted them, named in read_usage.py
  reason  why they went no further; entered and left on the rows counting what the
          stage was given and what it passed on
  unit    what is counted: read, isoform, gene or event
  count   how many
  gene    the gene they were counted for, empty where the stage has none

Within one stage, entered less the counts of its reasons is what left it.  Between
stages, what left one and what entered the next differ by whatever nothing accounts
for: nothing counts the input, so the table does not close.  See
dev/design/read-usage-accounting.md.
"""
from flair.pycbio.tsv import TsvReader, TsvWriter

COLUMNS = ('sample', 'region', 'stage', 'reason', 'unit', 'count', 'gene')

TYPE_MAP = {'sample': str, 'region': str, 'stage': str, 'reason': str,
            'unit': str, 'count': int, 'gene': str}


class ReadUsageReader(TsvReader):
    def __init__(self, read_usage_tsv):
        super().__init__(read_usage_tsv, typeMap=TYPE_MAP)


class ReadUsageWriter(TsvWriter):
    def __init__(self, read_usage_tsv, *, outFh=None, writeHeader=True):
        super().__init__(read_usage_tsv, columns=COLUMNS, typeMap=TYPE_MAP,
                         outFh=outFh, writeHeader=writeHeader)
