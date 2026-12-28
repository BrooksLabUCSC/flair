"""The length of every sequence in a FASTA, and the histogram of those lengths.

Sequence lengths:

  name         the FASTA record name, the whole line after '>'
  length       the number of residues

Histogram:

  length       a length that at least one sequence has
  count        how many sequences have it, in increasing length order

Both written by fasta_seq_lengths.
"""
from contextlib import contextmanager
from flair.pycbio.sys import fileOps
from flair.pycbio.tsv import TsvReader, TsvWriter

LENGTH_COLUMNS = ('name', 'length')
HISTOGRAM_COLUMNS = ('length', 'count')

# taken by both the reader and the writer, so the file is parsed as it was formatted
LENGTH_TYPE_MAP = {'name': str, 'length': int}

class SeqLengthsReader(TsvReader):
    def __init__(self, seq_lengths_tsv):
        super().__init__(seq_lengths_tsv, typeMap=LENGTH_TYPE_MAP)

class SeqLengthHistogramReader(TsvReader):
    def __init__(self, histogram_tsv):
        super().__init__(histogram_tsv, defaultColType=int)

class SeqLengthsWriter(TsvWriter):
    def __init__(self, seq_lengths_tsv):
        super().__init__(seq_lengths_tsv, columns=LENGTH_COLUMNS,
                         typeMap=LENGTH_TYPE_MAP)

class SeqLengthHistogramWriter(TsvWriter):
    def __init__(self, histogram_tsv):
        super().__init__(histogram_tsv, columns=HISTOGRAM_COLUMNS,
                         defaultColType=int)

@contextmanager
def seq_lengths_writer(seq_lengths_tsv):
    "write atomically; the path appears only once complete"
    fileOps.ensureFileDir(seq_lengths_tsv)
    with fileOps.AtomicFileCreate(seq_lengths_tsv) as tmp_tsv:
        with SeqLengthsWriter(tmp_tsv) as writer:
            yield writer

@contextmanager
def seq_length_histogram_writer(histogram_tsv):
    "write atomically; the path appears only once complete"
    fileOps.ensureFileDir(histogram_tsv)
    with fileOps.AtomicFileCreate(histogram_tsv) as tmp_tsv:
        with SeqLengthHistogramWriter(tmp_tsv) as writer:
            yield writer
