"""
fasta_seq_lengths: the length of every sequence in a FASTA, plain or compressed.
"""
import gzip
import os
import pytest
from flair import FlairToolError
from flair.fasta_seq_lengths import fasta_seq_lengths
from flair.seq_lengths_tsv import SeqLengthsReader, SeqLengthHistogramReader

FASTA = '>a\nACGT\n>b\nAC\nGTAC\n>c\nACGT\n'


def _lengths(path):
    with SeqLengthsReader(path) as reader:
        return [(row.name, row.length) for row in reader]


def test_every_sequence_is_measured(tmp_path):
    fasta = tmp_path / 'x.fa'
    fasta.write_text(FASTA)
    lengths = str(tmp_path / 'x.lengths.tsv')
    assert fasta_seq_lengths(str(fasta), lengths, '') == 3
    assert _lengths(lengths) == [('a', 4), ('b', 6), ('c', 4)]


def test_the_histogram_counts_the_lengths(tmp_path):
    fasta = tmp_path / 'x.fa'
    fasta.write_text(FASTA)
    histogram = str(tmp_path / 'x.hist.tsv')
    fasta_seq_lengths(str(fasta), str(tmp_path / 'x.lengths.tsv'), histogram)
    with SeqLengthHistogramReader(histogram) as reader:
        assert [(row.length, row.count) for row in reader] == [(4, 2), (6, 1)]


def test_a_gzipped_fasta_is_read(tmp_path):
    fasta = tmp_path / 'x.fa.gz'
    with gzip.open(fasta, 'wt') as fh:
        fh.write(FASTA)
    lengths = str(tmp_path / 'x.lengths.tsv')
    assert fasta_seq_lengths(str(fasta), lengths, '') == 3
    assert _lengths(lengths) == [('a', 4), ('b', 6), ('c', 4)]


def test_a_truncated_gzip_is_an_error_and_writes_nothing(tmp_path):
    """opengz decompresses through a program and reports its failure only when the
    file is closed.  Left open, the run finished 0 with a lengths file of the part
    that decompressed, which looks complete."""
    whole = tmp_path / 'whole.fa.gz'
    with gzip.open(whole, 'wt') as fh:
        fh.write(''.join(f'>seq{i}\n' + 'ACGT' * 50 + '\n' for i in range(200)))
    fasta = tmp_path / 'x.fa.gz'
    fasta.write_bytes(whole.read_bytes()[:300])
    lengths = str(tmp_path / 'x.lengths.tsv')
    with pytest.raises(FlairToolError, match='decompressing it failed'):
        fasta_seq_lengths(str(fasta), lengths, '')
    assert not os.path.exists(lengths)


def test_an_empty_fasta_has_no_rows(tmp_path):
    fasta = tmp_path / 'x.fa'
    fasta.write_text('')
    lengths = str(tmp_path / 'x.lengths.tsv')
    assert fasta_seq_lengths(str(fasta), lengths, '') == 0
    assert _lengths(lengths) == []
