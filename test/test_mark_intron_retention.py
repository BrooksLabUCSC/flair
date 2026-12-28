"""
mark_intron_retention: isoforms whose exon spans another isoform's intron, marked in
a BED column and listed in an introns TSV.
"""
import pytest
from flair import FlairInputDataError
from flair.marked_isoforms_bed import MarkedIsoformsReader
from flair.mark_intron_retention import mark_intron_retention
from flair.retained_introns_tsv import RetainedIntronsReader


def _bed_row(name, blocks, chrom='chr1', strand='+'):
    "a BED12 row of the given (start, end) blocks"
    start, end = blocks[0][0], blocks[-1][1]
    return '\t'.join((chrom, str(start), str(end), name, '0', strand, str(start), str(start), '0',
                      str(len(blocks)),
                      ','.join(str(b - a) for a, b in blocks) + ',',
                      ','.join(str(a - start) for a, _ in blocks) + ',')) + '\n'


def _run(tmp_path, *rows):
    "the marked rows as (name, retains_intron) and the retained introns"
    bed = tmp_path / 'in.bed'
    bed.write_text(''.join(rows))
    marked, introns = str(tmp_path / 'marked.bed'), str(tmp_path / 'introns.tsv')
    mark_intron_retention(str(bed), marked, introns)
    with MarkedIsoformsReader(marked) as reader:
        rows_out = [(row.col4, row.retains_intron) for row in reader]
    with RetainedIntronsReader(introns) as reader:
        introns_out = [(row.chrom, row.start, row.end, row.strand) for row in reader]
    return rows_out, introns_out


SPLICED = [(1000, 1200), (2000, 2200)]      # an intron of 800, chr1:1200-2000
RETAINING = [(1000, 2200)]                  # one exon over it


def test_an_isoform_spanning_anothers_intron_is_marked(tmp_path):
    rows, introns = _run(tmp_path, _bed_row('spliced', SPLICED), _bed_row('retaining', RETAINING))
    assert sorted(rows) == [('retaining', 1), ('spliced', 0)]
    assert introns == [('chr1', 1200, 2000, '+')]


def test_every_row_of_a_repeated_name_is_kept(tmp_path):
    # keyed on the name, all but the last row of a name was dropped from the
    # comparison and from the output, which was shorter than the input
    rows, introns = _run(tmp_path, _bed_row('iso', SPLICED), _bed_row('iso', RETAINING),
                         _bed_row('other', SPLICED))
    assert sorted(rows) == [('iso', 0), ('iso', 1), ('other', 0)]
    assert introns == [('chr1', 1200, 2000, '+')]


def test_isoforms_on_other_strands_are_not_compared(tmp_path):
    rows, introns = _run(tmp_path, _bed_row('spliced', SPLICED),
                         _bed_row('retaining', RETAINING, strand='-'))
    assert sorted(rows) == [('retaining', 0), ('spliced', 0)]
    assert introns == []


def test_an_intron_under_the_minimum_is_not_a_retention(tmp_path):
    # 60 bases: an exon spanning it is an alignment difference (MIN_RETAINED_INTRON)
    short = [(1000, 1200), (1260, 1460)]
    rows, introns = _run(tmp_path, _bed_row('spliced', short), _bed_row('retaining', [(1000, 1460)]))
    assert sorted(rows) == [('retaining', 0), ('spliced', 0)]
    assert introns == []


def test_an_exon_falling_just_short_still_retains(tmp_path):
    # 5 bases short at each end, within RETAINED_INTRON_SLOP
    rows, _ = _run(tmp_path, _bed_row('spliced', SPLICED), _bed_row('retaining', [(1205, 2195)]))
    assert sorted(rows) == [('retaining', 1), ('spliced', 0)]


def test_rows_of_different_widths_are_an_error(tmp_path):
    bed = tmp_path / 'in.bed'
    bed.write_text(_bed_row('a', SPLICED) + _bed_row('b', SPLICED).rstrip('\n') + '\textra\n')
    with pytest.raises(FlairInputDataError, match='columns'):
        mark_intron_retention(str(bed), str(tmp_path / 'm.bed'), str(tmp_path / 'i.tsv'))
