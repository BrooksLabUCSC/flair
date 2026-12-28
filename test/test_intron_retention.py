"""
The one rule for calling intron retention, used by mark_intron_retention and by flair
diffsplice's ir events (call_diffsplice_events), which had a rule each.
"""
from argparse import Namespace
from flair.call_diffsplice_events import call_events
from flair.event_quant_tsv import EventQuantReader
from flair.intron_retention import (MIN_RETAINED_INTRON, RETAINED_INTRON_SLOP,
                                    exon_retains_intron, is_retainable_intron)
from flair.marked_isoforms_bed import MarkedIsoformsReader
from flair.mark_intron_retention import mark_intron_retention


def test_an_intron_is_retainable_at_the_minimum_length():
    assert is_retainable_intron(1000, 1000 + MIN_RETAINED_INTRON)
    assert not is_retainable_intron(1000, 1000 + MIN_RETAINED_INTRON - 1)


def test_an_exon_may_fall_short_by_the_slop():
    short = RETAINED_INTRON_SLOP - 1
    assert exon_retains_intron(1200 + short, 2000 - short, 1200, 2000)
    assert not exon_retains_intron(1200 + RETAINED_INTRON_SLOP, 2000, 1200, 2000)
    assert not exon_retains_intron(1200, 2000 - RETAINED_INTRON_SLOP, 1200, 2000)


def _bed_row(name, blocks):
    start, end = blocks[0][0], blocks[-1][1]
    return '\t'.join(('chr1', str(start), str(end), name, '0', '+', str(start), str(start), '0',
                      str(len(blocks)),
                      ','.join(str(b - a) for a, b in blocks) + ',',
                      ','.join(str(a - start) for a, _ in blocks) + ',')) + '\n'


def _both_callers(tmp_path, rows):
    "the ir event coordinates and the names marked retains_intron, from the two callers"
    bed = tmp_path / 'in.bed'
    bed.write_text(''.join(rows))
    marked = str(tmp_path / 'marked.bed')
    mark_intron_retention(str(bed), marked, str(tmp_path / 'introns.tsv'))
    with MarkedIsoformsReader(marked) as reader:
        marked_names = sorted(row.col4 for row in reader if row.retains_intron)
    prefix = str(tmp_path / 'ev')
    call_events(Namespace(isoforms_bed=str(bed), out_prefix=prefix, counts_tsv=None, compress=False))
    with EventQuantReader(prefix + '.ir.events.quant.tsv') as reader:
        events = sorted({row.coordinate for row in reader})
    return events, marked_names


SPLICED = [(1000, 1200), (2000, 2200)]      # an intron of 800, chr1:1200-2000


def test_both_callers_report_the_same_retention(tmp_path):
    events, marked = _both_callers(tmp_path, [_bed_row('spliced', SPLICED),
                                              _bed_row('retaining', [(1000, 2200)])])
    assert events == ['chr1:1200-2000(+)']
    assert marked == ['retaining']


def test_neither_caller_reports_an_intron_under_the_minimum(tmp_path):
    # 60 bases: an exon spanning it is an alignment difference.  The ir caller
    # required strict containment of an intron of any length, so it called this one
    short = [(1000, 1200), (1260, 1460)]
    events, marked = _both_callers(tmp_path, [_bed_row('spliced', short),
                                              _bed_row('retaining', [(1000, 1460)])])
    assert events == []
    assert marked == []


def test_both_callers_allow_an_exon_falling_just_short(tmp_path):
    # the ir caller required the exon to pass both ends, so it did not call this one
    events, marked = _both_callers(tmp_path, [_bed_row('spliced', SPLICED),
                                              _bed_row('retaining', [(1205, 1995)])])
    assert events == ['chr1:1200-2000(+)']
    assert marked == ['retaining']
