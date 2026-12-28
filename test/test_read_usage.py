"""
A stage records what it was given, what it passed on, and a reason for each item in
between.  The workers of a run each write their own counts, which the parent sums:
BrooksLabUCSC/flair#739.
"""
import os
import pysam
import pytest
from flair.read_usage import (ReadUsage, UsageRow, combine_usage_files, region_name,
                              write_usage_rows, ENTERED, LEFT, INTAKE, CORRECTION,
                              ISOFORM_FILTERING, LOW_QUALITY, OUTSIDE_REGION,
                              JUNCTION_CORRECTION_FAILED, SUPPORT_BELOW_THRESHOLD,
                              UNNAMED_REASONS, READ, ISOFORM, ALIGNMENT,
                              DIRECT_ASSIGNMENT, REALIGNED, NO_SINGLE_EXON_ISOFORM,
                              CHIMERA_INTAKE, FOLDBACK, SECONDARY_ALIGNMENT,
                              SUPPLEMENTARY_ALIGNMENT, WRONG_REFERENCE)
from flair.read_discards_tsv import (ReadDiscardsReader, ReadDiscardsWriter,
                                     SECONDARY, SUPPLEMENTARY)
from flair.read_processing import should_process_read
from flair.read_usage_tsv import COLUMNS, ReadUsageReader
from flair.region_spec import SeqRange


def test_rows_are_in_the_order_they_were_counted():
    usage = ReadUsage(sample='s1', region=SeqRange('chr1', 100, 200))
    usage.entered(INTAKE, 10)
    usage.count(INTAKE, LOW_QUALITY, 3)
    usage.count(INTAKE, OUTSIDE_REGION)
    usage.left(INTAKE, 6)
    assert [(row.stage, row.reason, row.count) for row in usage.rows()] == [
        (INTAKE, ENTERED, 10), (INTAKE, LOW_QUALITY, 3),
        (INTAKE, OUTSIDE_REGION, 1), (INTAKE, LEFT, 6)]


def test_every_row_names_the_sample_and_the_region():
    usage = ReadUsage(sample='s1', region=SeqRange('chr1', 100, 200))
    usage.entered(INTAKE, 10)
    row = usage.rows()[0]
    assert (row.sample, row.region, row.unit, row.gene) == ('s1', 'chr1:100-200', READ, '')


def test_a_run_without_a_sample_or_a_region_leaves_both_empty():
    usage = ReadUsage()
    usage.entered(INTAKE, 1)
    row = usage.rows()[0]
    assert (row.sample, row.region) == ('', '')


def test_counting_the_same_reason_twice_adds_to_it():
    usage = ReadUsage()
    usage.count(INTAKE, LOW_QUALITY, 2)
    usage.count(INTAKE, LOW_QUALITY, 3)
    assert [row.count for row in usage.rows()] == [5]


def test_a_reason_that_never_applied_is_not_a_row():
    usage = ReadUsage()
    usage.count(INTAKE, LOW_QUALITY, 0)
    assert usage.rows() == []


def test_a_stage_that_ran_states_both_of_its_ends_at_zero():
    usage = ReadUsage()
    usage.entered(INTAKE, 0)
    usage.left(INTAKE, 0)
    assert [(row.reason, row.count) for row in usage.rows()] == [(ENTERED, 0), (LEFT, 0)]


def test_one_reason_counted_for_two_units_is_two_rows():
    usage = ReadUsage()
    usage.count(ISOFORM_FILTERING, SUPPORT_BELOW_THRESHOLD, 2, unit=ISOFORM)
    usage.count(ISOFORM_FILTERING, SUPPORT_BELOW_THRESHOLD, 17, unit=READ)
    assert [(row.unit, row.count) for row in usage.rows()] == [(ISOFORM, 2), (READ, 17)]


def test_one_reason_counted_for_two_genes_is_two_rows():
    usage = ReadUsage()
    usage.count(ISOFORM_FILTERING, SUPPORT_BELOW_THRESHOLD, 2, unit=ISOFORM, gene='g1')
    usage.count(ISOFORM_FILTERING, SUPPORT_BELOW_THRESHOLD, 5, unit=ISOFORM, gene='g2')
    assert [(row.gene, row.count) for row in usage.rows()] == [('g1', 2), ('g2', 5)]


def test_a_region_given_as_a_name_is_kept_as_it_is():
    assert ReadUsage(region='chr2').rows() == []
    usage = ReadUsage(region='chr2')
    usage.entered(INTAKE, 1)
    assert usage.rows()[0].region == 'chr2'


def test_region_name_of_nothing_is_empty():
    assert region_name(None) == ''


def _write_worker(tmp_path, name, region, counts):
    usage = ReadUsage(sample='s1', region=region)
    for stage, reason, count in counts:
        usage.count(stage, reason, count)
    path = str(tmp_path / name)
    usage.write(path)
    return path


def test_the_workers_tables_are_summed_by_stage_reason_and_region(tmp_path):
    first = _write_worker(tmp_path, 'a.tsv', SeqRange('chr1', 0, 10),
                          [(INTAKE, ENTERED, 10), (INTAKE, LOW_QUALITY, 2),
                           (CORRECTION, JUNCTION_CORRECTION_FAILED, 1)])
    second = _write_worker(tmp_path, 'b.tsv', SeqRange('chr1', 0, 10),
                           [(INTAKE, ENTERED, 5), (INTAKE, LOW_QUALITY, 1)])
    third = _write_worker(tmp_path, 'c.tsv', SeqRange('chr2', 0, 10),
                          [(INTAKE, ENTERED, 7)])
    rows = combine_usage_files([first, second, third])
    assert [(row.region, row.stage, row.reason, row.count) for row in rows] == [
        ('chr1:0-10', INTAKE, ENTERED, 15),
        ('chr1:0-10', INTAKE, LOW_QUALITY, 3),
        ('chr1:0-10', CORRECTION, JUNCTION_CORRECTION_FAILED, 1),
        ('chr2:0-10', INTAKE, ENTERED, 7)]


def test_the_table_round_trips(tmp_path):
    path = str(tmp_path / 'x.read_usage.tsv')
    usage = ReadUsage(sample='s1', region=SeqRange('chr1', 0, 10))
    usage.entered(INTAKE, 10)
    usage.count(ISOFORM_FILTERING, SUPPORT_BELOW_THRESHOLD, 2, unit=ISOFORM, gene='g1')
    usage.write(path)
    with open(path) as fh:
        assert fh.readline().rstrip('\n').split('\t') == list(COLUMNS)
    read_back = [UsageRow(row.sample, row.region, row.stage, row.reason, row.unit,
                          row.count, row.gene) for row in ReadUsageReader(path)]
    assert read_back == usage.rows()


def test_rows_written_by_the_parent_round_trip(tmp_path):
    path = str(tmp_path / 'y.read_usage.tsv')
    rows = [UsageRow('s1', 'chr1:0-10', INTAKE, ENTERED, READ, 3, '')]
    write_usage_rows(path, rows)
    assert [row.count for row in ReadUsageReader(path)] == [3]


# every stage of a run's table closes: what entered it, less the counts of its
# reasons, is what left it.  The tables of the committed runs are the check.

def _stage_totals(path):
    "(sample, region, stage, unit) -> (entered, reasons, left), where both ends are given"
    ends, reasons = {}, {}
    for row in ReadUsageReader(path):
        key = (row.sample, row.region, row.stage, row.unit)
        if row.reason in (ENTERED, LEFT):
            ends.setdefault(key, {})[row.reason] = row.count
        else:
            reasons[key] = reasons.get(key, 0) + row.count
    return {key: (both[ENTERED], reasons.get(key, 0), both[LEFT])
            for key, both in ends.items() if ENTERED in both and LEFT in both}


def usage_table(name):
    """The run's own output if the suite has produced it, and otherwise the committed
    expected file.  lib-tests runs after the targets that write these, so make test
    checks what the current code produces; run alone the tests check the committed
    files, which the suite's own diffs tie to a run.  Beside this file either way, so
    the tests pass wherever pytest is run from."""
    here = os.path.dirname(__file__)
    produced = os.path.join(here, 'output', name)
    return produced if os.path.exists(produced) else os.path.join(here, 'expected', name)


@pytest.mark.parametrize('table', ('test-transcriptome.read_usage.tsv',
                                   'test-quantify.read_usage.tsv',
                                   'test-spliceevents.read_usage.tsv',
                                   'test-fusion.read_usage.tsv',
                                   'test-quantify-fusion.read_usage.tsv',
                                   'test-combine.read_usage.tsv',
                                   'test-combine-nose.read_usage.tsv',
                                   'test-diffexp.read_usage.tsv',
                                   'test-diffsplice.read_usage.tsv',
                                   'test-isoalleles.read_usage.tsv'))
def test_every_stage_of_a_run_closes(table):
    totals = _stage_totals(usage_table(table))
    assert len(totals) > 0
    assert {key: total for key, total in totals.items()
            if total[0] - total[1] != total[2]} == {}


# the file naming the discarded reads matches the counts: a read is named once,
# for the reason it ended at, so its rows of a stage and reason count the same

def _discard_counts(path):
    "(stage, reason) -> rows, and each row's read in the stage that discarded it"
    counts, named = {}, []
    for row in ReadDiscardsReader(path):
        counts[(row.stage, row.reason)] = counts.get((row.stage, row.reason), 0) + 1
        named.append((row.read, row.sample, row.region, row.stage))
    return counts, named


def _unit_counts(path, unit=READ):
    """(stage, reason) -> the items of that unit counted, of the reasons rather than the
    stage ends, and not of a reason that names no read: one that passes the read to the
    next stage, or that restates a loss an earlier stage named"""
    counts = {}
    for row in ReadUsageReader(path):
        if row.unit == unit and row.reason not in (ENTERED, LEFT) + UNNAMED_REASONS:
            key = (row.stage, row.reason)
            counts[key] = counts.get(key, 0) + row.count
    return counts


@pytest.mark.parametrize('run', ('test-transcriptome', 'test-spliceevents', 'test-quantify',
                                 'test-fusion'))
def test_the_named_reads_count_the_same_as_the_counts(run):
    discards, named = _discard_counts(usage_table(f'{run}.read_discards.tsv'))
    counted = _unit_counts(usage_table(f'{run}.read_usage.tsv'))
    assert discards == counted
    # one row per read per stage.  A name repeats across samples and regions, and
    # across stages: a read whose junction correction failed is still given to the
    # realignment, so it can be discarded by both.  Twice in one stage would be a
    # read counted twice
    assert len(set(named)) == len(named)


# The two checks above are of the committed runs, and none of those drops an alignment
# at intake: every intake and batch_intake row has entered equal to left.  So neither
# check has met the case it is for.  This builds a run that does drop at intake, by
# the path that counts every intake reason, should_process_read.

_INTAKE_HEADER = pysam.AlignmentHeader.from_dict(
    {'SQ': [{'SN': 'chr1', 'LN': 10000}, {'SN': 'chr2', 'LN': 10000}]})
_INTAKE_REGION = SeqRange('chr1', 0, 1000)
_MIN_QUALITY = 10


def _alignment(name, *, start=100, chrom=0, mapq=60, secondary=False, supplementary=False):
    read = pysam.AlignedSegment(_INTAKE_HEADER)
    read.query_name, read.reference_id, read.reference_start = name, chrom, start
    read.cigartuples = [(pysam.CMATCH, 50)]
    read.query_sequence = 'A' * 50
    read.mapping_quality = mapq
    read.is_secondary = secondary
    read.is_supplementary = supplementary
    return read


@pytest.fixture
def intake_run(tmp_path):
    """a run of one region whose intake drops an alignment for each reason it has, with
    the two alignments of one read that is used through its primary"""
    alignments = [_alignment('used'), _alignment('used', secondary=True),
                  _alignment('also_used', start=200),
                  _alignment('poor', mapq=0),
                  _alignment('split', supplementary=True),
                  _alignment('elsewhere', chrom=1),
                  _alignment('past_the_end', start=990)]
    usage_path = str(tmp_path / 'r.read_usage.tsv')
    discards_path = str(tmp_path / 'r.read_discards.tsv')
    with ReadDiscardsWriter(discards_path) as discards:
        usage = ReadUsage(sample='s1', region=_INTAKE_REGION, discards=discards)
        usage.entered(INTAKE, len(alignments), unit=ALIGNMENT)
        taken = [read for read in alignments
                 if should_process_read(read, _INTAKE_REGION, _MIN_QUALITY, False, usage)]
        usage.left(INTAKE, len(taken), unit=ALIGNMENT)
    usage.write(usage_path)
    return usage_path, discards_path, taken


def test_the_intake_run_drops_alignments(intake_run):
    "the two checks below are of no use unless this run drops something"
    usage_path, _, taken = intake_run
    assert [read.query_name for read in taken] == ['used', 'also_used']
    assert set(_unit_counts(usage_path, ALIGNMENT)) == {
        (INTAKE, LOW_QUALITY), (INTAKE, SECONDARY_ALIGNMENT),
        (INTAKE, SUPPLEMENTARY_ALIGNMENT), (INTAKE, WRONG_REFERENCE),
        (INTAKE, OUTSIDE_REGION)}


def test_a_stage_that_drops_at_intake_closes(intake_run):
    usage_path, _, _ = intake_run
    totals = _stage_totals(usage_path)
    assert len(totals) == 1
    assert {key: total for key, total in totals.items()
            if total[0] - total[1] != total[2]} == {}


def test_the_dropped_alignments_count_the_same_as_the_rows(intake_run):
    usage_path, discards_path, _ = intake_run
    discards, _ = _discard_counts(discards_path)
    assert discards == _unit_counts(usage_path, ALIGNMENT)


def test_an_intake_row_names_which_alignment_of_the_read_it_is(intake_run):
    _, discards_path, _ = intake_run
    rows = [(row.read, row.aln, row.reason) for row in ReadDiscardsReader(discards_path)]
    assert ('used', SECONDARY, SECONDARY_ALIGNMENT) in rows
    assert ('split', SUPPLEMENTARY, SUPPLEMENTARY_ALIGNMENT) in rows
    # a row per alignment, so the read used through its primary still has one here
    assert len(set(rows)) == len(rows)
    assert 'used' in {read for read, _, _ in rows}


class _Rows:
    "a discards writer that keeps the rows, for the tests"

    def __init__(self):
        self.rows = []

    def writeRow(self, row):  # noqa: N802  the writer interface
        self.rows.append(row)


def test_discarding_no_reads_is_not_a_row():
    named = _Rows()
    usage = ReadUsage(discards=named)
    usage.discard_reads(INTAKE, LOW_QUALITY, [])
    assert (usage.rows(), named.rows) == ([], [])


def test_discarded_reads_are_counted_together_and_named_one_by_one():
    named = _Rows()
    usage = ReadUsage(sample='s1', discards=named)
    usage.discard_reads(CORRECTION, JUNCTION_CORRECTION_FAILED, ['readA', 'readB'], detail='why')
    assert [(row.reason, row.unit, row.count) for row in usage.rows()] == [
        (JUNCTION_CORRECTION_FAILED, READ, 2)]
    assert [(row.read, row.detail) for row in named.rows] == [('readA', 'why'), ('readB', 'why')]


def test_a_run_that_does_not_name_reads_still_counts_them():
    usage = ReadUsage()
    usage.discard(CORRECTION, JUNCTION_CORRECTION_FAILED, 'readA')
    usage.discard_reads(CORRECTION, JUNCTION_CORRECTION_FAILED, ['readB'])
    assert [row.count for row in usage.rows()] == [2]
    assert usage.names_reads() is False


def test_a_reason_that_passes_the_read_on_names_no_read():
    named = _Rows()
    usage = ReadUsage(discards=named)
    usage.discard(DIRECT_ASSIGNMENT, REALIGNED, 'readA')
    usage.discard(DIRECT_ASSIGNMENT, NO_SINGLE_EXON_ISOFORM, 'readB')
    assert [(row.reason, row.count) for row in usage.rows()] == [
        (REALIGNED, 1), (NO_SINGLE_EXON_ISOFORM, 1)]
    assert [row.read for row in named.rows] == ['readB']


def test_an_intake_row_says_which_alignment_it_is():
    named = _Rows()
    usage = ReadUsage(discards=named)
    usage.discard(INTAKE, LOW_QUALITY, 'readA', 'MAPQ 0 below 1', unit=ALIGNMENT, aln='s')
    assert [(row.read, row.aln, row.detail) for row in named.rows] == [
        ('readA', 's', 'MAPQ 0 below 1')]
    assert [row.unit for row in usage.rows()] == [ALIGNMENT]


# flair fusion counts a chimeric read once at its intake, though the alignment to
# transcripts and the genome alignment can each leave it out, for different reasons

def _chimera_intake(kept, low_quality, foldbacks):
    "the counts identify_prelim_fusions makes of its two sets of left-out reads"
    usage = ReadUsage()
    low = low_quality - kept
    folded = foldbacks - kept - low
    usage.entered(CHIMERA_INTAKE, len(kept) + len(low) + len(folded))
    usage.discard_reads(CHIMERA_INTAKE, LOW_QUALITY, sorted(low))
    usage.discard_reads(CHIMERA_INTAKE, FOLDBACK, sorted(folded))
    usage.left(CHIMERA_INTAKE, len(kept))
    return {row.reason: row.count for row in usage.rows()}


def test_a_chimeric_read_left_out_for_two_reasons_is_counted_once():
    rows = _chimera_intake({'kept'}, {'both'}, {'both'})
    assert rows == {ENTERED: 2, LOW_QUALITY: 1, LEFT: 1}


def test_chimeric_reads_left_out_for_one_reason_each_are_counted_apart():
    rows = _chimera_intake({'kept'}, {'low'}, {'folded'})
    assert rows == {ENTERED: 3, LOW_QUALITY: 1, FOLDBACK: 1, LEFT: 1}


def test_a_chimeric_read_kept_from_one_alignment_is_no_discard():
    rows = _chimera_intake({'read'}, {'read'}, {'read'})
    assert rows == {ENTERED: 1, LEFT: 1}
