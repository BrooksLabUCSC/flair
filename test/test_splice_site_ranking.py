from collections import Counter

import pysam
from flair.count_sam_transcripts import (ReadEnd, TranscriptCoverage, TranscriptFit, check_splicesites,
                                         process_cigar, return_best_transcript_stringent)
from flair.read_usage import CLIPPING_BEYOND_GENOMIC

# a transcript of two 100-base exons, its splice site at offset 100.  A coverage has
# 1 per matched transcript position and 0 per unmatched one in covered, and the bases
# inserted after a position in inserted, both indexed by 0-based transcript position;
# alignments span [tstart, tend)
EXONS = [100, 100]


def _coverage(covered, inserted=()):
    "a TranscriptCoverage of these positions, as process_cigar builds from a CIGAR"
    coverage = TranscriptCoverage(0)
    coverage.add_matches(covered)
    for pos, size in inserted:
        coverage.inserted[pos] = size
    return coverage


def test_coverage_is_indexed_by_transcript_position():
    # 10 aligned bases from 0-based transcript position 5, the third a mismatch
    _, coverage, _, blockstarts, _, tendpos = process_cigar([1, 1, 0] + [1] * 7, [(pysam.CMATCH, 10)], 5, None, None)
    assert coverage.covered == [0] * 5 + [1, 1, 0] + [1] * 7
    assert (blockstarts, tendpos) == ([5], 15)


def test_an_insertion_after_a_deleted_position_is_counted_as_both():
    # 10M 2D 1I 10M: two deleted positions and one inserted base are three mistakes,
    # where adding the insertion to the deleted position scored them as one
    _, coverage, _, _, _, tendpos = process_cigar(
        [1] * 20, [(pysam.CMATCH, 10), (pysam.CDEL, 2), (pysam.CINS, 1), (pysam.CMATCH, 10)], 0, None, None)
    assert coverage.covered[10:12] == [0, 0]
    assert coverage.inserted[11] == 1
    assert coverage.divergence(0, tendpos) == 3


def test_an_insertion_before_the_alignment_is_clipping():
    # 3I 20M from transcript position 10: the inserted bases are before the first
    # position the alignment covers, where scoring them marked position 9 as matched
    _, coverage, _, _, _, _ = process_cigar([1] * 20, [(pysam.CINS, 3), (pysam.CMATCH, 20)], 10, None, None)
    assert coverage.covered[9] == 0
    assert sum(coverage.inserted) == 0


def test_exact_match_has_no_divergence():
    assert check_splicesites(_coverage([1] * 200), EXONS, 0, 200, 't') == 0


def test_indel_moved_away_from_the_splice_site_still_ranks():
    # aligned to a transcript whose splice site is 15 bases off the read's, the read
    # has a 15-base insertion, here put 14 bases before the splice site: it passes
    # the splice site check, but ranks below an exact match
    coverage = _coverage([1] * 200, [(85, 15)])
    assert check_splicesites(coverage, EXONS, 0, 200, 't') == 15


def test_indel_at_the_splice_site_fails():
    coverage = _coverage([1] * 200, [(99, 15)])
    assert check_splicesites(coverage, EXONS, 0, 200, 't') is None


def test_positions_the_alignment_does_not_reach_are_divergence():
    # a read whose alignment starts 10 bases before the splice site: the 15 positions
    # of the ranking window it does not reach are counted, so an alignment covering
    # the whole window and matching it ranks above this one
    assert check_splicesites(_coverage([0] * 90 + [1] * 110), EXONS, 90, 200, 't') == 15


def test_an_alignment_stopping_just_past_a_junction_ranks_below_one_covering_it():
    # one read aligned to two transcripts: against the first its alignment stops 5
    # bases past the junction, against the second it covers the whole window.  Scored
    # over the bases it reached alone, the first ranked equal to the second
    stops_past = check_splicesites(_coverage([1] * 105), EXONS, 0, 105, 't')
    covers_window = check_splicesites(_coverage([1] * 200), EXONS, 0, 200, 't')
    assert (stops_past, covers_window) == (20, 0)


def test_read_ending_just_past_the_splice_site_fails():
    # the alignment ends a base into the second exon, as one of the read's clipped
    # bases can match by chance; the window's other 4 bases there are unmatched
    assert check_splicesites(_coverage([1] * 101), EXONS, 0, 101, 't') is None


def test_read_starting_just_before_the_splice_site_fails():
    assert check_splicesites(_coverage([0] * 99 + [1] * 101), EXONS, 99, 200, 't') is None

def _fit(tname, left_clipping, right_clipping, left_end_dist=5):
    "one alignment of a read to a transcript, as get_best_transcript ranks them"
    return TranscriptFit(splice_divergence=0, align_score=1000, matched=900, covered_juncs=2,
                         clipping=left_clipping + right_clipping, tlen=1500, tname=tname,
                         left_end=ReadEnd(0, 100, left_end_dist, left_clipping),
                         right_end=ReadEnd(1, 100, 5, right_clipping))


def _best_name(fits, **opts):
    "the transcript return_best_transcript_stringent selects, with the reason for none"
    best, reason = return_best_transcript_stringent(fits, [0, 0], 50, Counter(), **opts)
    return (None if best is None else best[0][0]), reason


def test_no_extra_clipping_rejects_alignments_clipped_at_a_transcript_end():
    clipped = [_fit('t1', 0, 30)]
    assert _best_name(clipped) == ('t1', None)
    # the read is counted for no transcript, and the table names the test that dropped it
    assert _best_name(clipped, no_extra_clipping=True) == (None, CLIPPING_BEYOND_GENOMIC)
    both = [_fit('t1', 0, 30), _fit('t2', 0, 0)]
    assert _best_name(both, no_extra_clipping=True) == ('t2', None)


def test_tied_transcripts_chosen_by_name_not_sam_order():
    # two transcripts tied on every ranking criterion, as identical paralogs are: the
    # same one is selected whatever order minimap2 reported them in, so a paralog pair's
    # tied reads all go to one copy rather than being split between them
    a, b = _fit('paralogB', 0, 0), _fit('paralogA', 0, 0)
    assert _best_name([a, b]) == ('paralogA', None)
    assert _best_name([b, a]) == ('paralogA', None)


def test_name_only_breaks_ties():
    # a better end still takes precedence over a name that sorts first
    better = _fit('zzz', 0, 0)
    worse = _fit('aaa', 0, 0, left_end_dist=40)
    assert _best_name([worse, better]) == ('zzz', None)


def test_the_alignment_covering_the_most_junctions_is_selected():
    # an alignment covering every junction of the read takes precedence over one
    # covering fewer, whatever its ends
    fewer = _fit('fewer', 0, 0)._replace(covered_juncs=1)
    assert _best_name([fewer, _fit('more', 0, 0)]) == ('more', None)


def test_the_least_divergence_at_the_splice_sites_is_selected():
    # of two alignments covering as many junctions, the one matching the read at them
    off_by_a_few = _fit('off', 0, 0)._replace(splice_divergence=6)
    assert _best_name([off_by_a_few, _fit('exact', 0, 0)]) == ('exact', None)
