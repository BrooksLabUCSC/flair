import pysam
from flair.count_sam_transcripts import (TranscriptCoverage, check_splicesites, process_cigar,
                                         return_best_transcript_stringent)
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

def _passing(tname, left_clipping, right_clipping):
    # an entry of get_best_transcript's passing transcripts: ranking keys, then the name
    # and each end's (intron index, distance to it, distance to the transcript end, clipping)
    return [0, -1000, -900, -2, left_clipping + right_clipping, 1500, tname,
            (0, 100, 5, left_clipping), (1, 100, 5, right_clipping)]


def _best_name(passing, **opts):
    "the transcript return_best_transcript_stringent selects, with the reason for none"
    best, reason = return_best_transcript_stringent(passing, [0, 0], 50, 'r', **opts)
    return (None if best is None else best[0][0]), reason


def test_no_extra_clipping_rejects_alignments_clipped_at_a_transcript_end():
    clipped = [_passing('t1', 0, 30)]
    assert _best_name(clipped) == ('t1', None)
    # the read is counted for no transcript, and the table names the test that dropped it
    assert _best_name(clipped, no_extra_clipping=True) == (None, CLIPPING_BEYOND_GENOMIC)
    both = [_passing('t1', 0, 30), _passing('t2', 0, 0)]
    assert _best_name(both, no_extra_clipping=True) == ('t2', None)


def test_tied_transcripts_chosen_by_name_not_sam_order():
    # two transcripts tied on every ranking criterion, as identical paralogs are: the
    # same one is selected whatever order minimap2 reported them in, so a paralog pair's
    # tied reads all go to one copy rather than being split between them
    a, b = _passing('paralogB', 0, 0), _passing('paralogA', 0, 0)
    assert _best_name([a, b]) == ('paralogA', None)
    assert _best_name([b, a]) == ('paralogA', None)


def test_name_only_breaks_ties():
    # a better end still takes precedence over a name that sorts first
    better = _passing('zzz', 0, 0)
    worse = [0, -1000, -900, -2, 0, 1500, 'aaa', (0, 100, 40, 0), (1, 100, 5, 0)]
    assert _best_name([worse, better]) == ('zzz', None)
