"""The region coverage of the variant caller, which coverage a variant is measured
against, and the positions the splice-junction and read-end filters compare."""
import pysam
from flair.identify_vars import (RegionCoverage, add_covered_pos, check_dist_from_ends,
                                 check_dist_from_sj, get_cov_for_var_pos, get_snvs_from_bam)

# the region is 1-based 100 to 200, as get_indels_from_bam builds it from the region
R_START, R_END = 100, 200


def _coverage(blocks):
    "a RegionCoverage of (1-based start, length, is_del) blocks"
    coverage = RegionCoverage(R_START, R_END)
    for start, length, is_del in blocks:
        coverage.add_block(start, length, is_del)
    return coverage


def test_a_position_no_read_covers_has_no_coverage():
    coverage = _coverage([(120, 10, False)])
    assert coverage.at(119) == [0, 0] and not coverage.covers(119)
    assert coverage.at(120) == [1, 1] and coverage.covers(120)
    assert coverage.at(129) == [1, 1]
    assert coverage.at(130) == [0, 0]


def test_a_deleted_base_counts_towards_the_covering_reads_only():
    coverage = _coverage([(120, 5, False), (120, 5, True), (120, 5, True)])
    assert coverage.at(122) == [1, 3]


def test_a_block_is_counted_only_where_it_is_inside_the_region():
    coverage = _coverage([(90, 20, False), (195, 20, False)])
    assert coverage.at(99) == [0, 0] and coverage.at(R_START) == [1, 1]
    assert coverage.at(R_END) == [1, 1]
    # a block wholly outside the region adds nothing and does not raise
    coverage.add_block(300, 10, False)
    assert coverage.at(R_END) == [1, 1]


def test_an_snv_is_measured_against_its_own_base():
    """one coverage was selected over the variant's position and the next and used for
    SNVs and indels both, so an SNV's VAF could be computed against the next base"""
    coverage = _coverage([(120, 1, False)] * 4 + [(121, 1, False)] * 40)
    snv_cov, indel_cov = get_cov_for_var_pos(120, coverage)
    assert snv_cov == [4, 4]
    # the indel anchored at 120 still takes the larger of the two, since at an exon
    # edge one of its bases is in the intron and has none
    assert indel_cov == [40, 40]


def test_an_indel_at_an_exon_edge_takes_the_base_that_is_covered():
    coverage = _coverage([(120, 1, False)] * 8)
    assert get_cov_for_var_pos(120, coverage)[1] == [8, 8]   # pos + 1 is in the intron
    assert get_cov_for_var_pos(119, coverage)[1] == [8, 8]   # pos is in the intron
    assert get_cov_for_var_pos(300, coverage)[1] == [0, 0]   # neither is covered


# an alignment of 100M100N100M from 1-based 101: exons 101-200 and 301-400, and the
# intron 201 to 300, which add_covered_pos reports as (201, 301)
CIGAR = [(0, 100), (3, 100), (0, 100)]
ALIGN_START = 100   # 0-based, as pysam gives it
INTRONS = [(201, 301)]


def test_the_introns_are_the_first_intronic_base_and_the_first_exonic_base_after():
    coverage = RegionCoverage(1, 500)
    introns, query_length = add_covered_pos(CIGAR, ALIGN_START, coverage)
    assert introns == INTRONS and query_length == 200
    assert coverage.covers(200) and not coverage.covers(201)
    assert not coverage.covers(300) and coverage.covers(301)


def test_the_splice_junction_filter_counts_from_the_junction():
    # the last exonic base, 200, is one base from the junction
    assert not check_dist_from_sj(1, 200, 200, INTRONS)
    assert check_dist_from_sj(1, 199, 199, INTRONS)
    assert not check_dist_from_sj(2, 199, 199, INTRONS)
    # and on the other side, the first exonic base after the intron is 301, which the
    # check measures from
    assert not check_dist_from_sj(1, 301, 301, INTRONS)
    assert not check_dist_from_sj(1, 302, 302, INTRONS)
    assert check_dist_from_sj(1, 303, 303, INTRONS)


def test_the_read_end_filter_counts_from_the_first_and_last_aligned_base():
    # the alignment's first aligned base is 101 and its last is 400
    assert check_dist_from_ends(10, 111, 111, 101, 400)
    assert not check_dist_from_ends(10, 110, 110, 101, 400)
    assert check_dist_from_ends(10, 390, 390, 101, 400)
    assert not check_dist_from_ends(10, 391, 391, 101, 400)


def _snv_read(pos, base):
    "an alignment of CIGAR with a mismatch at the 1-based position pos"
    header = pysam.AlignmentHeader.from_dict({'SQ': [{'SN': 'chr1', 'LN': 500}]})
    read = pysam.AlignedSegment(header)
    read.query_name, read.reference_id, read.reference_start = 'r', 0, ALIGN_START
    read.cigartuples, read.mapping_quality = CIGAR, 60
    seq = list('A' * 200)
    seq[pos - 101 if pos <= 200 else pos - 201 + 100] = base
    read.query_sequence = ''.join(seq)
    return read


def _aligned_pairs(pos):
    """the (query, 0-based reference, reference base) of the alignment, as pysam gives
    them with_seq and matches_only, with the base lowercase at the mismatch"""
    refs = list(range(100, 200)) + list(range(300, 400))
    return [(q, r, 'a' if r + 1 == pos else 'A') for q, r in enumerate(refs)]


def _snvs(pos):
    "the pos_to_var of an SNV at the 1-based position pos"
    read = _snv_read(pos, 'T')
    genome = type('G', (), {'fetch': staticmethod(lambda c, s, e: 'A' * (e - s))})()
    pos_to_var = {}
    get_snvs_from_bam(_aligned_pairs(pos), read.query_sequence, 'chr1', ALIGN_START, 400,
                      1, 500, genome, 200, INTRONS, pos_to_var, 10, 5)
    return pos_to_var


def test_an_snv_near_a_splice_junction_is_flagged_on_the_same_base_as_an_indel():
    """the SNV's position went into check_dist_from_sj 0-based against 1-based
    introns, which moved min_sj_dist one base on each side"""
    # min_sj_dist is 5: 196 to 200 are too close to the junction at 201, 195 is not
    assert _snvs(196)[196][('SNV', 'A', 'T')][1] == 1
    assert _snvs(195)[195][('SNV', 'A', 'T')][1] == 0
