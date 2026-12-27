"""
check_too_close rejects readthrough: fusion pieces on one chromosome and strand, the
downstream piece starting less than min_dist past the upstream piece in transcript
direction.  Genomic bounds are PieceBounds, start < end on either strand, in fusion order.
"""
from flair.convert_synthetic_to_genome_bed import check_too_close, PieceBounds

MIN_DIST = 100000


def test_plus_strand_readthrough():
    bounds = [PieceBounds('chr14', 37564218, 37579204, '+'), PieceBounds('chr14', 37595576, 37596008, '+')]
    assert check_too_close(2, bounds, MIN_DIST)


def test_minus_strand_readthrough():
    "TMEM64--LINC01030 in MCF7: 90,444 bp apart, with pieces long enough that their far ends are over min_dist apart"
    bounds = [PieceBounds('chr8', 90645110, 90645718, '-'), PieceBounds('chr8', 90447230, 90554666, '-')]
    assert check_too_close(2, bounds, MIN_DIST)


def test_far_apart_is_kept():
    assert not check_too_close(2, [PieceBounds('chr1', 1000, 2000, '+'), PieceBounds('chr1', 202000, 203000, '+')], MIN_DIST)
    assert not check_too_close(2, [PieceBounds('chr1', 202000, 203000, '-'), PieceBounds('chr1', 1000, 2000, '-')], MIN_DIST)


def test_backward_junction_is_kept():
    "MYO6--SENP6 in MCF7: the downstream gene's first exon joined back into the upstream gene"
    assert not check_too_close(2, [PieceBounds('chr6', 75749188, 75749423, '+'), PieceBounds('chr6', 75678582, 75715904, '+')], MIN_DIST)
    assert not check_too_close(2, [PieceBounds('chr8', 90447230, 90554666, '-'), PieceBounds('chr8', 90645110, 90645718, '-')], MIN_DIST)


def test_different_strand_or_chromosome_is_kept():
    assert not check_too_close(2, [PieceBounds('chr1', 1000, 2000, '+'), PieceBounds('chr1', 5000, 6000, '-')], MIN_DIST)
    assert not check_too_close(2, [PieceBounds('chr1', 1000, 2000, '+'), PieceBounds('chr2', 5000, 6000, '+')], MIN_DIST)


def test_every_pair_of_a_three_gene_fusion_is_compared():
    # the readthrough is between the first and last loci, the middle one being on
    # another chromosome: consecutive pairs alone did not compare them
    bounds = [PieceBounds('chr14', 37564218, 37579204, '+'), PieceBounds('chr3', 1000, 2000, '+'),
              PieceBounds('chr14', 37595576, 37596008, '+')]
    assert check_too_close(3, bounds, MIN_DIST)
    far = [PieceBounds('chr14', 37564218, 37579204, '+'), PieceBounds('chr3', 1000, 2000, '+'),
           PieceBounds('chr14', 38595576, 38596008, '+')]
    assert not check_too_close(3, far, MIN_DIST)
