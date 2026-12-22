"""
Tests for flair_diffExp: the side t-test on counts normalized by gene, which is
filtered on the read counts and run on the normalized ones.
"""
import logging
from flair.counts_matrix_tsv import CountsRow, QUANTIFY_COUNTS
from flair.flair_diffExp import (MIN_MEDIAN_COUNT_DIFF, do_mtc_ttest, get_gene_to_counts,
                                 median_count_difference, norm_row_by_gene, row_ttest)

REF_COLS = [0, 1, 2]
TEST_COLS = [3, 4, 5]

def counts_row(counts, gene_id='G1', isoform_id='I1'):
    return CountsRow(gene_id, isoform_id, [str(count) for count in counts])

def test_median_difference_is_of_the_read_counts():
    "one read per sample is one read, whatever its gene's depth in that sample"
    row = counts_row([0, 0, 0, 1, 1, 1])
    assert median_count_difference(row, REF_COLS, TEST_COLS) == 1

def test_normalizing_by_gene_inflates_a_single_read():
    """the rescaling of a gene whose depth differs between the conditions, which the
    median difference was taken from before: one read became hundreds"""
    gene_totals = [10000, 10000, 10000, 10, 10, 10]
    normalized = norm_row_by_gene(counts_row([0, 0, 0, 1, 1, 1]), gene_totals)
    assert median_count_difference(normalized, REF_COLS, TEST_COLS) > MIN_MEDIAN_COUNT_DIFF
    assert median_count_difference(counts_row([0, 0, 0, 1, 1, 1]),
                                   REF_COLS, TEST_COLS) <= MIN_MEDIAN_COUNT_DIFF

def test_constant_replicates_are_not_tested():
    """scipy gives two constant groups that differ a p-value of exactly 0, which would
    be reported as the strongest result of the run"""
    from scipy.stats import ttest_ind
    row = counts_row([0, 0, 0, 4, 4, 4])
    assert row_ttest(ttest_ind, row, [100] * 6, REF_COLS, TEST_COLS) is None

def test_a_group_that_varies_is_tested():
    from scipy.stats import ttest_ind
    row = counts_row([0, 0, 0, 4, 4, 5])
    deltausage, pvalue = row_ttest(ttest_ind, row, [100] * 6, REF_COLS, TEST_COLS)
    assert (0.0 < pvalue < 1.0) and (deltausage > 0)

def test_nothing_to_test_warns_rather_than_stopping(caplog):
    """DESeq2 and DRIMSeq filter for themselves and have their own results, which
    stopping here discarded"""
    rows = [counts_row([1, 1, 1, 2, 2, 2])]
    norm_rows = [norm_row_by_gene(rows[0], [10] * 6)]
    with caplog.at_level(logging.WARNING):
        allids, alldeltas, corrpval = do_mtc_ttest(rows, norm_rows, get_gene_to_counts(norm_rows),
                                                   REF_COLS, TEST_COLS, frozenset(), QUANTIFY_COUNTS)
    assert (allids, alldeltas, corrpval) == ([], [], [])
    assert 'nothing to test' in caplog.text
