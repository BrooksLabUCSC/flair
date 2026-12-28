"""
Tests for the batch_design module: which sample groupings ~ condition + batch can
be fitted for.  Both differential subcommands decide from this whether batch is in
the model, so the designs DESeq2 and DRIMSeq reject are the point of each case.
"""
from flair.batch_design import batch_is_estimable


def test_one_batch_is_not_modelled():
    "nothing to estimate: every sample is in the same batch"
    assert not batch_is_estimable(['A', 'A', 'A', 'B', 'B', 'B'],
                                  ['b1', 'b1', 'b1', 'b1', 'b1', 'b1'])


def test_a_batch_for_each_condition_is_the_condition():
    assert not batch_is_estimable(['A', 'A', 'A', 'B', 'B', 'B'],
                                  ['b1', 'b1', 'b1', 'b2', 'b2', 'b2'])


def test_batches_nested_in_a_condition_are_not_estimable():
    "two batches within each condition, none crossing it: checkFullRank rejects this"
    assert not batch_is_estimable(['A', 'A', 'A', 'B', 'B', 'B'],
                                  ['b1', 'b2', 'b1', 'b3', 'b4', 'b3'])


def test_a_batch_for_each_sample_is_not_estimable():
    assert not batch_is_estimable(['A', 'A', 'A', 'B', 'B', 'B'],
                                  ['b1', 'b2', 'b3', 'b4', 'b5', 'b6'])


def test_batches_crossing_the_conditions_are_estimable():
    assert batch_is_estimable(['A', 'A', 'A', 'B', 'B', 'B'],
                              ['b1', 'b2', 'b1', 'b1', 'b2', 'b2'])


def test_an_unbalanced_crossed_design_is_estimable():
    "a batch need not contain the same number of samples of each condition"
    assert batch_is_estimable(['A', 'A', 'A', 'B', 'B', 'B'],
                              ['b1', 'b1', 'b2', 'b1', 'b2', 'b2'])
