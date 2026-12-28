"""The DRIMSeq result tables flair diffsplice writes, one per alternative splicing
event type.

Columns, in order:

  feature_id   one side of one event, as the event quant table names it
  gene_id      the event the two sides belong to, the coordinate of the event table
  <sample>     one column per sample of the comparison, in formula order: the
               proportion DRIMSeq fitted for this side in that sample
  lr           the likelihood ratio of the test
  adj_pvalue   the p-value adjusted over every event the run tested

diffSplice_drimSeq.R runs DRIMSeq once per event type and writes the raw result of
each into the run directory: the same columns with df and the unadjusted pvalue, and
an adj_pvalue corrected within that type alone.  The four types are the events of one
run, reported together, so the adjustment applied here is Benjamini-Hochberg over the
tested features of all four, and the significance cut is applied to that.

A feature DRIMSeq could not fit has an NA p-value: it was not tested, so it is in no
family and is not reported.
"""
from collections import namedtuple
from contextlib import contextmanager
from typing import NamedTuple
from flair import FlairInputDataError
from flair.pycbio.sys import fileOps
from flair.pycbio.tsv import TsvReader, TsvWriter

# the fixed columns of a raw result table, before and after the sample proportions
RAW_ID_COLUMNS = ('feature_id', 'gene_id')
RAW_FEATURE_ID_COLUMN, RAW_GENE_ID_COLUMN = range(len(RAW_ID_COLUMNS))
RAW_STAT_COLUMNS = ('lr', 'df', 'pvalue', 'adj_pvalue')

# the fixed columns of the table written here
ID_COLUMNS = RAW_ID_COLUMNS
STAT_COLUMNS = ('lr', 'adj_pvalue')

# a feature is reported when its adjusted p-value is at most this
SIGNIFICANCE_CUT = 0.05

# what R writes where it has no value
NA = 'NA'

# the proportions and the likelihood ratio are rounded to this many places, the
# adjusted p-value given to this many significant digits
PROPORTION_PLACES = 3
LR_PLACES = 2
PVALUE_DIGITS = 3


class DrimseqResult(namedtuple('DrimseqResult', ('feature_id', 'gene_id', 'proportions',
                                                 'lr', 'pvalue'))):
    """One feature of one event: its proportion in each sample of the comparison, in
    formula order, and the test.  pvalue is None where DRIMSeq reported none, which is
    a feature it could not fit."""
    __slots__ = ()


def columns(samples):
    "the columns of the result table of a comparison of these samples"
    return list(ID_COLUMNS) + list(samples) + list(STAT_COLUMNS)


def _float_or_none(value):
    return None if value == NA else float(value)


def _check_raw_columns(raw_result_tsv, found, samples):
    "the raw table must be the one diffSplice_drimSeq.R wrote for these samples"
    expected = len(RAW_ID_COLUMNS) + len(samples) + len(RAW_STAT_COLUMNS)
    ends_match = (tuple(found[:len(RAW_ID_COLUMNS)]) == RAW_ID_COLUMNS
                  and tuple(found[-len(RAW_STAT_COLUMNS):]) == RAW_STAT_COLUMNS)
    if (len(found) != expected) or not ends_match:
        raise FlairInputDataError(
            f"{raw_result_tsv}: a DRIMSeq result must have the columns {', '.join(RAW_ID_COLUMNS)}, "
            f"one per sample of the comparison ({len(samples)}), then {', '.join(RAW_STAT_COLUMNS)}; "
            f"found: {', '.join(found)}.  diffSplice_drimSeq.R writes this file, so this is a bug; "
            "please report it")


def _raw_result(row, nsamples):
    "one row of the raw table, its sample proportions taken by position"
    proportions = [float(row[i]) for i in range(len(RAW_ID_COLUMNS), len(RAW_ID_COLUMNS) + nsamples)]
    return DrimseqResult(row[RAW_FEATURE_ID_COLUMN], row[RAW_GENE_ID_COLUMN], proportions,
                         _float_or_none(row[len(row) - 4]), _float_or_none(row[len(row) - 2]))


def _raw_results(reader, raw_result_tsv, samples):
    "the fitted features of an open raw table, once its columns are checked"
    _check_raw_columns(raw_result_tsv, reader.columns, samples)
    return [_raw_result(row, len(samples)) for row in reader]


def read_raw_results(raw_result_tsv, samples):
    """The features DRIMSeq fitted, from the raw table it wrote.  The sample columns
    are taken by position: they are the samples of the comparison in formula order,
    which is the order dmDSdata was given them."""
    with TsvReader(raw_result_tsv, defaultColType=str) as reader:
        return _raw_results(reader, raw_result_tsv, samples)


def adjust_over_results(results_by_event):
    """Benjamini-Hochberg over the tested features of every event type together, which
    are the events of one run: the adjusted p-value of each tested feature, by event
    type, in the order the results were read.  An untested feature is left out."""
    # imported here rather than at module scope; scipy takes 0.7s to import and a run
    # that tests nothing never reaches this
    from scipy.stats import false_discovery_control
    tested = {event: [result for result in results if result.pvalue is not None]
              for event, results in results_by_event.items()}
    pooled = [result.pvalue for results in tested.values() for result in results]
    if len(pooled) == 0:
        return {event: [] for event in results_by_event}
    adjusted = [float(value) for value in false_discovery_control(pooled)]
    return _split_by_event(tested, adjusted)


class AdjustedResult(NamedTuple):
    "one tested feature's result with the adjusted p-value of the pooled family"
    result: object
    adjusted: float


def _split_by_event(tested, adjusted):
    "the adjusted p-values of the pooled family, paired again with the results they came from"
    by_event, start = {}, 0
    for event, results in tested.items():
        by_event[event] = [AdjustedResult(result, value)
                           for result, value in zip(results, adjusted[start:start + len(results)])]
        start += len(results)
    return by_event


def _significant_digits(value, digits):
    "value to this many significant digits, as R's signif gives it"
    return float(f'%.{digits}g' % value)


def _result_row(result, adj_pvalue):
    return ([result.feature_id, result.gene_id]
            + [round(proportion, PROPORTION_PLACES) for proportion in result.proportions]
            + [round(result.lr, LR_PLACES), _significant_digits(adj_pvalue, PVALUE_DIGITS)])


@contextmanager
def drimseq_result_writer(result_tsv, samples):
    "write a result table atomically; the path appears only once complete"
    fileOps.ensureFileDir(result_tsv)
    with fileOps.AtomicFileCreate(result_tsv) as tmp_tsv:
        with TsvWriter(tmp_tsv, columns=columns(samples), defaultColType=str) as writer:
            yield writer


def write_results(result_tsv, samples, adjusted):
    """One event type's table: the features reaching the significance cut, most
    significant first.  adjusted is the (result, adjusted p-value) pairs of the type,
    as adjust_over_results gives them.  Returns the events reported, each of which has
    a row for each of its two sides."""
    reported = sorted((pair for pair in adjusted if pair.adjusted <= SIGNIFICANCE_CUT),
                      key=lambda pair: pair.adjusted)
    with drimseq_result_writer(result_tsv, samples) as writer:
        for result, adj_pvalue in reported:
            writer.writeRow(_result_row(result, adj_pvalue))
    return len({result.gene_id for result, _ in reported})
