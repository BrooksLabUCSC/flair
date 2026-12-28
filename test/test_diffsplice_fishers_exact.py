"""
diffsplice_fishers_exact: Fisher's exact test of an event's inclusion and exclusion
counts in two samples.
"""
import pytest
from flair import FlairInputDataError
from flair.diffsplice_fishers_exact import diffsplice_fishers_exact
from flair.diffsplice_fishers_tsv import DiffspliceFishersReader

HEADER = ['feature_id', 'coordinate', 's1', 's2', 'isoform_ids']
EVENT = 'chr1:100-200(+)'


def _quant(tmp_path, rows):
    path = tmp_path / 'x.events.quant.tsv'
    with open(path, 'w') as fh:
        fh.write('\t'.join(HEADER) + '\n')
        for row in rows:
            fh.write('\t'.join(str(x) for x in list(row) + ['iso1']) + '\n')
    return str(path)


def _pvals(tmp_path, rows):
    quant = _quant(tmp_path, rows)
    fishers = str(tmp_path / 'x.fishers.tsv')
    diffsplice_fishers_exact(quant, 's1', 's2', fishers)
    with DiffspliceFishersReader(fishers) as reader:
        column = reader.columns[-1]
        return {row.feature_id: float(row[reader.columns.index(column)]) for row in reader}


def test_both_sides_give_a_p_value(tmp_path):
    pvals = _pvals(tmp_path, [['inclusion_' + EVENT, EVENT, 20, 2],
                              ['exclusion_' + EVENT, EVENT, 2, 20]])
    assert sorted(pvals) == ['exclusion_' + EVENT, 'inclusion_' + EVENT]
    assert all(p < 0.001 for p in pvals.values())


def test_an_event_of_one_side_is_an_error(tmp_path):
    # scipy takes a table of any number of rows: one row returned a p-value of 1 silently
    with pytest.raises(FlairInputDataError, match='has 1 row,'):
        _pvals(tmp_path, [['inclusion_' + EVENT, EVENT, 20, 2]])


def test_an_event_of_three_rows_is_an_error(tmp_path):
    with pytest.raises(FlairInputDataError, match='has 3 rows,'):
        _pvals(tmp_path, [['inclusion_' + EVENT, EVENT, 20, 2],
                          ['exclusion_' + EVENT, EVENT, 2, 20],
                          ['inclusion_' + EVENT, EVENT, 5, 5]])


def test_an_event_of_two_rows_of_one_side_is_an_error(tmp_path):
    with pytest.raises(FlairInputDataError, match='has 2 rows,'):
        _pvals(tmp_path, [['inclusion_' + EVENT, EVENT, 20, 2],
                          ['inclusion_' + EVENT, EVENT, 2, 20]])
