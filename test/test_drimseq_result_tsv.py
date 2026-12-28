"""
Tests for drimseq_result_tsv: reading the raw DRIMSeq result of one event type, and
adjusting the p-values of the four types as one family.
"""
import pytest
from flair import FlairInputDataError
from flair.drimseq_result_tsv import (AdjustedResult, DrimseqResult, adjust_over_results,
                                      read_raw_results, write_results)

SAMPLES = ['A1', 'A2', 'B1', 'B2']
RAW_COLUMNS = ['feature_id', 'gene_id'] + SAMPLES + ['lr', 'df', 'pvalue', 'adj_pvalue']

def write_raw(path, rows):
    with open(path, 'w') as fh:
        fh.write('\t'.join(RAW_COLUMNS) + '\n')
        for row in rows:
            fh.write('\t'.join(str(value) for value in row) + '\n')
    return str(path)

def raw_row(feature, event, pvalue, lr=10.0):
    return [feature, event, 0.9, 0.9, 0.1, 0.1, lr, 1, pvalue, pvalue]

def result(event, pvalue, feature='inclusion_e'):
    return DrimseqResult(feature, event, [0.9, 0.9, 0.1, 0.1], 10.0, pvalue)

def test_raw_results_are_read_by_position(tmp_path):
    "the proportion columns are the samples of the comparison, whatever DRIMSeq headed them"
    path = write_raw(tmp_path / 'es_raw.tsv', [raw_row('inclusion_e1', 'e1', 1e-8)])
    results = read_raw_results(path, SAMPLES)
    assert [(r.feature_id, r.gene_id, r.proportions, r.lr, r.pvalue) for r in results] \
        == [('inclusion_e1', 'e1', [0.9, 0.9, 0.1, 0.1], 10.0, 1e-8)]

def test_a_feature_with_no_pvalue_is_not_tested(tmp_path):
    path = write_raw(tmp_path / 'es_raw.tsv', [raw_row('inclusion_e1', 'e1', 'NA')])
    results = read_raw_results(path, SAMPLES)
    assert results[0].pvalue is None
    assert adjust_over_results({'es': results}) == {'es': []}

def test_a_table_of_other_columns_is_rejected(tmp_path):
    path = str(tmp_path / 'wrong.tsv')
    with open(path, 'w') as fh:
        fh.write('feature_id\tgene_id\tlr\tdf\tpvalue\tadj_pvalue\n')
    with pytest.raises(FlairInputDataError, match='a DRIMSeq result must have the columns'):
        read_raw_results(path, SAMPLES)

def test_the_four_event_types_are_one_family():
    """the same two p-values adjusted over four features rather than over the two of
    their own type"""
    results = {'es': [result('e1', 0.01), result('e2', 0.02)],
               'alt5': [], 'alt3': [result('a1', 0.03), result('a2', 0.04)], 'ir': []}
    adjusted = adjust_over_results(results)
    assert [round(adj, 4) for _, adj in adjusted['es']] == [0.04, 0.04]
    assert [round(adj, 4) for _, adj in adjusted['alt3']] == [0.04, 0.04]

def test_an_event_type_that_tested_nothing_is_still_a_key():
    adjusted = adjust_over_results({'es': [], 'alt5': [], 'alt3': [], 'ir': []})
    assert adjusted == {'es': [], 'alt5': [], 'alt3': [], 'ir': []}

def test_only_the_significant_are_written(tmp_path):
    path = str(tmp_path / 'drimseq_es_A_v_B.tsv')
    adjusted = [AdjustedResult(result('e1', 0.001), 0.002), AdjustedResult(result('e2', 0.5), 0.5)]
    reported = write_results(path, SAMPLES, adjusted)
    with open(path) as fh:
        lines = fh.read().splitlines()
    assert reported == 1
    assert lines[0].split('\t') == ['feature_id', 'gene_id'] + SAMPLES + ['lr', 'adj_pvalue']
    assert [line.split('\t')[1] for line in lines[1:]] == ['e1']
    assert lines[1].split('\t')[-2:] == ['10.0', '0.002']
