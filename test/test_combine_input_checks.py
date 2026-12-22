"""
What flair combine rejects in its inputs: a sample's isoform named twice, which is
only ever the pieces of one fusion, and a sample given in more than one BED.
"""
import pytest
from flair import FlairInputDataError
from flair.flair_bed import FlairBed
from flair.flair_combine import load_isos_by_id, load_isoforms_by_junc_chain, parse_input


def _bed(name, sample, chrom='chr1', start=1000, end=2300, pos_in_fusion=None):
    bed = FlairBed(chrom, start, end, name, strand='+', gene_id='FLG00000001', samples=(sample,),
                   read_support=10, frac_support=0.5, pos_in_fusion=pos_in_fusion,
                   transcript_class='fusion' if pos_in_fusion is not None else 'basic')
    bed.addBlock(start, start + 200)
    bed.addBlock(end - 300, end)
    return bed


def _write(tmp_path, name, *beds):
    path = tmp_path / name
    with open(path, 'w') as fh:
        for bed in beds:
            bed.write(fh)
    return str(path)


def test_one_isoform_of_a_sample_is_read(tmp_path):
    path = _write(tmp_path, 's1.bed', _bed('FLT00000001', 's1'))
    isotoinfo, samples = load_isos_by_id(path)
    assert sorted(isotoinfo) == ['FLT00000001']
    assert samples == {'s1'}


def test_an_isoform_named_twice_is_an_error(tmp_path):
    # as a concatenation of two samples' BEDs is, since each numbers from FLT00000001
    path = _write(tmp_path, 'both.bed', _bed('FLT00000001', 's1'),
                  _bed('FLT00000001', 's1', start=5000, end=6300))
    with pytest.raises(FlairInputDataError, match='has 2 rows'):
        load_isos_by_id(path)


def test_an_isoform_named_twice_on_different_chromosomes_is_an_error(tmp_path):
    path = _write(tmp_path, 'both.bed', _bed('FLT00000001', 's1'),
                  _bed('FLT00000001', 's1', chrom='chr2'))
    with pytest.raises(FlairInputDataError, match='has 2 rows'):
        load_isos_by_id(path)


def test_a_fusions_pieces_share_its_name(tmp_path):
    path = _write(tmp_path, 'f.bed', _bed('FLT00000001', 's1', pos_in_fusion=0),
                  _bed('FLT00000001', 's1', chrom='chr2', pos_in_fusion=1))
    isotoinfo, _ = load_isos_by_id(path)
    assert [bed.chrom for _, bed in isotoinfo['FLT00000001']] == ['chr1', 'chr2']


def test_two_fusion_pieces_at_one_position_are_an_error(tmp_path):
    path = _write(tmp_path, 'f.bed', _bed('FLT00000001', 's1', pos_in_fusion=0),
                  _bed('FLT00000001', 's1', chrom='chr2', pos_in_fusion=0))
    with pytest.raises(FlairInputDataError, match='two pieces at position 0'):
        load_isos_by_id(path)


def test_a_sample_in_two_beds_is_an_error(tmp_path):
    first = _write(tmp_path, 's1.bed', _bed('FLT00000001', 's1'))
    again = _write(tmp_path, 's1-again.bed', _bed('FLT00000001', 's1'))
    with pytest.raises(FlairInputDataError, match='sample s1, .* is also in'):
        load_isoforms_by_junc_chain([first, again])


def test_two_samples_are_combined(tmp_path):
    first = _write(tmp_path, 's1.bed', _bed('FLT00000001', 's1'))
    second = _write(tmp_path, 's2.bed', _bed('FLT00000001', 's2'))
    chains, samples = load_isoforms_by_junc_chain([first, second])
    assert samples == ['s1', 's2']
    assert [len(isos) for isos in chains.values()] == [2]


def test_the_same_bed_given_twice_is_an_error():
    with pytest.raises(FlairInputDataError, match='same isoform BED more than once'):
        parse_input(None, None, ['a.bed,b.bed', 'a.bed'])
