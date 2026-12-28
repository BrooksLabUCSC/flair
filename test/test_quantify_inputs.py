import pytest
import pysam
from flair import FlairInputDataError
from flair.flair_bed import FlairBed
from flair.pycbio.hgdata.bed import BedBlock
from flair.counts_matrix_tsv import CountsRow
from flair.flair_quantify import (load_manifest, load_isoform_data, check_bam_chromosomes,
                                  write_cpm_matrix)
from flair.flair_spliceevents import load_manifest as spliceevents_manifest
from flair.manifest_tsv import ManifestReader, ManifestSample, read_manifest
from flair.sample_info_tsv import SampleInfo

_HEADER = pysam.AlignmentHeader.from_dict({'SQ': [{'SN': 'chr1', 'LN': 2000}]})


def _bam(path, index=True):
    with pysam.AlignmentFile(str(path), 'wb', header=_HEADER):
        pass
    if index:
        pysam.index(str(path))
    return str(path)


def _manifest(tmp_path, *lines):
    path = tmp_path / 'manifest.tsv'
    path.write_text(''.join(line + '\n' for line in lines))
    return str(path)


SAMPLE_AND_BAM_HEADER = 'sample_id\tbam'
WITH_CONDITIONS_HEADER = 'sample_id\tcondition\tbatch\tbam'


def test_manifest_skips_comments_and_blank_lines_after_the_header(tmp_path):
    bam = _bam(tmp_path / 's1.bam')
    manifest = _manifest(tmp_path, SAMPLE_AND_BAM_HEADER, '', f's1\t{bam}', '   ', f'# s2\t{bam}')
    assert read_manifest(manifest) == [ManifestSample('s1', None, None, bam)]


def test_the_header_may_begin_with_a_hash(tmp_path):
    "as the header of the other tables of a run may"
    bam = _bam(tmp_path / 's1.bam')
    assert read_manifest(_manifest(tmp_path, '#' + SAMPLE_AND_BAM_HEADER, f's1\t{bam}')) == [
        ManifestSample('s1', None, None, bam)]


def test_a_manifest_names_its_columns(tmp_path):
    bam = _bam(tmp_path / 's1.bam')
    with pytest.raises(FlairInputDataError, match=r"manifest.tsv: a manifest's first line names its columns"):
        read_manifest(_manifest(tmp_path, f's1\t{bam}'))
    with pytest.raises(FlairInputDataError, match=r"this one names: s1, .*s1.bam"):
        read_manifest(_manifest(tmp_path, f's1\t{bam}'))
    with pytest.raises(FlairInputDataError, match='this one names: sample, bam'):
        read_manifest(_manifest(tmp_path, 'sample\tbam', f's1\t{bam}'))


def test_a_manifest_row_has_the_columns_of_its_header(tmp_path):
    bam = _bam(tmp_path / 's1.bam')
    with pytest.raises(FlairInputDataError, match=r'manifest.tsv:2: a manifest row has a field for each column'):
        read_manifest(_manifest(tmp_path, SAMPLE_AND_BAM_HEADER, f's1\t{bam}\textra'))
    with pytest.raises(FlairInputDataError, match='separated by tabs rather than spaces'):
        read_manifest(_manifest(tmp_path, SAMPLE_AND_BAM_HEADER, f's1 {bam}'))


def test_manifest_fields_are_given_and_the_bam_is_there(tmp_path):
    bam = _bam(tmp_path / 's1.bam')
    with pytest.raises(FlairInputDataError, match='manifest.tsv: sample : its sample_id column is empty'):
        read_manifest(_manifest(tmp_path, SAMPLE_AND_BAM_HEADER, f'\t{bam}'))
    with pytest.raises(FlairInputDataError, match='its condition column is empty'):
        read_manifest(_manifest(tmp_path, WITH_CONDITIONS_HEADER, f's1\t\tb0\t{bam}'))
    with pytest.raises(FlairInputDataError, match=r'sample s2: bam file .*s2.bam does not exist'):
        read_manifest(_manifest(tmp_path, SAMPLE_AND_BAM_HEADER, f's1\t{bam}', f's2\t{tmp_path}/s2.bam'))


def test_an_empty_manifest_is_an_error(tmp_path):
    path = tmp_path / 'manifest.tsv'
    path.write_text('')
    with pytest.raises(FlairInputDataError, match='manifest is empty; its first line names its columns'):
        read_manifest(str(path))


def test_manifest_samples_named_once_and_some(tmp_path):
    bam = _bam(tmp_path / 's1.bam')
    with pytest.raises(FlairInputDataError, match='manifest.tsv: samples named more than once: s1'):
        read_manifest(_manifest(tmp_path, SAMPLE_AND_BAM_HEADER, f's1\t{bam}', f's1\t{bam}'))
    with pytest.raises(FlairInputDataError, match='no samples'):
        read_manifest(_manifest(tmp_path, SAMPLE_AND_BAM_HEADER, '# nothing'))


def test_a_sample_id_is_usable_in_the_files_named_for_it(tmp_path):
    "the manifest is where check_sample_name is reached for a sample of a run"
    bam = _bam(tmp_path / 's1.bam')
    for name, what in (('a,b', 'a comma'), ('a/b', 'a slash')):
        with pytest.raises(FlairInputDataError,
                           match=f"manifest.tsv: sample '{name}' contains {what}"):
            read_manifest(_manifest(tmp_path, SAMPLE_AND_BAM_HEADER, f'{name}\t{bam}'))


def test_the_manifest_is_closed_once_it_is_read(tmp_path):
    "a run reads a manifest a sample at a time, so its handle is not left open"
    bam = _bam(tmp_path / 's1.bam')
    reader = ManifestReader(_manifest(tmp_path, SAMPLE_AND_BAM_HEADER, f's1\t{bam}'))
    manifest_fh = reader._manifest_fh
    with reader:
        assert list(reader) == [ManifestSample('s1', None, None, bam)]
    assert manifest_fh.closed


def test_quantify_manifest_needs_indexed_bams(tmp_path):
    bam, unindexed = _bam(tmp_path / 's1.bam'), _bam(tmp_path / 's2.bam', index=False)
    assert load_manifest(_manifest(tmp_path, WITH_CONDITIONS_HEADER, f's1\tA\tb0\t{bam}')) == [('s1', 'A', 'b0', bam)]
    with pytest.raises(FlairInputDataError, match="sample s2's BAM .*s2.bam has no index"):
        load_manifest(_manifest(tmp_path, WITH_CONDITIONS_HEADER, f's1\tA\tb0\t{bam}', f's2\tB\tb0\t{unindexed}'))
    with pytest.raises(FlairInputDataError, match='manifest.tsv: flair quantify takes a manifest of'):
        load_manifest(_manifest(tmp_path, SAMPLE_AND_BAM_HEADER, f's1\t{bam}'))


def test_spliceevents_manifest(tmp_path):
    bam = _bam(tmp_path / 's1.bam')
    assert spliceevents_manifest(_manifest(tmp_path, SAMPLE_AND_BAM_HEADER, f's1\t{bam}')) == ([('s1', bam)], None)


def test_spliceevents_manifest_with_conditions(tmp_path):
    "the four column form, which is a flair quantify manifest"
    bam = _bam(tmp_path / 's1.bam')
    samples, sample_infos = spliceevents_manifest(_manifest(tmp_path, WITH_CONDITIONS_HEADER, f's1\tctl\tb0\t{bam}'))
    assert samples == [('s1', bam)]
    assert sample_infos == [SampleInfo('s1', 'ctl', 'b0')]


def test_manifest_samples_of_either_form_name_their_fields(tmp_path):
    "the two column form assigns no condition or batch, the four column form does"
    bam = _bam(tmp_path / 's1.bam')
    two = read_manifest(_manifest(tmp_path, SAMPLE_AND_BAM_HEADER, f's1\t{bam}'))[0]
    assert (two.sample_id, two.bam) == ('s1', bam)
    assert two.condition is None and two.batch is None and not two.has_conditions
    four = read_manifest(_manifest(tmp_path, WITH_CONDITIONS_HEADER, f's1\tctl\tb0\t{bam}'))[0]
    assert four.has_conditions and four.bam == bam
    assert four.sample_info() == SampleInfo('s1', 'ctl', 'b0')


def _iso(name, gene_id, chrom='chr1', strand='+', exons=((100, 200), (300, 400))):
    return FlairBed(chrom, exons[0][0], exons[-1][1], name, strand=strand, blocks=[BedBlock(s, e) for s, e in exons],
                    gene_id=gene_id)


def _bed(tmp_path, *beds):
    path = tmp_path / 'isoforms.bed'
    with open(path, 'w') as fh:
        for bed in beds:
            bed.write(fh)
    return str(path)


def test_isoform_bed_errors(tmp_path):
    with pytest.raises(FlairInputDataError, match="isoform 'T1' has no gene id"):
        load_isoform_data(_bed(tmp_path, _iso('T1', None)))
    with pytest.raises(FlairInputDataError, match="gene id 'G1' has isoforms on chr1 \\+ and on chr2 \\+"):
        load_isoform_data(_bed(tmp_path, _iso('T1', 'G1'), _iso('T2', 'G1', chrom='chr2')))
    with pytest.raises(FlairInputDataError, match='chr1 \\+ and on chr1 -.*current flair combine'):
        load_isoform_data(_bed(tmp_path, _iso('T1', 'G1'), _iso('T2', 'G1', strand='-')))
    with pytest.raises(FlairInputDataError, match="isoform name 'T1' is used more than once"):
        load_isoform_data(_bed(tmp_path, _iso('T1', 'G1'), _iso('T1', 'G2')))
    # counts and read maps are keyed by the name alone, so two chromosomes do not
    # make two isoforms of one name distinct
    with pytest.raises(FlairInputDataError, match="isoform name 'T1' is used more than once"):
        load_isoform_data(_bed(tmp_path, _iso('T1', 'G1'), _iso('T1', 'G2', chrom='chr2')))
    with pytest.raises(FlairInputDataError, match='no isoforms'):
        load_isoform_data(_bed(tmp_path))


def test_plain_bed12_is_not_a_flair_isoform_bed(tmp_path):
    path = tmp_path / 'plain.bed'
    path.write_text('chr1\t100\t400\tT1\t0\t+\t100\t100\t0\t2\t100,100,\t0,200,\n')
    with pytest.raises(FlairInputDataError, match='is not a FLAIR isoform BED, of the 25 columns'):
        load_isoform_data(str(path))


def test_bam_with_none_of_the_isoforms_chromosomes_is_an_error(tmp_path):
    bam = _bam(tmp_path / 's1.bam')
    gene_data, fusions = load_isoform_data(_bed(tmp_path, _iso('T1', 'G1')))
    check_bam_chromosomes([('s1', 'A', 'b0', bam)], gene_data, fusions, 'isoforms.bed')
    gene_data, fusions = load_isoform_data(_bed(tmp_path, _iso('T1', 'G1', chrom='1')))
    with pytest.raises(FlairInputDataError, match="s1's BAM .* has none of the chromosomes of isoforms.bed, such as 1; "
                                                  'its chromosomes are named as chr1'):
        check_bam_chromosomes([('s1', 'A', 'b0', bam)], gene_data, fusions, 'isoforms.bed')


def test_cpm_is_the_count_over_the_sample_total(tmp_path):
    rows = [CountsRow('G1', 'T1', [1, 3]), CountsRow('G1', 'T2', [3, 1])]
    write_cpm_matrix(str(tmp_path / 'cpm.tsv'), ['s1', 's2'], rows, [4, 4])
    # the same four reads in each sample, so each row is its count over four
    assert (tmp_path / 'cpm.tsv').read_text().splitlines() == ['gene_id\tisoform_id\ts1\ts2',
                                                               'G1\tT1\t250000.0\t750000.0',
                                                               'G1\tT2\t750000.0\t250000.0']


def test_cpm_of_a_sample_with_no_counts(tmp_path):
    rows = [CountsRow('G1', 'T1', [3, 0]), CountsRow('G1', 'T2', [1, 0])]
    write_cpm_matrix(str(tmp_path / 'cpm.tsv'), ['s1', 's2'], rows, [4, 0])
    assert (tmp_path / 'cpm.tsv').read_text().splitlines() == ['gene_id\tisoform_id\ts1\ts2', 'G1\tT1\t750000.0\t0',
                                                               'G1\tT2\t250000.0\t0']
