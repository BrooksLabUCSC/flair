"""The input options of flair combine: --manifest names the isoform BEDs a line each,
--prefixes names the transcriptomes by prefix, --isoform_beds by path, and the two
latter take a list (cli_options)."""
import pytest
from flair import FlairInputDataError
from flair.flair_combine import OUTPUT_BINARY_SUFFIXES, OUTPUT_TEXT_SUFFIXES, parse_input
from flair.output_compress import output_paths
from flair.run_checks import check_inputs_not_outputs


def combine_outputs(output):
    return output_paths(output, OUTPUT_TEXT_SUFFIXES, OUTPUT_BINARY_SUFFIXES)


def write_beds(tmp_path, prefixes):
    for prefix in prefixes:
        bed = tmp_path / (prefix + '.isoforms.bed')
        bed.parent.mkdir(parents=True, exist_ok=True)
        bed.write_text('')


def test_prefixes_name_the_isoform_beds(tmp_path):
    write_beds(tmp_path, ('one', 'sub/two'))
    paths = parse_input(None, [f'{tmp_path}/one', f'{tmp_path}/sub/two'], None)
    assert paths == [f'{tmp_path}/one.isoforms.bed', f'{tmp_path}/sub/two.isoforms.bed']


def test_isoform_beds_are_paths():
    assert parse_input(None, None, ['a.bed,b.bed', 'c.bed']) == ['a.bed', 'b.bed', 'c.bed']


def test_manifest_names_one_bed_a_line(tmp_path):
    write_beds(tmp_path, ('one', 'two'))
    manifest = tmp_path / 'manifest.txt'
    manifest.write_text(f'# two samples\n{tmp_path}/one.isoforms.bed\n\n{tmp_path}/two.isoforms.bed\n')
    assert parse_input(str(manifest), None, None) == [f'{tmp_path}/one.isoforms.bed',
                                                      f'{tmp_path}/two.isoforms.bed']


def test_an_empty_manifest_is_an_error(tmp_path):
    manifest = tmp_path / 'manifest.txt'
    manifest.write_text('\n# nothing here\n')
    with pytest.raises(FlairInputDataError, match='no isoform BEDs'):
        parse_input(str(manifest), None, None)


def test_a_bed_named_twice_is_an_error(tmp_path):
    write_beds(tmp_path, ('one',))
    manifest = tmp_path / 'manifest.txt'
    manifest.write_text(f'{tmp_path}/one.isoforms.bed\n{tmp_path}/one.isoforms.bed\n')
    with pytest.raises(FlairInputDataError, match='names the same isoform BED more than once'):
        parse_input(str(manifest), None, None)


def test_a_bed_the_manifest_names_must_exist(tmp_path):
    manifest = tmp_path / 'manifest.txt'
    manifest.write_text('nosuch.isoforms.bed\n')
    with pytest.raises(FlairInputDataError, match='isoform BED nosuch.isoforms.bed does not exist'):
        parse_input(str(manifest), None, None)


def test_a_manifest_line_with_a_tab_is_an_error(tmp_path):
    "a quantify manifest row, with its columns, given to flair combine"
    manifest = tmp_path / 'manifest.txt'
    manifest.write_text('s1\tA\tbatch1\ts1.bam\n')
    with pytest.raises(FlairInputDataError,
                       match='manifest.txt:1: a manifest line is the path of one isoform BED'):
        parse_input(str(manifest), None, None)


def test_an_input_that_the_run_writes_is_an_error(tmp_path):
    "a combined transcriptome combined again in the directory it was written to"
    output = f'{tmp_path}/flair'
    bed = output + '.combined.isoforms.bed'
    with pytest.raises(FlairInputDataError, match='isoform BED file is one this run writes'):
        check_inputs_not_outputs(combine_outputs(output), {'isoform BED': [bed]})


def test_an_input_beside_the_output_is_not_an_error(tmp_path):
    output = f'{tmp_path}/flair'
    check_inputs_not_outputs(combine_outputs(output),
                             {'isoform BED': [f'{tmp_path}/sample.isoforms.bed'],
                              'annotation GTF': None})


def test_the_annotation_that_the_run_writes_is_an_error(tmp_path):
    "-f naming the GTF of an earlier run with the same --output"
    output = f'{tmp_path}/flair'
    with pytest.raises(FlairInputDataError, match='annotation GTF file is one this run writes'):
        check_inputs_not_outputs(combine_outputs(output),
                                 {'annotation GTF': output + '.combined.isoforms.gtf'})
