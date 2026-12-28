"""
ReadMapIndex: an isoform's reads from a read map, plain, bgzip or gzip, without
reading the rest
"""
import gzip
import subprocess
import pytest
from flair import FlairInputDataError
from flair.read_map_index import ReadMapIndex, is_bgzip

ROWS = 'isoform_id\treads\niso1\tr1,r2\niso2\tr3\niso3\tr4,r5,r6\n'


def _write(path, text=ROWS):
    with open(path, 'w') as fh:
        fh.write(text)
    return str(path)


def _assigned(path, tmp_path, isoforms):
    with ReadMapIndex(path, str(tmp_path)).open_reader() as reader:
        return reader.assigned(isoforms)


@pytest.mark.parametrize('compress', ['plain', 'bgzip', 'gzip'])
def test_only_the_isoforms_asked_for_are_read(tmp_path, compress):
    path = _write(tmp_path / 'x.read.map.tsv')
    if compress == 'bgzip':
        subprocess.run(['bgzip', path], check=True)
        path += '.gz'
        assert is_bgzip(path)
    elif compress == 'gzip':
        with open(path, 'rb') as src, gzip.open(path + '.gz', 'wb') as dst:
            dst.write(src.read())
        path += '.gz'
        assert not is_bgzip(path)
    assert _assigned(path, tmp_path, ['iso3', 'iso1', 'missing']) == {'r4': 'iso3', 'r5': 'iso3', 'r6': 'iso3',
                                                                      'r1': 'iso1', 'r2': 'iso1'}


def test_a_map_without_a_header_is_read_too(tmp_path):
    path = _write(tmp_path / 'x.read.map.tsv', ROWS.split('\n', 1)[1])
    assert _assigned(path, tmp_path, ['iso2']) == {'r3': 'iso2'}


def test_an_isoform_of_two_rows_is_an_error(tmp_path):
    path = _write(tmp_path / 'x.read.map.tsv', 'iso1\tr1\niso1\tr2\n')
    with pytest.raises(FlairInputDataError, match='two rows'):
        ReadMapIndex(path, str(tmp_path))


def test_two_gzip_maps_of_one_basename_are_indexed_apart(tmp_path):
    """a run indexes each sample's map into one temp_dir and their paths can share a
    basename, as <sample>/flair.isoforms.read.map.tsv.gz does"""
    temp_dir = tmp_path / 'temp'
    temp_dir.mkdir()
    paths = []
    for sample, reads in (('a', 'ar1,ar2'), ('b', 'br1')):
        (tmp_path / sample).mkdir()
        path = tmp_path / sample / 'flair.isoforms.read.map.tsv.gz'
        with gzip.open(path, 'wt') as fh:
            fh.write(f'isoform_id\treads\niso1\t{reads}\n')
        assert not is_bgzip(str(path))
        paths.append(str(path))
    indexes = [ReadMapIndex(path, str(temp_dir)) for path in paths]
    assigned = []
    for index in indexes:
        with index.open_reader() as reader:
            assigned.append(reader.assigned(['iso1']))
    assert assigned == [{'ar1': 'iso1', 'ar2': 'iso1'}, {'br1': 'iso1'}]
