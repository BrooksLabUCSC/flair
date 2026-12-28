"""
The programs in bin/, which test/Makefile puts on PATH: one symlink for each entry
point of pyproject.toml, each resolving to an executable module.
"""
import os
import tomllib

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BIN = os.path.join(ROOT, 'bin')


def _entry_points():
    with open(os.path.join(ROOT, 'pyproject.toml'), 'rb') as fh:
        return tomllib.load(fh)['project']['scripts']


def test_bin_has_a_program_for_each_entry_point():
    assert sorted(os.listdir(BIN)) == sorted(_entry_points())


def test_every_program_resolves_to_an_executable():
    # bin/identify_gene_isoform and bin/junctions_from_sam were not removed with
    # their modules, so each installed a link to a program that does not exist
    missing = [name for name in os.listdir(BIN) if not os.path.exists(os.path.join(BIN, name))]
    assert missing == []
    not_executable = [name for name in os.listdir(BIN) if not os.access(os.path.join(BIN, name), os.X_OK)]
    assert not_executable == []


def test_every_program_is_the_module_of_its_entry_point():
    for name, entry in _entry_points().items():
        module = entry.partition(':')[0].partition('.')[2]
        assert os.path.realpath(os.path.join(BIN, name)) == os.path.join(ROOT, 'src', 'flair', module + '.py')
