"""
Tests for partition_runner module.
"""
import os
import pytest
from flair import FlairError, SeqRange
from flair.gtf_io import gtf_data_parser, GtfAttrsSet
from flair.junction_correct import JunctionCorrector, junction_corrector_factory
from flair.partition_runner import Partition, PartitionRunner, combine_temp_files_by_suffix

GTF_FILE = "input/basic.annotation.gtf"       # relative to test/ directory (run via make lib-tests)
INTRONS_BED = "input/basic.shortread_junctions.bed"

# Regions matching chroms in the test GTF
CHR12_REGION = SeqRange("chr12", 0, 30000000)
CHR17_REGION = SeqRange("chr17", 0, 30000000)
CHR20_REGION = SeqRange("chr20", 0, 70000000)

# KRAS transcripts expected in chr12 region
KRAS_TRANS_IDS = sorted(["ENST00000256078.9", "ENST00000311936.8",
                         "ENST00000556131.1", "ENST00000557334.5"])


@pytest.fixture(scope="session")
def gtf_data():
    return gtf_data_parser(GTF_FILE, attrs=GtfAttrsSet.FLAIR)


@pytest.fixture(scope="session")
def junction_corrector():
    junction_corrector = junction_corrector_factory(15, 1, intron_beds=INTRONS_BED)
    return junction_corrector


@pytest.fixture()
def runner(tmp_path, gtf_data, junction_corrector):
    regions = [CHR12_REGION, CHR17_REGION, CHR20_REGION]
    return PartitionRunner(regions, str(tmp_path), gtf_data=gtf_data, junction_corrector=junction_corrector)


def test_partition_dirs_created(runner):
    for part in runner:
        assert os.path.isdir(part.temp_dir)


def test_partition_no_annotation_files_written(runner):
    # annotation data is subset in the process running the partition, not pickled
    for part in runner:
        assert os.listdir(part.temp_dir) == []


def _write_region_chroms(*, partition, gtf_data, junction_corrector):
    with open(partition.temp_path("chroms.txt"), 'w') as fh:
        fh.write(','.join(sorted(gtf_data.get_chroms())))


def test_run_in_forked_workers_gets_region_data(tmp_path, gtf_data, junction_corrector):
    runner = PartitionRunner([CHR12_REGION, CHR20_REGION], str(tmp_path), gtf_data=gtf_data,
                             junction_corrector=junction_corrector, threads=2)
    runner.run(_write_region_chroms)
    for part in runner:
        with open(part.temp_path("chroms.txt")) as fh:
            assert fh.read() == part.region.name


def test_partition_load_gtf_data(runner):
    for part in runner:
        loaded = part.load_gtf_data()
        assert loaded is not None
        chroms = loaded.get_chroms()
        assert all(c == part.region.name for c in chroms)


def test_partition_load_junction_corrector(runner):
    chr12_part = next(p for p in runner if p.region.name == "chr12")
    loaded = chr12_part.load_junction_corrector()
    assert loaded is not None
    introns = list(loaded.intron_support.introns("chr12"))
    assert len(introns) > 0


def test_partition_gtf_subset_chr12(runner):
    chr12_part = next(p for p in runner if p.region.name == "chr12")
    loaded = chr12_part.load_gtf_data()
    trans_ids = sorted(loaded.iter_transcript_ids())
    assert KRAS_TRANS_IDS == [t for t in trans_ids if t in KRAS_TRANS_IDS]


def test_partition_gtf_no_cross_contamination(runner):
    chr17_part = next(p for p in runner if p.region.name == "chr17")
    loaded = chr17_part.load_gtf_data()
    assert "chr12" not in loaded.get_chroms()
    assert "chr20" not in loaded.get_chroms()


def test_partition_junction_corrector_empty_for_chr17(runner):
    chr17_part = next(p for p in runner if p.region.name == "chr17")
    loaded = chr17_part.load_junction_corrector()
    assert loaded is not None
    assert list(loaded.intron_support.introns("chr17")) == []


def test_runner_len(runner):
    assert len(runner) == 3


def test_runner_iter(runner):
    parts = list(runner)
    assert len(parts) == 3
    assert all(isinstance(p, Partition) for p in parts)


def test_runner_regions(runner):
    regions = [p.region for p in runner]
    assert regions == [CHR12_REGION, CHR17_REGION, CHR20_REGION]


def test_run_calls_func_for_each_partition(runner):
    seen_regions = []

    def record_region(*, partition, gtf_data, junction_corrector):
        seen_regions.append(partition.region)

    runner.run(record_region)
    assert seen_regions == [CHR12_REGION, CHR17_REGION, CHR20_REGION]


def test_run_passes_correct_kwargs(runner):
    received = {}

    def capture(*, partition, gtf_data, junction_corrector, extra):
        received[partition.region.name] = (gtf_data, junction_corrector, extra)

    runner.run(capture, extra="value")
    assert set(received.keys()) == {"chr12", "chr17", "chr20"}
    assert all(v[2] == "value" for v in received.values())


def test_run_gtf_data_is_gtf_data_type(runner):
    from flair.gtf_io import GtfData
    received_types = []

    def check_type(*, partition, gtf_data, junction_corrector):
        received_types.append(type(gtf_data))

    runner.run(check_type)
    assert all(t is GtfData for t in received_types)


def test_run_junction_corrector_is_junction_corrector_type(runner):
    received_types = []

    def check_type(*, partition, gtf_data, junction_corrector):
        received_types.append(type(junction_corrector))

    runner.run(check_type)
    assert all(t is JunctionCorrector for t in received_types)


def test_partition_no_gtf(tmp_path):
    regions = [CHR12_REGION]
    runner = PartitionRunner(regions, str(tmp_path))
    part = list(runner)[0]
    assert part.load_gtf_data() is None


def test_partition_no_junction_corrector(tmp_path):
    regions = [CHR12_REGION]
    runner = PartitionRunner(regions, str(tmp_path))
    part = list(runner)[0]
    assert part.load_junction_corrector() is None


def _record_item(*, partition, gtf_data, junction_corrector, item):
    with open(partition.output_path(f'{item}.done'), 'w'):
        pass


def test_run_with_items_runs_once_per_partition_and_item(tmp_path):
    # in a pool, as spliceevents runs its samples
    runner = PartitionRunner([CHR12_REGION, CHR20_REGION], str(tmp_path), threads=2)
    runner.run(_record_item, items=['s1', 's2', 's3'])
    assert sorted(os.path.basename(f) for p in runner for f in os.listdir(p.temp_dir)) == \
        sorted(f'{p.region.name}-{p.region.start}-{p.region.end}.{s}.done' for p in runner for s in ('s1', 's2', 's3'))


# combine_temp_files_by_suffix: the partition files joined into one
def _part(tmp_path, prefix, suffix, text):
    path = tmp_path / (prefix + suffix)
    path.write_text(text)
    return str(tmp_path / prefix)


def _joined(tmp_path, parts, *, headers=()):
    prefixes = [_part(tmp_path, f'p{num}.', '.tsv', text) for num, text in enumerate(parts)]
    output = str(tmp_path / 'joined')
    combine_temp_files_by_suffix(output, prefixes, ['.tsv'], headers=headers)
    return open(output + '.tsv').read()


HEADER = 'a\tb\n'


def test_parts_without_a_header_are_joined_whole(tmp_path):
    assert _joined(tmp_path, ['1\t2\n', '3\t4\n']) == '1\t2\n3\t4\n'


def test_a_header_is_kept_once(tmp_path):
    assert _joined(tmp_path, [HEADER + '1\t2\n', HEADER + '3\t4\n'], headers=['.tsv']) \
        == HEADER + '1\t2\n3\t4\n'


def test_an_empty_first_part_does_not_lose_the_header(tmp_path):
    # the first line was dropped from every part after the first without being read,
    # so an empty first part left the joined file with no header at all
    assert _joined(tmp_path, ['', HEADER + '3\t4\n'], headers=['.tsv']) == HEADER + '3\t4\n'


def test_an_empty_part_between_two_others_is_skipped(tmp_path):
    assert _joined(tmp_path, [HEADER + '1\t2\n', '', HEADER + '3\t4\n'], headers=['.tsv']) \
        == HEADER + '1\t2\n3\t4\n'


def test_a_part_whose_first_line_is_not_the_header_is_an_error(tmp_path):
    # dropped unread, that row of data went missing from the joined file
    with pytest.raises(FlairError, match='is not the header'):
        _joined(tmp_path, [HEADER + '1\t2\n', '3\t4\n'], headers=['.tsv'])
