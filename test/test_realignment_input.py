from types import SimpleNamespace

from flair.flair_transcriptome import _end_clusters, _reads_of_removed_isoforms, _spliced_group_reads


def _isoform(*names):
    return SimpleNamespace(reads=[SimpleNamespace(name=name) for name in names])


def _key(chrom, start, end, juncs):
    "an IsoformOverlapGroups key: chrom, median ends, junction chain"
    return (chrom, start, end, juncs)


# The realignment is offered the reads of the groups that survived grouping, and of
# the isoforms the filter kept.  A read it is not offered was named as discarded with
# its group or its isoform, and naming it again where it is counted would report one
# read twice.

def test_only_spliced_groups_are_realigned():
    # single-exon reads are counted from their cluster, not realigned
    groups = {_key('chr1', 100, 900, ((200, 300),)): _isoform('spliced1', 'spliced2'),
              _key('chr1', 100, 400, ()): _isoform('single')}
    assert [read.name for read in _spliced_group_reads(groups)] == ['spliced1', 'spliced2']


def test_a_dropped_group_takes_its_reads_out_of_the_realignment():
    # build_genes removes a group of unresolved strand, naming its reads
    groups = {_key('chr1', 100, 900, ((200, 300),)): _isoform('kept')}
    assert [read.name for read in _spliced_group_reads(groups)] == ['kept']


def test_the_reads_of_a_removed_isoform_are_the_filter_s_to_name():
    candidates = SimpleNamespace(isoforms={'kept': _isoform('a', 'b'), 'removed': _isoform('c')})
    firstpass = {'kept': _isoform('a', 'b')}
    assert _reads_of_removed_isoforms(candidates, firstpass) == {'c'}


def test_a_read_kept_by_another_isoform_is_not_the_filter_s():
    # one read of a removed subset is also a read of the isoform that contains it
    candidates = SimpleNamespace(isoforms={'kept': _isoform('a', 'b'), 'removed': _isoform('b', 'c')})
    firstpass = {'kept': _isoform('a', 'b')}
    assert _reads_of_removed_isoforms(candidates, firstpass) == {'c'}


# End clusters: a cluster is two or more read ends within BEST_END_WINDOW, whatever
# --single_exon_support is.  Taking a single end for a cluster made every distinct
# pair of read ends a one-read isoform, the loop removing one read end at a time.

def test_scattered_read_ends_make_no_cluster():
    assert _end_clusters([100, 200, 300], min, 1) == []


def test_read_ends_together_make_one():
    assert _end_clusters([100, 101, 102, 300], min, 1) == [101]


def test_a_cluster_below_the_support_ends_the_search():
    assert _end_clusters([100, 101, 102, 300, 301], min, 3) == [101]
