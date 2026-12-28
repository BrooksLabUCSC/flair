"""
flair combine's groups of similar ends within one junction chain: which isoforms
fall in a group (combineIsos) and which groups --max_ends keeps (filter_groups).
"""
from flair.flair_bed import FlairBed
from flair.flair_combine import combineIsos, filter_groups

def _iso(name, start, end, reads=10, frac=0.9):
    """one sample's isoform, two exons, from start to end.  combineIsos and
    filter_groups read only the ends and the support"""
    bed = FlairBed('chr1', start, end, name, strand='+', samples=(name,),
                   read_support=reads, frac_support=frac)
    bed.addBlock(start, start + 200)
    bed.addBlock(end - 300, end)
    return [bed]


def _groups(isos, endwindow=100):
    return [sorted(bed_list[0].name for bed_list in group) for group in combineIsos(list(isos), endwindow)]


def test_isoforms_within_the_window_are_one_group():
    assert _groups([_iso('a', 1000, 2300), _iso('b', 1090, 2300)]) == [['a', 'b']]


def test_a_group_does_not_chain_past_the_window():
    # a to b and b to c are each 90 apart, a to c is 180: measured against the
    # isoform before it, all three would be one group whose ends are 180 apart
    assert _groups([_iso('a', 1000, 2300), _iso('b', 1090, 2300), _iso('c', 1180, 2300)]) \
        == [['a', 'b'], ['c']]


def test_an_end_outside_the_window_starts_a_group():
    assert _groups([_iso('a', 1000, 2300), _iso('b', 1000, 2500)]) == [['a'], ['b']]


def _passing(groups, max_ends=10, frac_support=0.05, min_reads=3):
    kept = filter_groups([list(group) for group in groups], max_ends, frac_support, min_reads)
    return [sorted(bed_list[0].name for bed_list in group) for group in kept]


def test_a_group_is_filtered_on_its_samples_together():
    # the group's longest isoform has 2 reads, under --min_reads, and the group has 102
    group = [_iso('long', 1000, 2300, reads=2, frac=0.5), _iso('short', 1050, 2300, reads=100, frac=0.9)]
    other = [_iso('other', 5000, 6300, reads=10, frac=0.9)]
    assert _passing([group, other]) == [['long', 'short'], ['other']]


def test_a_group_under_the_thresholds_is_dropped():
    group = [_iso('weak', 1000, 2300, reads=1, frac=0.9)]
    other = [_iso('other', 5000, 6300, reads=10, frac=0.9)]
    assert _passing([group, other]) == [['other']]


def test_where_no_group_passes_the_one_with_the_most_reads_is_kept():
    # ends_to_iso_groups reaches filter_groups longest first; neither group passes
    # --min_reads 20 on its own
    longest = [_iso('longest', 1000, 2300, reads=5, frac=0.9)]
    most_reads = [_iso('most_reads', 5000, 6300, reads=15, frac=0.9)]
    assert _passing([longest, most_reads], min_reads=20) == [['most_reads']]


def test_max_ends_of_one_puts_every_group_in_the_first():
    a = [_iso('a', 1000, 2300)]
    b = [_iso('b', 5000, 6300)]
    assert _passing([a, b], max_ends=1) == [['a', 'b']]
