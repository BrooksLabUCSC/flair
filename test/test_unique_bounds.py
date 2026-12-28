from flair.isoform_data import Exon
from flair.flair_transcriptome import unique_bounds_past
from flair.direct_assignment import furthest_bounds
from flair.unique_bounds_tsv import FIVE_PRIME, THREE_PRIME, UniqueBoundsWriter, read_unique_bounds

# a subset's first exon ends at the splice site 1000 shared with a superset's
# internal exon 900-1000, and its last exon starts at 2000, shared with a superset's
# internal exon 2000-2100: each boundary is 100 from the splice site.  The sides here
# are genomic, as the subset checks record them
BOUNDS = [(0, 100), (1, 100), (0, 100)]


def test_only_boundaries_the_terminal_exons_extend_past():
    assert unique_bounds_past(BOUNDS, Exon(850, 1000), Exon(2000, 2050), '+') == [(FIVE_PRIME, 100)]
    assert unique_bounds_past(BOUNDS, Exon(950, 1000), Exon(2000, 2150), '+') == [(THREE_PRIME, 100)]
    # ending exactly at the superset exon's edge leaves no unique sequence
    assert unique_bounds_past(BOUNDS, Exon(900, 1000), Exon(2000, 2100), '+') == []


def test_minus_strand_sides_are_transcript_oriented():
    # the genomic left boundary is the transcript's 3' end on the minus strand
    assert unique_bounds_past(BOUNDS, Exon(850, 1000), Exon(2000, 2150), '-') == [(THREE_PRIME, 100), (FIVE_PRIME, 100)]


def test_a_boundary_file_reads_back_as_written(tmp_path):
    path = tmp_path / 'firstpass.uniquebound.tsv'
    with UniqueBoundsWriter(path) as writer:
        writer.writeBound('iso1', FIVE_PRIME, 100)
        writer.writeBound('iso1', THREE_PRIME, 40)
        writer.writeBound('iso2', THREE_PRIME, 7)
    assert read_unique_bounds(path) == {'iso1': {FIVE_PRIME: 100, THREE_PRIME: 40},
                                        'iso2': {THREE_PRIME: 7}}


def test_the_furthest_boundary_of_a_side_is_the_one_read():
    # a read has to reach past every boundary on the side, so the furthest governs
    assert furthest_bounds([(FIVE_PRIME, 40), (FIVE_PRIME, 100)]) == {FIVE_PRIME: 100}
