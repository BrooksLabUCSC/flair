"""
flair quantify's intake of the reads to realign to the fusion transcripts: the primary
alignments over a fusion's pieces that flair fusion takes as possibly chimeric, each
written once.
"""
from collections import namedtuple
import pysam
from flair.flair_quantify import fusion_candidate_reads, FUSION_MIN_CLIP

Piece = namedtuple('Piece', ('chrom', 'chromStart', 'chromEnd'))

# a fusion whose two pieces are on one chromosome and overlap, so their spans merge, one
# whose piece is far enough from them to stay a second span on that chromosome, and one
# on a chromosome the alignment file does not name
FUSIONS = {'G1--G2': [Piece('chr12', 1000, 3000), Piece('chr12', 2500, 4000)],
           'G3--G4': [Piece('chr20', 1000, 2000), Piece('chrUn', 1000, 2000)],
           'G5--G6': [Piece('chr12', 9000, 10000), Piece('chr20', 1000, 2000)]}

READS = (  # name, flag, chrom, start, cigar: see _write_bam
    ('sa_tagged', 0, 'chr12', 1100, '200M'),               # chimeric: written
    ('clipped_5', 0, 'chr12', 1200, f'{FUSION_MIN_CLIP}S160M'),   # a short partner piece
    ('clipped_3', 0, 'chr12', 1300, f'160M{FUSION_MIN_CLIP}S'),
    ('clip_below_min', 0, 'chr12', 1400, f'{FUSION_MIN_CLIP - 1}S160M'),
    ('aligned_end_to_end', 0, 'chr12', 1500, '200M'),
    ('in_both_spans', 0, 'chr12', 2600, '160M50S'),        # in two pieces that merge into one span
    ('across_two_spans', 0, 'chr12', 3500, '6000M50S'),    # long enough to be fetched for both spans
    ('secondary', 256, 'chr12', 1600, '160M50S'),
    ('supplementary', 2048, 'chr12', 1700, '160M50S'),
    ('other_chrom', 0, 'chr20', 1100, '160M50S'),          # in another fusion's piece
    ('outside_every_piece', 0, 'chr12', 8000, '160M50S'),
)

SA_TAGGED = {'sa_tagged'}


def _write_bam(path, reads):
    "an indexed alignment file of reads, those in SA_TAGGED with a supplementary alignment"
    header = {'HD': {'VN': '1.6', 'SO': 'coordinate'},
              'SQ': [{'SN': 'chr12', 'LN': 20000}, {'SN': 'chr20', 'LN': 20000}]}
    order = {'chr12': 0, 'chr20': 1}
    with pysam.AlignmentFile(path, 'wb', header=header) as out:
        for name, flag, chrom, start, cigar in sorted(reads, key=lambda r: (order[r[2]], r[3])):
            a = pysam.AlignedSegment(out.header)
            a.query_name, a.flag = name, flag
            a.reference_id, a.reference_start = out.header.get_tid(chrom), start
            a.cigarstring = cigar
            a.query_sequence = 'A' * sum(n for op, n in a.cigartuples if op in (0, 4))
            a.mapping_quality = 60
            if name in SA_TAGGED:
                a.set_tag('SA', 'chr20,1000,+,100M100S,60,0;')
            out.write(a)
    pysam.index(path)


def _candidates(tmp_path):
    "the reads written for the realignment, their clipping lines, and the count returned"
    bam = str(tmp_path / 'genome.bam')
    _write_bam(bam, READS)
    fasta, clipping = str(tmp_path / 'reads.fa'), str(tmp_path / 'reads.clipping')
    with pysam.AlignmentFile(bam) as aligns:
        count = fusion_candidate_reads(aligns, FUSIONS, fasta, clipping)
    names = [line[1:].strip() for line in open(fasta) if line.startswith('>')]
    return names, open(clipping).read().splitlines(), count


def test_possibly_chimeric_reads_over_a_piece_are_written(tmp_path):
    names, _, count = _candidates(tmp_path)
    assert sorted(names) == ['across_two_spans', 'clipped_3', 'clipped_5', 'in_both_spans',
                             'other_chrom', 'sa_tagged']
    assert count == 6


def test_each_read_is_written_once(tmp_path):
    "a read fetched for two of the chromosome's spans is written once"
    names, _, _ = _candidates(tmp_path)
    assert len(names) == len(set(names))


def test_the_clipping_written_is_none(tmp_path):
    "a read of a fused transcript aligns to it end to end, so no clipping is allowed for"
    names, clipping, _ = _candidates(tmp_path)
    assert sorted(clipping) == sorted(f'{name}\t0\t0' for name in names)
