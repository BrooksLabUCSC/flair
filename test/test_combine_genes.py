"""
flair combine's genes: isoforms without an annotated gene are grouped into novel
genes as flair transcriptome groups them, from the combined isoforms, so the genes
don't depend on which isoforms a sample put together, nor on the
order of the samples.
"""
import pytest
from flair import FlairError
from flair.flair_bed import FlairBed
from flair.flair_combine import assign_gene_keys, _combined_sort_key


def _bed(name, sample, gene_id, exons, strand='+', ref_genes=()):
    bed = FlairBed('chr1', exons[0][0], exons[-1][1], name, strand=strand, gene_id=gene_id,
                   ref_gene_mappings=ref_genes, samples=(sample,), read_support=10, frac_support=0.5)
    for start, end in exons:
        bed.addBlock(start, end)
    return bed


def _gene_keys(*beds):
    "gene keys of combined isoforms each made of one sample's isoform, in output order"
    combined = sorted([[(bed,)] for bed in beds], key=_combined_sort_key)
    keys, _ = assign_gene_keys(combined)
    return {group[0][0].name: key for group, (key, partners) in zip(combined, keys)}


def test_novel_isoforms_of_different_samples_sharing_a_splice_site_are_one_gene():
    # each sample's isoform is alone in its sample's gene; they share the 3' splice
    # site at 2000
    a = _bed('a', 's1', 'FLG1', [(1000, 1200), (2000, 2300)])
    b = _bed('b', 's2', 'FLG7', [(1500, 1700), (2000, 2300)])
    elsewhere = _bed('c', 's2', 'FLG8', [(9000, 9200), (9500, 9800)])
    keys = _gene_keys(a, b, elsewhere)
    assert keys['a'] == keys['b'] != keys['c']


def test_novel_isoforms_on_other_strands_are_other_genes():
    keys = _gene_keys(_bed('a', 's1', 'FLG1', [(1000, 1200), (2000, 2300)]),
                      _bed('b', 's2', 'FLG1', [(1000, 1200), (2000, 2300)], strand='-'))
    assert keys['a'] != keys['b']


def test_annotated_isoforms_are_in_their_genes():
    keys = _gene_keys(_bed('a', 's1', 'FLG1', [(1000, 1200), (2000, 2300)], ref_genes=('G1',)),
                      _bed('b', 's2', 'FLG3', [(1500, 1700), (2000, 2300)], ref_genes=('G1',)),
                      _bed('c', 's2', 'FLG3', [(1000, 1200), (2500, 2600)], ref_genes=('G2',)))
    assert keys['a'] == keys['b'] == ('ref', ('G1',)) and keys['c'] == ('ref', ('G2',))


def test_different_genes_from_different_samples_are_an_error():
    a = _bed('a', 's1', 'FLG1', [(1000, 1200), (2000, 2300)], ref_genes=('G1',))
    b = _bed('b', 's2', 'FLG1', [(1000, 1200), (2000, 2300)], ref_genes=('G2',))
    with pytest.raises(FlairError, match='s1: G1; s2: G2'):
        assign_gene_keys([[(a,), (b,)]])


def test_different_reference_transcripts_from_different_samples_are_an_error():
    a = _bed('a', 's1', 'FLG1', [(1000, 1200), (2000, 2300)], ref_genes=('G1',))
    b = _bed('b', 's2', 'FLG1', [(1000, 1200), (2000, 2300)], ref_genes=('G1',))
    a.ref_transcript_id, b.ref_transcript_id = 'T1', 'T1-endvar2'
    with pytest.raises(FlairError, match='s1: T1; s2: T1-endvar2'):
        assign_gene_keys([[(a,), (b,)]])


def _fusion(name, sample, gene_id, pieces, ref_genes, fused_genes):
    """one sample's fusion isoform: pieces as (chrom, exons) in fusion order, with an
    annotated gene or None for each"""
    beds = []
    for pos, (chrom, exons) in enumerate(pieces):
        bed = _bed(name, sample, gene_id, exons, ref_genes=ref_genes)
        bed.chrom, bed.pos_in_fusion, bed.transcript_class = chrom, pos, 'fusion'
        bed.fused_genes = fused_genes
        beds.append(bed)
    return tuple(beds)


def _fusion_keys(*fusions):
    "the gene key of each fusion, and its partners' keys, in output order"
    combined = sorted([[pieces] for pieces in fusions], key=_combined_sort_key)
    keys, _ = assign_gene_keys(combined)
    return {group[0][0].name: (key, tuple(partners)) for group, (key, partners) in zip(combined, keys)}


def test_fusions_of_one_annotated_gene_and_different_partners_are_different_genes():
    # a non-genic partner is None among the annotated genes, so the two fusions name
    # the same genes although their second pieces are 2 Mb apart
    a = _fusion('a', 's1', 'FLG1', [('chr20', [(1000, 1200)]), ('chr12', [(5000, 5300)])],
                ('G1', None), ('FLG2', 'FLG3'))
    b = _fusion('b', 's2', 'FLG1', [('chr20', [(1000, 1200)]), ('chr12', [(2005000, 2005300)])],
                ('G1', None), ('FLG2', 'FLG3'))
    keys = _fusion_keys(a, b)
    assert keys['a'][0] != keys['b'][0]
    assert keys['a'][1][0] == keys['b'][1][0] == ('ref', ('G1',))   # the shared annotated partner
    assert keys['a'][1][1] != keys['b'][1][1]                       # the non-genic partners


def test_fusions_of_the_same_annotated_genes_are_one_gene():
    a = _fusion('a', 's1', 'FLG1', [('chr20', [(1000, 1200)]), ('chr12', [(5000, 5300)])],
                ('G1', 'G2'), ('FLG2', 'FLG3'))
    b = _fusion('b', 's2', 'FLG1', [('chr20', [(1000, 1200)]), ('chr12', [(5000, 5300)])],
                ('G1', 'G2'), ('FLG2', 'FLG3'))
    keys = _fusion_keys(a, b)
    assert keys['a'] == keys['b']
    assert keys['a'][1] == (('ref', ('G1',)), ('ref', ('G2',)))
