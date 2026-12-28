#!/usr/bin/env python3

import logging
import pysam
from collections import Counter, defaultdict
from contextlib import ExitStack
from dataclasses import dataclass, field
from functools import partial
from statistics import median
from typing import NamedTuple, Union
from flair import FlairInputDataError, PosRange
from flair import read_usage
from flair.run_logging import plural
from flair.convert_synthetic_to_genome_bed import identify_fusion_problems, fusion_role
from flair.isoform_data import ALIGNED_CIGAR_OPS, REF_CONSUMING_CIGAR_OPS, Junc
from flair.pycbio.sys import fileOps


@dataclass
class GeneInfo:
    """A gene as the fusion annotation records it (flair_fusion.parse_gtf): where its
    transcripts span, on the chromosome of the first of them, and their 5' ends.  A
    transcript of the gene on another chromosome is left out of start and end."""
    chrom: str
    start: int
    end: int
    strand: str
    tss: list = field(default_factory=list)


class PieceEnd(NamedTuple):
    "one end of a piece: its offset in the read and the genome position aligned there"
    qpos: int
    refpos: int


class ReadPiece(NamedTuple):
    """One piece of a chimeric read: its 5' and 3' ends in read coordinates, the gene it
    was assigned or the (chrom, start, end) of a non-genic locus, and where it aligned.
    The field order is also the sort order, so sorting a read's pieces puts them in read
    order."""
    start: PieceEnd
    end: PieceEnd
    gene: Union[str, tuple]
    strand: str
    chrom: str


def _nearer_of(arr, mid, neighbour, t):
    "arr[mid] when it is strictly nearer t than arr[neighbour] is, else arr[neighbour]"
    return arr[mid] if abs(arr[mid] - t) < abs(arr[neighbour] - t) else arr[neighbour]


def binarySearch(arr, t):
    """Nearest value in a sorted list.  The loop used to fall off the end returning
    None when i and j converged without a branch firing, and the caller then indexed
    with it.  A value exactly between two entries gives the lower one or the higher
    one depending on which branch the search reaches: binarySearch([0, 2], 1) returns 2 and
    binarySearch([0, 2, 4, 6], 1) returns 0."""
    if t <= arr[0]:
        return arr[0]
    if t >= arr[-1]:
        return arr[-1]
    i, j, mid = 0, len(arr) - 1, 0
    while i < j:
        mid = int((i + j) / 2)
        if arr[mid] == t:
            return arr[mid]
        elif t < arr[mid]:
            if mid > 0 and t > arr[mid - 1]:
                return _nearer_of(arr, mid, mid - 1, t)
            j = mid
        else:
            if mid < len(arr) - 1 and t < arr[mid + 1]:
                return _nearer_of(arr, mid, mid + 1, t)
            i = mid + 1
    return arr[i]


def _transcript_intron_locs(intronLocs, tname):
    "the splice sites of an annotated transcript a read is aligned to"
    try:
        return intronLocs[tname]
    except KeyError as ex:
        raise FlairInputDataError(
            f"transcript {tname} is in the annotated transcript sequences but not in the "
            "annotation's splice sites; parse_gtf keeps only the transcripts on the sequence "
            "of their gene's first one, so give the transcript its own gene id or drop it "
            "from the GTF") from ex


def getGenomicPreciseLoc(tname, bpCoord, genedir, intronLocs, intronToGenome):
    closestSS = binarySearch(_transcript_intron_locs(intronLocs, tname), bpCoord)
    bpIntronEnds = intronToGenome[tname][closestSS]
    genomeSS = None
    diffFromSS = bpCoord - closestSS
    if closestSS == 0:  # start of gene
        if genedir == '+':
            genomeSS = bpIntronEnds.end
        else:
            genomeSS = bpIntronEnds.start
    elif closestSS == max(intronLocs[tname]):  # end of gene
        if genedir == '+':
            genomeSS = bpIntronEnds.start
        else:
            genomeSS = bpIntronEnds.end
    elif genedir == '+':
        if bpCoord >= closestSS:
            genomeSS = bpIntronEnds.end
        else:
            genomeSS = bpIntronEnds.start
    else:
        if bpCoord >= closestSS:
            genomeSS = bpIntronEnds.start
        else:
            genomeSS = bpIntronEnds.end
    genomepos = None
    if genedir == '+':
        genomepos = genomeSS + diffFromSS
    else:
        genomepos = genomeSS - diffFromSS
    return genomepos


class ReadBlocks(NamedTuple):
    "an alignment's introns and the blocks it aligns between them, in genome order"
    introns: tuple
    exons: list


def get_exon_intron_blocks(read):
    align_start = read.reference_start
    align_end = read.reference_end
    ref_pos = align_start
    intron_blocks = []
    has_match = False
    for operation, length in read.cigartuples:
        if operation == pysam.CIGAR_OPS.CREF_SKIP:  # intron
            if has_match:
                intron_blocks.append(Junc(ref_pos, ref_pos + length))
            # this fixes weird bug if there's an intron, then an insertion, then another intron???
            elif len(intron_blocks) > 0:
                intron_blocks[-1] = Junc(intron_blocks[-1].start, intron_blocks[-1].end + length)
            has_match = False
            ref_pos += length
        elif operation in REF_CONSUMING_CIGAR_OPS:
            ref_pos += length
            if operation in ALIGNED_CIGAR_OPS:
                has_match = True
    intron_blocks = tuple(intron_blocks)
    if len(intron_blocks) == 0:
        exon_blocks = [PosRange(align_start, align_end)]
    else:
        exon_blocks = ([PosRange(align_start, intron_blocks[0].start)]
                       + [PosRange(intron_blocks[x].end, intron_blocks[x + 1].start)
                          for x in range(len(intron_blocks) - 1)]
                       + [PosRange(intron_blocks[-1].end, align_end)])
    return ReadBlocks(intron_blocks, exon_blocks)


def _junction_gene(juncs_to_gene, chrom, intron_blocks):
    """The gene most of the piece's junctions are in, or None when none of them is in a
    gene.  The genes of a junction are a set, and most_common broke a tie by the order it
    was iterated in, which per-process string hashing makes a different gene from one run
    to the next.  The gene id breaks it, so a piece whose junctions are in a gene and in a
    readthrough of the same length is the same gene's in every run."""
    found_genes = []
    for j in intron_blocks:
        if j in juncs_to_gene[chrom]:
            found_genes.extend(juncs_to_gene[chrom][j])
    if len(found_genes) == 0:
        return None
    counts = Counter(found_genes)
    return min(counts, key=lambda gene: (-counts[gene], gene))


class GenePos(NamedTuple):
    "where one gene is, as chrom_to_gene_pos sorts them"
    start: int
    end: int
    strand: str
    gene: str


class GeneOverlap(NamedTuple):
    "how many of a read piece's bases a gene's exons cover, and which gene"
    covered: int
    gene: str


def _gene_exonic_overlaps(gene_positions, gene_to_all_exons, exon_blocks, thisdir):
    "a GeneOverlap for each gene on thisdir whose exons the blocks overlap"
    s, e = exon_blocks[0].start, exon_blocks[-1].end
    overlaps = []
    for start, end, strand, gene in gene_positions:
        if start > e:  # requires sorted
            break
        if strand == thisdir and min(e, end) > max(start, s):  # require strand match
            totoverlap = exonic_overlap(exon_blocks, gene_to_all_exons.get(gene, ()))
            if totoverlap > 0:
                overlaps.append(GeneOverlap(totoverlap, gene))
    return overlaps


def _exon_overlapping_gene(chrom_to_gene_pos, gene_to_all_exons, chrom, exon_blocks, thisdir):
    """The gene on the piece's strand whose exons its aligned blocks overlap by the most
    bases, or None when none does.  A piece in a gene's introns, or spliced across its
    exons without aligning to them, is not the gene's: it's a non-genic locus."""
    gene_overlaps = _gene_exonic_overlaps(chrom_to_gene_pos[chrom], gene_to_all_exons, exon_blocks,
                                          thisdir)
    if len(gene_overlaps) == 0:
        return None
    gene_overlaps.sort(reverse=True)
    return gene_overlaps[0].gene


def getCorrectGene(chrom_to_gene_pos, gene_to_all_exons, juncs_to_gene, chrom, readblocks, thisdir):
    intron_blocks, exon_blocks = readblocks
    non_genic = (chrom, exon_blocks[0].start, exon_blocks[-1].end)
    if chrom not in chrom_to_gene_pos:
        return non_genic
    my_gene = _junction_gene(juncs_to_gene, chrom, intron_blocks)
    if my_gene is None:
        my_gene = _exon_overlapping_gene(chrom_to_gene_pos, gene_to_all_exons, chrom, exon_blocks,
                                         thisdir)
    return non_genic if my_gene is None else my_gene


def name_nongenic_group(ognongenic_to_genes, group, chrom, start, end):
    "name every locus in an overlapping group after the group's merged span"
    gname = f'{chrom}:{start}-{end}'
    for n in group:
        ognongenic_to_genes[n] = gname


def group_nongenic_loci(nongenicloci):
    """Map each non-genic locus to the merged span of the overlapping loci it belongs
    to.  nongenicloci must be sorted."""
    ognongenic_to_genes = {}
    lastchrom, laststart, lastend, group = None, -1, -1, []
    for chrom, s, e in nongenicloci:
        if s > lastend or chrom != lastchrom:
            name_nongenic_group(ognongenic_to_genes, group, lastchrom, laststart, lastend)
            group = []
            lastchrom, laststart, lastend = chrom, s, e
        elif e > lastend:
            lastend = e
        group.append((chrom, s, e))
    name_nongenic_group(ognongenic_to_genes, group, lastchrom, laststart, lastend)
    return ognongenic_to_genes


def exonic_overlap(blocks, exons):
    """Bases of the sorted blocks that fall in the sorted, merged exons, both
    PosRanges."""
    total, i = 0, 0
    for block in blocks:
        while i < len(exons) and exons[i].end <= block.start:
            i += 1
        j = i
        while j < len(exons) and exons[j].start < block.end:
            total += min(block.end, exons[j].end) - max(block.start, exons[j].start)
            j += 1
    return total


def _record_sharing(gene, strand, active, gene_to_all_exons, sharing):
    "the still open genes on the strand whose exons overlap this gene's, both ways"
    for _, _, strand2, gene2 in active:
        if strand2 == strand and exonic_overlap(gene_to_all_exons.get(gene, ()),
                                                gene_to_all_exons.get(gene2, ())) > 0:
            sharing[gene].add(gene2)
            sharing[gene2].add(gene)


def _chrom_sharing_genes(genes, gene_to_all_exons, sharing):
    "one chromosome's genes, each against those still open where it starts"
    active = []
    for start, end, strand, gene in genes:
        active = [a for a in active if a.end > start]
        _record_sharing(gene, strand, active, gene_to_all_exons, sharing)
        active.append(GenePos(start, end, strand, gene))


def exon_sharing_genes(chrom_to_gene_pos, gene_to_all_exons):
    """gene -> the genes on its strand sharing exon sequence with it, as a gene and a
    readthrough annotation containing it.  chrom_to_gene_pos is chrom -> sorted
    (start, end, strand, gene), gene_to_all_exons gene -> sorted merged exons."""
    sharing = defaultdict(set)
    for genes in chrom_to_gene_pos.values():
        _chrom_sharing_genes(genes, gene_to_all_exons, sharing)
    return sharing


# a shorter gene is taken if its exons contain this much of what the assigned gene's do
SHORTER_GENE_MIN_COVER = 0.95


def prefer_shorter_gene(gene, blocks, sharing, genetoinfo, gene_to_all_exons):
    """The gene for a read piece aligned to blocks (sorted PosRanges): of gene
    and the genes sharing exons with it, the shortest whose exons cover the blocks
    about as well as gene's, so a readthrough or other long annotation gives way to
    the gene it contains.  Otherwise a fusion's reads are split between the two,
    each needing min_support on its own, and both are reported."""
    if gene not in sharing:
        return gene
    cover = exonic_overlap(blocks, gene_to_all_exons[gene])
    if cover == 0:  # nothing to compare: a gene covering none of it is no better
        return gene
    best, best_len = gene, genetoinfo[gene].end - genetoinfo[gene].start
    for other in sorted(sharing[gene]):
        other_len = genetoinfo[other].end - genetoinfo[other].start
        if other_len < best_len and exonic_overlap(blocks, gene_to_all_exons[other]) >= SHORTER_GENE_MIN_COVER * cover:
            best, best_len = other, other_len
    return best


# chimeric pieces on opposite strands this close are a fold-back, not a fusion
FOLDBACK_MAX_DIST = 1000

# a preliminary fusion's loci, which make its synthetic contig, are padded by this
# beyond its reads
LOCUS_PADDING = 1000


def is_foldback(pieces):
    """Is a chimeric read a fold-back: two of its pieces on opposite strands of one
    chromosome overlapping or within FOLDBACK_MAX_DIST.  cDNA that folds back on
    itself gives a read of a region joined to its own reverse complement, and the
    piece on the other strand would be assigned to an antisense gene there, as
    SLC7A5--SLC7A5-AS1 in MCF7.  pieces are a read's ReadPieces."""
    spans = [(piece.chrom, piece.strand, min(piece.start.refpos, piece.end.refpos),
              max(piece.start.refpos, piece.end.refpos)) for piece in pieces]
    for i, (chrom, strand, start, end) in enumerate(spans):
        for chrom2, strand2, start2, end2 in spans[i + 1:]:
            if chrom2 == chrom and strand2 != strand and max(start, start2) - min(end, end2) <= FOLDBACK_MAX_DIST:
                return True
    return False


def is_low_quality(read, min_mapq):
    """Is this piece of a chimeric read below min_mapq: a piece that pieces about as well
    elsewhere places a partner the read may not have, as the multi-copy subtelomeric
    DDX11L genes, or TAOK3--RPS2 in MCF7 at MAPQ 1 to 15."""
    return min_mapq > 0 and read.is_mapped and not read.is_secondary and read.mapping_quality < min_mapq


# an annotated transcript start this far downstream of a read's 5' end still counts as
# its start, for reads running a little past the annotated TSS
TSS_DOWNSTREAM_BUFFER = 500


def dist_to_upstream_tss(end5, strand, tstarts, buffer=TSS_DOWNSTREAM_BUFFER):
    """Distance from a 5' gene's read 5' end to the nearest of the gene's transcript
    starts upstream of it on the gene's strand, or None if there is none.  A start
    downstream of the read's 5' end can't be its promoter: for reads beginning in ETV6
    exon 5 (SeraCare ETV6--NTRK3), the nearest start was an alternative one 16 kb
    downstream.  Starts up to buffer downstream count, at distance 0."""
    if strand == '+':
        dists = [end5 - t for t in tstarts if t <= end5 + buffer]
    else:
        dists = [t - end5 for t in tstarts if t >= end5 - buffer]
    return max(0, min(dists)) if dists else None


def fusion_tss_distance(ends5, strand, tstarts):
    """The smallest distance from any of a fusion's 5' ends (the most upstream one and
    the median one) to an upstream transcript start of its 5' gene, or None."""
    dists = [d for d in (dist_to_upstream_tss(e, strand, tstarts) for e in ends5) if d is not None]
    return min(dists) if dists else None


def needs_transcriptome(read, min_clip):
    """Can aligning this read to annotated transcripts find a fusion the genome alignment
    doesn't: it is unmapped, chimeric, or leaves min_clip or more unaligned at an end.  A
    read aligned to the genome in one piece, chimeric in the transcript alignment, is the
    transcript alignment putting consecutive sequence on two annotated genes, as
    overlapping or nested genes (MACC1--MACC1-OT1 in SeraCare) or segmental duplications
    (UPK3B in MCF7).  A clipped end can be a short partner piece minimap2 didn't align
    as supplementary (MYO6--SENP6 in MCF7)."""
    if read.is_unmapped or read.has_tag('SA'):
        return True
    cigar = read.cigartuples
    clip5 = cigar[0][1] if cigar[0][0] in (4, 5) else 0
    clip3 = cigar[-1][1] if cigar[-1][0] in (4, 5) else 0
    return clip5 >= min_clip or clip3 >= min_clip


def scan_genome_alignment(genome_bam, min_clip, chim_bam=None, reads_fa=None):
    """One pass over the genome alignment: writes the alignments of its chimeric reads to
    chim_bam, and the reads that need_transcriptome to reads_fa, each skipped when None,
    and returns the names of the latter.  Only those reads are aligned to annotated
    transcripts, a small share of them: 11% in MCF7, 1.5% in SeraCare.

    Each file is written under a temporary name and renamed when the pass is done, so
    a run that stops partway leaves nothing that a later run takes for a finished
    file and skips the pass over."""
    with ExitStack() as stack:
        chim_tmp = stack.enter_context(fileOps.AtomicFileCreate(chim_bam)) if chim_bam else None
        fa_tmp = stack.enter_context(fileOps.AtomicFileCreate(reads_fa)) if reads_fa else None
        return _scan_genome_alignment(genome_bam, min_clip, chim_tmp, fa_tmp)


def _scan_one_alignment(read, min_clip, chim_out, fa_out, needed):
    "one alignment written to each file it belongs in, and named in needed if it is to realign"
    if chim_out is not None and read.is_mapped and read.has_tag('SA'):
        chim_out.write(read)
    if not read.is_supplementary and needs_transcriptome(read, min_clip):
        needed.add(read.query_name)
        if fa_out is not None and read.query_sequence:
            fa_out.write('>' + read.query_name + '\n' + read.get_forward_sequence() + '\n')

def _scan_alignments(pieces, min_clip, chim_out, fa_out):
    "one pass over the open alignment file, returning the names of the reads to realign"
    needed = set()
    for read in pieces.fetch(until_eof=True):
        if not read.is_secondary:
            _scan_one_alignment(read, min_clip, chim_out, fa_out, needed)
    return needed

def _scan_genome_alignment(genome_bam, min_clip, chim_bam, reads_fa):
    with ExitStack() as stack:
        pieces = stack.enter_context(pysam.AlignmentFile(genome_bam, 'rb'))
        chim_out = stack.enter_context(pysam.AlignmentFile(chim_bam, 'wb', template=pieces)) if chim_bam else None
        fa_out = stack.enter_context(open(reads_fa, 'w')) if reads_fa else None
        return _scan_alignments(pieces, min_clip, chim_out, fa_out)


def query_span(read):
    "a piece's start and end in the read, counting hard-clipped bases"
    qstart, qend = read.query_alignment_start, read.query_alignment_end
    cigar = read.cigartuples
    if cigar[0][0] == 5:  # just hard clipping
        qstart += cigar[0][1]
        qend += cigar[0][1]
    return qstart, qend


def genomic_piece(read, chrom_to_gene_pos, gene_to_all_exons, juncs_to_gene, sharing, genetoinfo):
    "the ReadPiece of a read aligned to the genome, its ends in read coordinates"
    refstart, refend = read.reference_start, read.reference_end
    readdir = '-' if read.is_reverse else '+'
    qstart, qend = query_span(read)
    refchr = read.reference_name
    readblocks = get_exon_intron_blocks(read)
    genename = getCorrectGene(chrom_to_gene_pos, gene_to_all_exons, juncs_to_gene, refchr, readblocks, readdir)
    if type(genename) is not tuple:  # tuples are non-genic loci
        genename = prefer_shorter_gene(genename, readblocks.exons, sharing, genetoinfo, gene_to_all_exons)
    if readdir == '+':
        return ReadPiece(PieceEnd(qstart, refstart), PieceEnd(qend, refend), genename, readdir, refchr)
    readlen = read.infer_read_length()
    return ReadPiece(PieceEnd(readlen - qend, refend), PieceEnd(readlen - qstart, refstart),
                     genename, readdir, refchr)


def transcriptomic_piece(read, genetoinfo, intronLocs, intronToGenome, sharing, gene_to_all_exons):
    "a piece of a read aligned to an annotated transcript, as genomic_piece, in genome coordinates"
    readdir = '-' if read.is_reverse else '+'
    qstart, qend = query_span(read)
    tname, genename = read.reference_name.split('|')
    # can do this because already required the read to be forward strand
    refchr, genedir = genetoinfo[genename].chrom, genetoinfo[genename].strand
    refstart = getGenomicPreciseLoc(tname, read.reference_start, genedir, intronLocs, intronToGenome)
    refend = getGenomicPreciseLoc(tname, read.reference_end, genedir, intronLocs, intronToGenome)
    refstart, refend = min(refstart, refend), max(refstart, refend)
    genename = prefer_shorter_gene(genename, [PosRange(refstart, refend)], sharing, genetoinfo,
                                   gene_to_all_exons)
    if genedir == '+':
        return ReadPiece(PieceEnd(qstart, refstart), PieceEnd(qend, refend), genename, readdir, refchr)
    return ReadPiece(PieceEnd(qstart, refend), PieceEnd(qend, refstart), genename, genedir, refchr)


def _collect_read_pieces(bam_file, read_to_pieces, low_quality, *, mode, piece_of, min_mapq, only_reads):
    """each chimeric alignment of the open BAM, added to read_to_pieces by read name;
    a genomic read below min_mapq is named in low_quality instead"""
    for read in bam_file:
        if mode == 'genomic' and is_low_quality(read, min_mapq):
            low_quality.add(read.query_name)
        if read.is_mapped and not read.is_secondary and read.has_tag('SA') \
                and (mode == 'genomic' or not read.is_reverse) \
                and (only_reads is None or read.query_name in only_reads):
            read_to_pieces.setdefault(read.query_name, []).append(piece_of(read))


def read_pieces(mode, bam, piece_of, min_mapq, only_reads):
    """read -> its chimeric pieces, made by piece_of.  Aligned to transcripts, a piece must
    be on the transcript's strand.  Mapping quality is only used for genome alignments:
    aligned to transcripts, a read of a gene with several overlapping isoforms has a low
    one regardless.  Reads with a low piece are left out after the pass, as the piece can
    come after the others.  Returns the pieces and the names those left out, which the
    caller counts (read_usage)."""
    low_quality = set()
    read_to_pieces = {}
    with pysam.AlignmentFile(bam, "rb") as bam_file:
        _collect_read_pieces(bam_file, read_to_pieces, low_quality, mode=mode, piece_of=piece_of,
                             min_mapq=min_mapq, only_reads=only_reads)
    for read in low_quality:
        read_to_pieces.pop(read, None)
    return read_to_pieces, low_quality


def drop_foldbacks(mode, read_to_pieces):
    """Remove the reads whose pieces fold back on themselves, returning their names
    for the caller to count (read_usage)"""
    foldbacks = [read for read, pieces in read_to_pieces.items() if is_foldback(pieces)]
    for read in foldbacks:
        del read_to_pieces[read]
    logging.info(f"{mode} chimeras: {plural(len(foldbacks), 'fold-back read')} of "
                 f"{len(read_to_pieces) + len(foldbacks)} left out")
    return set(foldbacks)


def consensus_gene(genes):
    """the gene most of a locus's pieces were given, an annotated gene over a non-genic
    locus (chrom:start-end) on a tie, then the first by name"""
    counts = Counter(genes)
    return min(counts, key=lambda g: (-counts[g], ':' in g, g))


def _locus_extents(reads, read_to_pieces):
    "per fusion position, the (chrom, strand, start, end) its reads' pieces span"
    extents = []
    for i in range(len(read_to_pieces[reads[0]])):
        pieces = [sorted(read_to_pieces[read])[i] for read in reads]
        extents.append((pieces[0].chrom, pieces[0].strand,
                        min(min(p.start.refpos, p.end.refpos) for p in pieces),
                        max(max(p.start.refpos, p.end.refpos) for p in pieces)))
    return extents


def _same_loci(extents1, extents2):
    """do two fusions have their loci in the same places: each position's on one
    strand, overlapping once padded by LOCUS_PADDING, as their synthetic contigs would
    be, which would then contain the same sequence"""
    return len(extents1) == len(extents2) and all(
        (c1, s1) == (c2, s2) and b1 - LOCUS_PADDING < e2 + LOCUS_PADDING and b2 - LOCUS_PADDING < e1 + LOCUS_PADDING
        for (c1, s1, b1, e1), (c2, s2, b2, e2) in zip(extents1, extents2))


def _root(parent, i):
    "the group i was merged into, flattening the chain of parents it is found through"
    while parent[i] != i:
        parent[i] = parent[parent[i]]
        i = parent[i]
    return i


def _merge_matching_groups(members, extents, parent):
    "the groups on one set of chromosomes and strands whose loci are in the same places"
    for x, i in enumerate(members):
        for j in members[x + 1:]:
            if _same_loci(extents[i], extents[j]):
                parent[_root(parent, j)] = _root(parent, i)


def _merge_same_loci(groups, read_to_pieces):
    "groups of reads, those whose loci are in the same places (_same_loci) merged, transitively"
    extents = [_locus_extents(reads, read_to_pieces) for reads in groups]
    parent = list(range(len(groups)))
    # only groups with their loci on the same chromosomes and strands can have the same loci
    by_place = defaultdict(list)
    for i, ext in enumerate(extents):
        by_place[tuple((c, s) for c, s, _, _ in ext)].append(i)
    for members in by_place.values():
        _merge_matching_groups(members, extents, parent)
    merged = defaultdict(list)
    for i, reads in enumerate(groups):
        merged[_root(parent, i)].extend(reads)
    return list(merged.values())


def reads_by_genes(read_to_pieces, gene_to_all_exons, max_loci):
    """The genes of a fusion's loci in read order -> its reads.  Reads are grouped by
    the genes of their pieces, then groups whose loci are in the same places at every
    position (_same_loci), on one strand and overlapping, are merged: reads of one
    fusion whose pieces were given different genes, by ending in a gene's exons or
    short of them, were otherwise split into several fusions, each a synthetic contig
    of the same sequence its reads were divided between at random.  A merged fusion's
    genes are its reads' consensus (consensus_gene).  Reads of 2 to max_loci genes, in
    fusions with an annotated 5' gene; overlapping non-genic loci are named as one."""
    nongenic_loci = sorted(piece.gene for pieces in read_to_pieces.values() for piece in pieces
                           if type(piece.gene) is tuple)
    nongenic_to_locus = group_nongenic_loci(nongenic_loci)
    by_genes = defaultdict(list)
    for read in read_to_pieces:
        read_genes = tuple(nongenic_to_locus.get(piece.gene, piece.gene)
                           for piece in sorted(read_to_pieces[read]))
        if 2 <= len(set(read_genes)) <= max_loci:
            by_genes[read_genes].append(read)
    genes_to_reads = defaultdict(list)
    for reads in _merge_same_loci(list(by_genes.values()), read_to_pieces):
        pieces = [sorted(read_to_pieces[r]) for r in reads]
        genes = tuple(consensus_gene([nongenic_to_locus.get(p[i].gene, p[i].gene) for p in pieces])
                      for i in range(len(pieces[0])))
        if genes[0] in gene_to_all_exons:  # 5' gene is annotated
            genes_to_reads[genes].extend(reads)
    return dict(genes_to_reads)


def fusion_partners(fusions, gene_to_paralogs):
    "(gene, role in the fusion) -> the sets of its partners, paralogs as their group"
    gene_to_partners = defaultdict(set)
    for fusion_genes in fusions:
        for pos, gene in enumerate(fusion_genes):
            others = set(fusion_genes) - {gene}
            other_groups = frozenset(gene_to_paralogs.get(g, g) for g in others)
            gene_to_partners[(gene, fusion_role(pos, len(fusion_genes)))].add(other_groups)
    return gene_to_partners


class LocusEnds(NamedTuple):
    "the genome positions where the reads' pieces of one locus start and end"
    starts: list
    ends: list


def fusion_read_positions(reads, read_to_pieces, num_loci):
    """of reads with a piece per locus: the reads, the read gaps between consecutive pieces
    per junction, and each locus's LocusEnds"""
    read_gaps = [[] for x in range(num_loci - 1)]
    piece_ends = [LocusEnds([], []) for x in range(num_loci)]
    good_reads = []
    for read in reads:
        if len(read_to_pieces[read]) == num_loci:
            pieces = sorted(read_to_pieces[read])
            good_reads.append(read)
            for i in range(num_loci - 1):
                # positive where the pieces overlap in the read, negative where bases between them are unaligned
                read_gaps[i].append(pieces[i].end.qpos - pieces[i + 1].start.qpos)
            for i in range(num_loci):
                piece_ends[i].starts.append(pieces[i].start.refpos)
                piece_ends[i].ends.append(pieces[i].end.refpos)
    return good_reads, read_gaps, piece_ends


def outer_bound(positions, low):
    """the outermost of positions shared by 2 or more reads within 300 bases of each other,
    or the median if further out or none are, padded by LOCUS_PADDING: the lowest if low, else the
    highest"""
    poslist = sorted(positions)
    simplemed = median(poslist)
    groups, g = [], [-500]
    for p in poslist:
        if p - g[-1] > 300:
            if g[0] != -500:
                groups.append(g)
            g = [p]
        else:
            g.append(p)
    groups.append(g)
    goodpos = [p for g in groups if len(g) > 1 for p in g]
    if low:
        outpos = int(min(simplemed, min(goodpos))) - LOCUS_PADDING if len(goodpos) > 0 else int(simplemed) - LOCUS_PADDING
    else:
        outpos = int(max(simplemed, max(goodpos))) + LOCUS_PADDING if len(goodpos) > 0 else int(simplemed) + LOCUS_PADDING
    return max(0, outpos)


class LocusBounds(NamedTuple):
    """A locus's padded outer bounds in the direction of its reads, so pos5 is above pos3
    on the minus strand: their order is what the strand is read from."""
    pos5: int
    pos3: int


class GenePiece(NamedTuple):
    "where a preliminary fusion's piece of one gene lies, its bounds in read direction"
    gene: str
    chrom: str
    pos5: int
    pos3: int


class PrelimFusion(NamedTuple):
    """A called preliminary fusion: the reads supporting it, the distance from its 5'
    end to the TSS of its 5' gene (-1 when no annotated start is upstream), the read
    gaps at each junction, and its pieces in fusion order, one per gene."""
    reads: set
    tss_dist: int
    read_gaps: list
    pieces: tuple


def locus_bounds(piece_ends):
    "per locus, its padded outer 5' and 3' bounds in the direction of its reads"
    bounds = []
    for locus in piece_ends:
        strand = '+' if median(locus.ends) > median(locus.starts) else '-'
        bounds.append(LocusBounds(outer_bound(locus.starts, strand == '+'),
                                  outer_bound(locus.ends, strand == '-')))
    return bounds


def tss_check(gene_info, bounds5, median5, max_dist_to_tss):
    """Does the 5' gene's locus run in its direction, implying a plausible promoter, with
    the distance to its TSS in max_dist_to_tss.  Returns that and the distance, -1 when no
    start is upstream, with the check off."""
    gene_strand, gene_tss = gene_info.strand, gene_info.tss
    # the most upstream 5' end, shared by 2 or more reads, which with 5' truncated
    # reads is the one near the promoter, or the median one: either counts
    end5 = (bounds5.pos5 - LOCUS_PADDING if bounds5.pos5 > bounds5.pos3
            else bounds5.pos5 + LOCUS_PADDING)
    tss_dist = fusion_tss_distance((end5, median5), gene_strand, gene_tss)
    forward = ((gene_strand == '+' and bounds5.pos5 < bounds5.pos3)
               or (gene_strand == '-' and bounds5.pos5 > bounds5.pos3))
    if not forward or (max_dist_to_tss is not None and (tss_dist is None or tss_dist > max_dist_to_tss)):
        return False, None
    return True, -1 if tss_dist is None else tss_dist


def _largest_cluster_near_zero(gaps):
    """Is the largest cluster of a junction's read gaps, each within 10 bases of the
    next, strictly larger than the others and centred within 10 bases of 0: most
    reads support the same junction with their pieces abutting, though others overlap
    more, as SMARCC1--EMCN in MCF7, where 14 of 36 reads' pieces abut and the rest
    have their SMARCC1 piece run on 125 or 400 bases into the sequence the EMCN
    piece aligns"""
    gaps = sorted(gaps)
    clusters = [[gaps[0]]]
    for gap in gaps[1:]:
        if gap - clusters[-1][-1] <= 10:
            clusters[-1].append(gap)
        else:
            clusters.append([gap])
    clusters.sort(key=len, reverse=True)
    return abs(median(clusters[0])) <= 10 and (len(clusters) == 1 or len(clusters[0]) > len(clusters[1]))


def breakpoints_consistent(read_gaps):
    """do the reads' pieces have few gaps between them, or very consistent ones, or
    does the largest cluster of reads have pieces that abut, at every junction
    (_largest_cluster_near_zero).  Gaps are mostly segmentation artifacts, and
    overlaps of more than microhomology mostly paralogs and template switching"""
    spacings = []
    for gaps in read_gaps:
        gaps = sorted(gaps)
        spacing = [gaps[i] - gaps[i - 1] for i in range(1, len(gaps))]
        # a single supporting read gives no consecutive differences,
        # and median([]) raises.  One read matches itself
        spacings.append(median(spacing) if len(spacing) > 0 else 0)
    return max([abs(median(x)) for x in read_gaps]) <= 10 \
        or (max([abs(min(x)) for x in read_gaps]) <= 10 and max(spacings) <= 3) \
        or all(_largest_cluster_near_zero(gaps) for gaps in read_gaps)


def call_fusion(fusion_genes, reads, read_to_pieces, genetoinfo, chroms, max_dist_to_tss):
    "the fusion as a PrelimFusion, or None if it fails a check"
    num_loci = len(fusion_genes)
    good_reads, read_gaps, piece_ends = fusion_read_positions(reads, read_to_pieces, num_loci)
    # the typical 5' end of the reads, for the TSS distance with the most upstream one.
    # A few reads starting further upstream than the rest set that one: in MCF7,
    # ESR1--CCDC170's reads mostly start at an annotated ESR1 TSS, but 3 start 14 kb
    # upstream, 19 kb from the nearest annotated start upstream of them
    median5 = median(piece_ends[0].starts)
    bounds = locus_bounds(piece_ends)
    if fusion_genes[0] not in genetoinfo:
        return None
    passes, tss_dist = tss_check(genetoinfo[fusion_genes[0]], bounds[0], median5, max_dist_to_tss)
    if not passes or not breakpoints_consistent(read_gaps):
        return None
    pieces = tuple(GenePiece(fusion_genes[i], chroms[i], bounds[i].pos5, bounds[i].pos3)
                   for i in range(num_loci))
    return PrelimFusion(set(good_reads), tss_dist, read_gaps, pieces)


def _num_genes(pieces):
    "the number of distinct genes or non-genic loci of a read's pieces"
    return len({piece.gene for piece in pieces})


def _query_span(piece):
    "the read bases a piece aligns, in query order"
    return PosRange(min(piece.start.qpos, piece.end.qpos), max(piece.start.qpos, piece.end.qpos))


def _singly_aligned(pieces):
    "the number of read bases in exactly one of a read's pieces"
    spans = [_query_span(piece) for piece in pieces]
    edges = sorted(edge for span in spans for edge in ((span.start, 1), (span.end, -1)))
    total, depth, prev = 0, 0, 0
    for pos, step in edges:
        if depth == 1:
            total += pos - prev
        depth += step
        prev = pos
    return total


def _use_transcript_pieces(transcript_pieces, genome_pieces):
    """a read's transcript pieces over its genome ones if they give it more genes and
    explain as much of the read, by bases aligned once, not left unaligned or aligned
    twice: a 3-gene fusion's short middle exon, which the genome alignment missed or
    aligned as part of the piece before it, rather than a short alignment to another
    gene of sequence the genome alignment put in one piece"""
    return _num_genes(transcript_pieces) > _num_genes(genome_pieces) and \
        _singly_aligned(transcript_pieces) >= _singly_aligned(genome_pieces)


def id_chimeras(genome_bam, annot, min_support, usage, max_loci=10, max_dist_to_tss=None, max_partners=4,
                transcriptome_bam=None, min_mapq=0, transcriptome_reads=None):
    """The preliminary fusions of the chimeric reads of the genome alignment and, if
    given, of the alignment to annotated transcripts (of transcriptome_reads), as one
    set of reads: each read's genome pieces, or its transcript ones if they give it
    more genes and explain as much of the read, as a 3-gene fusion's short middle exon
    the genome alignment missed (_use_transcript_pieces).
    The transcript alignment can split a read into more pieces of one gene, aligned to
    different transcripts, so the pieces alone do not determine it.  Reads are grouped into
    fusions by reads_by_genes, and min_support and the filters apply to each fusion's
    reads from both alignments together.  annot is flair fusion's Annotation.
    Returns the fusions' genes joined by __ -> their PrelimFusion (call_fusion)."""
    sharing = exon_sharing_genes(annot.chrom_to_gene_pos, annot.gene_to_all_exons)

    # each read's pieces, from the alignment to transcripts, then the genome alignment
    read_to_pieces = {}
    low_quality, foldbacks = set(), set()
    if transcriptome_bam is not None:
        piece_of = partial(transcriptomic_piece, genetoinfo=annot.genetoinfo, intronLocs=annot.intronLocs,
                           intronToGenome=annot.intronToGenome, sharing=sharing,
                           gene_to_all_exons=annot.gene_to_all_exons)
        read_to_pieces, low = read_pieces('transcriptomic', transcriptome_bam, piece_of, min_mapq,
                                          transcriptome_reads)
        low_quality |= low
        foldbacks |= drop_foldbacks('transcriptomic', read_to_pieces)
    piece_of = partial(genomic_piece, chrom_to_gene_pos=annot.chrom_to_gene_pos,
                       gene_to_all_exons=annot.gene_to_all_exons, juncs_to_gene=annot.juncs_to_gene,
                       sharing=sharing, genetoinfo=annot.genetoinfo)
    read_to_genome_pieces, low = read_pieces('genomic', genome_bam, piece_of, min_mapq, None)
    low_quality |= low
    foldbacks |= drop_foldbacks('genomic', read_to_genome_pieces)

    # the genome pieces take precedence unless the transcript ones find a gene they missed
    for read, genome_pieces in read_to_genome_pieces.items():
        if read not in read_to_pieces or not _use_transcript_pieces(read_to_pieces[read], genome_pieces):
            read_to_pieces[read] = genome_pieces
    num_from_genome = sum(read_to_pieces[read] is genome_pieces for read, genome_pieces in read_to_genome_pieces.items())
    logging.info(f'chimeric reads: {num_from_genome} with pieces from the genome alignment, '
                 f'{len(read_to_pieces) - num_from_genome} from the alignment to transcripts')

    # a read left out of one alignment's pieces and kept from the other's is not
    # dropped.  A read can be in both sets, a fold-back in the alignment to
    # transcripts and below MAPQ in the genome alignment, and is counted once, for
    # the first reason, as an intake stage counts an alignment once
    kept = set(read_to_pieces)
    low = low_quality - kept
    folded = foldbacks - kept - low
    usage.entered(read_usage.CHIMERA_INTAKE, len(kept) + len(low) + len(folded))
    usage.discard_reads(read_usage.CHIMERA_INTAKE, read_usage.LOW_QUALITY,
                        sorted(low), detail=f'below MAPQ {min_mapq}')
    usage.discard_reads(read_usage.CHIMERA_INTAKE, read_usage.FOLDBACK, sorted(folded))
    usage.left(read_usage.CHIMERA_INTAKE, len(kept))

    # reads grouped into fusions by their genes, each fusion then filtered as a whole
    genes_to_reads = reads_by_genes(read_to_pieces, annot.gene_to_all_exons, max_loci)
    usage.entered(read_usage.FUSION_GROUPING, len(kept))
    grouped = {read for reads in genes_to_reads.values() for read in reads}
    usage.discard_reads(read_usage.FUSION_GROUPING, read_usage.NOT_A_FUSION_CANDIDATE,
                        sorted(kept - grouped))
    supported = set(genes for genes, reads in genes_to_reads.items() if len(reads) >= min_support)
    for genes, reads in genes_to_reads.items():
        if genes not in supported:
            usage.discard_reads(read_usage.FUSION_GROUPING, read_usage.BELOW_MIN_SUPPORT, reads,
                                detail=f"{len(reads)} reads of {'__'.join(str(g) for g in genes)}, "
                                       f'below {min_support}')
    gene_to_partners = fusion_partners(supported, annot.gene_to_paralogs)
    prelim_fusions = {}
    called = 0
    # in gene order, not the order a set of gene tuples is iterated in: the rows of
    # the preliminary BED, the contigs of the synthetic genome and the transcript ids
    # of its annotation follow it, and differed between runs of the same data
    for fusion_genes in sorted(supported, key=lambda genes: tuple(str(g) for g in genes)):
        fusion_name = '__'.join(str(g) for g in fusion_genes)
        chroms = [annot.genetoinfo[g].chrom if g in annot.genetoinfo else g.split(':')[0] for g in fusion_genes]
        if identify_fusion_problems(fusion_genes, gene_to_partners, max_partners, annot.genetoname,
                                    annot.gene_to_paralogs, chroms):
            prelim = call_fusion(fusion_genes, genes_to_reads[fusion_genes], read_to_pieces, annot.genetoinfo,
                                 chroms, max_dist_to_tss)
            if prelim is not None:
                prelim_fusions[fusion_name] = prelim
                called += len(genes_to_reads[fusion_genes])
            else:
                usage.discard_reads(read_usage.FUSION_GROUPING, read_usage.NO_FUSION_CALLED,
                                    genes_to_reads[fusion_genes],
                                    detail=f'no breakpoint called for {fusion_name}')
        else:
            usage.discard_reads(read_usage.FUSION_GROUPING, read_usage.TOO_MANY_PARTNERS,
                                genes_to_reads[fusion_genes], detail=f'of {fusion_name}')
    usage.left(read_usage.FUSION_GROUPING, called)
    return prelim_fusions
