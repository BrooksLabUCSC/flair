"""Reads corrected to junction chains, per sample and region: their genes, the
fragments of first and last exons among their unspliced reads, and the files
passing them to event calling.  Used by flair spliceevents"""

import os
import os.path as osp
import shutil
import pysam
from collections import namedtuple
from flair.read_processing import fetch_reads, generate_genomic_alignment_read_to_clipping_file
from flair import read_usage
from flair.read_correction import filter_correct_group_reads
from flair.annotation_alignment import identify_good_match_to_annot
from flair.junction_correct import UNKNOWN_STRAND
from flair.gene_identification import get_gene_name_firstpass, get_gene_name_unknown_strand
from flair import PosRange
from flair.isoform_data import Junc
from flair.interval_index import IntervalIndex
from flair.spliceevents_events import lies_left
from flair import read_chains_tsv
from flair.read_chains_tsv import read_chains_writer


def _correct_from_alignments(bam_file, temp_prefix, region, annots, genome, windows,
                             junction_corrector, sj_to_ends, usage, *, no_align_to_annot,
                             trust_strand, trust_junctions, quality, keep_supplementary):
    "the region's reads matched to the annotation, then corrected and grouped, into sj_to_ends"
    generate_genomic_alignment_read_to_clipping_file(temp_prefix, bam_file, region.name, region.start,
                                                     region.end, windows)
    read_to_transcript = identify_good_match_to_annot(
        temp_prefix, region, annots, genome, bam_file, no_align_to_annot=no_align_to_annot,
        directRNA=False, trust_strand=trust_strand, fusion_breakpoints=None, windows=windows)
    filter_correct_group_reads(bam_file=bam_file, region=region,
                               read_to_annot_transcript=read_to_transcript,
                               annots=annots, junction_corrector=junction_corrector,
                               genome=genome,
                               quality=quality, keep_sup=keep_supplementary,
                               sj_to_ends=sj_to_ends, usage=usage,
                               allow_outside_range=True,
                               keep_single_exon=True, trust_strand=trust_strand,
                               check_motifs=not trust_junctions, windows=windows)


def _write_region_read_fasta(bam, out, region, windows):
    """the region's primary reads as FASTA, in each read's own orientation; one with
    no SEQ has no sequence to align to the transcripts and is left out"""
    for read in fetch_reads(bam, region.name, region.start, region.end, windows):
        sequence = None if (read.is_secondary or read.is_supplementary) else read.get_forward_sequence()
        if sequence is not None:
            out.write(f'>{read.query_name}\n{sequence}\n')


def correct_sample_reads(region, work_dir, bamfile_name, genome, annots, junction_corrector, *,
                         no_align_to_annot, trust_strand, trust_junctions, quality, keep_supplementary,
                         usage, windows=None):
    """The sample's reads in region, corrected as flair transcriptome corrects them,
    grouped by junction chain: aligned to the annotated transcripts, then their
    junctions corrected, the unspliced reads under no junctions.  Given windows,
    ReadWindows (read_windows), only the reads in them.  The alignment's
    intermediates are written in work_dir, removed after"""
    os.makedirs(work_dir, exist_ok=True)
    temp_prefix = osp.join(work_dir, 'reads')
    # the reads as samtools fasta writes them: primary alignments, in the read's own
    # orientation.  A placed record with no SEQ has none to align to the transcripts,
    # and get_forward_sequence gives None, which was written as the literal None;
    # its junctions are corrected from its alignment either way
    with pysam.AlignmentFile(bamfile_name, 'rb') as bam, open(temp_prefix + '.reads.fasta', 'w') as out:
        _write_region_read_fasta(bam, out, region, windows)
    sj_to_ends = {}
    try:
        with pysam.AlignmentFile(bamfile_name, 'rb') as bam_file:
            _correct_from_alignments(bam_file, temp_prefix, region, annots, genome, windows,
                                     junction_corrector, sj_to_ends, usage,
                                     no_align_to_annot=no_align_to_annot, trust_strand=trust_strand,
                                     trust_junctions=trust_junctions, quality=quality,
                                     keep_supplementary=keep_supplementary)
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)
    return sj_to_ends


# a read's corrected ends, all event calling needs of it beyond its junction chain
ReadEnds = namedtuple('ReadEnds', ('start', 'end'))


def read_usage_path(partition, sample):
    "the file of why a sample's reads in a partition were used or not, BrooksLabUCSC/flair#739"
    return f'{partition.file_prefix}_{sample}.read_usage.tsv'


def read_discards_path(partition, sample):
    "the file naming a sample's reads in a partition that went no further, #739"
    return f'{partition.file_prefix}_{sample}.read_discards.tsv'


def read_chains_path(partition, sample):
    "the file of a sample's corrected reads in a partition, passed from its correction to the region's event calling"
    return f'{partition.file_prefix}_{sample}.read_chains.tsv'


# a sample's corrected junction chain: its annotated genes, 5' to 3', or () for none,
# its junctions, strand, and its reads' ends.  Or its unspliced reads that are
# fragments of one gene, with no junctions, and fragment 'last' for 3' fragments,
# 'first' for 5' (AnnotatedFragmentExons)
class ReadChain(namedtuple('ReadChain', ('genes', 'juncs', 'strand', 'ends', 'fragment'))):
    "the junctions are Juncs, whatever pairs they are built from"

    def __new__(cls, genes, juncs, strand, ends, fragment=''):
        return super().__new__(cls, genes, tuple(Junc(*junc) for junc in juncs), strand, ends, fragment)


def write_read_chains(path, chrom, chains):
    """Write a sample's corrected reads, ReadChains, a row per junction chain
    (read_chains_tsv), whole or not at all, as a rerun with --keep_intermediate skips
    the samples whose file exists"""
    with read_chains_writer(path) as writer:
        for chain in chains:
            writer.writeRow([list(chain.genes), chrom, chain.juncs, chain.strand,
                             [(r.start, r.end) for r in chain.ends], chain.fragment])


def _ranges(field):
    "the comma separated start-end pairs of a field"
    return tuple(PosRange(*(int(x) for x in pair.split('-'))) for pair in field.split(',')) if field else ()


def _read_headerless_chains(path):
    "the read chains of an earlier spliceevents' file, without header or fragments"
    chains = []
    with open(path) as fh:
        _read_chain_lines(fh, chains)
    return chains


def _read_chain_lines(fh, chains):
    "each line of an open headerless chain file, read into chains"
    for line in fh:
        genes, _, juncs, strand, ends, *fragment = line.rstrip('\n').split('\t')
        chains.append(ReadChain(tuple(genes.split(',')) if genes else (), _ranges(juncs), strand,
                                [ReadEnds(*pair) for pair in _ranges(ends)], *fragment))


def read_read_chains(path):
    """a sample's corrected reads from write_read_chains, ReadChains; of an earlier
    version's files, without header or fragments, too"""
    with open(path) as fh:
        if not fh.readline().startswith('\t'.join(read_chains_tsv.COLUMNS[:2])):
            return _read_headerless_chains(path)
    return [ReadChain(tuple(row.genes), row.juncs, row.strand, [ReadEnds(*pair) for pair in row.ends], row.fragment)
            for row in read_chains_tsv.ReadChainsReader(path)]


def annotated_genes(isoform, annots):
    """A corrected junction chain's annotated genes, 5' to 3', and its strand, as
    flair transcriptome finds them (gene_identification): () if it has none, and a
    strand of None for a chain of unknown strand that no gene gives one"""
    if isoform.strand == UNKNOWN_STRAND:
        genes, _, strand = get_gene_name_unknown_strand(isoform, annots)
        if genes is None:
            return (), None
    else:
        genes, _ = get_gene_name_firstpass(isoform, annots)
        if genes is None:
            return (), isoform.strand
        strand = annots.gene_to_strand[genes[0]]
    # a readthrough's genes in the order it reads them
    return tuple(sorted(genes, key=lambda g: annots.gene_to_exons[g][0][0], reverse=(strand == '-'))), strand


def fragment_chains(reads, fragment_exons, trust_strand, usage):
    """the unspliced reads that are fragments of one gene (AnnotatedFragmentExons), as a ReadChain
    per gene and kind, counting into usage the reads that are a fragment of none"""
    by_fragment, of_no_exon = {}, []
    for read in reads:
        found = fragment_exons.fragment(read.start, read.end, read.strand if trust_strand else None)
        if found is None:
            of_no_exon.append(read.name)
        else:
            by_fragment.setdefault(found, []).append(ReadEnds(read.start, read.end))
    usage.discard_reads(read_usage.GROUPING, read_usage.NOT_A_TERMINAL_EXON_FRAGMENT, of_no_exon)
    return [ReadChain((gene,), (), strand, ends, kind) for (kind, gene, strand), ends in sorted(by_fragment.items())]


def sample_read_chains(region, work_dir, bamfile_name, genome, junction_corrector, annots, terminal_exons, *,
                       no_align_to_annot, trust_strand, trust_junctions, quality, keep_supplementary,
                       usage, windows=None):
    """A sample's reads in region, corrected and grouped into junction chains with
    their annotated genes, and the unspliced reads that are fragments of one gene's
    first or last exons, terminal_exons; the chains of no annotated gene get novel
    genes in event calling, over all samples.  The alignment's intermediates go in
    work_dir"""
    sj_to_ends = correct_sample_reads(region, work_dir, bamfile_name, genome, annots, junction_corrector,
                                      no_align_to_annot=no_align_to_annot, trust_strand=trust_strand,
                                      trust_junctions=trust_junctions, quality=quality,
                                      keep_supplementary=keep_supplementary, usage=usage,
                                      windows=windows)
    fragment_exons = AnnotatedFragmentExons(terminal_exons, annots)
    chains = []
    usage.entered(read_usage.GROUPING, sum(isoform.num_reads for isoform in sj_to_ends.values()))
    for (_, juncs), isoform in sj_to_ends.items():
        if len(juncs) > 0:
            genes, strand = annotated_genes(isoform, annots)
            if strand is None:
                usage.discard_reads(read_usage.GROUPING, read_usage.STRAND_UNRESOLVED,
                                    (read.name for read in isoform.reads),
                                    detail=read_usage.isoform_label(isoform))
            else:
                chains.append(ReadChain(genes, tuple(juncs), strand, isoform.reads))
        else:
            chains.extend(fragment_chains(isoform.reads, fragment_exons, trust_strand, usage))
    usage.left(read_usage.GROUPING, sum(len(chain.ends) for chain in chains))
    return chains


# an exon's first or last exon by kind: 'first' or 'last', strand, start, end, gene
AnnotatedTerminalExon = namedtuple('AnnotatedTerminalExon', ('kind', 'strand', 'start', 'end', 'gene'))


def annotated_terminal_exons(transcripts):
    """chrom -> the first and last exons, AnnotatedTerminalExons, of the spliced transcripts, as
    of GENCODE basic, whose first and last exons are real ones"""
    exons_by_chrom = {}
    for trans in transcripts:
        exons = sorted((exon.start, exon.end) for exon in trans.exons)
        if len(exons) > 1:
            first, last = (exons[0], exons[-1]) if trans.strand == '+' else (exons[-1], exons[0])
            terminal = exons_by_chrom.setdefault(trans.chrom, set())
            terminal.add(AnnotatedTerminalExon('first', trans.strand, *first, trans.gene_id))
            terminal.add(AnnotatedTerminalExon('last', trans.strand, *last, trans.gene_id))
    return {chrom: sorted(exons) for chrom, exons in exons_by_chrom.items()}


def annotated_terminal_splice_sites(terminal_exons):
    """chrom -> strand -> the splice sites, sorted, of terminal_exons' first exons, and
    of their last exons, which mark alternative first and last exons.  By strand, not
    gene, so they don't depend on the reads' genes"""
    afe_ss, ale_ss = {}, {}
    for chrom, exons in terminal_exons.items():
        for sites in (afe_ss, ale_ss):
            sites[chrom] = {'+': set(), '-': set()}
        for exon in exons:
            # the splice site of a first exon is its 3' end, of a last exon its 5' end
            exon_left = lies_left(exon.kind == 'first', exon.strand)
            site = exon.end if exon_left else exon.start
            (afe_ss if exon.kind == 'first' else ale_ss)[chrom][exon.strand].add(site)
    return tuple({chrom: {strand: sorted(strand_sites) for strand, strand_sites in by_strand.items()}
                  for chrom, by_strand in sites.items()} for sites in (afe_ss, ale_ss))


# how far past its splice site, into the intron, the end of an unspliced read in a
# first or last exon may be, as flair transcriptome's --end_window
FRAGMENT_SPLICE_SITE_WINDOW = 100


class AnnotatedFragmentExons:
    """The annotated first and last exons of a region, and the exons of all its genes,
    to tell the unspliced reads that are fragments of a gene's transcripts: in a last
    exon, a 3' fragment, whose end is a transcript's end, or in a first exon, a 5'
    fragment, whose start is a transcript's start"""
    def __init__(self, terminal_exons, annots):
        self.terminal = IntervalIndex()
        for exon in terminal_exons:
            self.terminal.add(exon.start, exon.end, exon)
        # each gene's exons, merged, so the bases a read shares with a gene count once
        self.exons = IntervalIndex()
        for gene, exons in annots.gene_to_exons.items():
            strand = annots.gene_to_strand[gene]
            merged = []
            for start, end in sorted(exons):
                if merged and start <= merged[-1].end:
                    merged[-1] = PosRange(merged[-1].start, max(merged[-1].end, end))
                else:
                    merged.append(PosRange(start, end))
            for exon in merged:
                self.exons.add(exon.start, exon.end, (gene, strand, exon.start, exon.end))

    def fragment(self, start, end, strand=None):
        """('last' or 'first', gene, strand) of an unspliced read, or None: of the genes
        whose exons overlap the read, the one sharing the most bases with it, if that's
        one gene, and the read's end at its splice site, its 5' end in a last exon or
        its 3' end in a first, lies in the exon or within FRAGMENT_SPLICE_SITE_WINDOW
        past the site, while its other end may run past the transcript's end.  Given
        strand, the read's trusted strand, only the genes on it; otherwise the genes of
        both strands, as an unspliced read's strand isn't known"""
        shared = {}
        for gene, gene_strand, exon_start, exon_end in self.exons.overlap(start, end):
            if strand in (None, gene_strand):
                key = (gene, gene_strand)
                shared[key] = shared.get(key, 0) + min(end, exon_end) - max(start, exon_start)
        if len(shared) == 0:
            return None
        most = max(shared.values())
        best = [key for key, bases in shared.items() if bases == most]
        if len(best) != 1:
            return None
        gene, gene_strand = best[0]
        found = set()
        for exon in self.terminal.overlap(start, end, slack=FRAGMENT_SPLICE_SITE_WINDOW):
            if exon.gene == gene:
                # a first exon is upstream of its splice site, a last exon downstream
                if lies_left(exon.kind == 'first', exon.strand):  # the splice site is the exon's end
                    at_site = exon.start < end <= exon.end + FRAGMENT_SPLICE_SITE_WINDOW
                else:
                    at_site = exon.start - FRAGMENT_SPLICE_SITE_WINDOW <= start < exon.end
                if at_site:
                    found.add(exon.kind)
        if len(found) != 1:
            return None
        return found.pop(), gene, gene_strand
