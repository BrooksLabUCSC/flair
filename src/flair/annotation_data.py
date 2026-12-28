"""External gene annotation data loaded from GTF.

Provides indexed lookups for junction-to-gene mapping, gene strand,
transcript exon structure, and single-exon gene tracking.  Used by
flair_transcriptome and flair_spliceevents for read correction, gene
assignment, and isoform filtering.
"""

from bisect import bisect_left
from typing import NamedTuple
from flair import FlairInputDataError, PosRange
from flair.interval_index import IntervalIndex
from flair.isoform_data import Exon, exons_to_juncs, merge_intervals


class TerminalEnd(NamedTuple):
    """a confirmed genomic end of an annotated transcript, with the splice site of the
    terminal exon it is in: what has_transcript_end matches a candidate's end against"""
    splice_site: int
    pos: int


class AnnotData(object):
    def __init__(self):
        # map of (transcript_id, gene_id) -> tuple of Exon
        self.transcript_to_exons = {}

        # list of (transcript_id, gene_id, strand)
        self.transcripts = []

        # map of transcript_id -> gene_id, so that a transcript id read back from an
        # alignment target names its gene without the gene being part of the id
        self.transcript_to_gene = {}

        # map of gene_id -> number of transcripts
        self.gene_to_num_transcripts = {}

        # map of junction chain tuple -> (transcript_id, gene_id)
        self.juncchain_to_transcript = {}

        # map of Junc -> set of (transcript_id, gene_id)
        self.junc_to_gene = {}

        # map of splice site position (a junction start or end) -> set of gene_id
        self.splice_site_to_genes = {}

        # single-exon annotations by strand: {'+': [], '-': []}
        # each entry is Exon(start, end, gene_id), sorted by position
        self.all_annot_se = {'+': [], '-': []}

        # the same annotations by strand, indexed by range, for the single-exon gene
        # assignment of gene_identification.  Built when the annotation is loaded, so
        # workers forked afterwards share it
        self.annot_se_index = {'+': IntervalIndex(), '-': IntervalIndex()}

        # map of strand -> gene_id -> the disjoint ranges of the gene's single-exon
        # transcripts, built with the index rather than on every lookup
        self.unspliced_exons = {'+': {}, '-': {}}

        # map of strand -> gene_id -> the exons of the gene's spliced transcripts.
        # A set of Exon while the annotation is read, then the disjoint (start, end)
        # of merge_intervals, so that the bases a gene covers are counted without the
        # union being rebuilt on every lookup
        # FIXME: why is strand needed here
        self.spliced_exons = {'+': {}, '-': {}}

        # map of gene_id -> set of Junc
        self.gene_to_annot_juncs = {}

        # map of gene_id -> strand
        self.gene_to_strand = {}

        # map of gene_id -> gene_name, of the genes the annotation names
        self.gene_to_name = {}

        # map of gene_id -> tuple of sorted exon coordinate tuples
        # union of all exons across all transcripts in the gene
        self.gene_to_exons = {}

        # map of Junc -> gene_id (single value, the last gene read replaces earlier ones)
        # used by spliceevents for simple junction-to-gene lookup
        self.junc_to_gene_id = {}

        # gene_id -> strand -> set of CDS start positions (start codon start on +,
        # end on -), by the strand of the transcripts they come from
        self.gene_to_cds_starts = {}

        self.transcript_to_nmd_except = {}

        self.start_codon_count = 0

        # annotated transcripts' genomic start and end, for keeping subset isoforms
        # that match them: strand -> sorted list of (start, end), only for
        # transcripts whose tags do not record that an end wasn't found
        self.transcript_ends = {'+': [], '-': []}
        # each side's confirmed ends on its own, for a subset isoform truncated on
        # one side, with the splice site of the terminal exon there: (strand, side)
        # -> sorted (splice site, genomic start (side 0) or end (side 1)) of spliced
        # basic transcripts.  Only basic ones: other transcripts, retained_intron
        # ones especially, are often fragments whose ends aren't the transcript's,
        # though their tags do not record it
        self.confirmed_terminal_ends = {}

    def index_single_exon_annots(self):
        """index the single-exon annotations of each strand by range, and merge each
        gene's, once the annotation is loaded, for gene_identification"""
        for strand, annot_exons in self.all_annot_se.items():
            by_gene = {}
            for annot_exon in annot_exons:
                self.annot_se_index[strand].add(annot_exon.start, annot_exon.end, annot_exon)
                by_gene.setdefault(annot_exon.name, []).append((annot_exon.start, annot_exon.end))
            self.annot_se_index[strand].build()
            self.unspliced_exons[strand] = {gene_id: merge_intervals(intervals)
                                            for gene_id, intervals in by_gene.items()}

    def has_transcript_ends(self, strand, start, end, window):
        """does an annotated transcript on strand, with both ends confirmed, start
        and end within window of start and end"""
        ends = self.transcript_ends[strand]
        i = bisect_left(ends, (start - window,))
        while i < len(ends) and ends[i].start <= start + window:
            if abs(ends[i].end - end) <= window:
                return True
            i += 1
        return False

    def has_transcript_end(self, strand, side, splice_site, pos, window, ss_window):
        """does an annotated transcript on strand, whose first (side 0) or last
        (side 1) exon has a splice site within ss_window of splice_site, have a
        confirmed genomic start or end there within window of pos"""
        ends = self.confirmed_terminal_ends.get((strand, side), [])
        i = bisect_left(ends, (splice_site - ss_window,))
        while i < len(ends) and ends[i].splice_site <= splice_site + ss_window:
            if abs(ends[i].pos - pos) <= window:
                return True
            i += 1
        return False


def _check_transcript_strand(trans, gtf_file):
    """flair keeps annotations per strand, so an unstranded transcript has nowhere
    to go; gtf_io accepts '.' for the features that take it."""
    if trans.strand not in ('+', '-'):
        raise FlairInputDataError(
            f"{gtf_file}: transcript {trans.transcript_id} has strand '{trans.strand}'; "
            "flair needs + or - on every transcript of an annotation, so give the record "
            "a strand or drop it from the GTF")


def annot_data_from_gtf(gtf_data, region):
    """Build AnnotData for a region from a pre-partitioned GtfData object.  Every
    transcript of gtf_data is kept, whatever region is given, so a caller that needs the
    annotation of a cluster must pass gtf_data.subset_for_region() for it; see
    dev/design/clusters-and-partitions.md"""
    annots = AnnotData()
    if gtf_data is None:
        return annots
    region_map = {region: annots}
    for trans in gtf_data.transcripts:
        if len(trans.exons) > 0:
            _check_transcript_strand(trans, gtf_data.gtf_file)
            _process_transcript(annots, region, region_map, trans)
    # finalize gene_to_exons as sorted tuples
    for gene_id in annots.gene_to_exons:
        annots.gene_to_exons[gene_id] = tuple(sorted(annots.gene_to_exons[gene_id]))
    # and each gene's spliced exons as disjoint ranges, once rather than on every
    # gene assignment (get_spliced_exon_overlaps)
    for by_gene in annots.spliced_exons.values():
        for gene_id in by_gene:
            by_gene[gene_id] = merge_intervals((exon.start, exon.end) for exon in by_gene[gene_id])
    # once, not once per transcript, which made annotation loading quadratic.  The
    # binary search over these needs them sorted
    for se_strand in ('+', '-'):
        annots.all_annot_se[se_strand] = sorted(annots.all_annot_se[se_strand])
        annots.transcript_ends[se_strand].sort()
    annots.index_single_exon_annots()
    for ends in annots.confirmed_terminal_ends.values():
        ends.sort()
    return annots

class AnnotsByChrom:
    """An annotation's AnnotData for a chromosome, from its parsed GTF (GtfData), made
    when first requested, as a flair transcriptome partition makes it for its region.

    The last KEPT_CHROMS are kept: a run works through the isoforms in position order,
    so it requests one chromosome at a time, and keeping every one it had touched
    retained a whole genome's gene exon sets and junction maps beside the GtfData they are
    built from.  More than one, since a fusion isoform has pieces on two."""

    # chromosomes whose AnnotData is kept, the one in hand and those of a fusion's pieces
    KEPT_CHROMS = 3

    def __init__(self, gtf_data):
        self.gtf_data = gtf_data
        self.by_chrom = {}

    def get(self, chrom):
        if chrom in self.by_chrom:
            # back to the most recently used end
            self.by_chrom[chrom] = self.by_chrom.pop(chrom)
        else:
            self.by_chrom[chrom] = annot_data_from_gtf(self.gtf_data.subset_for_region(chrom, 0, 2 ** 62), chrom)
            if len(self.by_chrom) > self.KEPT_CHROMS:
                del self.by_chrom[next(iter(self.by_chrom))]
        return self.by_chrom[chrom]


def _process_transcript(annots, region, region_map, trans):
    exons = [Exon(exon.start, exon.end) for exon in trans.exons]
    sorted_exons = sorted(exons)
    t_start = sorted_exons[0].start
    t_end = sorted_exons[-1].end
    if trans.gene_name:
        annots.gene_to_name[trans.gene_id] = trans.gene_name
    _save_transcript_annot(trans.transcript_id, trans.gene_id, region,
                           region_map, t_start, t_end, trans.strand, sorted_exons,
                           trans.attrs['tag'], trans.start_codon)

def _save_cds_starts(gene_id, start_codon, strand, annots):
    """a transcript's CDS start, by gene and the transcript's strand, so an isoform
    only takes start codons on its own strand (get_annot_start_codons)"""
    starts_by_strand = annots.gene_to_cds_starts.setdefault(gene_id, {})
    if start_codon is not None:
        annots.start_codon_count += 1
        starts_by_strand.setdefault(strand, set()).add(start_codon.start if strand == '+' else start_codon.end)

def _save_junc_chain(annots, chain, transcript_id, gene_id):
    """the transcript a junction chain names.  Two annotated transcripts can have the
    same junctions and different ends: the first by transcript id is kept, so the
    isoform built from those junctions is named after the same one in every run"""
    named = annots.juncchain_to_transcript.get(chain)
    if (named is None) or (transcript_id < named[0]):
        annots.juncchain_to_transcript[chain] = (transcript_id, gene_id)


def _save_spliced_transcript_info(gene_id, t_exons, juncs, transcript_id, strand, annots):
    if gene_id not in annots.spliced_exons[strand]:
        annots.spliced_exons[strand][gene_id] = set()
    annots.spliced_exons[strand][gene_id].update(set(t_exons))
    _save_junc_chain(annots, tuple(juncs), transcript_id, gene_id)
    if gene_id not in annots.gene_to_annot_juncs:
        annots.gene_to_annot_juncs[gene_id] = set()
    for j in juncs:
        if j not in annots.junc_to_gene:
            annots.junc_to_gene[j] = set()
        annots.junc_to_gene[j].add((transcript_id, gene_id))
        annots.junc_to_gene_id[j] = gene_id
        annots.gene_to_annot_juncs[gene_id].add(j)
        for site in (j.start, j.end):
            if site not in annots.splice_site_to_genes:
                annots.splice_site_to_genes[site] = set()
            annots.splice_site_to_genes[site].add(gene_id)


# GENCODE tags for a transcript end that couldn't be confirmed, the 5' (start)
# and 3' (end) of the mRNA
_MRNA_START_NOT_FOUND_TAG = 'mRNA_start_NF'
_MRNA_END_NOT_FOUND_TAG = 'mRNA_end_NF'


_BASIC_TAG = 'basic'


def _save_transcript_ends(annots, strand, t_start, t_end, transcript_tags, t_exons=None):
    """record the transcript's ends, unless its tags record that they weren't found: both
    together, and for a spliced transcript, each by its terminal exon's splice site"""
    five_prime_found = _MRNA_START_NOT_FOUND_TAG not in transcript_tags
    three_prime_found = _MRNA_END_NOT_FOUND_TAG not in transcript_tags
    if five_prime_found and three_prime_found:
        annots.transcript_ends[strand].append(PosRange(t_start, t_end))
    if t_exons is not None and len(t_exons) > 1 and _BASIC_TAG in transcript_tags:
        # the genomic start is the 5' end on +, the 3' end on -
        if (five_prime_found if strand == '+' else three_prime_found):
            annots.confirmed_terminal_ends.setdefault((strand, 0), []).append(
                TerminalEnd(t_exons[0].end, t_start))
        if (three_prime_found if strand == '+' else five_prime_found):
            annots.confirmed_terminal_ends.setdefault((strand, 1), []).append(
                TerminalEnd(t_exons[-1].start, t_end))

def _save_transcript_annot(transcript_id, gene_id, region, region_map, t_start, t_end,
                           strand, t_exons, transcript_tags, start_codon):
    # region is a SeqRegion object
    annots = region_map[region]

    _save_cds_starts(gene_id, start_codon, strand, annots)
    annots.transcript_to_nmd_except[transcript_id] = False
    if 'NMD_exception' in transcript_tags:
        annots.transcript_to_nmd_except[transcript_id] = True

    _save_transcript_ends(annots, strand, t_start, t_end, transcript_tags, t_exons)
    annots.transcript_to_exons[(transcript_id, gene_id)] = tuple(t_exons)
    juncs = exons_to_juncs(t_exons)
    annots.transcripts.append((transcript_id, gene_id, strand))
    prev_gene = annots.transcript_to_gene.get(transcript_id)
    if (prev_gene is not None) and (prev_gene != gene_id):
        raise FlairInputDataError(
            f"transcript {transcript_id} is in two genes, {prev_gene} and {gene_id}; "
            "transcript ids must be unique across genes, since alignment targets are "
            "named by them")
    annots.transcript_to_gene[transcript_id] = gene_id
    annots.gene_to_num_transcripts[gene_id] = annots.gene_to_num_transcripts.get(gene_id, 0) + 1
    if gene_id not in annots.gene_to_strand:
        annots.gene_to_strand[gene_id] = strand
    # accumulate exons per gene (as coordinate tuples for spliceevents compatibility)
    exon_coords = set((e.start, e.end) for e in t_exons)
    if gene_id not in annots.gene_to_exons:
        annots.gene_to_exons[gene_id] = exon_coords
    else:
        annots.gene_to_exons[gene_id].update(exon_coords)
    if len(juncs) == 0:
        annots.all_annot_se[strand].append(Exon(t_start, t_end, gene_id))
    else:
        _save_spliced_transcript_info(gene_id, t_exons, juncs, transcript_id, strand, annots)
