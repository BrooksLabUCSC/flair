#! /usr/bin/env python3

import os
import time
import pysam
import shutil
import itertools
import logging
from bisect import bisect_right
from contextlib import ExitStack
from dataclasses import dataclass
from typing import NamedTuple
from flair import FlairInputDataError, PosRange
from flair.counts_matrix_tsv import CountsRow, write_counts_matrix
from flair import read_usage
from flair.read_map_tsv import ReadMapReader, ReadMapWriter, check_read_ids_unique
from flair.read_discards_tsv import ReadDiscardsReader, ReadDiscardsWriter, alignment_kind
from flair.read_usage import (READ_DISCARDS_SUFFIX, READ_USAGE_SUFFIX, ReadUsage,
                              combine_discard_files, combine_usage_files, write_usage_rows)
from flair.read_usage_tsv import ReadUsageWriter
from flair.transcript_counts_tsv import TranscriptCountsReader
from flair.sample_info_tsv import SampleInfo, sample_info_path, write_sample_info
from flair.io_utils import GenomeFasta, make_run_temp_dir, read_manifest_rows
from flair.run_checks import check_option_ranges, check_sample_name, precheck, report_result_count
from flair.run_logging import (count_reads_read, plural, report_reads_used, report_task_done,
                               start_task_progress)
from flair.output_compress import compressed_path, open_seekable_output, output_paths
from flair import thread_share
from flair.pycbio.hgdata.bed import BedBlock
from flair.flair_bed import FlairBedReader
from flair.terminal_exon_ends import GeneTerminalExonEnds, NORM_END_EXTRA_LEN
from flair.count_sam_transcripts import (run_count_sam_transcripts, TRUST_ENDS_WINDOW, MINIMAP2_SECONDARY_ALIGNMENTS,
                                         LARGE_INDEL_TOLERANCE, covers_single_exon, covers_terminal_exon)
from flair.annotation_precheck import read_introns, splice_sites_cleanly_aligned
from flair.interval_index import IntervalIndex
from flair.identify_prelim_fusions import needs_transcriptome
from flair.cpm_tsv import cpm_writer
from flair.isoform_data import get_reverse_complement, cigar_clipping
from flair.process_pool import ProcessPool


# the programs a run executes, checked before it starts
PROGRAMS = ('minimap2',)

# batches of loci per thread, for the pool to balance them
BATCHES_PER_THREAD = 8
# a read clipped this much at an end may be a fusion's, as flair fusion's default --min_fragment_size
FUSION_MIN_CLIP = 40

# the direct assignments' lookups over all genes (direct_assignment_chains,
# single_exon_index), and per sample the reads counted for fusions (count_fusions),
# for the batch tasks (set_batch_lookups)
_chains = {}
_single_exon_index = {}
_fusion_reads = []


def set_batch_lookups(chains, se_index, fusion_reads):
    """Give this process the lookups count_batch uses: quantify's own with one thread,
    otherwise each pool worker's, as its initializer.  The pool forks, so they are
    shared, not copied."""
    global _chains, _single_exon_index, _fusion_reads
    _chains, _single_exon_index, _fusion_reads = chains, se_index, fusion_reads

def add_subparser(subparsers):
    desc = "Quantify the expression level of isoforms across samples"
    parser = subparsers.add_parser('quantify', help="Quantify isoform expression",
                                   description=desc)
    required = parser.add_argument_group('required named arguments')
    required.add_argument('--manifest', type=str, required=True,
                          help='tab-separated file of the samples, a line each of four fields: sample id, condition, '
                               "batch, and the sample's reads aligned to the genome as a sorted, indexed BAM.  Blank "
                               "lines and lines starting with '#' are skipped; each sample id once")
    required.add_argument('-g', '--genome', type=str, required=True,
                          help='FASTA of the genome the reads are aligned to, plain or bgzip, indexed with samtools '
                               'faidx (for a plain FASTA, a .fai is made beside it if missing and the directory is '
                               'writable)')
    required.add_argument('--isoform_bed', type=str, required=True,
                          help='the isoforms to count, a FLAIR isoform BED (the 25 columns of flair transcriptome, '
                               'flair combine and flair fusion), whose fusion isoforms are counted too')
    parser.add_argument('-o', '--output', type=str, default='flair.quantify',
                        help='output file name base for FLAIR quantify (default: %(default)s)')
    parser.add_argument('-t', '--threads', type=int, default=12,
                        help='number of threads: batches of genes counted at once, with minimap2 given any '
                             'left idle (default: %(default)s)')
    parser.add_argument('--trust_ends', action='store_true',
                        help="count a read for a spliced isoform only if its ends are within 50 bp of the isoform's, "
                             'for reads of full-length molecules, as from a protocol with little fragmentation')
    parser.add_argument('--read_discards', action='store_true',
                        help='write the reads this run does not count, <output>.read_discards.tsv: a '
                             'row of a read, the stage that went no further with it and why.  The '
                             'counts of <output>.read_usage.tsv are written whatever this is; this '
                             'names the reads those counts are of.  It is a row per discarded read, which for a '
                             'large library is a large file: run a region while investigating '
                             '(docs/source/understanding-results.rst)')
    parser.add_argument('--generate_map', action='store_true',
                        help="write each sample's reads by isoform, <output>.isoforms.<sample id>.read.map.tsv: a row of "
                             'an isoform and its reads, comma-separated, under a header')
    parser.add_argument('--normalize_ends', action='store_true',
                        help="give each spliced isoform, for counting, the furthest ends of its gene's isoforms with "
                             'terminal exons like its own, so reads are counted whatever their ends; recommended '
                             'when the isoforms of a gene differ only in their ends, and not usable with --trust_ends')
    parser.add_argument('--temp_dir',
                        help='directory for temporary files; each run makes its own directory, named for the '
                             'output, in it, with the reads and isoforms of each batch of genes realigned '
                             '(default: $TMPDIR or the system temporary directory)')
    parser.add_argument('--keep_intermediate', action='store_true',
                        help="keep intermediate and temporary files for debugging, in the run's own directory, "
                             'whose path the run reports: it is in --temp_dir when that is given and in $TMPDIR '
                             'otherwise')
    parser.set_defaults(entry=quantify_cmd)


# what a run writes, so that an input that is one of them is rejected before the run
# starts (precheck).  The read maps, one a sample, are named for samples the manifest
# has not been read for yet, so they are not here
OUTPUT_TEXT_SUFFIXES = ('.isoforms.counts.tsv', '.isoforms.cpm.tsv', '.isoforms.sample_info.tsv',
                        READ_USAGE_SUFFIX, READ_DISCARDS_SUFFIX)


def quantify_cmd(args):
    if args.trust_ends and args.normalize_ends:
        raise FlairInputDataError(
            f"--trust_ends and --normalize_ends cannot be used together: --normalize_ends moves a "
            f"spliced isoform's ends out to the furthest ends of its gene's isoforms, padded by "
            f"{NORM_END_EXTRA_LEN} bases, which is beyond the {TRUST_ENDS_WINDOW} bases --trust_ends "
            f"allows, so every spliced isoform would count zero reads; give one or the other")
    check_option_ranges(args, positive=('threads',))
    precheck(files={'isoform models BED': args.isoform_bed, 'manifest': args.manifest},
             programs=PROGRAMS, genome=args.genome, isoform_beds=(args.isoform_bed,),
             outputs=output_paths(args.output, OUTPUT_TEXT_SUFFIXES))
    quantify(manifest=args.manifest, genome=args.genome, isoform_bed=args.isoform_bed,
             output=args.output, threads=args.threads,
             trust_ends=args.trust_ends, generate_map=args.generate_map,
             read_discards=args.read_discards,
             normalize_ends=args.normalize_ends,
             temp_dir=args.temp_dir, keep_intermediate=args.keep_intermediate)

def load_manifest(manifest):
    """the manifest rows, (id, condition, batch, bam) each (io_utils.read_manifest_rows),
    each bam indexed.  The id, condition and batch fields may contain anything:
    they are written to the sample info file as their own columns rather than being
    joined into the counts column names."""
    sample_data = [tuple(row) for row in read_manifest_rows(
        manifest, (4,), "a sample id, its condition, its batch, and the sample's reads aligned to the genome as a "
        'sorted, indexed BAM', {3: 'reads file'})]
    for sample, group, batch, bamfile in sample_data:
        check_sample_name(sample, where=f'{manifest}: sample')
        with pysam.AlignmentFile(bamfile, 'rb') as bam_file:
            if not bam_file.has_index():
                raise FlairInputDataError(f"{manifest}: sample {sample}'s BAM {bamfile} has no index; make one with "
                                          'samtools index')
    return sample_data

def check_bam_chromosomes(sample_data, gene_data, fusions, isoform_bed):
    """Each sample's BAM has some of the isoforms' chromosomes, so names that differ, as
    chr1 and 1, are an error, not a sample of no reads"""
    chroms = {gene_info.chrom for gene_info in gene_data.values()}
    chroms.update(piece.chrom for pieces in fusions.values() for piece in pieces)
    for sample, group, batch, bamfile in sample_data:
        with pysam.AlignmentFile(bamfile, 'rb') as bam_file:
            if chroms.isdisjoint(bam_file.references):
                raise FlairInputDataError(f"sample {sample}'s BAM {bamfile} has none of the chromosomes of "
                                          f"{isoform_bed}, such as {sorted(chroms)[0]}; its chromosomes are named "
                                          f"as {', '.join(bam_file.references[:3])}")

class GeneData():
    def __init__(self, gene_id, chrom, strand):
        self.gene_id = gene_id
        self.chrom = chrom
        self.strand = strand
        self.left_bound = None
        self.right_bound = None
        self.isoform_beds = []
        # the reads that built the isoforms, from the BED's read_support column, 0
        # where it is empty.  make_batches weighs a gene by it
        self.read_support = 0
        self.terminal_exon_ends = GeneTerminalExonEnds(gene_id)

    def add_isoform_bed(self, isoform):
        self.isoform_beds.append(isoform)
        self.read_support += isoform.read_support or 0
        if self.left_bound is None or isoform.chromStart < self.left_bound:
            self.left_bound = isoform.chromStart
        if self.right_bound is None or isoform.chromEnd > self.right_bound:
            self.right_bound = isoform.chromEnd
        if len(isoform.blocks) > 1:
            self.terminal_exon_ends.add(isoform.blocks[0].start, isoform.blocks[0].end,
                                        isoform.blocks[-1].start, isoform.blocks[-1].end)


def load_isoform_data(isoform_bed):
    """The isoforms by gene, gene id -> GeneData, and fusion isoforms, name -> their
    pieces in pos_in_fusion order.  A fusion's pieces share its name and gene id, on
    any chromosomes and strands, so they aren't in a gene (count_fusions).  A gene's
    isoforms are on one chromosome and strand, and isoform names are unique on a
    chromosome, but for a fusion's pieces."""
    gene_data, fusions = {}, {}
    names = {}
    for bed in FlairBedReader(isoform_bed):
        if bed.pos_in_fusion is not None:
            fusions.setdefault(bed.name, []).append(bed)
        else:
            _add_gene_isoform(isoform_bed, bed, gene_data, names)
    if not gene_data and not fusions:
        raise FlairInputDataError(f'{isoform_bed}: no isoforms')
    _order_fusion_pieces(isoform_bed, fusions, set(names))
    return gene_data, fusions


def _add_gene_isoform(isoform_bed, bed, gene_data, names):
    "add one isoform to its gene, checking that it names a gene and is named once"
    if not bed.gene_id:
        raise FlairInputDataError(f"{isoform_bed}: isoform '{bed.name}' has no gene id (column 13); quantify needs "
                                  'the isoforms of flair transcriptome or flair combine')
    gene_info = gene_data.get(bed.gene_id)
    if gene_info is None:
        gene_info = gene_data[bed.gene_id] = GeneData(bed.gene_id, bed.chrom, bed.strand)
    elif bed.chrom != gene_info.chrom or bed.strand != gene_info.strand:
        raise FlairInputDataError(f"{isoform_bed}: gene id '{bed.gene_id}' has isoforms on {gene_info.chrom} "
                                  f"{gene_info.strand} and on {bed.chrom} {bed.strand}; a gene's isoforms are on one "
                                  'chromosome and strand.  A set from an older flair combine can have such genes: '
                                  'combine the samples again with the current flair combine')
    # isoforms are realigned to and counted by name alone, a batch of genes at a
    # time, so two isoforms of one name anywhere would share a counts row
    if bed.name in names:
        raise FlairInputDataError(f"{isoform_bed}: isoform name '{bed.name}' is used more than once; "
                                  "each isoform of a set must have its own name, whatever its chromosome")
    names[bed.name] = bed.gene_id
    gene_info.add_isoform_bed(bed)

def _order_fusion_pieces(isoform_bed, fusions, other_names):
    "sort each fusion's pieces by pos_in_fusion, 0, 1, ..., and check its name is its own"
    for name, pieces in fusions.items():
        pieces.sort(key=lambda bed: bed.pos_in_fusion)
        if [bed.pos_in_fusion for bed in pieces] != list(range(len(pieces))) or len(pieces) < 2:
            raise FlairInputDataError(f"{isoform_bed}: fusion isoform '{name}' needs pieces with pos_in_fusion 0, 1, ...; "
                                      f"it has {[bed.pos_in_fusion for bed in pieces]}")
        if name in other_names:
            raise FlairInputDataError(f"{isoform_bed}: isoform name '{name}' is both a fusion and another isoform")

def _normalize_isoform_ends(bed, gene_info, genome):
    "one spliced isoform given the ends its gene's isoforms with like terminal exons share"
    bed.chromStart, bed.chromEnd = gene_info.terminal_exon_ends.normalized_ends(
        bed.blocks[0].end, bed.blocks[-1].start, genome.get_reference_length(bed.chrom))
    bed.blocks[0] = BedBlock(bed.chromStart, bed.blocks[0].end)
    bed.blocks[-1] = BedBlock(bed.blocks[-1].start, bed.chromEnd)


def _normalize_gene_ends(gene_info, genome):
    "one gene's spliced isoforms normalized, and the gene's bounds taken over them all"
    for bed in gene_info.isoform_beds:
        if len(bed.blocks) > 1:
            _normalize_isoform_ends(bed, gene_info, genome)
    gene_info.left_bound = min(bed.chromStart for bed in gene_info.isoform_beds)
    gene_info.right_bound = max(bed.chromEnd for bed in gene_info.isoform_beds)


def _normalize_genes_ends(gene_data, genome):
    for gene_info in gene_data.values():
        _normalize_gene_ends(gene_info, genome)


def normalize_isoform_ends(gene_data, genome_file):
    """With --normalize_ends, give each spliced isoform the ends its gene's isoforms
    with terminal exons like its own share (GeneTerminalExonEnds), before batching,
    so the batches' loci and the direct assignments see the isoforms as realigned to"""
    with GenomeFasta(genome_file) as genome:
        _normalize_genes_ends(gene_data, genome)

def gene_weight(gene_info):
    """What a gene costs a batch: its isoforms, which go into the reference the batch
    realigns against, plus the reads that built them, which stand for the reads the
    batch will fetch and realign.  Batching by isoforms alone put a highly expressed
    gene in a batch of its own size on paper and many times that in work.  A BED with
    no read_support column weighs by isoforms, as before."""
    return len(gene_info.isoform_beds) + gene_info.read_support


def make_batches(gene_data, num_batches):
    """The genes in batches realigned together, as dicts of chrom, start and end of
    their loci, the loci as (start, end), the end of the previous batch's last locus
    on the chromosome (prev_end, None for the first), gene ids, and weight
    (gene_weight).  Genes whose spans overlap, a locus, are always in one batch, and
    consecutive loci of a chromosome are grouped up to an even share of the weight
    over num_batches.  A batch takes the reads overlapping its loci (batch_reads),
    as quantify always fetched a gene's reads, but not those starting before
    prev_end, which overlap the previous batch's last locus and are its reads, so each
    read is considered by one batch."""
    by_chrom = {}
    for gene_info in gene_data.values():
        by_chrom.setdefault(gene_info.chrom, []).append(gene_info)
    per_batch = max(1, -(-sum(gene_weight(g) for g in gene_data.values()) // max(1, num_batches)))
    batches = []
    for chrom, genes in by_chrom.items():
        genes.sort(key=lambda g: (g.left_bound, g.right_bound))
        chrom_batches = []
        for locus in _overlapping_loci(genes):
            if chrom_batches and chrom_batches[-1]['weight'] < per_batch:
                batch = chrom_batches[-1]
                batch['end'] = locus.end
                batch['loci'].append(PosRange(locus.start, locus.end))
                batch['gene_ids'].extend(locus.gene_ids)
                batch['weight'] += locus.weight
            else:
                chrom_batches.append({'chrom': chrom, 'start': locus.start, 'end': locus.end,
                                      'loci': [PosRange(locus.start, locus.end)],
                                      'prev_end': chrom_batches[-1]['end'] if chrom_batches else None,
                                      'gene_ids': list(locus.gene_ids), 'weight': locus.weight})
        batches.extend(chrom_batches)
    return batches

@dataclass(slots=True)
class _Locus:
    """A run of overlapping genes of one chromosome, which a batch never splits.  It is
    widened and added to as each further gene is merged into it (_overlapping_loci)."""
    start: int
    end: int
    gene_ids: list
    weight: int


def _overlapping_loci(genes):
    "the genes of one chromosome, in position order, merged into runs that overlap"
    loci = []
    for gene_info in genes:
        if loci and gene_info.left_bound < loci[-1].end:
            loci[-1].end = max(loci[-1].end, gene_info.right_bound)
            loci[-1].gene_ids.append(gene_info.gene_id)
            loci[-1].weight += gene_weight(gene_info)
        else:
            loci.append(_Locus(gene_info.left_bound, gene_info.right_bound, [gene_info.gene_id],
                               gene_weight(gene_info)))
    return loci


def _overlaps_loci(loci, start, end):
    "does start-end overlap any of loci, sorted PosRanges not overlapping each other"
    i = bisect_right(loci, (end, -1)) - 1
    return i >= 0 and loci[i].end > start

def direct_assignment_chains(isoform_beds):
    """The isoforms reads can be assigned to without the realignment, by chromosome and
    junction chain: the spliced isoforms, but not a chain more than one isoform has,
    where the realignment selects between them by their ends.  Fusions' pieces
    aren't genes' isoforms (load_isoform_data)."""
    by_chain = {}
    for bed in isoform_beds:
        if len(bed.blocks) > 1:
            by_chain.setdefault((bed.chrom, tuple((gap.start, gap.end) for gap in bed.getGaps())), []).append(bed)
    return {chain: beds[0] for chain, beds in by_chain.items() if len(beds) == 1}

def _covers_terminal_exons(read, bed, trust_ends):
    """Does a read's genome alignment reach as far into the isoform's first and last
    exons as the realignment requires (covers_terminal_exon).  Only the ends are in
    question, the read's chain being the isoform's, and quantify collects no unique
    sequence boundaries.  splice_sites_cleanly_aligned requires the same bases next
    to the terminal splice sites, so this rejects nothing beyond it now, and keeps
    both paths on one rule if that window changes."""
    first, last = bed.blocks[0], bed.blocks[-1]
    return (covers_terminal_exon(first.end - max(read.reference_start, first.start),
                                 abs(read.reference_start - bed.chromStart), None, trust_ends)
            and covers_terminal_exon(min(read.reference_end, last.end) - last.start,
                                     abs(read.reference_end - bed.chromEnd), None, trust_ends))


def _has_large_indel(read):
    """Is an indel in the read longer than the realignment tolerates.  Where it falls
    in the transcript determines whether it is tolerated (process_cigar), which the
    realignment determines."""
    return any((op in (pysam.CINS, pysam.CDEL)) and (length > LARGE_INDEL_TOLERANCE)
               for op, length in read.cigartuples)


def direct_isoform(read, chains, genome, trust_ends):
    """The isoform a read is assigned to without the realignment, or None: its
    introns are the chain of one isoform (direct_assignment_chains), aligned cleanly
    at their splice sites, as flair transcriptome's direct assignment requires of
    reads, and it reaches into the isoform's terminal exons as far as the
    realignment requires.  Unlike flair transcriptome, the read needn't cover the
    isoform's unique sequence past the exons of an isoform whose chain contains its
    own: a read is full-length for the one isoform with exactly its junctions, so
    that is its isoform, as in the realignment (count_batch).  With trust_ends, its
    ends must also be near the isoform's, as count_sam_transcripts requires.  A
    read with a supplementary alignment, perhaps a fusion's, is realigned, as is one
    the realignment may reject for a large indel."""
    if read.has_tag('SA'):
        return None
    introns = read_introns(read)
    bed = chains.get((read.reference_name, introns))
    if bed is None or not splice_sites_cleanly_aligned(read, introns, genome):
        return None
    if _has_large_indel(read) or not _covers_terminal_exons(read, bed, trust_ends):
        return None
    return bed

def is_realigned_to(bed):
    """Is an isoform in the realignment's reference: spliced isoforms, but not
    single-exon isoforms, whose reads are the unspliced reads (single_exon_isoform),
    as in flair transcriptome, so a spliced read isn't counted for one with its
    intron as a deletion"""
    return len(bed.blocks) > 1

class SingleExonIsoform(NamedTuple):
    """A single-exon isoform an unspliced read can be assigned to (single_exon_isoform).
    The field order is also the tie-break order of that assignment, which sorts the
    record whole after the distance from the read's ends."""
    start: int
    end: int
    name: str
    gene_id: str


def single_exon_index(gene_data):
    """The single-exon isoforms of every gene, by chromosome, that unspliced reads are
    assigned to (single_exon_isoform)"""
    index = {}
    for gene_info in gene_data.values():
        for bed in gene_info.isoform_beds:
            if not is_realigned_to(bed):
                index.setdefault(bed.chrom, IntervalIndex()).add(
                    bed.chromStart, bed.chromEnd,
                    SingleExonIsoform(bed.chromStart, bed.chromEnd, bed.name, gene_info.gene_id))
    for chrom_index in index.values():
        chrom_index.build()
    return index

def single_exon_isoform(read, se_index):
    """The SingleExonIsoform an unspliced read is assigned to, or None, without the
    realignment, as flair transcriptome assigns its unspliced reads: of the single-exon
    isoforms the read covers more than half of, the one whose ends are nearest the
    read's, then the leftmost.  Strand isn't known.  The isoforms of every gene are
    candidates, whatever batch the read is in."""
    chrom_index = se_index.get(read.reference_name)
    if chrom_index is None:
        return None
    start, end = read.reference_start, read.reference_end
    covered = [iso for iso in chrom_index.overlap(start, end)
               if covers_single_exon(min(iso.end, end) - max(iso.start, start), iso.end - iso.start)]
    return min(covered, key=lambda iso: (abs(start - iso.start) + abs(end - iso.end),) + iso,
               default=None)

def _batch_intake_reason(read, loci, prev_end, fusion_reads):
    """Why this batch does not count the alignment, and None where it does: the batch
    counts a primary alignment with a sequence, over the batch's loci, past the
    previous batch's end so that a read in both is counted once, and not one already
    counted for a fusion.  The first reason that applies is the one returned, the
    tests after it never reached, so the reasons that are a real loss are tested
    before the two that pass the alignment to another batch or to the fusions."""
    if read.is_secondary:
        return read_usage.SECONDARY_ALIGNMENT
    if read.is_supplementary:
        return read_usage.SUPPLEMENTARY_ALIGNMENT
    if read.query_sequence is None:
        return read_usage.NO_SEQUENCE
    if not _overlaps_loci(loci, read.reference_start, read.reference_end):
        return read_usage.OVER_NO_ISOFORM
    # the handoffs last: an alignment another batch or the fusion counting takes is
    # not counted here, and one that is no use to either is the real loss
    if prev_end is not None and read.reference_start < prev_end:
        return read_usage.IN_AN_EARLIER_BATCH
    if read.query_name in fusion_reads:
        return read_usage.COUNTED_FOR_A_FUSION
    return None

def _merged_spans(spans):
    "the spans, sorted, with the overlapping ones joined"
    spans = sorted(spans)
    merged = [PosRange(*spans[0])]
    for start, end in spans[1:]:
        if start <= merged[-1].end:
            merged[-1] = PosRange(merged[-1].start, max(merged[-1].end, end))
        else:
            merged.append(PosRange(start, end))
    return merged

def _batch_alignments(bam_file, batch):
    """The batch's alignments.  A sample's BAM contains some of the isoforms'
    chromosomes, which check_bam_chromosomes allows, and fetch raises on one it
    does not have, as fusion_candidate_reads also checks for."""
    if batch['chrom'] in bam_file.references:
        return bam_file.fetch(batch['chrom'], batch['start'], batch['end'])
    else:
        return ()


def _write_for_realignment(read, fa_fh, clip_fh):
    "a read the direct assignment did not place, for count_sam_transcripts to realign"
    fa_fh.write('>' + read.query_name + '\n' + read.get_forward_sequence() + '\n')
    clip_fh.write(read.query_name + '\t'
                  + '\t'.join(str(c) for c in cigar_clipping(read.cigartuples)) + '\n')

def _assign_unspliced_read(read, direct, se_index, usage):
    "an unspliced read to a single-exon isoform, in this batch or not; these are never realigned"
    iso = single_exon_isoform(read, se_index)
    if iso is None:
        usage.discard(read_usage.DIRECT_ASSIGNMENT, read_usage.NO_SINGLE_EXON_ISOFORM, read.query_name)
    else:
        direct.setdefault(iso.name, []).append(read.query_name)

def _assign_spliced_read(read, direct, fa_fh, clip_fh, chains, genome, trust_ends):
    """a spliced read to the isoform whose junction chain it matches, or written for the
    realignment.  Returns the number written, 0 or 1."""
    bed = direct_isoform(read, chains, genome, trust_ends)
    if bed is None:
        _write_for_realignment(read, fa_fh, clip_fh)
        return 1
    direct.setdefault(bed.name, []).append(read.query_name)
    return 0

def _assign_batch_read(read, direct, fa_fh, clip_fh, *, chains, genome, trust_ends, se_index, usage):
    """one read the batch takes in, assigned to an isoform or written for the
    realignment.  Returns the number written for the realignment, 0 or 1."""
    if read_introns(read):
        return _assign_spliced_read(read, direct, fa_fh, clip_fh, chains, genome, trust_ends)
    _assign_unspliced_read(read, direct, se_index, usage)
    return 0

def batch_reads(bam_file, batch, chains, genome, trust_ends, se_index, fasta, clipping, usage,
                fusion_reads=frozenset()):
    """Assign the batch's primary reads (make_batches), returning isoform name -> read
    names for those assigned without the realignment, the number of reads written to
    fasta, with their genome alignment's clipping to clipping, to be realigned, and the
    number the batch took in.  Reads matching a spliced isoform's chain go to it
    (direct_isoform), and unspliced reads, never realigned, to a single-exon isoform
    (single_exon_isoform), in this batch or not.  Reads counted for a fusion
    (count_fusions), fusion_reads, are skipped.  The alignments read, those the batch
    counts and what became of each are counted into usage, a ReadUsage."""
    direct = {}
    with open(fasta, 'w') as fa_fh, open(clipping, 'w') as clip_fh:
        intake = _take_batch_alignments(bam_file, batch, direct, fa_fh, clip_fh,
                                        fusion_reads=fusion_reads, chains=chains, genome=genome,
                                        trust_ends=trust_ends, se_index=se_index, usage=usage)
    usage.entered(read_usage.BATCH_INTAKE, intake.fetched, unit=read_usage.ALIGNMENT)
    usage.left(read_usage.BATCH_INTAKE, intake.taken, unit=read_usage.ALIGNMENT)
    usage.entered(read_usage.DIRECT_ASSIGNMENT, intake.taken)
    # a read passed to the realignment goes no further in this stage, and is what
    # enters the next one
    usage.count(read_usage.DIRECT_ASSIGNMENT, read_usage.REALIGNED, intake.realign)  # a handoff, not a discard
    usage.left(read_usage.DIRECT_ASSIGNMENT, sum(len(reads) for reads in direct.values()))
    return direct, intake.realign, intake.taken


class BatchIntake(NamedTuple):
    "a batch's alignments: those read, those taken in, and those written for realignment"
    fetched: int
    taken: int
    realign: int


def _take_batch_alignments(bam_file, batch, direct, fa_fh, clip_fh, *, fusion_reads,
                           chains, genome, trust_ends, se_index, usage):
    """each alignment of the batch, counted into usage: one the batch takes in is
    assigned directly or written to fa_fh and clip_fh for realignment"""
    fetched = taken = realign = 0
    loci, prev_end = batch['loci'], batch['prev_end']
    for read in _batch_alignments(bam_file, batch):
        fetched += 1
        reason = _batch_intake_reason(read, loci, prev_end, fusion_reads)
        if reason is not None:
            usage.discard(read_usage.BATCH_INTAKE, reason, read.query_name,
                          unit=read_usage.ALIGNMENT, aln=alignment_kind(read))
        else:
            taken += 1
            realign += _assign_batch_read(read, direct, fa_fh, clip_fh, chains=chains,
                                          genome=genome, trust_ends=trust_ends,
                                          se_index=se_index, usage=usage)
    return BatchIntake(fetched, taken, realign)

def read_count_sam_results(counts_file, read_map_file, assigned):
    """Add count_sam_transcripts' assignments, from its read map, or its counts without
    one, to assigned, isoform name -> read names (or counts), returning how many reads
    it assigned"""
    added = 0
    if read_map_file is not None:
        for row in ReadMapReader(read_map_file):
            assigned.setdefault(row.isoform_id, []).extend(row.reads)
            added += len(row.reads)
    else:
        for row in TranscriptCountsReader(counts_file):
            assigned[row.transcript] = assigned.get(row.transcript, 0) + row.count
            added += row.count
    return added

def _write_reference_isoform(fh_bed, fh_fa, bed, genome):
    "one isoform of the batch's reference, as a BED row and its sequence"
    bed.write(fh_bed)
    seq = ''.join(genome.fetch(bed.chrom, block.start, block.end) for block in bed.blocks)
    if bed.strand == '-':
        seq = get_reverse_complement(seq)
    fh_fa.write('>' + bed.name + '\n' + seq + '\n')


def _write_reference_isoforms(fh_bed, fh_fa, batch_beds, genome):
    "the isoforms realigned to, returning whether there are any"
    any_reference = False
    for bed in batch_beds:
        if is_realigned_to(bed):
            any_reference = True
            _write_reference_isoform(fh_bed, fh_fa, bed, genome)
    return any_reference


def write_batch_reference(batch_beds, genome, temp_prefix):
    "the isoforms realigned to (is_realigned_to), as bed and fasta, and whether there are any"
    with open(temp_prefix + 'isoforms.bed', 'w') as fh_bed, open(temp_prefix + 'isoforms.fa', 'w') as fh_fa:
        return _write_reference_isoforms(fh_bed, fh_fa, batch_beds, genome)

def batch_discards_path(temp_dir, batch):
    "and where it names the reads those counts are of, with --read_discards"
    return temp_dir + f"{batch['chrom']}_{batch['start']}.read_discards.tsv"


def batch_usage_path(temp_dir, batch):
    """Where a batch writes why its reads were used or not, in the run's directory
    rather than the batch's, which is removed when the batch is done.  Named from the
    batch, so the parent combines the files without listing the directory."""
    return temp_dir + f"{batch['chrom']}_{batch['start']}.read_usage.tsv"


def _direct_assignments(bamfile, batch, genome, prefix, trust_ends, i, usage):
    "the batch's reads of one sample assigned without the realignment, from its alignment file"
    with pysam.AlignmentFile(bamfile, 'rb') as bam_file:
        return batch_reads(bam_file, batch, _chains, genome, trust_ends, _single_exon_index,
                           prefix + '.reads.fasta', prefix + '.reads.genomicclipping.tsv', usage,
                           _fusion_reads[i] if _fusion_reads else frozenset())


def _realign_batch_reads(prefix, temp_prefix, assigned, usage, *, trust_ends, generate_map,
                         read_discards):
    """The reads the direct assignment passed on, counted for the batch's isoforms by
    count_sam_transcripts, their assignments added to assigned.

    A read counts for an isoform it is full-length for, covering all its junctions and
    into its first and last exons.  Without unique sequence bounds, a read whose
    junctions are a contiguous run of a longer isoform's is that shorter isoform's, not
    given to neither: it is not full-length for the longer one.  The batch's isoforms of
    all its genes are realigned to together, so a read fitting isoforms of two
    overlapping genes is ranked against both, once."""
    read_map_file = prefix + '.isoforms.read.map.tsv' if generate_map else None
    realign_usage = prefix + '.realign.read_usage.tsv'
    realign_discards = prefix + '.realign.read_discards.tsv' if read_discards else None
    mm2_cmd = ['minimap2', '-a', '-N', str(MINIMAP2_SECONDARY_ALIGNMENTS), '--MD',
               temp_prefix + 'isoforms.fa', prefix + '.reads.fasta']
    # minimap2 borrows threads left idle in the thread budget while it runs
    with thread_share.program_threads() as mm2_threads:
        run_count_sam_transcripts(
            mm2_cmd=mm2_cmd[:1] + ['-t', str(mm2_threads)] + mm2_cmd[1:],
            output=prefix + '.isoforms.counts.tsv',
            trimmedreads=prefix + '.reads.genomicclipping.tsv',
            generate_map=read_map_file,
            stringent=True,
            allow_UTR_indels=True,
            transcript_fasta=temp_prefix + 'isoforms.fa',
            check_splice=True,
            isoforms=temp_prefix + 'isoforms.bed',
            trust_ends=trust_ends,
            read_usage_tsv=realign_usage,
            read_discards_tsv=realign_discards,
        )
    usage.add_usage_file(realign_usage)
    if read_discards:
        usage.add_discards(ReadDiscardsReader(realign_discards))
    usage.left(read_usage.REALIGNMENT,
               read_count_sam_results(prefix + '.isoforms.counts.tsv', read_map_file, assigned))


def _count_one_sample(batch, sample, bamfile, i, genome, temp_prefix, has_reference, usage, *,
                      trust_ends, generate_map, read_discards):
    "one sample's reads of the batch, assigned directly and then by the realignment"
    prefix = temp_prefix + sample
    direct, num_realign, num_intake = _direct_assignments(bamfile, batch, genome, prefix,
                                                          trust_ends, i, usage)
    # the reads the batch took in, rather than those it went on to assign: a read
    # dropped between the two is one of this run's reads as well
    count_reads_read(num_intake)
    assigned = {name: (reads if generate_map else len(reads)) for name, reads in direct.items()}
    logging.debug(f"{batch['chrom']}:{batch['start']} {sample}: "
                  f"{sum(len(r) for r in direct.values())} reads assigned without realignment, "
                  f"{num_realign} realigned")
    usage.entered(read_usage.REALIGNMENT, num_realign)
    if num_realign > 0 and not has_reference:
        # nothing to realign to: the reads passed on are counted for no isoform rather
        # than leaving the table with no stage
        usage.count(read_usage.REALIGNMENT, read_usage.NO_TRANSCRIPT_PASSED, num_realign)
        usage.left(read_usage.REALIGNMENT, 0)
    if num_realign > 0 and has_reference:
        _realign_batch_reads(prefix, temp_prefix, assigned, usage, trust_ends=trust_ends,
                             generate_map=generate_map, read_discards=read_discards)
    return assigned


def _count_batch_samples(batch, batch_beds, sample_data, region, discards, genome, temp_prefix,
                         usages, *, trust_ends, generate_map, read_discards):
    "each sample's assignments of the batch, in sample_data order, its usage kept in usages"
    has_reference = write_batch_reference(batch_beds, genome, temp_prefix)
    results = []
    for i, (sample, group, sample_batch, bamfile) in enumerate(sample_data):
        usage = ReadUsage(sample=sample, region=region, discards=discards)
        usages.append(usage)
        results.append(_count_one_sample(batch, sample, bamfile, i, genome, temp_prefix,
                                         has_reference, usage, trust_ends=trust_ends,
                                         generate_map=generate_map, read_discards=read_discards))
    return results


def count_batch(batch, batch_beds, sample_data, temp_dir, genome_file, trust_ends, generate_map,
                keep_intermediate, read_discards=False):
    """Count the reads of one batch of genes in every sample.  Returns a list, per
    sample, of isoform name -> read names with generate_map, otherwise -> counts.
    Only minimap2's input and count_sam_transcripts' output are written, in the
    batch's own directory, removed after unless keep_intermediate.  Why each sample's
    reads were counted or not goes to batch_usage_path."""
    temp_prefix = temp_dir + f"{batch['chrom']}_{batch['start']}/"
    os.makedirs(temp_prefix)
    region = f"{batch['chrom']}:{batch['start']}-{batch['end']}"
    usages = []
    try:
        with ExitStack() as files:
            # one file for the batch, written as the reads are read rather than kept
            discards = (files.enter_context(ReadDiscardsWriter(batch_discards_path(temp_dir, batch)))
                        if read_discards else None)
            genome = files.enter_context(GenomeFasta(genome_file))
            results = _count_batch_samples(batch, batch_beds, sample_data, region, discards, genome,
                                           temp_prefix, usages, trust_ends=trust_ends,
                                           generate_map=generate_map, read_discards=read_discards)
    finally:
        _write_batch_usage(batch_usage_path(temp_dir, batch), usages)
        if not keep_intermediate:
            shutil.rmtree(temp_prefix, ignore_errors=True)
    return results


def _write_batch_usage(path, usages):
    "one file for the batch, a sample's counts after the one before it"
    with ReadUsageWriter(path) as writer:
        for usage in usages:
            for row in usage.rows():
                writer.writeRow(row)


def fused_transcript(pieces, genome):
    """A fusion isoform's transcript, its pieces' exons in pos_in_fusion order, each
    piece in its own strand's orientation, as its sequence and exon sizes"""
    seqs, sizes = [], []
    for piece in pieces:
        for block in (piece.blocks if piece.strand == '+' else piece.blocks[::-1]):
            seq = genome.fetch(piece.chrom, block.start, block.end)
            seqs.append(seq if piece.strand == '+' else get_reverse_complement(seq))
            sizes.append(block.end - block.start)
    return ''.join(seqs), sizes

def write_fusion_reference(fusions, genome, temp_prefix):
    """The fusion isoforms' fused transcripts as fasta, and as a bed of plus-strand
    records, each on a sequence of its own named for it, exon after exon.  A fusion's
    junctions are then the transcript's junctions to count_sam_transcripts, so a read
    counts for a fusion only full-length across all of them, with each splice site,
    those of the fusion junctions too, checked as for any isoform."""
    with open(temp_prefix + 'fusions.bed', 'w') as fh_bed, open(temp_prefix + 'fusions.fa', 'w') as fh_fa:
        _write_fusion_records(fusions, genome, fh_bed, fh_fa)


def _write_fusion_records(fusions, genome, fh_bed, fh_fa):
    "each fusion's fused transcript as a fasta record and a BED record of its exons"
    for name, pieces in fusions.items():
        seq, sizes = fused_transcript(pieces, genome)
        fh_fa.write('>' + name + '\n' + seq + '\n')
        starts = [sum(sizes[:i]) for i in range(len(sizes))]
        fh_bed.write('\t'.join([name, '0', str(len(seq)), name, '0', '+', '0', '0', '0', str(len(sizes)),
                                ','.join(map(str, sizes)) + ',', ','.join(map(str, starts)) + ',']) + '\n')

def _fusion_piece_spans(fusions):
    "chrom -> the spans of the fusions' pieces on it, overlapping ones merged"
    regions = {}
    for pieces in fusions.values():
        for piece in pieces:
            regions.setdefault(piece.chrom, []).append((piece.chromStart, piece.chromEnd))
    return {chrom: _merged_spans(spans) for chrom, spans in regions.items()}

def _is_fusion_candidate(read, seen):
    """is this alignment one to realign: a primary alignment with its sequence, of a read
    not already written and possibly chimeric (needs_transcriptome)"""
    return (not read.is_secondary and not read.is_supplementary
            and read.query_sequence is not None and read.query_name not in seen
            and needs_transcriptome(read, FUSION_MIN_CLIP))

def _write_fusion_candidates(bam_file, chrom, spans, seen, fa_fh, clip_fh):
    "the candidate reads over one chromosome's spans, each written once, added to seen"
    for start, end in spans:
        for read in bam_file.fetch(chrom, start, end):
            if _is_fusion_candidate(read, seen):
                seen.add(read.query_name)
                fa_fh.write('>' + read.query_name + '\n' + read.get_forward_sequence() + '\n')
                clip_fh.write(read.query_name + '\t0\t0\n')

def fusion_candidate_reads(bam_file, fusions, fasta, clipping):
    """Write the primary alignments overlapping a fusion's piece of the reads flair
    fusion takes as possibly chimeric (needs_transcriptome): those with a supplementary
    alignment (an SA tag), or FUSION_MIN_CLIP or more clipped at an end, as a short
    partner piece the genome aligner didn't place, once each, to fasta, and their
    clipping as none: a read of a fused transcript aligns to it end to end.  Returns
    the number written."""
    seen = set()
    with open(fasta, 'w') as fa_fh, open(clipping, 'w') as clip_fh:
        for chrom, spans in _fusion_piece_spans(fusions).items():
            if chrom in bam_file.references:
                _write_fusion_candidates(bam_file, chrom, spans, seen, fa_fh, clip_fh)
    return len(seen)

def fusions_discards_path(temp_dir):
    "and where it names the reads those counts are of, with --read_discards"
    return temp_dir + 'fusions.read_discards.tsv'


def fusions_usage_path(temp_dir):
    "where count_fusions writes why the chimeric reads were counted or not"
    return temp_dir + 'fusions.read_usage.tsv'


def _realign_fusion_reads(prefix, temp_prefix, assigned, usage, *, threads, trust_ends,
                          read_discards):
    "the sample's chimeric reads counted for the fused transcripts, returning how many were"
    realign_discards = prefix + '.realign.read_discards.tsv' if read_discards else None
    run_count_sam_transcripts(
        mm2_cmd=['minimap2', '-a', '-N', str(MINIMAP2_SECONDARY_ALIGNMENTS), '--MD', '-t', str(threads),
                 temp_prefix + 'fusions.fa', prefix + '.reads.fasta'],
        output=prefix + '.isoforms.counts.tsv',
        trimmedreads=prefix + '.reads.genomicclipping.tsv',
        generate_map=prefix + '.isoforms.read.map.tsv',
        stringent=True,
        allow_UTR_indels=True,
        transcript_fasta=temp_prefix + 'fusions.fa',
        check_splice=True,
        isoforms=temp_prefix + 'fusions.bed',
        trust_ends=trust_ends,
        read_usage_tsv=prefix + '.realign.read_usage.tsv',
        read_discards_tsv=realign_discards,
    )
    usage.add_usage_file(prefix + '.realign.read_usage.tsv')
    if realign_discards is not None:
        usage.add_discards(ReadDiscardsReader(realign_discards))
    return read_count_sam_results(prefix + '.isoforms.counts.tsv',
                                  prefix + '.isoforms.read.map.tsv', assigned)


def _fusion_candidates_of_sample(bamfile, fusions, prefix):
    "the sample's possibly chimeric reads written for the realignment, and how many"
    with pysam.AlignmentFile(bamfile, 'rb') as bam_file:
        return fusion_candidate_reads(bam_file, fusions, prefix + '.reads.fasta',
                                      prefix + '.reads.genomicclipping.tsv')


def _count_one_fusion_sample(sample, bamfile, fusions, temp_prefix, discards, usages, *, threads,
                             trust_ends, read_discards):
    "one sample's chimeric reads assigned to the fusion isoforms"
    prefix = temp_prefix + sample
    assigned = {}
    num_reads = _fusion_candidates_of_sample(bamfile, fusions, prefix)
    logging.info(f'{sample}: {num_reads} chimeric reads realigned to {len(fusions)} fusion isoforms')
    # no region: these reads are counted for the fusion isoforms, which are of two loci.
    # The rows are the sample's, beside its batches' own
    usage = ReadUsage(sample=sample, discards=discards)
    usages.append(usage)
    # the chimeric reads are this run's reads too: without them the summary line divides
    # by fewer reads than it counted
    count_reads_read(num_reads)
    usage.entered(read_usage.REALIGNMENT, num_reads)
    counted_reads = 0
    if num_reads > 0:
        counted_reads = _realign_fusion_reads(prefix, temp_prefix, assigned, usage, threads=threads,
                                              trust_ends=trust_ends, read_discards=read_discards)
    # both ends whether or not the sample had a chimeric read, as every stage that ran
    # states both
    usage.left(read_usage.REALIGNMENT, counted_reads)
    return assigned


def _count_fusion_samples(fusions, sample_data, temp_prefix, genome_file, discards, results,
                          counted, usages, *, threads, trust_ends, generate_map, read_discards):
    "each sample's assignments to the fusion isoforms, and the reads they counted"
    with GenomeFasta(genome_file) as genome:
        write_fusion_reference(fusions, genome, temp_prefix)
    for sample, group, sample_batch, bamfile in sample_data:
        assigned = _count_one_fusion_sample(sample, bamfile, fusions, temp_prefix, discards, usages,
                                            threads=threads, trust_ends=trust_ends,
                                            read_discards=read_discards)
        counted.append(frozenset(read for reads in assigned.values() for read in reads))
        results.append(assigned if generate_map else {name: len(reads) for name, reads in assigned.items()})


def count_fusions(fusions, sample_data, temp_dir, genome_file, threads, trust_ends, generate_map,
                  keep_intermediate, read_discards=False):
    """Count the fusion isoforms' reads in every sample, before the genes' (count_batch),
    by realigning the chimeric reads (fusion_candidate_reads) to the fused transcripts
    (write_fusion_reference) with count_sam_transcripts, as the genes' reads are.
    Returns a list, per sample, of isoform name -> read names with generate_map,
    otherwise -> counts, and of the sets of the reads counted, which the genes' batches
    skip, so a fusion's read isn't counted for its partners' isoforms too."""
    results, counted, usages = [], [], []
    if not fusions:
        return [{} for _ in sample_data], [frozenset() for _ in sample_data]
    temp_prefix = temp_dir + 'fusions/'
    os.makedirs(temp_prefix)
    try:
        with ExitStack() as files:
            discards = (files.enter_context(ReadDiscardsWriter(fusions_discards_path(temp_dir)))
                        if read_discards else None)
            _count_fusion_samples(fusions, sample_data, temp_prefix, genome_file, discards, results,
                                  counted, usages, threads=threads, trust_ends=trust_ends,
                                  generate_map=generate_map, read_discards=read_discards)
    finally:
        _write_batch_usage(fusions_usage_path(temp_dir), usages)
        if not keep_intermediate:
            shutil.rmtree(temp_prefix, ignore_errors=True)
    return results, counted

def _count_batch_task(packed):
    batch = packed[0]
    thread_share.task_start(batch['weight'])
    start_time = time.time()
    try:
        result = count_batch(*packed)
        report_task_done('batch', plural(len(batch['gene_ids']), 'gene'), start_time)
        return result
    finally:
        thread_share.task_done()

def write_cpm_matrix(cpm_tsv, samples, rows, totals):
    """Write the counts as counts per million: each count over the sample's counted
    reads, times a million, so each sample's column sums to a million.  A sample with
    no reads counted gets 0 in every row.  These are counts per million rather than
    transcripts per million: a long read is not one transcript, since reads are
    fragmented, so the counts are not normalized by isoform length."""
    scales = [total / 1e6 for total in totals]
    with cpm_writer(cpm_tsv, samples) as writer:
        _write_cpm_rows(writer, rows, scales)


def _write_cpm_rows(writer, rows, scales):
    "each counts row scaled to counts per million, a sample with no reads counted zero"
    for row in rows:
        cpm = [round(count / scale, 5) if scale > 0 else 0
               for count, scale in zip(row.counts, scales)]
        writer.writeCountsRow(CountsRow(row.gene_id, row.isoform_id, cpm))

def _count_batch_sample(assigned, counts, waiting_sample, num_samples, i, generate_map):
    "one sample's assignments of one batch added to its counts, and its reads retained for its map"
    for name, reads in assigned.items():
        counts.setdefault(name, [0] * num_samples)[i] += len(reads) if generate_map else reads
        if generate_map:
            waiting_sample.setdefault(name, []).extend(reads)

def _write_finished_isoforms(writer, waiting_sample, own):
    "the reads of each isoform the batch owns, which no later batch adds to"
    for name in [name for name in waiting_sample if name in own]:
        writer.writeReads(name, sorted(waiting_sample.pop(name)))

def _collect_batch_results(batch_isoforms, results_iter, counts, waiting, map_writers,
                           num_samples, generate_map):
    """Each batch's counts per sample, and its reads written to each sample's map as the
    batch that owns an isoform finishes, so no map contains every read at once.  What is
    left over at the end is the isoforms no batch owned."""
    for own, results in zip(batch_isoforms, results_iter):
        for i, assigned in enumerate(results):
            _count_batch_sample(assigned, counts, waiting[i], num_samples, i, generate_map)
            if generate_map:  # without it there are no writers and nothing is waiting
                _write_finished_isoforms(map_writers[i], waiting[i], own)
    for writer, left in zip(map_writers, waiting):
        for name, reads in left.items():
            writer.writeReads(name, sorted(reads))

def write_outputs(results_iter, batch_isoforms, sample_data, gene_data, fusions, output, generate_map):
    """Write the counts matrix and the CPM matrix, and with generate_map each sample's
    read map, from the results of the fusions and of the batches of genes as they
    arrive, in genomic order, batch_isoforms naming each one's isoforms.  The counts
    have the genes' isoforms in the bed's order, then the fusions.  A read map has a
    row per isoform: a batch can assign a read to an isoform of a later batch, the
    read starting in this batch's loci but the isoform being another's, so those reads
    wait until that batch is written.  A row is written when its batch finishes, so the row order
    follows the batching, which --threads sets; the reads of a row are sorted, since
    they are collected batch by batch.  Returns each sample's total reads counted."""
    counts = {}
    # bgzip when compressed, so flair isoalleles can read an isoform's row by its offset
    map_paths = [f'{output}.isoforms.{sample}.read.map.tsv' for sample, *_ in sample_data] if generate_map else []
    waiting = [{} for _ in sample_data]
    # the maps are installed under their names when they are complete, so a failed
    # run leaves no truncated map that read_map_index would read as a whole one
    with ExitStack() as stack:
        map_fhs = [stack.enter_context(open_seekable_output(path)) for path in map_paths]
        map_writers = [ReadMapWriter(compressed_path(path), outFh=fh) for path, fh in zip(map_paths, map_fhs)]
        _collect_batch_results(batch_isoforms, results_iter, counts, waiting, map_writers,
                               len(sample_data), generate_map)
    # every id of a sample passes through its map, so this is the one check that covers
    # the whole sample rather than a batch of loci
    for path in map_paths:
        check_read_ids_unique(compressed_path(path))
    rows = [CountsRow(gene_id, bed.name, counts.get(bed.name, [0] * len(sample_data)))
            for gene_id, gene_info in gene_data.items() for bed in gene_info.isoform_beds]
    rows += [CountsRow(pieces[0].gene_id, name, counts.get(name, [0] * len(sample_data)))
             for name, pieces in fusions.items()]
    samples = [sample for sample, *_ in sample_data]
    write_counts_matrix(compressed_path(output + '.isoforms.counts.tsv'), samples, rows)
    totals = [sum(sample_counts) for sample_counts in zip(*counts.values())] if counts else [0] * len(sample_data)
    write_cpm_matrix(compressed_path(output + '.isoforms.cpm.tsv'), samples, rows, totals)
    return totals

def quantify(*, manifest, genome, isoform_bed, output, threads,
             trust_ends, generate_map, normalize_ends, read_discards=False,
             temp_dir=None, keep_intermediate=False):
    logging.info('loading isoforms')
    sample_data = load_manifest(manifest)
    gene_data, fusions = load_isoform_data(isoform_bed)
    check_bam_chromosomes(sample_data, gene_data, fusions, isoform_bed)
    if normalize_ends:
        normalize_isoform_ends(gene_data, genome)
    all_beds = [bed for gene_info in gene_data.values() for bed in gene_info.isoform_beds]
    chains, se_index = direct_assignment_chains(all_beds), single_exon_index(gene_data)
    batches = make_batches(gene_data, threads * BATCHES_PER_THREAD)

    # a directory of this run's own, so no earlier run's files are read
    run_temp_dir = make_run_temp_dir(output, temp_dir)
    logging.info(f'temporary files in {run_temp_dir}')
    more = f" and {plural(len(fusions), 'fusion isoform')}" if fusions else ''
    logging.info(f"realigning reads to the transcriptome in "
                 f"{plural(len(batches), 'batch', 'batches')} of genes{more}")
    try:
        fusion_results, fusion_reads = count_fusions(fusions, sample_data, run_temp_dir, genome, threads, trust_ends,
                                                     generate_map, keep_intermediate, read_discards)
        lookups = (chains, se_index, fusion_reads)
        packed = [(batch, [bed for gene_id in batch['gene_ids'] for bed in gene_data[gene_id].isoform_beds],
                   sample_data, run_temp_dir, genome, trust_ends, generate_map, keep_intermediate,
                   read_discards)
                  for batch in batches]
        # the isoforms of the fusions' results, then of each batch's
        batch_isoforms = [set(fusions)] + [{bed.name for bed in batch_beds} for _, batch_beds, *_ in packed]
        # minimap2 borrows threads left idle as the pool drains, more for batches of more isoforms
        thread_share.init(threads, len(packed), max((batch['weight'] for batch in batches), default=1))
        start_task_progress(len(packed))
        if threads == 1:
            set_batch_lookups(*lookups)
            totals = write_outputs(itertools.chain([fusion_results], map(_count_batch_task, packed)), batch_isoforms,
                                   sample_data, gene_data, fusions, output, generate_map)
        else:
            with ProcessPool(threads, initializer=set_batch_lookups, initargs=lookups) as pool:
                totals = write_outputs(itertools.chain([fusion_results], pool.imap(_count_batch_task, packed)),
                                       batch_isoforms, sample_data, gene_data, fusions, output, generate_map)
        for (sample, *_), total in zip(sample_data, totals):
            if total == 0:
                logging.warning(f'sample {sample} has no reads counted for any isoform; its CPM are 0')
        report_result_count('read counted', sum(totals), plural_what='reads counted',
                            remedy='check that the reads are aligned to the genome given and that the '
                            'isoforms are of the same assembly, and read <output>.read_usage.tsv for '
                            'what became of the reads')
        report_reads_used(sum(totals), 'counted for an isoform',
                          'read over the isoforms', 'reads over the isoforms')
        write_usage_rows(compressed_path(output + READ_USAGE_SUFFIX),
                         combine_usage_files([batch_usage_path(run_temp_dir, batch) for batch in batches]
                                             + [fusions_usage_path(run_temp_dir)], missing_ok=True))
        if read_discards:
            combine_discard_files(compressed_path(output + READ_DISCARDS_SUFFIX),
                                  [batch_discards_path(run_temp_dir, batch) for batch in batches]
                                  + [fusions_discards_path(run_temp_dir)], missing_ok=True)
        counts_tsv = compressed_path(output + '.isoforms.counts.tsv')
        write_sample_info(sample_info_path(counts_tsv),
                          [SampleInfo(sample, condition, batch)
                           for sample, condition, batch, _ in sample_data])
    finally:
        # also on failure, so runs don't leave their files in $TMPDIR
        if keep_intermediate:
            logging.info(f'intermediate files kept in {run_temp_dir}')
        else:
            shutil.rmtree(run_temp_dir, ignore_errors=True)
