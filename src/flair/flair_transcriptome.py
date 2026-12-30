#!/usr/bin/env python3
import os
import re
from contextlib import ExitStack
import shutil
import pysam
import logging
import math
from bisect import bisect_left, bisect_right
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from statistics import median
from typing import NamedTuple
from collections import Counter
from flair import FlairError, FlairInputDataError, PosRange, SeqRange, resolve_deprecated_option
from flair.gtf_io import gtf_data_parser, GtfAttrsSet, TRANSCRIPT_EXON_FEATURES
from flair.junction_correct import junction_corrector_factory
from flair.annotation_alignment import (_exon_bounds, _write_reads_subset,
                                        identify_good_match_to_annot, normalize_gene_terminal_exons,
                                        transcriptome_align_and_count)
from flair.count_sam_transcripts import MINIMAP2_SECONDARY_ALIGNMENTS
from flair.direct_assignment import (covers_unique_bounds, direct_assignments, furthest_bounds,
                                     unassignable_reads, write_direct_assignments)
from flair.partition_runner import PartitionRunner, partition_regions, combine_temp_files_by_suffix
from flair.unique_bounds_tsv import UniqueBoundsWriter, read_unique_bounds
from flair.region_spec import REGION_FORMAT_HELP, parse_regions, write_regions, write_regions_bed
from flair.io_utils import GenomeFasta, make_run_temp_dir, open_sorted_bed, run_program
from flair.bed_to_gtf import bed_to_gtf
from flair.isoform_data import (Exon, Isoform, ReadRec, convert_to_bed12, convert_to_flair_bed, make_big_bed)
from flair.gene_identification import build_genes, _gene_span, get_single_exon_annot_strand
from flair.read_processing import generate_genomic_alignment_read_to_clipping_file
from flair.read_correction import filter_correct_group_reads
from flair import read_usage
from flair.read_discards_tsv import ReadDiscardsReader, ReadDiscardsWriter
from flair.read_usage import (ALIGNMENT, READ, READ_DISCARDS_SUFFIX, READ_USAGE_SUFFIX,
                              ReadUsage, combine_usage_files, write_usage_rows)
from flair.annotation_data import annot_data_from_gtf
from flair.pycbio.hgdata.bed import BedReader
from flair.predictProductivity import predict_productivity
from flair.flair_bed import FlairBed
from flair.aaseq_tsv import write_aaseqs
from flair.isoform_counts_tsv import IsoformCountsReader, IsoformCountsWriter
from flair.read_ends_tsv import ReadEndsReader, ReadEndsWriter, read_ends_records
from flair.read_map_tsv import ReadMapReader, ReadMapWriter
from flair.output_compress import compressed_path, open_fasta_output, open_output, output_paths
from flair.pycbio.sys import fileOps
from flair.terminal_exon_ends import TerminalExonEnds
from flair.interval_index import IntervalIndex
from flair.run_logging import count_reads_read, plural, report_reads_used
from flair.run_checks import (check_annotation, check_option_ranges, check_sample_name, precheck, report_result_count,
                              count_records)

# the programs a run executes, checked before it starts
PROGRAMS = ('flair_partition', 'bedtools', 'samtools', 'minimap2', 'bedToBigBed')

MIN_POLYA_FRAC_DIFF_FOR_SE_STRANDING = 0.1

# FIXME: add object for all file names
# FIXME: use real TSVs
# FIXME: need to document all the files
# FIXME: discarding a single read for one unsupported junction is too strict.
#        These can be recovered from other reads. Simple way is to add all reads valid
#        junctions, although maybe faster to track with introns are support and figure
#        this out in correct.  Another might have a polymorphic different with the reference
#        that changes splice junctions.  Should this be discarded if multiple long-reads
#        support it, but it isn't annotated.  Maybe these can be identified.

# --filter: one of these, or <N>X, keeping a subset isoform with more than N times
# the reads of the isoforms it is a subset of
FILTER_MODES = ('nosubset', 'comprehensive', 'ginormous')
DEFAULT_FILTER = 'nosubset'
# the --filter modes keeping every subset isoform, so a truncated read is aligned alike
# to its own isoform and every isoform containing it, and the secondary alignments to
# them minimap2 reports in the realignment, for the read's own to be among them: with
# the default 4, of a KIF5B--RET fusion's 123 reads, mostly 5' truncated, 74 were
# assigned among its 20 isoforms, and 117 with 50
KEEP_SUBSET_NAMED_FILTERS = ('comprehensive', 'ginormous')
KEEP_SUBSET_SECONDARY_ALIGNMENTS = 50
_SUPPORT_RATIO_FILTER_RE = re.compile(r'^(\d+(?:\.\d+)?)[xX]$')


def subset_support_ratio(filter_mode):
    """For a --filter of <N>X, N, the ratio of reads by which a subset isoform must
    exceed the isoform containing it that has the most reads to be kept, and by which
    a single-exon isoform must exceed one it overlaps; None for the named modes"""
    match = _SUPPORT_RATIO_FILTER_RE.match(filter_mode)
    return float(match.group(1)) if match else None


def keeps_subset_isoforms(filter_mode):
    """Does this --filter keep subset isoforms?  True for the named modes that keep
    them all and for every <N>X mode, which keeps those with the reads to pass the
    ratio."""
    return (filter_mode in KEEP_SUBSET_NAMED_FILTERS) or (subset_support_ratio(filter_mode) is not None)


def parse_filter(filter_mode):
    "validate a --filter value"
    if filter_mode in FILTER_MODES:
        return filter_mode
    if filter_mode == 'bysupport':
        raise FlairInputDataError("--filter bysupport is now --filter <N>X, which keeps a subset isoform "
                                  "with more than N times the reads of the isoforms it is a subset of; "
                                  "bysupport was 1.2X")
    ratio = subset_support_ratio(filter_mode)
    if ratio is None or ratio <= 0:
        raise FlairInputDataError(f"invalid --filter '{filter_mode}': expected one of {', '.join(FILTER_MODES)}, "
                                  "or a ratio such as 10X")
    return filter_mode


@dataclass(frozen=True)
class TranscriptomeOpts:
    """Options shared by the functions that make up a transcriptome run.  This is
    internal to this module: the public entry point takes named parameters, and
    this is what they are bundled into for the partition workers, which receive it
    through pickling."""
    genome_aligned_bam: str
    genome: str
    sample_name: str
    output: str
    annot_gtf: str
    junction_star: str
    junction_bed: str
    junction_support: int
    ss_window: int
    end_window: int
    sjc_support: int
    single_exon_support: int
    keep_internally_primed: bool
    subset_backup_support: int
    frac_support: float
    directRNA: bool
    stranded: bool
    trust_junctions: bool
    no_align_to_annot: bool
    max_ends: int
    filter: str
    keep_supplementary: bool
    quality: int
    threads: int
    regions: list
    fusion_breakpoints: str
    keep_intermediate: bool
    temp_dir: str
    normalize_ends: bool
    generate_map: bool
    read_discards: bool


# shared by the --region_bed and --region help: what restricting the run does to the
# transcripts in the regions and next to them
REGION_RESTRICT_HELP = (
    'If no region is given, the whole genome is used.  A region is expanded over the reads and '
    'annotated transcripts that overlap it, until nothing more overlaps, so the transcripts reported '
    'are the same as a whole-genome run\'s.  The expansion can reach a gene next to the region, '
    'which is reported too.  The expanded regions are written to <output>.regions.bed.  Isoform and '
    'gene ids are numbered within a run, so they are not the ids a whole-genome run gives the same '
    'transcripts')

def add_subparser(subparsers):
    desc = ('generates confident transcript models directly from a bam file '
            'of aligned long rna-seq reads')
    parser = subparsers.add_parser('transcriptome', help="Build a transcriptome from aligned reads",
                                   description=desc)
    required = parser.add_argument_group('required named arguments')
    required.add_argument('-b', '--genome_aligned_bam', required=True,
                          help='sorted and indexed BAM file aligned to the genome')
    required.add_argument('-g', '--genome', type=str, required=True,
                          help='FASTA of reference genome, can be minimap2 indexed; a compressed genome '
                               'must be bgzip and indexed with samtools faidx')
    required.add_argument('--sample_name', required=True,
                          help='name of the sample, written as metadata in the output files')
    parser.add_argument('-o', '--output',
                        help='prefix for the output file names; defaults to the '
                             'required --sample_name')

    parser.add_argument('-f', '--gtf', dest="annot_gtf", default=None, metavar='GTF',
                        help='GTF annotation file, used for identifying annotated isoforms')
    parser.add_argument('--junction_star', help='splice junctions in STAR SJ.out.tab format, as STAR writes '
                                                'when it aligns reads')
    parser.add_argument('--junction_tab', help='deprecated name for --junction_star')
    parser.add_argument('--junction_bed', help='splice junctions as BED6 to BED9 with the number of supporting '
                                               'reads in the score column, as intron-prospector writes from a BAM '
                                               'of either short or long reads.  An alternative format to '
                                               '--junction_star, not a different kind of evidence')
    parser.add_argument('--junction_support', type=int, default=2,
                        help='minimum number of supporting reads to keep a junction, from either --junction_star '
                             'or --junction_bed; for bed the score column contains the count (default: %(default)s)')

    parser.add_argument('--ss_window', type=int, default=10,
                        help='window size for correcting splice sites (default: %(default)s)')
    parser.add_argument('--end_window', type=int, default=100,
                        help='window size for comparing TSS/TES (default: %(default)s)')

    parser.add_argument('--sjc_support', type=int, default=1,
                        help='minimum number of supporting reads for a spliced isoform (default: %(default)s)')
    parser.add_argument('--single_exon_support', type=int, default=3,
                        help='minimum number of supporting reads for a single exon isoform (default: %(default)s)')
    parser.add_argument('--keep_internally_primed', action='store_true',
                        help="keep single-exon reads whose 3' end looks oligo-dT primed on the "
                             "genome's own A rather than on a transcript's poly(A) tail, which are "
                             'removed by default.  Primed is either of:\n'
                             '- at least 60%% A in the 20 genome bases after the end, with no poly(A) '
                             'tail clipped there\n'
                             '- at least 80%% A in the last 20 bases the read aligns to\n'
                             'Keep them for reads that were not primed on poly(A), such as a random '
                             'primed total RNA library: nothing is then mispriming, and the check only '
                             'drops reads of real transcript ends in A-rich sequence, '
                             'non-polyadenylated transcripts among them')
    parser.add_argument('--subset_backup_support', type=int, default=10,
                        help='a spliced isoform removed as a subset of other isoforms is reported after all, '
                             'with its reads, if every isoform it is a subset of fails support and it has at '
                             'least this many reads; 0 never reports it (default: %(default)s)')
    parser.add_argument('--frac_support', type=float, default=0.05,
                        help='minimum share of its gene\'s reads for an isoform to be reported: its reads '
                             'over the reads of every isoform of the gene, spliced and single exon together, '
                             'which is the frac_support column.  An isoform at exactly this fraction is kept.  '
                             'Set to 0 for max recall (default: %(default)s)')

    parser.add_argument('--directRNA', action='store_true',
                        help='the reads are direct RNA: this implies --stranded, and large deletions '
                             'in UTRs, an artifact of cDNA amplification, are not allowed')
    parser.add_argument('--stranded', action='store_true',
                        help='the reads are in their sense orientation, so each keeps the strand of its '
                             'alignment and no strand correction is attempted: a spliced read is corrected '
                             'only with splice junctions on that strand, and is assigned only to transcripts '
                             'on that strand')
    parser.add_argument('--trust_junctions', action='store_true',
                        help='trust the strand of every input splice junction for read correction, without '
                             'checking splice motifs.  By default, an unannotated junction without a GT-AG '
                             'motif, such as GC-AG or AT-AC, is only weak evidence of strand: a read stranded '
                             'only by such junctions gets its strand from gene identification, or is dropped')
    parser.add_argument('--no_align_to_annot', action='store_true',
                        help="skip the initial alignment to the annotated sequences and detect transcripts "
                             "only from the genomic alignment. Slightly faster but less accurate when the "
                             "annotation is complete")

    parser.add_argument('--max_ends', type=int, default=1,
                        help='maximum number of TSS/TES selected per spliced junction chain; make higher for more '
                             'precise end detection.  Single-exon isoforms are reported at each of their clustered '
                             'ends, however many (default: %(default)s)')
    parser.add_argument('--filter', default=DEFAULT_FILTER,
                        metavar='{nosubset,comprehensive,ginormous,<N>X}',
                        help='which subset isoforms (a contiguous part of another isoform) to keep:\n'
                             '- nosubset: no subset isoform is kept\n'
                             '- comprehensive: every spliced subset isoform is kept\n'
                             '- ginormous: comprehensive, plus every single-exon subset isoform\n'
                             '- <N>X, such as 10X: a subset isoform with more than N times the reads '
                             'of the isoform containing it that has the most reads.  N also replaces '
                             f'the {SINGLE_EXON_EXPRESSION_RATIO} ratio of the same test between two '
                             'overlapping single-exon isoforms\n'
                             'A kept subset isoform is counted only reads reaching past the sequence it '
                             'shares with the isoforms containing it\n'
                             '(default: %(default)s)')

    parser.add_argument('--keep_supplementary', action='store_true',
                        help='keep supplementary alignments when defining isoforms')
    parser.add_argument('--quality', default=1, type=int,
                        help='minimum mapping quality threshold to consider genomic alignments for '
                             'defining transcripts (default: %(default)s)')

    parser.add_argument('-t', '--threads', type=int, default=12,
                        help='number of threads to run with (default: %(default)s)')

    parser.add_argument('--region_bed',
                        help='BED file of the regions to build transcripts in, such as the genes of '
                             'interest.  ' + REGION_RESTRICT_HELP)
    parser.add_argument('--region', dest='regions', action='append', default=[], metavar='REGION',
                        help='region to build transcripts in.  The notes under --region_bed apply to '
                             'it as well.  ' + REGION_FORMAT_HELP)

    parser.add_argument('--fusion_breakpoints',
                        help='for fusion detection only: BED file containing locations of fusion breakpoints '
                             'on the synthetic genome')

    parser.add_argument('--temp_dir',
                        help='directory for temporary files; each run makes its own directory, named for the '
                             'output, in it.  Many small files are written and removed, so a local disk is much '
                             'faster than network storage (default: $TMPDIR or the system temporary directory)')
    parser.add_argument('--keep_intermediate', action='store_true',
                        help='keep intermediate and temporary files for debugging, in the run\'s own directory, '
                             'whose path the run reports: it is in --temp_dir when that is given and in $TMPDIR '
                             'otherwise.  Intermediate files include the promoter-supported reads file and read '
                             'assignments to firstpass isoforms')

    parser.add_argument('--normalize_ends', action='store_true',
                        help='report each spliced isoform with the ends it shares with the isoforms of its gene '
                             'whose terminal exons have splice sites near its own: the furthest of their read '
                             'ends, rather than the ends of the reads assigned to it.  Each spliced junction '
                             'chain gives a single isoform, overriding --max_ends')
    parser.add_argument('--generate_map', action='store_true',
                        help='write the reads by isoform, <output>.isoforms.read.map.tsv: a row of '
                             'an isoform and its reads, comma-separated, under a header')
    parser.add_argument('--read_discards', action='store_true',
                        help='write the reads this run does not use, <output>.read_discards.tsv: a row '
                             'of a read, the stage that went no further with it and why.  The counts '
                             'of <output>.read_usage.tsv are written whatever this is; this names the '
                             'reads those counts are of.  It is a row per discarded read, which for a large '
                             'library is a large file: run a region while investigating '
                             '(docs/source/understanding-results.rst)')
    parser.set_defaults(entry=transcriptome_cmd)


# what a run writes, so that an input that is one of them is rejected before the run
# starts (precheck).  The bigBed is the one that does not take the compression suffix
OUTPUT_TEXT_SUFFIXES = ('.isoforms.bed', '.isoforms.gtf', '.isoforms.fa', '.isoforms.counts.tsv',
                        '.isoforms.read.map.tsv', '.aaseq.tsv', '.regions.bed', '.firstpass.bed',
                        '.firstpass.unfiltered.bed', '.firstpass.reallyunfiltered.bed',
                        READ_USAGE_SUFFIX, READ_DISCARDS_SUFFIX)
OUTPUT_BINARY_SUFFIXES = ('.isoforms.bb',)


def transcriptome_cmd(args):
    resolve_deprecated_option(args, deprecated="junction_tab", current="junction_star")
    check_sample_name(args.sample_name)
    parse_filter(args.filter)
    check_option_ranges(args, fraction=('frac_support',),
                        count=('junction_support', 'ss_window', 'end_window', 'sjc_support',
                               'single_exon_support', 'subset_backup_support', 'quality'),
                        positive=('max_ends', 'threads'))
    output = args.output if args.output is not None else args.sample_name
    precheck(files={'aligned reads BAM': args.genome_aligned_bam, 'annotation GTF': args.annot_gtf,
                    'junction BED': args.junction_bed, 'STAR junction': args.junction_star,
                    'region BED': args.region_bed},
             programs=PROGRAMS, genome=args.genome, indexed_alignments=(args.genome_aligned_bam,),
             outputs=output_paths(output, OUTPUT_TEXT_SUFFIXES, OUTPUT_BINARY_SUFFIXES))
    flair_transcriptome(genome_aligned_bam=args.genome_aligned_bam, genome=args.genome,
                        sample_name=args.sample_name, output=output,
                        annot_gtf=args.annot_gtf, junction_star=args.junction_star,
                        junction_bed=args.junction_bed, junction_support=args.junction_support,
                        ss_window=args.ss_window, end_window=args.end_window,
                        sjc_support=args.sjc_support,
                        single_exon_support=args.single_exon_support,
                        subset_backup_support=args.subset_backup_support,
                        frac_support=args.frac_support, directRNA=args.directRNA, stranded=args.stranded, keep_internally_primed=args.keep_internally_primed,
                        trust_junctions=args.trust_junctions,
                        no_align_to_annot=args.no_align_to_annot, max_ends=args.max_ends,
                        filter=args.filter, keep_supplementary=args.keep_supplementary,
                        quality=args.quality, threads=args.threads,
                        regions=parse_regions(args.regions, args.region_bed),
                        fusion_breakpoints=args.fusion_breakpoints,
                        keep_intermediate=args.keep_intermediate, temp_dir=args.temp_dir,
                        normalize_ends=args.normalize_ends, generate_map=args.generate_map,
                        read_discards=args.read_discards)


####
# basic types
####

# tolerance for terminal exon boundary comparisons
TERMINAL_EXON_BOUNDARY_TOLERANCE = 20

# a spliced junction chain's best supported start and end
# are the read start and end with the most others within this distance
BEST_END_WINDOW = 25
# a single-exon end variant's least share of its cluster's reads: whether a cluster
# of read ends is an end of the transcript or noise among its own reads, unlike
# frac_support, an isoform's share of its gene's reads (_single_exon_end_variants)
SINGLE_EXON_END_MIN_FRAC = 0.05

# margin for single-exon isoform overlap comparisons
SINGLE_EXON_OVERLAP_MARGIN = 10

# expression ratio threshold for filtering overlapping single-exon isoforms with
# --filter comprehensive; with <N>X, N is used
SINGLE_EXON_EXPRESSION_RATIO = 1.2


####
# transcriptome alignment
####
##
# Transcript end assignment
##

# reads in an end group above which get_best_ends scores an end by the number of
# reads sharing it exactly rather than by the windowed score.  A count of reads: it
# was --end_window, a distance in bases, so the rule changed with a window option
EXACT_ENDS_MIN_READS = 100


def _exact_end_scores(curr_group):
    "each read's ends, scored by the reads sharing each of them exactly"
    all_starts = Counter([x.start for x in curr_group])
    all_ends = Counter([x.end for x in curr_group])
    return [(all_starts[read_info.start] + all_ends[read_info.end], read_info.start, read_info.end)
            for read_info in curr_group]


def _windowed_end_score(read_info1, curr_group, end_window):
    "one read's ends, scored by how near the group's other ends are within end_window"
    weighted_score = 0
    for read_info2 in curr_group:
        if abs(read_info1.start - read_info2.start) <= end_window and abs(read_info1.end - read_info2.end) <= end_window:
            weighted_score += (((end_window - abs(read_info1.start - read_info2.start)) / end_window) +
                               ((end_window - abs(read_info1.end - read_info2.end)) / end_window))
    return weighted_score


def _windowed_end_scores(curr_group, end_window):
    "each read's ends with its windowed score, quadratic in the group"
    return [(_windowed_end_score(read_info1, curr_group, end_window), read_info1.start, read_info1.end)
            for read_info1 in curr_group]


def get_best_ends(curr_group, end_window):
    """the start and end of the read best supported by the group's other ends.  Above
    EXACT_ENDS_MIN_READS reads the score is the count of reads sharing each end
    exactly, the windowed score below it being quadratic in the group."""
    if len(curr_group) > EXACT_ENDS_MIN_READS:
        best_ends = _exact_end_scores(curr_group)
    else:
        best_ends = _windowed_end_scores(curr_group, end_window)
    best_ends.sort(reverse=True)
    # FIXME: the selected ends are not moved to a nearby annotated TSS or TTS; what
    # that would change in the isoforms needs a measurement against the annotation
    return best_ends[0]

def group_reads_by_ends(read_info_list, sort_index, end_window):
    sorted_ends = sorted(read_info_list, key=lambda x: x.start if sort_index == 0 else x.end)
    new_groups, group = [], []
    last_edge = 0
    for iso_info in sorted_ends:
        edge = iso_info.start if sort_index == 0 else iso_info.end
        if edge - last_edge <= end_window:
            group.append(iso_info)
        else:
            if len(group) > 0:
                new_groups.append(group)
            group = [iso_info]
        last_edge = edge
    if len(group) > 0:
        new_groups.append(group)
    return new_groups

# MAIN METHOD
# read_ends is a list containing elements with: (read.start, read.end, read.strand, read.name)
# If the reads are spliced, the group will contain only the info for reads with a shared splice junction
# if the reads are unspliced, the group will contain info for all unspliced reads in a given chromosome/region,
# The output is a list of Isoform objects containing:
#    - weighted_score (represents how many reads have ends similar to this exact position)
#    - start, end, strand, read_id (representative read id)
#    - supporting_reads (list of all read names in group)

def collapse_end_groups(end_window, isoform):
    start_groups = group_reads_by_ends(isoform.reads, 0, end_window)
    all_end_groups, iso_end_groups = [], []
    for start_group in start_groups:
        all_end_groups.extend(group_reads_by_ends(start_group, 1, end_window))
    for end_group in all_end_groups:
        weighted_score, start, end = get_best_ends(end_group, end_window)
        read_end_info = Isoform.regroup(isoform, start, end, end_group)
        iso_end_groups.append(read_end_info)
    return iso_end_groups


def get_isos_with_similar_juncs(juncs, junc_to_names):
    """Find isoforms sharing junctions with the given junction set."""
    novel_isos = set()
    for j in juncs:
        if junc_to_names and j in junc_to_names:
            novel_isos.update(junc_to_names[j])
    return novel_isos

def _is_junction_subset(juncs, otheriso_juncs):
    """Check if juncs is a contiguous run of junctions inside the longer
    otheriso_juncs.  A junction chain is sorted and has no repeats, so the run can
    only start where juncs' first junction is."""
    if len(juncs) >= len(otheriso_juncs):
        return False
    if len(juncs) == 0:
        return True
    try:
        start = otheriso_juncs.index(juncs[0])
    except ValueError:
        return False
    return tuple(otheriso_juncs[start:start + len(juncs)]) == tuple(juncs)


FIRST_EXON_SIDE = 0
LAST_EXON_SIDE = 1


class RemovedSubset(NamedTuple):
    """an isoform dropped for being a subset of others, which promote_backup_subsets
    puts back when none of them passes the support filter"""
    subset: object
    supersets: list
    unique_seq: list


@dataclass(slots=True)
class GeneReadCounts:
    """a gene's reads: those of its spliced isoforms, and those of its spliced and its
    single exon ones together, which is frac_support's denominator"""
    spliced: int = 0
    total: int = 0


@dataclass(slots=True)
class SideFlags:
    "a flag for each side of an isoform, its first exon's and its last exon's"
    first: bool = False
    last: bool = False

    def both(self):
        return self.first and self.last


def _check_terminal_exon_overlap(first_exon, last_exon, other_exon, otheriso_score,
                                 terminal_exon_is_subset, superset_support):
    """Check overlap with terminal exon of other transcript (first or last).
    Only requires sharing the same terminal splice site."""
    if first_exon.end == other_exon.end:
        terminal_exon_is_subset.first = True
        superset_support.append(otheriso_score)
    elif last_exon.start == other_exon.start:
        terminal_exon_is_subset.last = True
        superset_support.append(otheriso_score)


def _check_internal_exon_overlap(first_exon, last_exon, other_exon, otheriso_score,
                                 terminal_exon_is_subset, superset_support, unique_seq_bound):
    """Check overlap with internal exon of other transcript.
    Records unique sequence boundaries and checks containment within tolerance.
    A boundary is recorded whatever the terminal exon's end, as the transcript
    built may have different ends from those checked here; unique_bounds_past
    keeps the ones a transcript's terminal exons extend past."""
    if first_exon.end == other_exon.end:
        unique_seq_bound.append((0, first_exon.end - other_exon.start))
        if first_exon.start >= (other_exon.start - TERMINAL_EXON_BOUNDARY_TOLERANCE):
            terminal_exon_is_subset.first = True
            superset_support.append(otheriso_score)
    if last_exon.start == other_exon.start:
        unique_seq_bound.append((1, other_exon.end - last_exon.start))
        if last_exon.end <= (other_exon.end + TERMINAL_EXON_BOUNDARY_TOLERANCE):
            terminal_exon_is_subset.last = True
            superset_support.append(otheriso_score)


def unique_bounds_past(unique_seq_bound, first_exon, last_exon, strand):
    """The unique sequence boundaries, from the subset checks, that a transcript's
    terminal exons extend past, so it has unique sequence there for reads to cover,
    as (side, distance from the splice site) pairs.  unique_seq_bound names the
    genomic side; the pairs name the transcript's own, as unique_bounds_tsv does"""
    bounds = []
    for genomic_side, dist in sorted(set(unique_seq_bound)):
        exon = first_exon if genomic_side == 0 else last_exon
        if exon.end - exon.start > dist:
            side = genomic_side if strand == '+' else 1 - genomic_side
            bounds.append((side, dist))
    return bounds

def _check_junction_subset(juncs, first_exon, last_exon, otheriso_score, otheriso_juncs, otheriso_exons,
                           terminal_exon_is_subset, superset_support, unique_seq_bound):
    """Check if juncs is a subset of otheriso_juncs and update tracking lists."""
    if not _is_junction_subset(juncs, otheriso_juncs):
        return
    for i, other_exon in enumerate(otheriso_exons):
        is_terminal = (i == 0 or i == len(otheriso_exons) - 1)
        if is_terminal:
            _check_terminal_exon_overlap(first_exon, last_exon, other_exon, otheriso_score,
                                         terminal_exon_is_subset, superset_support)
        else:
            _check_internal_exon_overlap(first_exon, last_exon, other_exon, otheriso_score,
                                         terminal_exon_is_subset, superset_support, unique_seq_bound)


def _check_novel_iso_subset(novel_iso_id, all_isoforms,
                            juncs, first_exon, last_exon, terminal_exon_is_subset,
                            superset_support, unique_seq_bound):
    """Check if query isoform is subset of a novel (candidate) isoform."""
    otheriso = all_isoforms[novel_iso_id]
    _check_junction_subset(juncs, first_exon, last_exon, otheriso.score, otheriso.juncs, otheriso.exons,
                           terminal_exon_is_subset, superset_support, unique_seq_bound)

def _matches_annotated_ends(annots, strand, exons, truncated, end_window, ss_window):
    """Does a subset isoform end, within end_window, where an annotated transcript
    has confirmed ends.  Truncated on one side, the other sharing a superset's
    terminal exon, it can match just that side's end of a basic transcript with the
    same terminal exon, its splice site within ss_window of the subset's: the end of
    a transcript with another terminal exon, or of a non-basic one, is often a
    fragment's, ending inside the full-length isoform's exon.  Otherwise, or truncated on both sides,
    it has to match both ends of one transcript."""
    if truncated.first != truncated.last:
        side, splice_site, pos = ((FIRST_EXON_SIDE, exons[0].end, exons[0].start) if truncated.first
                                  else (LAST_EXON_SIDE, exons[-1].start, exons[-1].end))
        if annots.has_transcript_end(strand, side, splice_site, pos, end_window, ss_window):
            return True
    return annots.has_transcript_ends(strand, exons[0].start, exons[-1].end, end_window)

def _juncs_outside_gene(juncs, gene, annots):
    """Do the junctions reach outside the span of the gene's annotated junctions
    (_gene_span), or of its genes' together, for a readthrough.  A novel gene, or
    one without annotated junctions, has no span to be within."""
    gene_ids = [g for g in (gene.gene_desc if gene is not None else ())
                if g in getattr(annots, 'gene_to_annot_juncs', {})]
    if not gene_ids:
        return True
    spans = [_gene_span(g, annots) for g in gene_ids]
    return juncs[0].start < min(s for s, e in spans) or juncs[-1].end > max(e for s, e in spans)

def _contained_in_novel_iso(novel_iso_id, name, support, all_isoforms, juncs, first_exon,
                            last_exon, unique_seq_bound):
    """Is this candidate contained in novel_iso_id, with the boundaries that isoform gives
    it added to unique_seq_bound.

    Only a superset with enough support to be reported itself can make this a subset.  A
    full-length isoform still removes its truncated subsets however many reads they have,
    but one with too few reads to keep can't take a well-supported isoform with it: its
    reads, which don't cover the superset's extra exons, would be left unassigned.

    It is contained only in an isoform containing both its first and its last exon: with the
    two from different isoforms, no one isoform contains it.  Unique sequence boundaries
    come from any isoform with its junctions, whose truncated reads could otherwise look
    like this one's."""
    if novel_iso_id == name or all_isoforms[novel_iso_id].score < support:
        return False
    terminal_exon_is_subset = SideFlags()
    _check_novel_iso_subset(novel_iso_id, all_isoforms, juncs, first_exon, last_exon,
                            terminal_exon_is_subset, [], unique_seq_bound)
    return terminal_exon_is_subset.both()


def _record_containing_iso(otheriso, isoform, novel_iso_id, juncs, truncated, superset_support,
                           supersets, any_gene_superset):
    """One isoform containing this candidate: whether it truncates either end, and its
    support when it counts against the candidate.

    An isoform within its gene's junctions isn't taken to be a fragment of another gene's
    isoform, as of a readthrough or of an overlapping gene containing it, while one
    reaching past them, as a fragment spanning a readthrough junction, is.  A subset kept
    or promoted (promote_backup_subsets) keeps the gene it was assigned."""
    # its junctions are a contiguous run of the other's: a side short of the other's
    # first or last junction has an internal exon there
    first = otheriso.juncs.index(juncs[0])
    truncated.first |= first > 0
    truncated.last |= first + len(juncs) < len(otheriso.juncs)
    if any_gene_superset or otheriso.gene_id == isoform.gene_id:
        superset_support.append(otheriso.score)
        if supersets is not None:
            supersets.append(novel_iso_id)


def filter_spliced_iso(filter_type, support, juncs, exons, name, score, annots,
                       junc_to_names, all_isoforms,
                       strand, end_window=0, ss_window=0, supersets=None):
    """Is a spliced candidate kept by the subset filter, and its unique sequence
    boundaries.  It is a subset of isoforms of its own gene, and of other genes'
    only if its junctions reach outside its own gene (_juncs_outside_gene).  An
    isoform of any gene containing it still determines its unique sequence boundaries,
    which come from any isoform with its junctions, as for a subset: none if its
    ends match an annotated transcript's.  The names of the isoforms it is a subset
    of are added to supersets, if given."""
    isoform = all_isoforms[name]
    any_gene_superset = _juncs_outside_gene(juncs, isoform.gene, annots)

    novel_isos = get_isos_with_similar_juncs(juncs, junc_to_names)
    first_exon, last_exon = exons[0], exons[-1]
    superset_support = []  # of the isoforms this is a subset of
    contained = False  # in an isoform of any gene
    truncated = SideFlags()  # its first or last exon is inside a containing isoform's internal exon
    unique_seq_bound = []
    for novel_iso_id in novel_isos:
        if _contained_in_novel_iso(novel_iso_id, name, support, all_isoforms, juncs, first_exon,
                                   last_exon, unique_seq_bound):
            contained = True
            _record_containing_iso(all_isoforms[novel_iso_id], isoform, novel_iso_id, juncs,
                                   truncated, superset_support, supersets, any_gene_superset)
    # the transcript's ends aren't known yet, so these are all the boundaries,
    # for unique_bounds_past to choose from once they are
    unique_seq_bound = sorted(set(unique_seq_bound))

    if not contained:
        return True, unique_seq_bound
    elif _matches_annotated_ends(annots, strand, exons, truncated, end_window, ss_window):
        # a contained isoform whose ends match an annotated transcript's confirmed
        # ends is a known isoform, not a fragment of a longer one.  It gets no unique sequence
        # boundaries: its ends are within TERMINAL_EXON_BOUNDARY_TOLERANCE of the
        # containing isoform's exons, so its reads needn't cover sequence past them, which its
        # transcript may only have from end normalization
        return True, []
    elif len(superset_support) == 0:
        # contained only in other genes' isoforms
        return True, unique_seq_bound
    else:
        ratio = subset_support_ratio(filter_type)
        if ratio is not None and score >= support and score > max(superset_support) * ratio:
            return True, unique_seq_bound
    # a removed subset's boundaries are kept for promote_backup_subsets
    return False, unique_seq_bound

def max_terminal_exons_ends_from_iso_infos(iso_to_info):
    max_terminal_exons_ends = TerminalExonEnds()
    for iso_name in iso_to_info:
        isoform = iso_to_info[iso_name]
        max_terminal_exons_ends.add_transcript(isoform.gene_id, isoform.strand, _exon_bounds(isoform.exons))
    return max_terminal_exons_ends

def rank_end_variants(isoforms):
    """Sort a junction chain's or single-exon cluster's end variants, best first;
    with max_ends above 1, the best max_ends of those with the support are kept"""
    # the rank is read support times length, so a 1-read 10kb variant outranks a
    # 10-read 500bp one.  A two-level sort, (num_reads, genomic_length), was tried
    # when this also selected the ends of every single-exon isoform: it selected the
    # modal end pair, for long reads a 5' truncation cluster, over the pair
    # reproducing the annotated 3' end.  Which ranking is right takes a measurement
    # on real data: BrooksLabUCSC/flair#734
    isoforms.sort(key=lambda x: x.num_reads * x.genomic_length, reverse=True)

def _densest_end_clustered(positions, window, outer):
    """densest_end, and whether it is a cluster of read ends: another read end
    within window of it"""
    positions = sorted(positions)
    exact = Counter(positions)

    def support(pos):
        return bisect_right(positions, pos + window) - bisect_left(positions, pos - window)
    best = max(support(pos) for pos in exact)
    if best == 1:
        return outer(positions), False
    densest = [pos for pos in exact if support(pos) == best]
    most = max(exact[pos] for pos in densest)
    modal = sorted(pos for pos in densest if exact[pos] == most)
    middle = len(modal) // 2
    return (modal[middle] if len(modal) % 2 else outer(modal[middle - 1], modal[middle])), True

def densest_end(positions, window, outer):
    """The read end with the most read ends within window of it.  In a tight
    cluster of read ends, every position in it has about as many, so ties go to the
    position the most reads end at exactly, then to the middle of the tied
    positions, and only between two middle ones to the outer: outer is min for
    starts and max for ends.  Going to the outer one first moved ends past the
    cluster's mode, out of polyA and CAGE peaks.  If no read end has another within
    window, there is no cluster, and the outer end is taken."""
    return _densest_end_clustered(positions, window, outer)[0]

def normalize_chain_ends(isoform):
    """A spliced junction chain is a single first-pass isoform, ending at the
    furthest start and end of its reads.  Its densest read ends are its best
    supported ends, which the subset check uses, and whether its 3' one is a
    cluster of read ends, which the 3' UTR fragment check uses (_ThreePrimeFragments)."""
    starts, ends = isoform.starts, isoform.ends
    best_start, start_clustered = _densest_end_clustered(starts, BEST_END_WINDOW, min)
    best_end, end_clustered = _densest_end_clustered(ends, BEST_END_WINDOW, max)
    isoform.best_ends = PosRange(best_start, best_end)
    isoform.three_prime_clustered = end_clustered if isoform.strand == '+' else start_clustered
    isoform.start, isoform.end = min(starts), max(ends)
    return isoform

def _write_unfiltered_ends(isoforms, fh):
    for iso_readrec in isoforms:
        convert_to_bed12(iso_readrec).write(fh)

def store_by_name(isoforms, isoform, what):
    """Store an isoform in a dict under its name, a name already there being an error.
    An isoform's name is a hash of its chromosome and its exons, so two take one name
    only when the code building them made two of one structure, or when their hashes
    collide.  Either way the second replaces the first in the dict, and that isoform is
    gone from the run with nothing reported: FLAIR 3.0.1 dropped end variants that way,
    which is BrooksLabUCSC/flair#732."""
    other = isoforms.get(isoform.name)
    if other is not None:
        raise FlairError(f'two {what} isoforms have the name {isoform.name}: '
                         f'{isoform.chrom}:{isoform.start}-{isoform.end} with {len(isoform.juncs)} junctions '
                         f'and {other.chrom}:{other.start}-{other.end} with {len(other.juncs)} junctions; '
                         'the name is a hash of the chromosome and the exons, so this is a defect in '
                         'flair rather than something the input can be changed to avoid: report it at '
                         'https://github.com/BrooksLabUCSC/flair/issues with this message')
    isoforms[isoform.name] = isoform

class CandidateIsoforms:
    """Candidate isoforms before filtering, with junction and exon indices.

    isoforms: dict of isoform_name -> Isoform
    junc_to_names: dict of Junc -> set of isoform_names sharing that junction
    exons: dict of strand -> set of Exon (named exons for SE, all exons for
           spliced, with the ends the subset check uses)
    """
    def __init__(self):
        self.isoforms = {}
        self.junc_to_names = {}
        self.exons = {}

    def add(self, isoform):
        store_by_name(self.isoforms, isoform, 'candidate')
        strand_exons = self.exons.setdefault(isoform.strand, set())
        if isoform.juncs == ():
            strand_exons.add(Exon(isoform.start, isoform.end, isoform.name))
        else:
            for j in isoform.juncs:
                if j not in self.junc_to_names:
                    self.junc_to_names[j] = set()
                self.junc_to_names[j].add(isoform.name)
            # single-exon isoforms on the same strand are checked against these for
            # being subsets
            strand_exons.update(subset_check_exons(isoform))


def _generate_candidate_isos(args, isoform, candidates, iso_fh, iso_unfilt_fh, usage):
    "the end variants of one junction chain, as candidates; returns how many it built"
    if isoform.juncs != ():
        # no end groups: one isoform, whatever max_ends is; assign_final_ends splits
        # it into end variants
        these_firstpass = [normalize_chain_ends(isoform)]
        support = args.sjc_support
    else:
        # single-exon isoforms aren't realigned to, so a cluster's end variants are
        # final here, each with its own reads; assign_single_exon_isoforms gives a
        # cluster none of whose variants passes support one isoform instead
        # NOTE: Harrison's TED code will be slotted in here to find the end clusters
        these_firstpass = [variant for variant, _ in _single_exon_end_variants(isoform, isoform.reads, support=args.single_exon_support,
                                                                               min_frac=SINGLE_EXON_END_MIN_FRAC)]
        cluster = (isoform.chrom, isoform.strand, min(isoform.starts), max(isoform.ends))
        for variant in these_firstpass:
            variant.end_variant_cluster = cluster
        support = args.single_exon_support
    _write_unfiltered_ends(these_firstpass, iso_unfilt_fh)
    num_reads = sum(variant.num_reads for variant in these_firstpass)
    if num_reads < support:
        usage.count(read_usage.CANDIDATE_ISOFORMS, read_usage.SUPPORT_BELOW_THRESHOLD,
                    len(these_firstpass), unit=read_usage.ISOFORM)
        if isoform.juncs != ():
            # the chain is built from too few reads to be an isoform, but each of
            # those reads is passed to the realignment, which counts it for an
            # isoform its chain is part of: that is how a truncated read is counted
            usage.discard_count(read_usage.CANDIDATE_ISOFORMS, read_usage.REALIGNED, num_reads)
        else:
            # single-exon reads are not realigned, so the cluster takes them with it
            usage.discard_reads(read_usage.CANDIDATE_ISOFORMS, read_usage.SUPPORT_BELOW_THRESHOLD,
                                (read.name for variant in these_firstpass for read in variant.reads),
                                detail=f'{num_reads} reads of the cluster, below {support}')
        return len(these_firstpass)
    for variant in these_firstpass:
        candidates.add(variant)
        convert_to_bed12(variant).write(iso_fh)
    return len(these_firstpass)


def correct_se_strand_polyA(read_group, se_support):
    # strand correction for single exon genes based on location of polyA tail sequence

    # FIXME: only poly(A) is read, not poly(T); whether checking poly(T) corrects
    # more single exon reads needs a measurement
    left_polyA = [read.polyA.left for read in read_group]
    right_polyA = [read.polyA.right for read in read_group]
    num_reads = len(read_group)

    left_polyA_count = sum([1 for x in left_polyA if x > 0])
    right_polyA_count = sum([1 for x in right_polyA if x > 0])

    left_polyA_frac = left_polyA_count / num_reads
    right_polyA_frac = right_polyA_count / num_reads

    if (abs(left_polyA_frac - right_polyA_frac) <= MIN_POLYA_FRAC_DIFF_FOR_SE_STRANDING
            or max((left_polyA_count, right_polyA_count)) < se_support):
        return None
    return '+' if right_polyA_count > left_polyA_count else '-'

def _se_group_strand(read_group, se_support, annots):
    """The strand of a single-exon read group: the poly(A) consensus of its reads,
    or, where they have no tails, the strand of the annotated single-exon
    transcripts the group overlaps."""
    strand = correct_se_strand_polyA(read_group, se_support)
    if (strand is None) and (annots is not None):
        strand = get_single_exon_annot_strand(Exon(read_group[0].start,
                                                   max(read.end for read in read_group)),
                                              annots)
    return strand

def _group_se_reads_by_overlap(reads):
    """Group single-exon reads into clusters by coordinate overlap."""
    read_groups = []
    last_end = -1
    read_group = None
    for r in sorted(reads, key=lambda x: (x.start, x.end)):
        if r.start >= last_end:
            if read_group is not None:
                read_groups.append(read_group)
            last_end = r.end
            read_group = []
        if r.end > last_end:
            last_end = r.end
        read_group.append(r)
    if read_group is not None:
        read_groups.append(read_group)
    return read_groups

def _internally_primed(read, stranded):
    """Is a single-exon read internally primed at an end that may be its 3' end
    (ReadRec.intprim, from isoform_data.internally_primed_end).  With stranded,
    only the read's 3' end is checked; otherwise either end, its strand not yet
    known: priming at its start is priming on the - strand."""
    if read.intprim is None:
        return False
    left, right = read.intprim
    if stranded:
        return right if read.strand == '+' else left
    return left or right

def _se_read_groups(reads, se_support, stranded, usage, annots, keep_internally_primed=False):
    """(strand, reads) for each overlap group of single-exon reads.  With
    stranded, the reads' strands are their transcripts', and each strand's reads
    are grouped separately, so sense and antisense transcripts at a locus are both
    kept.  Otherwise a group is of reads from both strands, and its strand comes
    from the poly(A) tails of its reads, None if they don't give one.  Internally
    primed reads are left out first (_internally_primed): with oligo-dT priming they
    are reads of no transcript end, which would otherwise make single-exon isoforms in
    introns and UTRs.  With keep_internally_primed they are kept, for reads not primed
    on poly(A), where the check only drops real ends in A-rich sequence."""
    if not keep_internally_primed:
        kept = [read for read in reads if not _internally_primed(read, stranded)]
        primed = set(id(read) for read in kept)
        usage.discard_reads(read_usage.GROUPING, read_usage.INTERNALLY_PRIMED,
                            (read.name for read in reads if id(read) not in primed))
        reads = kept
    if stranded:
        by_strand = {}
        for read in reads:
            by_strand.setdefault(read.strand, []).append(read)
        return [(strand, read_group) for strand, strand_reads in sorted(by_strand.items())
                for read_group in _group_se_reads_by_overlap(strand_reads)]
    return [(_se_group_strand(read_group, se_support, annots), read_group)
            for read_group in _group_se_reads_by_overlap(reads)]

def group_se_by_overlap(chrom, isoform, se_support, stranded, usage, annots, keep_internally_primed=False):
    for new_strand, read_group in _se_read_groups(isoform.reads, se_support, stranded, usage,
                                                  annots, keep_internally_primed):
        # filter out single exon groups that fail stranding
        if new_strand is None:
            # the group is sorted by (start, end), so the last read to start is not
            # the last to end: the range is of the group, not of that read
            usage.discard_reads(read_usage.GROUPING, read_usage.STRAND_UNRESOLVED,
                                (read.name for read in read_group),
                                detail=f'single-exon reads at {chrom}:{read_group[0].start}-'
                                       f'{max(read.end for read in read_group)}')
        else:
            new_key = (chrom, median([x.start for x in read_group]), median([x.end for x in read_group]), (), new_strand)
            yield new_key, new_strand, read_group


# the junction chain field of an IsoformOverlapGroups key, empty for single-exon reads
GROUP_KEY_JUNCS = 3


class IsoformOverlapGroups:
    """Isoforms grouped by junction chain with overlap-clustered ends.

    Key: (chrom, median_start, median_end, juncs) for spliced isoforms, and
    (chrom, median_start, median_end, (), strand) for single-exon ones.
    Value: Isoform.

    For spliced isoforms, strand is determined during junction correction and
    stored on the Isoform.  For single-exon reads, strand cannot be determined
    from junctions: with stranded, each strand's reads are grouped by
    coordinate overlap separately; otherwise overlapping reads are grouped
    regardless of strand, and each group's strand is resolved by polyA
    consensus (see _se_read_groups).
    """
    def __init__(self):
        self._groups = {}

    def add_spliced(self, chrom, juncs, isoform):
        """Add a spliced isoform, keyed by chrom, median ends, and junction chain."""
        self._groups[(chrom, median(isoform.starts), median(isoform.ends), juncs)] = isoform

    def add_se_overlap_groups(self, chrom, isoform, se_support, stranded, usage, annots,
                              keep_internally_primed=False):
        """Split single-exon reads into overlap groups and resolve strand."""
        for new_key, new_strand, read_group in group_se_by_overlap(chrom, isoform, se_support, stranded,
                                                                   usage, annots, keep_internally_primed):
            self._groups[new_key] = Isoform.regroup(isoform, newreads=read_group, newstrand=new_strand)

    def __iter__(self):
        return iter(self._groups)

    def __getitem__(self, key):
        return self._groups[key]

    def remove(self, key):
        del self._groups[key]

    def items(self):
        return self._groups.items()


def group_by_overlap(sj_to_ends, se_support, stranded, usage, annots, keep_internally_primed=False):
    groups = IsoformOverlapGroups()
    for (chrom, juncs), isoform in sj_to_ends.items():
        if len(juncs) > 0:
            groups.add_spliced(chrom, juncs, isoform)
        else:
            groups.add_se_overlap_groups(chrom, isoform, se_support, stranded, usage, annots,
                                         keep_internally_primed)
    return groups


def _grouped_reads(groups):
    "the reads of every group, which a group dropped takes with it"
    return sum(isoform.num_reads for _, isoform in groups.items())


def process_juncs_to_firstpass_isos(args, temp_prefix, sj_to_ends, annots, region_chrom, usage):
    usage.entered(read_usage.GROUPING, sum(isoform.num_reads for isoform in sj_to_ends.values()))
    sjc_with_overlap_groups = group_by_overlap(sj_to_ends, args.single_exon_support, args.stranded,
                                               usage, annots, args.keep_internally_primed)
    # FIXME everything below here requires confidence in transcript strand
    build_genes(sjc_with_overlap_groups, annots, region_chrom, sjc_with_overlap_groups, usage,
                stranded=args.stranded)
    grouped_reads = _grouped_reads(sjc_with_overlap_groups)
    usage.left(read_usage.GROUPING, grouped_reads)

    # a group gives an isoform for each of its end variants, so the candidates are
    # counted in the reads they were built from as well as in the isoforms built
    usage.entered(read_usage.CANDIDATE_ISOFORMS, grouped_reads)
    candidates = CandidateIsoforms()
    built = 0
    with open(temp_prefix + '.firstpass.unfiltered.bed', 'w') as iso_fh, \
            open(temp_prefix + '.firstpass.reallyunfiltered.bed', 'w') as iso_unfilt_fh:
        for juncs, isoform in sjc_with_overlap_groups.items():
            built += _generate_candidate_isos(args, isoform, candidates, iso_fh, iso_unfilt_fh, usage)
    usage.left(read_usage.CANDIDATE_ISOFORMS,
               sum(isoform.num_reads for isoform in candidates.isoforms.values()))
    # the isoforms built, those below support among them, so that the isoform unit
    # closes as the read unit does
    usage.entered(read_usage.CANDIDATE_ISOFORMS, built, unit=read_usage.ISOFORM)
    usage.left(read_usage.CANDIDATE_ISOFORMS, len(candidates.isoforms), unit=read_usage.ISOFORM)
    return candidates, _spliced_group_reads(sjc_with_overlap_groups)


def _spliced_group_reads(groups):
    """the reads of the spliced groups, which is what the realignment is given: a
    group dropped at this stage, as one of unresolved strand, takes its reads with it
    and they are not counted for another isoform after being named as discarded.
    The junction chain is the fourth field of a group's key, empty for single-exon
    reads, which are not realigned (IsoformOverlapGroups)"""
    return [read for key, isoform in groups.items() if key[GROUP_KEY_JUNCS] != ()
            for read in isoform.reads]

####
# single-exon transcript processing
####
def _single_exon_contained_in(exon, single_exon, isoform, all_isoforms):
    """Does exon of the overlap group contain single_exon, within
    SINGLE_EXON_OVERLAP_MARGIN?  The end variants of one cluster of reads aren't
    compared with each other: they were selected as its ends (_end_variants)."""
    same_cluster = (isoform.end_variant_cluster is not None and exon.name != ''
                    and all_isoforms[exon.name].end_variant_cluster == isoform.end_variant_cluster)
    return (not same_cluster and exon != single_exon
            and (exon.start - SINGLE_EXON_OVERLAP_MARGIN) <= single_exon.start
            and single_exon.end <= (exon.end + SINGLE_EXON_OVERLAP_MARGIN))


def _above_containing_single_exon(args, exon, isoform, all_isoforms):
    "is the isoform expressed above the single-exon isoform containing it, by the --filter ratio"
    other_score = all_isoforms[exon.name].score
    ratio = subset_support_ratio(args.filter) or SINGLE_EXON_EXPRESSION_RATIO
    return isoform.score >= args.single_exon_support and other_score * ratio < isoform.score


def filter_single_exon_iso(args, single_exon, curr_group, all_isoforms):
    "Check if a single-exon isoform passes filtering against its overlap group."
    isoform = all_isoforms[single_exon.name]
    expression_comp_with_superset = []
    for exon in curr_group:
        if _single_exon_contained_in(exon, single_exon, isoform, all_isoforms):
            if exon.name == '' or args.filter == 'nosubset':  # is exon from spliced transcript
                return False  # contained in a spliced transcript's exon: filter out
            # is other single exon - check relative expression, by the --filter ratio
            expression_comp_with_superset.append(
                _above_containing_single_exon(args, exon, isoform, all_isoforms))
    return all(expression_comp_with_superset)


def filter_single_exon_group(args, curr_group, all_isoforms, firstpass, utr_fragment, usage):
    """Filter single-exon isoforms in an overlap group against spliced exons."""
    for exon in curr_group:
        if exon.name != '':  # is single exon with name
            if utr_fragment(all_isoforms[exon.name]):
                usage.discarded(read_usage.ISOFORM_FILTERING, read_usage.IN_A_TERMINAL_EXON,
                                all_isoforms[exon.name])
            elif filter_single_exon_iso(args, exon, curr_group, all_isoforms):
                firstpass[exon.name] = all_isoforms[exon.name]
            else:
                usage.discarded(read_usage.ISOFORM_FILTERING, read_usage.CONTAINED_OR_LOW_EXPRESSION,
                                all_isoforms[exon.name])
    return firstpass


class _ThreePrimeFragments:
    """Which of a strand's single-exon isoforms are 3' UTR fragments of a spliced
    transcript: starting inside its 3' terminal exon, within BEST_END_WINDOW, as
    far as a cluster of read ends reaches, a fragment of its 3' UTR or of an
    extension of it, rather than a transcript of their own.

    The 3' terminal exons are those of the annotated spliced transcripts, which
    catch fragments of a long annotated 3' UTR the sample's spliced isoforms don't
    reach, and of the kept spliced isoforms whose 3' end is a cluster of read ends
    (Isoform.three_prime_clustered): a few reads running through a neighbouring
    transcript don't make it a fragment.  An isoform's are taken to its best
    supported ends, as the containment check takes them (subset_check_exons).  A
    single-exon isoform matching an annotated single-exon transcript, overlapping
    more than half of each, is a transcript of its own."""
    def __init__(self, spliced, annots, strand):
        self.strand = strand
        self.terminal = IntervalIndex()
        self.annotated_single = IntervalIndex()
        exon_lists = [subset_check_exons(isoform) for isoform in spliced.values()
                      if isoform.juncs != () and isoform.strand == strand and isoform.three_prime_clustered]
        if annots is not None:
            exon_lists.extend(annots.transcript_to_exons[(transcript_id, gene_id)]
                              for transcript_id, gene_id, tx_strand in annots.transcripts if tx_strand == strand)
            for exon in annots.all_annot_se[strand]:
                self.annotated_single.add(exon.start, exon.end, exon)
        for exons in exon_lists:
            if len(exons) > 1:
                exon = exons[-1] if strand == '+' else exons[0]
                self.terminal.add(exon.start, exon.end, None)

    def _matches_annotated_single_exon(self, isoform):
        for annot in self.annotated_single.overlap(isoform.start, isoform.end):
            overlap = min(isoform.end, annot.end) - max(isoform.start, annot.start)
            if overlap > (isoform.end - isoform.start) / 2 and overlap > (annot.end - annot.start) / 2:
                return True
        return False

    def __call__(self, isoform):
        five_prime = isoform.start if isoform.strand == '+' else isoform.end - 1
        return (len(self.terminal.overlap(five_prime, five_prime + 1, slack=BEST_END_WINDOW)) > 0
                and not self._matches_annotated_single_exon(isoform))

def filter_all_single_exon(args, sorted_exons, all_isoforms, firstpass, utr_fragment, usage):
    """Group exons by overlap and filter single-exon isoforms."""
    last_end = 0
    curr_group = []

    for exon in sorted_exons:
        if exon.start < last_end:
            curr_group.append(exon)
        else:
            if len(curr_group) > 0:
                firstpass = filter_single_exon_group(args, curr_group, all_isoforms, firstpass,
                                                     utr_fragment, usage)
            curr_group = [exon]
        if exon.end > last_end:
            last_end = exon.end
    if len(curr_group) > 0:
        firstpass = filter_single_exon_group(args, curr_group, all_isoforms, firstpass, utr_fragment, usage)

    return firstpass


def subset_check_exons(isoform):
    """An isoform's exons with its best supported ends, which is what the subset
    check compares; these differ from its furthest ends"""
    exons = list(isoform.exons)
    if isoform.best_ends is not None:
        exons[0] = Exon(isoform.best_ends.start, exons[0].end)
        exons[-1] = Exon(exons[-1].start, isoform.best_ends.end)
    return exons

def filter_firstpass_isos(args, candidates, annots, usage, removed_subsets=None):
    """Filter candidate isoforms by subset/support criteria.
    Returns (firstpass dict, iso_to_unique_bound dict).  Each spliced candidate removed
    as a subset is added to removed_subsets, if given, by name, with the candidates
    it is a subset of and its unique sequence boundaries (promote_backup_subsets)."""
    iso_to_unique_bound = {}
    firstpass = {}
    usage.entered(read_usage.ISOFORM_FILTERING, len(candidates.isoforms), unit=read_usage.ISOFORM)
    usage.entered(read_usage.ISOFORM_FILTERING,
                  sum(isoform.num_reads for isoform in candidates.isoforms.values()))
    for iso_name, isoform in candidates.isoforms.items():
        if isoform.juncs != ():
            _filter_spliced_candidate(args, iso_name, isoform, candidates, annots,
                                      firstpass, iso_to_unique_bound, removed_subsets, usage)
    # HANDLE SINGLE EXONS SEPARATELY - group first - one traversal of each strand's
    # exons, a single-exon isoform only compared with isoforms on its strand.  3' UTR
    # fragments are of the spliced isoforms kept above, not of candidates the
    # filter dropped
    spliced_kept = dict(firstpass)
    if args.filter == 'ginormous':
        _keep_all_single_exon(candidates, firstpass)
    else:
        for strand in sorted(candidates.exons):
            firstpass = filter_all_single_exon(args, sorted(candidates.exons[strand]), candidates.isoforms, firstpass,
                                               _ThreePrimeFragments(spliced_kept, annots, strand), usage)

    usage.left(read_usage.ISOFORM_FILTERING, len(firstpass), unit=read_usage.ISOFORM)
    usage.left(read_usage.ISOFORM_FILTERING, sum(isoform.num_reads for isoform in firstpass.values()))
    return firstpass, iso_to_unique_bound


def _keep_all_single_exon(candidates, firstpass):
    "every single-exon candidate, which is what ginormous keeps in place of the filter"
    for iso_name, isoform in candidates.isoforms.items():
        if isoform.juncs == ():
            firstpass[iso_name] = isoform


def _filter_spliced_candidate(args, iso_name, isoform, candidates, annots, firstpass,
                              iso_to_unique_bound, removed_subsets, usage):
    """Keep or drop one spliced candidate and record its unique sequence boundaries.
    With --filter comprehensive or ginormous every candidate is kept, but the subset
    check still runs: the boundaries it returns are what the realignment needs to tell
    a subset isoform's reads from those of the isoforms containing it."""
    supersets = []
    is_not_subset, unique_seq = filter_spliced_iso(args.filter, args.sjc_support, isoform.juncs,
                                                   subset_check_exons(isoform),
                                                   iso_name, isoform.num_reads, annots,
                                                   candidates.junc_to_names, candidates.isoforms,
                                                   isoform.strand,
                                                   end_window=args.end_window, ss_window=args.ss_window,
                                                   supersets=supersets)
    if is_not_subset or (args.filter in KEEP_SUBSET_NAMED_FILTERS):
        firstpass[iso_name] = isoform
        if len(unique_seq) > 0:
            iso_to_unique_bound[iso_name] = unique_seq
    else:
        usage.discarded(read_usage.ISOFORM_FILTERING, read_usage.SUBSET_OF_ANOTHER_ISOFORM, isoform)
        if removed_subsets is not None:
            removed_subsets[iso_name] = RemovedSubset(isoform,
                                                      [candidates.isoforms[name] for name in supersets],
                                                      unique_seq)


def write_first_pass_isoforms(iso_name, isoform, max_terminal_exons_ends, unique_bound, unique_writer, iso_fh, seq_fh, genome):
    # the exons the subset check compared, with the isoform's best supported ends,
    # before normalization moves them to the gene's furthest
    check_exons = subset_check_exons(isoform)
    # FIXME: do normalization outside of write function
    if len(isoform.exons) > 1:  # don't normalize ends for single exon transcripts
        # kept so the padding can be removed from the final isoform, since clamping
        # to the chromosome means it is not always NORM_END_EXTRA_LEN
        isoform.unpadded_ends = max_terminal_exons_ends.furthest_ends(isoform.gene_id, isoform.strand, _exon_bounds(isoform.exons))
        exons = normalize_gene_terminal_exons(max_terminal_exons_ends, isoform.gene_id, isoform.strand, isoform.exons,
                                              genome.get_reference_length(isoform.chrom))
        isoform.reset_from_exons(exons)

    if unique_bound and iso_name in unique_bound:
        # only boundaries the isoform's own best supported ends reach past, as the
        # subset check read them: one past them can only be covered by reads running
        # on past the isoform's end, as to the gene's furthest end, which isn't its
        # own, so it would only take the isoform's reads from it
        for side, dist in unique_bounds_past(unique_bound[iso_name], check_exons[0], check_exons[-1], isoform.strand):
            unique_writer.writeBound(isoform.name, side, dist)

    convert_to_bed12(isoform).write(iso_fh)
    if len(isoform.exons) > 1:  # single-exon isoforms get their reads without realignment
        seq_fh.write('>' + isoform.name + '\n')
        seq_fh.write(isoform.get_sequence(genome) + '\n')

def write_firstpass(temp_prefix, chrom, firstpass, annots, genome, *, unique_bound=None):
    # generating standardized set of ends for gene
    max_terminal_exons_ends = max_terminal_exons_ends_from_iso_infos(firstpass)

    with (open(temp_prefix + '.firstpass.bed', 'w') as iso_fh,
          open(temp_prefix + '.firstpass.fa', 'w') as seq_fh,
          UniqueBoundsWriter(temp_prefix + '.firstpass.uniquebound.tsv') as unique_writer):
        for iso_name in firstpass:
            write_first_pass_isoforms(iso_name, firstpass[iso_name], max_terminal_exons_ends,
                                      unique_bound, unique_writer, iso_fh, seq_fh, genome)


####
# results output
####

def _iso_passes_support_filter(args, iso, gene, num_exons, iso_to_counts, gene_to_tot, longest_supported=False):
    """does an isoform pass support, and its fraction of its gene's reads; a
    single-exon cluster's longest supported variant (_single_exon_end_variants)
    needs single_exon_support alone in a gene without spliced reads, where all of
    the gene's reads, frac_support's denominator, are its own and its fragments'"""
    if iso not in iso_to_counts:
        return False, 0
    else:
        count = iso_to_counts[iso]
        # one denominator for every isoform of the gene, spliced or not: the two
        # scales this had, the gene's spliced reads for a spliced isoform and its
        # spliced and unspliced reads for a single exon one, put the rows of one
        # gene on two scales with no column stating which
        frac = count / gene_to_tot[gene].total
        if num_exons > 1:
            return (count >= args.sjc_support) and (frac >= args.frac_support), frac
        else:
            exempt = longest_supported and gene_to_tot[gene].spliced == 0
            return (count >= args.single_exon_support) and (exempt or frac >= args.frac_support), frac


EMPTY_TSV_WRITERS = {'.isoforms.counts.tsv': IsoformCountsWriter,
                     '.isoforms.read.map.tsv': ReadMapWriter,
                     '.countsam.read.map.tsv': ReadMapWriter,
                     '.isoforms.ends.tsv': ReadEndsWriter}

def generate_empty_intermediate_files(file_prefix, suffixes):
    for s in suffixes:
        writer_class = EMPTY_TSV_WRITERS.get(s)
        if writer_class is None:
            open(file_prefix + s, 'w').close()
        else:
            writer_class(file_prefix + s).close()

def single_exon_reads(sj_to_ends):
    "the reads with no junctions after correction"
    return [read for (chrom, juncs), isoform in sj_to_ends.items() if juncs == () for read in isoform.reads]

def _nearest_end_variant(read, variants):
    return min(variants, key=lambda v: abs(read.start - v.start) + abs(read.end - v.end))

def _longest_supported_read_ends(reads):
    """The ends of the longest read whose start and end each have another read's
    within BEST_END_WINDOW, so a read sticking out past the others doesn't set
    them.  If no read's both are, the longest read, less any more than twice the
    length of the next longest."""
    starts, ends = sorted(read.start for read in reads), sorted(read.end for read in reads)

    def near(positions, pos):
        return bisect_right(positions, pos + BEST_END_WINDOW) - bisect_left(positions, pos - BEST_END_WINDOW)
    supported = [read for read in reads if near(starts, read.start) > 1 and near(ends, read.end) > 1]
    by_length = sorted(supported or reads, key=lambda read: (read.end - read.start, -read.start), reverse=True)
    if len(supported) == 0:
        while len(by_length) > 1 and by_length[0].end - by_length[0].start > 2 * (by_length[1].end - by_length[1].start):
            by_length.pop(0)
    return PosRange(by_length[0].start, by_length[0].end)

def _one_end_variant(isoform, reads):
    """The one isoform a junction chain's or single-exon cluster's reads give, with
    all of them: a spliced one at the densest read starts and ends, a single-exon
    one, with no junctions between its ends to place them, at the ends of one real
    read (_longest_supported_read_ends)"""
    if isoform.juncs == ():
        start, end = _longest_supported_read_ends(reads)
    else:
        start = densest_end([read.start for read in reads], BEST_END_WINDOW, min)
        end = densest_end([read.end for read in reads], BEST_END_WINDOW, max)
    return Isoform.regroup(isoform, start, end, reads)

def _end_variants(isoform, reads, *, max_ends, end_window, support):
    """The isoforms, with their reads, that a junction chain's or single-exon
    cluster's reads give: one with all of them (_one_end_variant), or with
    max_ends above 1, the best ranked max_ends of its end groups with at least
    support reads, each read going to the one whose ends are nearest its own, unless
    fewer than two groups have the support"""
    if max_ends > 1:
        groups = collapse_end_groups(end_window, Isoform.regroup(isoform, newreads=reads))
        rank_end_variants(groups)
        variants = [group for group in groups if group.num_reads >= support][:max_ends]
        if len(variants) > 1:
            variant_reads = {id(v): [] for v in variants}
            for read in reads:
                variant_reads[id(_nearest_end_variant(read, variants))].append(read)
            return [(Isoform.regroup(isoform, v.start, v.end, variant_reads[id(v)]), variant_reads[id(v)]) for v in variants]
    return [(_one_end_variant(isoform, reads), reads)]

def _end_clusters(positions, outer, min_reads):
    """The clusters of read ends: the densest of the read ends left (densest_end),
    while it is a cluster and at least min_reads read ends are within BEST_END_WINDOW
    of it, which are then left out.  A single read end is no cluster whatever
    min_reads is: with --single_exon_support below 2 it would be taken as one, and
    every distinct pair of read ends would become a one-read isoform."""
    remaining, clusters = sorted(positions), []
    while remaining:
        pos, clustered = _densest_end_clustered(remaining, BEST_END_WINDOW, outer)
        if not clustered or sum(1 for p in remaining if abs(p - pos) <= BEST_END_WINDOW) < min_reads:
            break
        clusters.append(pos)
        remaining = [p for p in remaining if abs(p - pos) > BEST_END_WINDOW]
    return clusters

def _nearest_cluster(pos, clusters):
    "the cluster within BEST_END_WINDOW of a read end, if any"
    near = [c for c in clusters if abs(c - pos) <= BEST_END_WINDOW]
    return min(near, key=lambda c: abs(c - pos)) if near else None

def _overlaps_half_of_each(a, b):
    "do two PosRanges overlap by more than half of each"
    overlap = min(a.end, b.end) - max(a.start, b.start)
    return overlap > len(a) / 2 and overlap > len(b) / 2

def _single_exon_end_variants(isoform, reads, *, support, min_frac):
    """The isoforms, with their reads, that a single-exon cluster's reads give, at
    its clustered ends, whatever max_ends is: each pair of a start and an end
    cluster of read ends (_end_clusters) that at least support reads, and min_frac
    of the cluster's reads, have both their ends in, each read going to the one
    whose ends are nearest its own.  Reads ending anywhere, as truncated reads of a
    long transcript do, make no cluster, so a transcript isn't split into pieces;
    min_frac keeps chance clusters of a deeply covered one out.

    A transcript's full-length reads can be too few for a pair, though each of its
    ends is a cluster, where most of its reads are fragments ending in clusters of
    their own, so the longest supported read's ends (_longest_supported_read_ends)
    give a variant too, kept with support reads alone in a gene without spliced
    reads (Isoform.longest_supported, _iso_passes_support_filter).
    If a clustered pair is the same transcript, overlapping more than half of each,
    the nearest such takes, of the longest supported read's ends, those in a
    cluster, at the cluster, instead: a read sticking out past the cluster is
    outlier support, not an end.  Without a clustered pair, one isoform with all
    the reads (_one_end_variant)."""
    min_reads = max(support, math.ceil(min_frac * len(reads)))
    starts = _end_clusters([read.start for read in reads], min, min_reads)
    ends = _end_clusters([read.end for read in reads], max, min_reads)
    pairs = Counter()
    for read in reads:
        start, end = _nearest_cluster(read.start, starts), _nearest_cluster(read.end, ends)
        if start is not None and end is not None and start < end:
            pairs[PosRange(start, end)] += 1
    variants = sorted(pair for pair, n in pairs.items() if n >= min_reads)
    if len(variants) == 0:
        return [(_one_end_variant(isoform, reads), reads)]
    longest = _longest_supported_read_ends(reads)
    same = [variant for variant in variants if _overlaps_half_of_each(longest, variant)]
    if same:
        nearest = min(same, key=lambda v: (abs(longest.start - v.start) + abs(longest.end - v.end), v))
        start, end = _nearest_cluster(longest.start, starts), _nearest_cluster(longest.end, ends)
        longest = PosRange(nearest.start if start is None else start,
                           nearest.end if end is None else end)
        variants.remove(nearest)
    variants = sorted(set(variants) | {longest})
    variant_reads = {pair: [] for pair in variants}
    for read in reads:
        variant_reads[min(variants, key=lambda v: (abs(read.start - v.start) + abs(read.end - v.end), v))].append(read)
    out = []
    for start, end in variants:
        variant = Isoform.regroup(isoform, start, end, variant_reads[(start, end)])
        variant.longest_supported = (start, end) == longest
        out.append((variant, variant_reads[(start, end)]))
    return out

class _RealignedRead:
    "a read's genomic ends from its alignment in the final realignment"
    __slots__ = ('name', 'start', 'end')

    def __init__(self, name, start, end):
        self.name, self.start, self.end = name, start, end

def _realigned_read(isoform, ends):
    """A read's genomic ends from its alignment to a spliced isoform in the final
    realignment, from count_sam_transcripts' ends row for it (ReadEnds), which gives,
    in genomic order, how far it aligns before the isoform's first junction and past
    its last.  The padding of the isoform's terminal exons is genome sequence, so
    these are the read's ends on the genome.  None if the row has no distances."""
    if ends.start_sj_dist is None or ends.end_sj_dist is None:
        return None
    return _RealignedRead(ends.read, isoform.juncs[0].start - ends.start_sj_dist,
                          isoform.juncs[-1].end + ends.end_sj_dist)

def _gene_spliced_reads(firstpass, ends_by_iso):
    """each gene's spliced reads, frac_support's denominator, which splitting a
    junction chain between end variants doesn't change"""
    totals = {}
    for isoform in firstpass.values():
        if isoform.juncs != ():
            totals[isoform.gene_id] = totals.get(isoform.gene_id, 0) + len(ends_by_iso.get(isoform.name, []))
    return totals

def _rewrite_ends_and_map(ends_rows, ends_path, map_path):
    "write the ends rows (ReadEnds), and from them the read map"
    with ReadEndsWriter(ends_path) as fh:
        for ends in ends_rows:
            fh.writeRow(ends)
    if map_path is not None:
        iso_reads = {}
        for ends in ends_rows:
            iso_reads.setdefault(ends.transcript, []).append(ends.read)
        with ReadMapWriter(map_path) as fh:
            for name, names in iso_reads.items():
                fh.writeReads(name, names)

def _covers_half(read, isoform):
    "does a single-exon read cover more than half of a single-exon isoform"
    return min(isoform.end, read.end) - max(isoform.start, read.start) > (isoform.end - isoform.start) / 2

def _variants_all_unsupported(variant_counts, passes_support, isoform):
    """do several end variants, with variant_counts reads each, all fail support,
    though together they pass it"""
    return len(variant_counts) > 1 and passes_support(isoform, sum(variant_counts)) and \
        not any(passes_support(isoform, n) for n in variant_counts)

def assign_final_ends(firstpass, ends_path, map_path, *, normalize_ends, max_ends, end_window, sjc_support, frac_support):
    """Each spliced isoform's reported ends come from the reads assigned to it in the
    final realignment, or directly (direct_assignment), each read's ends taken from
    its alignment, its normalized and padded transcript being only what reads align
    to: one isoform at the densest read ends, or with max_ends above 1, its end
    variants (_end_variants).  With normalize_ends, it keeps instead the ends it
    shares with its gene's isoforms with similar terminal splice sites, set when the
    first-pass isoforms were written (write_first_pass_isoforms), with all its reads.
    A junction chain whose reads pass sjc_support and frac_support, though none of
    its several end variants' do, gives one isoform with all its reads instead, as
    with max_ends 1 (_one_end_variant).

    Single-exon first-pass isoforms are returned as they are, in their places, for
    assign_single_exon_isoforms.  Rewrites the ends and read map files for the
    spliced isoforms this gives, and returns all of them by name."""
    ends_by_iso = {}
    for ends in read_ends_records(ends_path):
        ends_by_iso.setdefault(ends.transcript, []).append(ends)
    gene_spliced_reads = _gene_spliced_reads(firstpass, ends_by_iso)

    def passes_support(isoform, num_reads):
        total = gene_spliced_reads.get(isoform.gene_id, 0)
        return num_reads >= sjc_support and total > 0 and num_reads / total >= frac_support

    final, out_ends = {}, []
    for isoform in firstpass.values():
        iso_ends = ends_by_iso.get(isoform.name, [])
        reads = [] if isoform.juncs == () else [r for r in (_realigned_read(isoform, e) for e in iso_ends) if r is not None]
        if len(reads) == 0 or normalize_ends:
            final[isoform.name] = isoform
            out_ends.extend(iso_ends)
        else:
            ends_by_read = {e.read: e for e in iso_ends}
            variants = _end_variants(isoform, reads, max_ends=max_ends, end_window=end_window, support=sjc_support)
            # stringent assignments always have both distances; any row without them
            # goes to the first variant
            others = {e.read for e in iso_ends} - {read.name for read in reads}
            variant_counts = [len(variant_reads) + (len(others) if i == 0 else 0)
                              for i, (variant, variant_reads) in enumerate(variants)]
            if _variants_all_unsupported(variant_counts, passes_support, isoform):
                variants = [(_one_end_variant(isoform, reads), reads)]
            for i, (variant, variant_reads) in enumerate(variants):
                variant.unpadded_ends = (variant.start, variant.end)
                store_by_name(final, variant, 'end variant')
                names = [read.name for read in variant_reads] + (sorted(others) if i == 0 else [])
                out_ends.extend(ends_by_read[n]._replace(transcript=variant.name) for n in names)
    _rewrite_ends_and_map(out_ends, ends_path, map_path)
    return final

def assign_single_exon_isoforms(isoforms, iso_to_counts, gene_to_tot, *, se_support, frac_support):
    """The final single-exon isoforms, by the name of the first-pass isoform each
    comes from.  Single-exon isoforms aren't realigned to: each keeps the reads it
    was built from that cover more than half of it.  A cluster whose reads pass
    support, though none of its several end variants' do, gives one isoform with all
    its reads instead, as with max_ends 1 (_one_end_variant).  Support is se_support
    reads and frac_support of the gene's full-length reads: all its spliced ones, as
    calc_final_iso_support counted them, and its single-exon ones covering their
    isoforms.  Adds the isoforms' reads to iso_to_counts and gene_to_tot, as
    calc_final_iso_support counts them."""
    covering = {isoform.name: [read for read in isoform.reads if _covers_half(read, isoform)] for isoform in isoforms}
    gene_total = {}
    for isoform in isoforms:
        gene_total[isoform.gene_id] = (gene_total.get(isoform.gene_id,
                                                      gene_to_tot.get(isoform.gene_id, GeneReadCounts()).total)
                                       + len(covering[isoform.name]))

    def passes_support(isoform, num_reads):
        total = gene_total[isoform.gene_id]
        return num_reads >= se_support and total > 0 and num_reads / total >= frac_support

    clusters = {}
    for isoform in isoforms:
        clusters.setdefault(isoform.end_variant_cluster or isoform.name, []).append(isoform)
    final = {}
    for variants in clusters.values():
        # if they all fail, the one isoform is at the longest supported ends anyway
        if _variants_all_unsupported([len(covering[v.name]) for v in variants], passes_support, variants[0]):
            merged = _one_end_variant(variants[0], [read for variant in variants for read in variant.reads])
            merged.reads = [read for read in merged.reads if _covers_half(read, merged)]
            final[variants[0].name] = [merged]
        else:
            for variant in variants:
                variant.reads = covering[variant.name]
                final[variant.name] = [variant]
    for isoform in (isoform for variants in final.values() for isoform in variants):
        if isoform.num_reads > 0:
            iso_to_counts[isoform.name] = isoform.num_reads
            gene_reads = gene_to_tot.setdefault(isoform.gene_id, GeneReadCounts())
            # the gene's reads, which frac_support divides by; its spliced count is
            # not touched, these isoforms having no junctions
            gene_reads.total += isoform.num_reads
    return final

def _with_single_exon_isoforms(final, single_exon):
    "the final isoforms by name, each single-exon one in the place of the first-pass isoform it comes from"
    out = {}
    for name, isoform in final.items():
        for final_isoform in (single_exon.get(name, []) if isoform.juncs == () else [isoform]):
            out[final_isoform.name] = final_isoform
    return out

def calc_final_iso_support(read_ends_file, final_transcript_objs):
    iso_to_counts = {}
    gene_to_tot = {}
    for row in ReadEndsReader(read_ends_file):
        read, transcript = row.read, row.transcript
        start_sj_index, end_sj_index = row.start_sj_index, row.end_sj_index
        gene = final_transcript_objs[transcript].gene_id
        if gene not in gene_to_tot:
            gene_to_tot[gene] = GeneReadCounts()
        if transcript not in iso_to_counts:
            iso_to_counts[transcript] = 0
        # only spliced isoforms' reads have ends lines (assign_single_exon_isoforms),
        # and a read is counted for an isoform only if it is full-length on it
        if start_sj_index == 0 and end_sj_index == len(final_transcript_objs[transcript].juncs) - 1:
            iso_to_counts[transcript] += 1
            gene_to_tot[gene].spliced += 1
            gene_to_tot[gene].total += 1
        else:  # this is only kept to catch bugs in count_sam_transcripts transcript assignment
            # the FIXME above states that count_sam_transcripts no longer emits these, so
            # reaching this means the two differ about what ends.tsv contains
            raise FlairError(f"{read_ends_file}: read '{read}' on transcript '{transcript}' is not "
                             f"full length: junctions {start_sj_index} to {end_sj_index} of "
                             f"{len(final_transcript_objs[transcript].juncs)}; this is an internal "
                             "error, please report it with the input that produced it")
    return iso_to_counts, gene_to_tot

def promote_backup_subsets(args, removed_subsets, final_transcript_objs, iso_to_counts, gene_to_tot,
                           ends_path, usage):
    """Report a spliced isoform the subset filter removed after all, when every
    isoform it is a subset of fails support: a fragment of a well-supported isoform
    is still removed, but one of a read through or extra exon too weak to report
    doesn't take a well-supported isoform with it.  It gets the reads it was built
    from that no other isoform was assigned and that cover its unique sequence
    boundaries, as an assigned read must (covers_unique_bounds), at least
    sjc_support and subset_backup_support of them, and its ends from theirs
    (_one_end_variant).  It
    keeps the gene and reference transcript build_genes gave its junction chain, as
    any isoform does, rather than taking them from an isoform it is a subset of,
    which could put an annotated transcript in a readthrough gene; its reads count
    toward the gene's, as an assigned read's do.  Adds the promoted isoforms to
    final_transcript_objs, iso_to_counts and gene_to_tot.

    The isoform filtering counted and named every one of these as dropped, so the
    backup_subsets stage states how many came back and with how many reads."""
    if args.subset_backup_support <= 0 or not removed_subsets:
        return
    usage.entered(read_usage.BACKUP_SUBSETS, len(removed_subsets), unit=read_usage.ISOFORM)
    usage.entered(read_usage.BACKUP_SUBSETS,
                  sum(removed.subset.num_reads for removed in removed_subsets.values()))
    restored = []
    passing = {(isoform.strand, isoform.juncs) for name, isoform in final_transcript_objs.items()
               if isoform.juncs != () and _iso_passes_support_filter(args, name, isoform.gene_id, len(isoform.exons),
                                                                     iso_to_counts, gene_to_tot)[0]}
    assigned = {row.read for row in ReadEndsReader(ends_path)} if os.path.exists(ends_path) else set()
    # longest chains first, so an isoform's supersets are determined before it: a fragment
    # of a promoted subset is still a fragment
    for name, removed in sorted(removed_subsets.items(), key=lambda item: -len(item[1].subset.juncs)):
        subset = removed.subset
        if not ((subset.strand, subset.juncs) in passing
                or any((s.strand, s.juncs) in passing for s in removed.supersets)):
            promoted = _promote_subset(args, name, subset, removed.unique_seq, assigned, passing,
                                       final_transcript_objs, iso_to_counts, gene_to_tot)
            if promoted is not None:
                restored.append(promoted)
    _count_backup_subsets(usage, removed_subsets, restored)


def _count_backup_subsets(usage, removed_subsets, restored):
    "the subsets put back, counted apart from the isoform filtering that dropped them"
    reads = sum(iso.num_reads for iso in restored)
    usage.count(read_usage.BACKUP_SUBSETS, read_usage.RESTORED, len(restored), unit=read_usage.ISOFORM)
    usage.count(read_usage.BACKUP_SUBSETS, read_usage.RESTORED, reads)
    usage.count(read_usage.BACKUP_SUBSETS, read_usage.SUPERSET_REPORTED,
                len(removed_subsets) - len(restored), unit=read_usage.ISOFORM)
    usage.count(read_usage.BACKUP_SUBSETS, read_usage.SUPERSET_REPORTED,
                sum(subset.num_reads for subset, _, _ in removed_subsets.values()) - reads)
    # a subset put back leaves this stage as a reported isoform; one that stays
    # dropped was already counted by the isoform filtering
    usage.left(read_usage.BACKUP_SUBSETS, len(restored), unit=read_usage.ISOFORM)
    usage.left(read_usage.BACKUP_SUBSETS, reads)


def _promote_subset(args, name, subset, unique_seq, assigned, passing, final_transcript_objs,
                    iso_to_counts, gene_to_tot):
    """Keep a subset isoform whose supersets all failed support, where its own reads
    reach sjc_support and subset_backup_support.  Returns the isoform put back, or
    None where its own reads are too few."""
    # truncated reads of the isoforms it is a subset of, which don't reach its
    # own sequence, aren't its reads
    check_exons = subset_check_exons(subset)
    bounds = furthest_bounds(unique_bounds_past(unique_seq, check_exons[0], check_exons[-1], subset.strand))
    reads = [read for read in subset.reads
             if read.name not in assigned and covers_unique_bounds(subset, bounds, read.start, read.end)]
    if len(reads) >= max(args.sjc_support, args.subset_backup_support):
        # a copy of the subset, with its gene, strand and reference transcript
        promoted = _one_end_variant(subset, reads)
        promoted.unpadded_ends = (promoted.start, promoted.end)
        promoted.backup_subset = True
        logging.debug(f"subset isoform promoted, its supersets failing support: {name} ({len(reads)} reads)")
        final_transcript_objs[promoted.name] = promoted
        iso_to_counts[promoted.name] = len(reads)
        gene_reads = gene_to_tot.setdefault(promoted.gene_id, GeneReadCounts())
        gene_reads.spliced += len(reads)
        gene_reads.total += len(reads)
        passing.add((promoted.strand, promoted.juncs))
        return promoted
    return None

def unpadded_exons(exons, unpadded_ends, name=None):
    """A spliced isoform's exons with the realignment padding taken off its first and
    last exons, back to unpadded_ends.  An end at or past its exon's other edge is
    left where it is, as it would make the exon empty, or reversed, which Exon rejects
    with an assertion that stopped the run."""
    exons = list(exons)
    start, end = unpadded_ends
    if start < exons[0].end:
        exons[0] = Exon(start, exons[0].end)
    else:
        logging.debug(f"unpadded start {start} not before the first exon's end {exons[0].end}, kept at {exons[0].start}: {name}")
    if end > exons[-1].start:
        exons[-1] = Exon(exons[-1].start, end)
    else:
        logging.debug(f"unpadded end {end} not after the last exon's start {exons[-1].start}, kept at {exons[-1].end}: {name}")
    return exons


def _isoform_read_names(isoform, tname, transcript_to_reads):
    """The names of the reads counted for an isoform: a single-exon or promoted subset
    isoform has its own, and the reads of the other spliced ones are in the read map
    the realignment wrote.  A spliced isoform the final support filter drops has no row
    in that map; the reads counted for it are its own, as iso_to_counts records the
    same number."""
    if isoform.juncs == () or isoform.backup_subset or tname not in transcript_to_reads:
        return [read.name for read in isoform.reads]
    return transcript_to_reads[tname]


class _IsoformOutput(NamedTuple):
    "the four files a region's final isoforms are written to"
    bed: object
    fasta: object
    counts: object
    read_map: object

def _count_isoform_below_support(usage, isoform, tname, iso_to_counts, transcript_to_reads):
    "the final support filter dropping one isoform, with the reads counted for it"
    usage.count(read_usage.FINAL_SUPPORT, read_usage.SUPPORT_BELOW_THRESHOLD, 1,
                unit=read_usage.ISOFORM)
    usage.discard_count(read_usage.FINAL_SUPPORT, read_usage.SUPPORT_BELOW_THRESHOLD,
                        iso_to_counts.get(tname, 0),
                        lambda: _isoform_read_names(isoform, tname, transcript_to_reads),
                        detail=read_usage.isoform_label(isoform))

def _write_kept_isoform(out, isoform, tname, *, args, annots, genome, iso_to_counts,
                        frac_support, generate_map, transcript_to_reads):
    "one isoform the final support filter keeps, written to each of the four files"
    if len(isoform.exons) > 1:
        # removing the padding the realignment needed from the ends
        isoform.reset_from_exons(unpadded_exons(isoform.exons, isoform.unpadded_ends, isoform.name))
    thickStart, thickEnd, productivity, aaseq = predict_productivity(isoform, annots.start_codon_count,
                                                                     annots.gene_to_cds_starts,
                                                                     annots.transcript_to_nmd_except, genome)
    convert_to_flair_bed(isoform, thickStart=thickStart, thickEnd=thickEnd, read_support=iso_to_counts[tname],
                         frac_support=frac_support, productivity=productivity,
                         samples=(args.sample_name,), aaseq_id=aaseq).write(out.bed)
    out.fasta.write('>' + isoform.name + '\n')
    out.fasta.write(isoform.get_sequence(genome) + '\n')
    out.counts.writeRow((isoform.name, iso_to_counts[tname]))
    if generate_map:
        out.read_map.writeReads(isoform.name, _isoform_read_names(isoform, tname, transcript_to_reads))

def _write_supported_isoforms(out, final_transcript_objs, *, args, annots, genome, iso_to_counts,
                              gene_to_tot, generate_map, transcript_to_reads, usage):
    """Each isoform written or counted as dropped, returning how many were kept and the
    reads counted for those.  Spliced isoforms are checked against the gene's spliced
    total, single-exon ones against its full-length total."""
    kept = kept_reads = 0
    for tname, isoform in final_transcript_objs.items():
        passes_support, my_frac_support = _iso_passes_support_filter(
            args, tname, isoform.gene_id, len(isoform.exons), iso_to_counts, gene_to_tot,
            longest_supported=isoform.longest_supported)
        if not passes_support:
            _count_isoform_below_support(usage, isoform, tname, iso_to_counts, transcript_to_reads)
        else:
            kept += 1
            kept_reads += iso_to_counts.get(tname, 0)
            _write_kept_isoform(out, isoform, tname, args=args, annots=annots, genome=genome,
                                iso_to_counts=iso_to_counts, frac_support=my_frac_support,
                                generate_map=generate_map, transcript_to_reads=transcript_to_reads)
    return kept, kept_reads

def write_final_isoform_output(partition, args, final_transcript_objs, iso_to_counts, gene_to_tot, annots,
                               genome, generate_map, usage):
    """The region's isoforms, those that reach the support thresholds on the reads the
    realignment counted for them.  That filter is the last of the run's, and what it
    drops is the final_support stage."""
    usage.entered(read_usage.FINAL_SUPPORT, len(final_transcript_objs), unit=read_usage.ISOFORM)
    usage.entered(read_usage.FINAL_SUPPORT, sum(iso_to_counts.get(name, 0) for name in final_transcript_objs))
    # the realignment's read map, which names the reads of a spliced isoform: read
    # for the output map, and to name the reads this filter drops
    transcript_to_reads = {}
    if generate_map or usage.names_reads():
        for row in ReadMapReader(partition.output_path('countsam.read.map.tsv')):
            transcript_to_reads[row.isoform_id] = row.reads

    with open(partition.output_path('isoforms.bed'), 'w') as iso_fh, \
         open(partition.output_path('isoforms.fa'), 'w') as seq_fh, \
         IsoformCountsWriter(partition.output_path('isoforms.counts.tsv')) as counts_fh, \
         ReadMapWriter(partition.output_path('isoforms.read.map.tsv')) as map_fh:
        kept, kept_reads = _write_supported_isoforms(
            _IsoformOutput(iso_fh, seq_fh, counts_fh, map_fh), final_transcript_objs, args=args,
            annots=annots, genome=genome, iso_to_counts=iso_to_counts, gene_to_tot=gene_to_tot,
            generate_map=generate_map, transcript_to_reads=transcript_to_reads, usage=usage)
    usage.left(read_usage.FINAL_SUPPORT, kept, unit=read_usage.ISOFORM)
    usage.left(read_usage.FINAL_SUPPORT, kept_reads)
    dropped = len(final_transcript_objs) - kept
    if dropped > 0:
        logging.info(f'{plural(dropped, "isoform")} of {partition.region.name} below '
                     '--sjc_support, --single_exon_support or --frac_support on the reads counted '
                     'for them, in OUTPUT.read_usage.tsv as the final_support stage')


def _region_usage(files, partition, args):
    """The region's ReadUsage, with its discards writer on files when they are kept.
    With --keep_supplementary each alignment of a split read goes through the run on its
    own, so the stages after the intake count alignments."""
    discards = (files.enter_context(ReadDiscardsWriter(partition.file_prefix + READ_DISCARDS_SUFFIX))
                if args.read_discards else None)
    return ReadUsage(sample=args.sample_name, region=partition.region, discards=discards,
                     item_unit=ALIGNMENT if args.keep_supplementary else READ)

def _run_region(*, partition, gtf_data, junction_corrector, args):
    """One partition's isoforms, and why its reads were used or not.  The discards are
    written as they are found rather than kept, so a region of many reads keeps none
    of them, and a run without --read_discards keeps nothing per read."""
    with ExitStack() as files:
        usage = _region_usage(files, partition, args)
        _run_region_usage(partition=partition, gtf_data=gtf_data,
                          junction_corrector=junction_corrector, args=args, usage=usage)
    # written by every partition, so that combine_chunks has one file from each
    usage.write(partition.file_prefix + READ_USAGE_SUFFIX)


def _run_region_usage(*, partition, gtf_data, junction_corrector, args, usage):
    region = partition.region
    # junction chains are interned in class-level caches; with one thread every region
    # runs in this process, so they have to be dropped between regions
    ReadRec.clear_juncs_cache()
    Isoform.clear_juncs_cache()

    # first extract reads for region as fasta.  The region is 1-based and closed to
    # samtools, and region.start is a 0-based BED coordinate
    run_program([('samtools', 'view', '-h', args.genome_aligned_bam, f'{region.name}:{region.start + 1}-{region.end}'),
                 ('samtools', 'fasta', '-')],
                stdout=partition.output_path('reads.fasta'))
    if os.path.getsize(partition.output_path('reads.fasta')) > 0:
        _run_region_reads(partition=partition, region=region, gtf_data=gtf_data,
                          junction_corrector=junction_corrector, args=args, usage=usage)
    else:
        generate_empty_intermediate_files(partition.file_prefix, ['.firstpass.bed', '.isoforms.counts.tsv', '.isoforms.read.map.tsv', '.isoforms.bed', '.isoforms.fa', '.firstpass.reallyunfiltered.bed', '.firstpass.unfiltered.bed'])


def _annot_matches(partition, region, annots, genome, bam_file, args):
    """each read's match to an annotated transcript that passed the checks, after
    recording the reads' clipping in the genome alignment"""
    # genomic clipping: amount of clipping (from cigar) at ends of reads when aligned to genome
    # generates file with [read{\t}clipping amount] on each line
    # For comparing with amount of clipping after alignment to transcriptome
    # to check whether transcriptome alignment is comparable to or better than genomic alignment,
    # which can be considered to support isoform.

    # never zero reads here: _run_region only calls this when samtools fasta found
    # reads, and both skip secondary and supplementary alignments
    reads_read, clipping_file = generate_genomic_alignment_read_to_clipping_file(
        partition.file_prefix, bam_file, region.name, region.start, region.end)
    count_reads_read(reads_read)

    # aligning to reference transcriptome, then identifying reads that match well to reference transcripts
    # with filter_transcriptome_align
    if not args.no_align_to_annot:
        logging.debug('aligning to transcriptome reference')
    return identify_good_match_to_annot(
        partition.file_prefix, region, annots, genome, bam_file, no_align_to_annot=args.no_align_to_annot,
        directRNA=args.directRNA, stranded=args.stranded,
        fusion_breakpoints=args.fusion_breakpoints)


def _directly_assigned(args, partition, firstpass, spliced_reads):
    """the reads matching a firstpass isoform exactly, assigned without the realignment,
    and the reads no firstpass isoform can take, which aren't realigned either (see
    direct_assignment).  With fusion_breakpoints, count_sam_transcripts checks that
    reads cover the breakpoint, so every read is realigned"""
    if args.fusion_breakpoints:
        return {}, set()
    direct = direct_assignments(spliced_reads, firstpass.values(),
                                read_unique_bounds(partition.output_path('firstpass.uniquebound.tsv')))
    unassignable = unassignable_reads(spliced_reads, firstpass.values(), args.ss_window)
    logging.debug(f'{len(direct)} reads assigned to firstpass isoforms without realignment, '
                  f'{len(unassignable)} not realigned as no firstpass isoform can take them')
    return direct, unassignable


def _reads_of_removed_isoforms(candidates, firstpass):
    """the reads the isoform filter named as discarded: those of the candidates it
    removed that are in no isoform it kept.  Their chain is gone, so the realignment
    has nothing to align them to, and the reason they were not used is the one the
    filter gave"""
    kept = {read.name for isoform in firstpass.values() for read in isoform.reads}
    return {read.name for isoform in candidates.isoforms.values() for read in isoform.reads} - kept


def _realign_and_count(args, partition, firstpass, se_reads, direct, unassignable, named_by_filter, usage):
    """the other spliced reads aligned to the spliced firstpass isoforms and counted.
    What the realignment counted a read for no isoform for is merged into usage, from
    the files count_sam_transcripts writes"""
    # the read map is also what names the reads the final support filter drops
    read_map_file = (partition.output_path('countsam.read.map.tsv')
                     if args.generate_map or usage.names_reads() else None)
    num_realigned = _write_reads_subset(partition.output_path('reads.fasta'), partition.output_path('realign.reads.fasta'),
                                        {read.name for read in se_reads} | direct.keys() | unassignable)
    # the stage takes the spliced reads no first-pass isoform has already taken, with
    # the reads it has nothing to align, which the log line alone reported.  A read
    # of an isoform the filter removed is not among them: the filter named it, with
    # the reason that isoform went
    no_isoform_fits = sorted(unassignable - named_by_filter)
    usage.entered(read_usage.REALIGNMENT, num_realigned + len(no_isoform_fits))
    usage.discard_reads(read_usage.REALIGNMENT, read_usage.NO_ISOFORM_FITS, no_isoform_fits,
                        detail='no first-pass isoform has the chain, or has it in its own')
    if num_realigned > 0 and any(isoform.juncs != () for isoform in firstpass.values()):
        realign_usage = partition.output_path('realign.read_usage.tsv')
        realign_discards = partition.output_path('realign.read_discards.tsv') if usage.names_reads() else None
        transcriptome_align_and_count(partition.output_path('realign.reads.fasta'),
                                      partition.output_path('firstpass.fa'),
                                      partition.output_path('firstpass.bed'),
                                      partition.output_path('isoforms.counts.tsv'),
                                      read_map_file, False,  # not annot, requires stringent, returns different end values
                                      partition.output_path('reads.genomicclipping.tsv'),
                                      unique_bound=partition.output_path('firstpass.uniquebound.tsv'),
                                      directRNA=args.directRNA, stranded=args.stranded,
                                      fusion_breakpoints=args.fusion_breakpoints,
                                      read_usage_tsv=realign_usage, read_discards_tsv=realign_discards,
                                      secondary_alignments=(KEEP_SUBSET_SECONDARY_ALIGNMENTS
                                                            if keeps_subset_isoforms(args.filter)
                                                            else MINIMAP2_SECONDARY_ALIGNMENTS))
        usage.add_usage_file(realign_usage)
        if realign_discards is not None:
            usage.add_discards(ReadDiscardsReader(realign_discards))
        # the child counts its reasons and not the stage's ends, which are the
        # caller's: the caller has the count of the reads it sent
        usage.left(read_usage.REALIGNMENT,
                   num_realigned + len(no_isoform_fits) - usage.reasons_counted(read_usage.REALIGNMENT))
    else:
        # the reads the realignment would have counted are counted for no isoform:
        # there is no spliced isoform for them to be realigned to
        usage.count(read_usage.REALIGNMENT, read_usage.NO_TRANSCRIPT_PASSED, num_realigned)
        usage.left(read_usage.REALIGNMENT, 0)
        generate_empty_intermediate_files(partition.file_prefix, ['.isoforms.counts.tsv', '.countsam.read.map.tsv', '.isoforms.ends.tsv'])


def _count_firstpass_reads(args, partition, region, firstpass, spliced_reads, se_reads, named_by_filter,
                           iso_to_unique_bound, annots, genome, usage):
    """the reads of the firstpass isoforms, written to the region's ends and read map
    files: the annotated names and normalized ends of the isoforms first, since the
    assignment is made against them"""
    # this section identifies annotated gene and isoform names (primarily based on splice junction matching, secondarily by exon overlap)
    # also adjusts isoform strand, determines novel isoform and gene names
    # also normalizes transcript ends (temporarily extends ends so that transcript end alignment does not drive transcript assignment during transcriptome alignment)
    # writes out bed and fa files
    logging.debug('realigning to firstpass and getting final isoforms')
    write_firstpass(partition.file_prefix, region.name, firstpass, annots, genome, unique_bound=iso_to_unique_bound)

    direct, unassignable = _directly_assigned(args, partition, firstpass, spliced_reads)
    _realign_and_count(args, partition, firstpass, se_reads, direct, unassignable, named_by_filter, usage)
    with open(partition.output_path('isoforms.ends.tsv'), 'a') as ends_fh:
        write_direct_assignments(direct, ReadEndsWriter(None, outFh=ends_fh, writeHeader=False))


def _write_region_isoforms(args, partition, firstpass, se_reads, removed_subsets, annots, genome, usage):
    "the region's isoforms with their final ends and support, from the counted reads"
    # every spliced isoform's ends, from the reads assigned to it; this also writes
    # the read map, for every way spliced reads were assigned, from the ends
    final_transcript_objs = assign_final_ends(firstpass, partition.output_path('isoforms.ends.tsv'),
                                              partition.output_path('countsam.read.map.tsv') if args.generate_map else None,
                                              normalize_ends=args.normalize_ends,
                                              max_ends=args.max_ends, end_window=args.end_window,
                                              sjc_support=args.sjc_support, frac_support=args.frac_support)
    iso_to_counts, gene_to_tot = calc_final_iso_support(partition.output_path('isoforms.ends.tsv'), final_transcript_objs)
    # single-exon isoforms after the spliced reads are counted, which their support is a fraction of
    single_exon = assign_single_exon_isoforms([isoform for isoform in final_transcript_objs.values() if isoform.juncs == ()],
                                              iso_to_counts, gene_to_tot,
                                              se_support=args.single_exon_support, frac_support=args.frac_support)
    final_transcript_objs = _with_single_exon_isoforms(final_transcript_objs, single_exon)
    promote_backup_subsets(args, removed_subsets, final_transcript_objs, iso_to_counts, gene_to_tot,
                           partition.output_path('isoforms.ends.tsv'), usage)
    write_final_isoform_output(partition, args, final_transcript_objs, iso_to_counts, gene_to_tot, annots, genome,
                               args.generate_map, usage)


def _run_region_reads(*, partition, region, gtf_data, junction_corrector, args, usage):
    # FIXME confusing name if taking gtf_data,
    # FIXME: should only have region, so why take region arg
    # a partition is one cluster, so gtf_data, the junctions and the firstpass isoforms
    # reads are realigned to are all the cluster's; nothing here may be given more than
    # that (dev/design/clusters-and-partitions.md)
    annots = annot_data_from_gtf(gtf_data, region)

    # then align reads to transcriptome and run count_sam_transcripts
    with GenomeFasta(args.genome) as genome, \
         pysam.AlignmentFile(args.genome_aligned_bam, 'rb') as bam_file:
        _build_region_isoforms(partition, region, annots, genome, bam_file, junction_corrector,
                               args, usage)


def _corrected_region_reads(partition, region, annots, genome, bam_file, junction_corrector, args, usage):
    """The region's reads matched to the annotation, then corrected and grouped by junction
    chain, which also corrects read strandedness.  Returns the junction chains to read
    ends, and the single-exon reads."""
    read_to_annot_transcript = _annot_matches(partition, region, annots, genome, bam_file, args)
    logging.debug('correcting and grouping reads, filtering isoforms')
    sj_to_ends = {}
    filter_correct_group_reads(bam_file=bam_file, region=region,
                               read_to_annot_transcript=read_to_annot_transcript,
                               annots=annots, junction_corrector=junction_corrector,
                               genome=genome,
                               quality=args.quality, keep_sup=args.keep_supplementary,
                               sj_to_ends=sj_to_ends, usage=usage,
                               stranded=args.stranded,
                               check_motifs=not args.trust_junctions)
    bam_file.close()
    return sj_to_ends, single_exon_reads(sj_to_ends)


def _count_or_empty_firstpass(firstpass, args, partition, region, candidates, spliced_reads,
                              se_reads, iso_to_unique_bound, annots, genome, usage):
    "the reads counted for the first-pass isoforms, or empty files when there are none"
    if len(firstpass) > 0:
        _count_firstpass_reads(args, partition, region, firstpass, spliced_reads, se_reads,
                               _reads_of_removed_isoforms(candidates, firstpass),
                               iso_to_unique_bound, annots, genome, usage)
    else:
        logging.debug('no firstpass isoforms found')
        generate_empty_intermediate_files(partition.file_prefix,
                                          ['.firstpass.fa', '.firstpass.bed', '.isoforms.counts.tsv',
                                           '.countsam.read.map.tsv', '.isoforms.ends.tsv'])


def _build_region_isoforms(partition, region, annots, genome, bam_file, junction_corrector, args, usage):
    """The region's isoforms, from its reads: corrected and grouped by junction chain, made
    into first-pass isoforms with their ends clustered, filtered, then counted and
    written.  Single-exon isoforms are separated from spliced ones here, as the two are
    given annotated gene and isoform names differently."""
    sj_to_ends, se_reads = _corrected_region_reads(partition, region, annots, genome, bam_file,
                                                   junction_corrector, args, usage)
    candidates, spliced_reads = process_juncs_to_firstpass_isos(args, partition.file_prefix, sj_to_ends,
                                                                annots, region.name, usage)
    # filter isoforms: remove subsets, generate unique boundary sequences
    removed_subsets = {}
    firstpass, iso_to_unique_bound = filter_firstpass_isos(args, candidates, annots, usage,
                                                           removed_subsets=removed_subsets)
    _count_or_empty_firstpass(firstpass, args, partition, region, candidates, spliced_reads, se_reads,
                              iso_to_unique_bound, annots, genome, usage)
    _write_region_isoforms(args, partition, firstpass, se_reads, removed_subsets, annots, genome, usage)


TSV_SUFFIXES = ('.isoforms.counts.tsv', '.isoforms.read.map.tsv')

# the joined partition files still have the hash ids of the regions that built them,
# so they are joined under this prefix and the run's outputs are written from them by
# fix_iso_labels.  Joined under the output names, a run that stopped between the two
# left files with hash ids under the names of the run's results, which the next
# command reads without a word
JOINED_PREFIX = '.joined'


def _report_unstranded_single_exon(usage_rows, output):
    """Report the single-exon reads dropped for want of a strand at the default log
    level.  The gene they cover is then absent from the transcriptome, and the run
    reported nothing else that states why (BrooksLabUCSC/flair#726)."""
    dropped = sum(row.count for row in usage_rows
                  if row.stage == read_usage.GROUPING and row.reason == read_usage.STRAND_UNRESOLVED)
    if dropped > 0:
        logging.info(f'{plural(dropped, "single-exon read")} dropped for want of a strand: '
                     f'no poly(A) tail and no annotated single-exon transcript at the locus, '
                     f'so the transcripts they support are not reported.  Counted in '
                     f'{output + READ_USAGE_SUFFIX}, and --stranded gives the reads the '
                     f'strand of their alignment')

def combine_chunks(args, output, partitions):
    prefixes = [p.file_prefix for p in partitions]
    with_hash_ids = ['.isoforms.bed', '.isoforms.fa', '.isoforms.counts.tsv']
    if args.generate_map:
        with_hash_ids.append('.isoforms.read.map.tsv')
    combine_temp_files_by_suffix(output + JOINED_PREFIX, prefixes, with_hash_ids, headers=TSV_SUFFIXES)
    if args.keep_intermediate:
        combine_temp_files_by_suffix(output, prefixes,
                                     ['.firstpass.reallyunfiltered.bed', '.firstpass.unfiltered.bed',
                                      '.firstpass.bed'], headers=TSV_SUFFIXES)
    # summed rather than joined, so that a reason counted in several regions is one
    # row per region rather than one per partition file
    usage_rows = combine_usage_files([p.file_prefix + READ_USAGE_SUFFIX for p in partitions])
    _report_unstranded_single_exon(usage_rows, output)
    write_usage_rows(compressed_path(output + READ_USAGE_SUFFIX), usage_rows)
    if args.read_discards:
        # joined rather than summed: a row is one read, and the partitions' rows are
        # of different reads
        combine_temp_files_by_suffix(output, [p.file_prefix for p in partitions], [READ_DISCARDS_SUFFIX],
                                     headers=(READ_DISCARDS_SUFFIX,), compress=True)

class _RunIds:
    """The id given to each isoform, gene and protein of a run, in the order the
    joined BED lists them, by the hash the partitions named it with."""

    def __init__(self):
        self.iso_hash_to_id = {}
        self.gene_hash_to_id = {}
        self.aaseq_to_id = {}

    @staticmethod
    def _id_of(table, key, prefix):
        "the id of key, a new one in prefix's series the first time it is seen"
        if key not in table:
            table[key] = f'{prefix}{len(table) + 1:08d}'
        return table[key]

    def rename(self, bed_rec, joined):
        "the record with its hashes replaced by the ids of this run"
        if bed_rec.name in self.iso_hash_to_id:
            # one id on two isoforms, which the counts matrix and the read map
            # would contain as one; the names are hashes of the exons (store_by_name)
            raise FlairError(f'two isoforms of {joined} have the name {bed_rec.name}, '
                             f'the second at {bed_rec.chrom}:{bed_rec.chromStart}-{bed_rec.chromEnd}; '
                             'report it at https://github.com/BrooksLabUCSC/flair/issues with this message')
        bed_rec.name = self._id_of(self.iso_hash_to_id, bed_rec.name, 'FLT')
        bed_rec.gene_id = self._id_of(self.gene_hash_to_id, bed_rec.gene_id, 'FLG')
        if bed_rec.aaseq_id is not None:
            bed_rec.aaseq_id = self._id_of(self.aaseq_to_id, bed_rec.aaseq_id, 'FLP')
        return bed_rec


def _write_renamed_isoforms(joined, run_ids, fh):
    "each isoform of the joined BED, under the ids of this run"
    for bed_rec in BedReader(joined, bedClass=FlairBed):
        run_ids.rename(bed_rec, joined).write(fh)


def get_new_ids(output):
    """the run's isoform BED, written from the joined one with an id per isoform, gene
    and protein in place of the hashes, and the map from hash to isoform id for the
    other files"""
    joined = output + JOINED_PREFIX + '.isoforms.bed'
    run_ids = _RunIds()
    with open_sorted_bed(compressed_path(output + '.isoforms.bed')) as fh:
        _write_renamed_isoforms(joined, run_ids, fh)
    write_aaseqs(compressed_path(output + '.aaseq.tsv'), run_ids.aaseq_to_id)
    return run_ids.iso_hash_to_id

def _write_renamed_rows(in_fh, fh, iso_hash_to_id):
    """the header, then each row whose first field is an isoform of the output under its
    new id.  A row of this file can name an isoform the final filters dropped"""
    fh.write(in_fh.readline())  # header, whose first field is a column name
    for line in in_fh:
        fields = line.split('\t', 1)
        if fields[0] in iso_hash_to_id:
            fields[0] = iso_hash_to_id[fields[0]]
            fh.write('\t'.join(fields))

def fix_ids_txt_file(iso_hash_to_id, oldfile, newfile):
    """Rename the ids in the first column, keeping the header.  This is the last
    write to these two files, so it is where they are compressed."""
    with fileOps.opengz(oldfile) as in_fh, fileOps.AtomicFileOpen(newfile, 'w') as fh:
        _write_renamed_rows(in_fh, fh, iso_hash_to_id)

def _write_renamed_records(oldfile, fh, iso_hash_to_id):
    "each record whose name is an isoform of the output, under its new id"
    keeping = False
    for line in open(oldfile):
        if line[0] == '>':
            keeping = line[1:].rstrip('\n') in iso_hash_to_id
            if keeping:
                line = '>' + iso_hash_to_id[line[1:].rstrip('\n')] + '\n'
        if keeping:
            fh.write(line)

def fix_ids_fa_file(iso_hash_to_id, oldfile, newfile):
    with open_fasta_output(newfile) as fh:
        _write_renamed_records(oldfile, fh, iso_hash_to_id)

def fix_iso_labels(output, generate_map):
    """The run's isoforms, sequences, counts and read map, written from the joined
    partition files with an id per isoform in place of the hash of its exons.  The
    joined files are removed: each of the run's own is written from them complete."""
    joined = output + JOINED_PREFIX
    iso_hash_to_id = get_new_ids(output)
    fix_ids_txt_file(iso_hash_to_id, joined + '.isoforms.counts.tsv',
                     compressed_path(output + '.isoforms.counts.tsv'))
    fix_ids_fa_file(iso_hash_to_id, joined + '.isoforms.fa', output + '.isoforms.fa')
    suffixes = ['.isoforms.bed', '.isoforms.fa', '.isoforms.counts.tsv']
    if generate_map:
        fix_ids_txt_file(iso_hash_to_id, joined + '.isoforms.read.map.tsv',
                         compressed_path(output + '.isoforms.read.map.tsv'))
        suffixes.append('.isoforms.read.map.tsv')
    for suffix in suffixes:
        os.unlink(joined + suffix)

####
# main
####

def region_chromosomes(regions, genome_fa):
    """The whole chromosomes of the --region/--region_bed regions, which the annotation
    is loaded for: the regions themselves are expanded over the reads and transcripts
    that overlap them, and the annotation is subset per partition after that"""
    chroms = sorted({region.name for region in regions})
    genome_seqs = set(genome_fa.references)
    missing = [chrom for chrom in chroms if chrom not in genome_seqs]
    if missing:
        raise FlairInputDataError(f"--region/--region_bed names {', '.join(missing)}, which the genome "
                                  f"does not have; the regions must name sequences of "
                                  f"{genome_fa.filename.decode()}")
    return [SeqRange(chrom, 0, genome_fa.get_reference_length(chrom)) for chrom in chroms]


def write_partition_regions(regions, output):
    """The regions transcripts were built in, as an output: with --region/--region_bed,
    the given regions after they were expanded over the reads and transcripts that
    overlap them"""
    with open_output(output + '.regions.bed') as fh:
        write_regions(regions, fh)


# a partition worker keeps its cluster's reads while it corrects and assembles them,
# measured at about this much memory per input item (notes, scaling review)
BYTES_PER_PARTITION_ITEM = 2700
# the item count past which that is worth reporting before the run rather than after it
LARGE_PARTITION_ITEMS = 2000000


def report_partition_sizes(regions, item_counts):
    """Log the largest cluster and what one worker will need for it.  A cluster is
    never split (dev/design/clusters-and-partitions.md), so its reads set the most
    memory any one worker needs, whatever --threads is."""
    if len(item_counts) == 0:
        return
    items = max(item_counts)
    region = regions[item_counts.index(items)]
    where = f'{region.name}:{region.start}-{region.end}'
    logging.info(f'largest partition {where}, {items} reads and annotated transcripts')
    if items >= LARGE_PARTITION_ITEMS:
        logging.warning(
            f'partition {where} contains {items} reads and annotated transcripts, which one worker '
            f'corrects and assembles on its own, needing roughly '
            f'{items * BYTES_PER_PARTITION_ITEM / 1e9:.0f} GB.  Overlapping reads are never split '
            'between partitions, so lower --threads to run fewer of them at once, or give --region '
            'or --region_bed to work on part of the genome')


def _parse_while_partitioning(executor, args, annot_regions, region_bed):
    """The annotation and the junction database, parsed while flair_partition runs on
    executor, and that run's regions and weights"""
    partitioning = executor.submit(partition_regions, args.genome_aligned_bam,
                                   args.annot_gtf, max(1, args.threads - 1), region_bed)
    annot_gtf_data = None
    if args.annot_gtf:
        logging.info('loading annotation GTF')
        annot_gtf_data = gtf_data_parser(args.annot_gtf, attrs=GtfAttrsSet.FLAIR,
                                         include_features=TRANSCRIPT_EXON_FEATURES, regions=annot_regions)
        check_annotation(annot_gtf_data, args.genome, region_filtered=annot_regions is not None)
    logging.info('building intron support database')
    junction_corrector = junction_corrector_factory(args.ss_window, args.junction_support,
                                                    annot_gtf_data=annot_gtf_data,
                                                    intron_beds=args.junction_bed,
                                                    star_sj_tabs=args.junction_star)
    regions, weights = partitioning.result()
    return annot_gtf_data, junction_corrector, regions, weights


def flair_transcriptome(*, genome_aligned_bam, genome, sample_name, output, annot_gtf,
                        junction_star, junction_bed, junction_support, ss_window, end_window,
                        sjc_support, single_exon_support, frac_support, directRNA, stranded, keep_internally_primed,
                        trust_junctions, no_align_to_annot,
                        max_ends, filter, keep_supplementary, quality, threads,
                        fusion_breakpoints, keep_intermediate, temp_dir, normalize_ends, generate_map,
                        read_discards=False, regions=None, subset_backup_support=10):
    args = TranscriptomeOpts(genome_aligned_bam=genome_aligned_bam, genome=genome,
                             sample_name=sample_name, output=output, annot_gtf=annot_gtf,
                             junction_star=junction_star, junction_bed=junction_bed,
                             junction_support=junction_support, ss_window=ss_window,
                             end_window=end_window, sjc_support=sjc_support,
                             single_exon_support=single_exon_support, frac_support=frac_support,
                             subset_backup_support=subset_backup_support,
                             directRNA=directRNA, stranded=stranded or directRNA, keep_internally_primed=keep_internally_primed,
                             trust_junctions=trust_junctions,
                             no_align_to_annot=no_align_to_annot, max_ends=max_ends,
                             filter=filter, keep_supplementary=keep_supplementary,
                             quality=quality, threads=threads,
                             regions=regions, fusion_breakpoints=fusion_breakpoints,
                             keep_intermediate=keep_intermediate, temp_dir=temp_dir, normalize_ends=normalize_ends,
                             generate_map=generate_map, read_discards=read_discards)

    logging.info('loading genome')
    genome_fa = GenomeFasta(args.genome)

    parse_filter(args.filter)
    temp_dir = make_run_temp_dir(args.output, args.temp_dir)
    logging.info(f'temporary files in {temp_dir}')
    try:
        # partitioning, mostly flair_partition, runs while the annotation is parsed; it
        # gets one thread fewer, since the parsing uses one
        logging.info('partitioning genome')
        # with regions, only the annotation of their chromosomes is parsed, and the
        # regions go to flair_partition as a BED
        annot_regions = region_chromosomes(args.regions, genome_fa) if args.regions else None
        region_bed = write_regions_bed(args.regions, os.path.join(temp_dir, 'regions.bed')) if args.regions else None
        with ThreadPoolExecutor(max_workers=1) as executor:
            annot_gtf_data, junction_corrector, regions, weights = _parse_while_partitioning(
                executor, args, annot_regions, region_bed)
        write_partition_regions(regions, args.output)

        runner = PartitionRunner(regions, temp_dir, gtf_data=annot_gtf_data, junction_corrector=junction_corrector,
                                 threads=args.threads, weights=weights)
        # the partition count and the distribution of their sizes are reported by
        # flair_partition, which runs at this run's log level
        report_partition_sizes(regions, weights)

        logging.info('running partitions')
        runner.run(_run_region, args=args)
        # the annotation and the junction corrector are not needed by what follows
        runner.release()
        combine_chunks(args, args.output, runner.partitions)

        #  simplify isoform and gene ID hashes in bed file, read map, counts, and fa files
        fix_iso_labels(args.output, args.generate_map)

        # index of column with gene id in extracols, then additional column indexes + names
        bed_to_gtf(compressed_path(args.output + '.isoforms.bed'),
                   compressed_path(args.output + '.isoforms.gtf'), is_flair_bed=True)

        make_big_bed(genome_fa, args.output + '.isoforms')

        report_result_count('isoform', count_records(compressed_path(args.output + '.isoforms.bed')),
                            remedy='lower --sjc_support, --single_exon_support or --frac_support, or check that '
                            'the reads are aligned to the genome and annotation given')
        report_reads_used(sum(row.full_length_reads for row in
                              IsoformCountsReader(compressed_path(args.output + '.isoforms.counts.tsv'))),
                          'assigned to a reported isoform',
                          'read aligned in the regions', 'reads aligned in the regions')

    finally:
        # also on failure, so runs don't leave their files in $TMPDIR
        if args.keep_intermediate:
            logging.info(f'intermediate files kept in {temp_dir}')
        else:
            shutil.rmtree(temp_dir, ignore_errors=True)

    genome_fa.close()
