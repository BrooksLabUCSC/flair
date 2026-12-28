#! /usr/bin/env python3

import os
import pysam
import logging
from typing import NamedTuple
from collections import namedtuple
from flair import FlairInputDataError, PosRange
from flair.gtf_to_bed import gtf_data_to_bed
from flair.convert_synthetic_to_genome_bed import convert_synthetic_isos, get_paralog_ref, paralog_groups_for_genes
from flair.identify_prelim_fusions import GeneInfo, GenePos, id_chimeras, scan_genome_alignment
from flair.prelim_fusion_bed import PrelimFusionLocus, write_prelim_fusion_locus
from flair.gtf_io import gtf_data_parser, GtfAttrsSet, TRANSCRIPT_EXON_FEATURES
from flair.annotation_data import AnnotsByChrom
from flair.make_synthetic_fusion_reference import make_synthetic_reference
from flair.read_processing import get_sequence_from_bed
from flair.pycbio.hgdata.bed import BedReader
from flair.flair_bed import FlairBed
from flair.bed_to_gtf import bed_to_gtf
from flair.isoform_data import make_big_bed, Junc
from flair.fusion_table import write_fusion_table, write_table
from flair.flair_transcriptome import DEFAULT_FILTER, parse_filter
from flair.io_utils import (GenomeFasta, index_bam, index_fasta, keep_or_remove,
                            make_run_temp_dir, run_program)
from flair.pycbio.sys import fileOps
from flair.reuse import provenance, record_provenance, reuse_file
from contextlib import ExitStack
from flair.read_discards_tsv import ReadDiscardsWriter
from flair.read_usage import READ_DISCARDS_SUFFIX, READ_USAGE_SUFFIX, ReadUsage
from flair.run_checks import (check_annotation, check_option_ranges, check_sample_name, precheck,
                              report_result_count,
                              count_records)
from flair.output_compress import compressed_path, open_output, open_fasta_output, output_paths

# the programs a run executes, checked before it starts; it runs flair transcriptome
# on the synthetic fusion genome, so that subcommand's programs are here too
PROGRAMS = ('flair', 'flair_partition', 'bedtools', 'samtools', 'minimap2', 'bedToBigBed', 'intron-prospector')


def add_subparser(subparsers):
    desc = ("Identify gene fusions and generate a fusion transcriptome.  Reads must be stranded, each "
            "oriented 5' to 3' as its RNA: the 5' and 3' genes of a fusion come from the order of a read's "
            "pieces, so a reversed read gives the fusion backwards, which is then rejected, and poorly "
            "stranded data will miss fusions.")
    parser = subparsers.add_parser('fusion', help="Identify gene fusions", description=desc)
    required = parser.add_argument_group('required named arguments')
    required.add_argument('-g', '--genome', type=str, required=True,
                          help='FASTA of reference genome')
    required.add_argument('-f', '--gtf', dest='annot_gtf', metavar='GTF', type=str, required=True,
                          help='GTF annotation file, used for renaming FLAIR isoforms to annotated isoforms and adjusting TSS/TESs')
    required.add_argument('-b', '--genome_aligned_bam', type=str, required=True,
                          help='BAM file of reads aligned to the genome with minimap2 -ax splice.  All reads, '
                               'not only the chimeric ones: reads are also aligned to annotated transcripts, which '
                               'finds partner pieces the genome alignment leaves clipped.  The chimeric reads taken '
                               'from it are kept as OUTPUT.genome_aligned.chim.bam and '
                               'OUTPUT.transcriptome_aligned.chim.bam, which a later run with this -o reuses '
                               'when they were made from the same bam, genome, annotation and '
                               '--min_fragment_size, and makes again otherwise')
    required.add_argument('--sample_name', required=True,
                          help='name of the sample, written as metadata in the output files')
    parser.add_argument('-o', '--output',
                        help='output file name base for FLAIR isoforms, defaults to --sample_name.  The chimeric '
                             'reads bams OUTPUT.genome_aligned.chim.bam and OUTPUT.transcriptome_aligned.chim.bam '
                             'from an earlier run with this -o are reused when that run was given the same -b, '
                             '-g, -f and --min_fragment_size')
    parser.add_argument('-t', '--threads', type=int, default=12,
                        help='number of threads for minimap2 and for flair transcriptome on the synthetic '
                             'fusion genome (default: %(default)s)')
    parser.add_argument('--min_fragment_size', type=int, default=40,
                        help='minimum size of alignment kept, used in minimap -s. More important '
                             'when doing downstream fusion detection (default: %(default)s)')
    parser.add_argument('--min_support', type=float, default=3.0,
                        help='minimum number of supporting reads for a fusion (default: %(default)s)')
    parser.add_argument('--max_loci', type=int, default=2,
                        help='max loci detected in fusion. Set higher for detection of 3-gene+ fusions (default: %(default)s)')
    parser.add_argument('--max_dist_to_tss', type=int, default=15000,
                        help="maximum allowed distance of a fusion's 5' end to an annotated transcript start "
                             "of its 5' gene upstream of it.  With fragmented or 5' truncated reads, which start "
                             "far from any TSS, set this very high or to -1, which does not check this "
                             "(default: %(default)s)")
    parser.add_argument('--min_dist_between_breakpoints', type=int, default=100000,
                        help='minimum allowed distance between breakpoints when they are on the same '
                             'strand; removes read-through transcripts.  A fusion from a deletion between genes '
                             'closer than the maximum intron length of the genome alignment (minimap2 -G) aligns '
                             'as one spliced read and is not found: to find fusions between close genes, align '
                             'with a smaller minimap2 -G and lower this to match (default: %(default)s)')
    parser.add_argument('--max_partners', type=int, default=1000,
                        help='maximum number of fusion partners of a gene in one role (5\' gene, 3\' gene or '
                             'between them) before its fusions are rejected as promiscuous.  A gene with many '
                             'partners can be an alignment or library artifact, but in highly rearranged genomes, '
                             'such as cancer cell lines with amplified regions, genes have many real partners: in '
                             'MCF7, SULF2 is the 5\' gene of 5 fusions and the 3\' gene of ARFGEF2--SULF2.  The '
                             'high default keeps them; lower it for genomes without substantially rearranged genomes '
                             '(default: %(default)s)')
    parser.add_argument('--quality', type=int, default=10,
                        help='minimum MAPQ of every piece of a chimeric read in the genome alignment for the '
                             'read to count toward a fusion. Applies to the genome alignments only, not to the '
                             'alignment of reads to annotated transcripts, where a read of a gene with several '
                             'overlapping isoforms has a low MAPQ regardless.  The default is higher than in the '
                             'subcommands that assign a read to an isoform: each piece of a chimeric read is short, '
                             'and a piece placed on the wrong copy of a repeated sequence reports a fusion that is '
                             'not there (default: %(default)s)')
    parser.add_argument('--frac_support', type=float, default=0.05,
                        help='minimum fraction of a fusion\'s reads for a fusion isoform to be reported; '
                             'a fusion with one dominant isoform drops its minor ones below this.  For the most '
                             'recall, give 0 with --filter comprehensive (default: %(default)s)')
    parser.add_argument('--filter', default=DEFAULT_FILTER,
                        metavar='{nosubset,comprehensive,ginormous,<N>X}',
                        help='which subset fusion isoforms, a contiguous part of another, to keep, as flair '
                             'transcriptome\'s --filter: nosubset, comprehensive, ginormous or <N>X.  A fusion\'s '
                             'reads are often 5\' truncated, and with nosubset its isoforms take only its few '
                             'full-length reads: for the most recall, give comprehensive, every spliced subset '
                             'isoform kept, with --frac_support 0 (default: %(default)s)')
    parser.add_argument('--no_transcriptome_alignment', action='store_true',
                        help='find fusions from the chimeric reads of the genome alignment only, without '
                             'aligning reads to annotated transcripts.  About half the time and a third of the '
                             'memory, and -b can then contain only the chimeric reads, but drops fusion reads whose '
                             'partner piece the genome alignment leaves clipped, particularly short 5\' exons')
    parser.add_argument('--temp_dir',
                        help='directory for temporary files; each run makes its own directory, named for the '
                             'output, in it, with the annotated transcripts, the preliminary fusion reads and '
                             'the synthetic fusion genome with its annotation, breakpoints, alignments and '
                             'flair transcriptome output (default: $TMPDIR or the system temporary directory)')
    parser.add_argument('--keep_intermediate', action='store_true',
                        help="keep intermediate and temporary files for debugging, in the run's own directory, "
                             'whose path the run reports: it is in --temp_dir when that is given and in $TMPDIR '
                             'otherwise.  The fusion isoforms can be viewed on the synthetic fusion genome it '
                             'contains.  The chimeric reads bams and OUTPUT.fusions.prelim.bed are beside the '
                             'output and always kept')
    parser.add_argument('--read_discards', action='store_true',
                        help='write the chimeric reads this run does not use, '
                             '<output>.read_discards.tsv: a row of a read, the stage that went no '
                             'further with it and why.  The counts of <output>.read_usage.tsv are '
                             'written whatever this is; this names the reads those counts are of.  '
                             'It is a row per discarded read, which for a large library is a large '
                             'file: run a region while investigating '
                             '(docs/source/understanding-results.rst)')
    parser.set_defaults(entry=fusion_cmd)


# what a run writes, so that an input that is one of them is rejected before the run
# starts (precheck)
OUTPUT_TEXT_SUFFIXES = ('.fusions.isoforms.bed', '.fusions.isoforms.gtf', '.fusions.isoforms.fa',
                        '.fusions.isoforms.counts.tsv', '.fusions.isoforms.read.map.tsv',
                        '.fusions.aaseq.tsv', '.fusions.tsv',
                        READ_USAGE_SUFFIX, READ_DISCARDS_SUFFIX)
# the files written under their plain names, whatever --compress: the preliminary
# fusions are a text file among them, written and read by name beside the output
OUTPUT_BINARY_SUFFIXES = ('.fusions.isoforms.bb', '.genome_aligned.chim.bam',
                          '.transcriptome_aligned.chim.bam', '.fusions.prelim.bed')


def fusion_cmd(args):
    check_sample_name(args.sample_name)
    parse_filter(args.filter)
    if args.max_dist_to_tss < -1:
        raise FlairInputDataError(f"--max_dist_to_tss is {args.max_dist_to_tss}, which is not a distance "
                                  "of 0 or more; give -1 to report a fusion whatever the distance from "
                                  "its 5' end to an annotated transcript start")
    check_option_ranges(args, fraction=('frac_support',),
                        count=('min_support', 'min_dist_between_breakpoints', 'max_partners', 'quality'),
                        positive=('threads', 'max_loci', 'min_fragment_size'))
    output = args.output if args.output is not None else args.sample_name
    precheck(files={'annotation GTF': args.annot_gtf, 'aligned reads BAM': args.genome_aligned_bam},
             programs=PROGRAMS, genome=args.genome, alignments=(args.genome_aligned_bam,),
             outputs=output_paths(output, OUTPUT_TEXT_SUFFIXES, OUTPUT_BINARY_SUFFIXES))
    detectfusions(genome=args.genome, annot_gtf=args.annot_gtf,
                  genome_aligned_bam=args.genome_aligned_bam, sample_name=args.sample_name,
                  output=output,
                  threads=args.threads, min_fragment_size=args.min_fragment_size,
                  min_support=args.min_support, max_loci=args.max_loci,
                  # -1 turns the TSS distance check off
                  max_dist_to_tss=None if args.max_dist_to_tss == -1 else args.max_dist_to_tss,
                  min_dist_between_breakpoints=args.min_dist_between_breakpoints,
                  frac_support=args.frac_support, subset_filter=args.filter, quality=args.quality,
                  max_partners=args.max_partners, transcriptome_alignment=not args.no_transcriptome_alignment,
                  keep_intermediate=args.keep_intermediate, temp_dir=args.temp_dir,
                  read_discards=args.read_discards)

def report_nofusions(outputprefix):
    # the empty outputs; the run goes on to report the fusion count, which states
    # that there are none and what to do about it
    # written through the openers, so that a compressed run gets an empty gzip file
    # rather than an empty file wearing a .gz name
    with open_output(outputprefix + '.fusions.isoforms.bed'):
        pass
    with open_fasta_output(outputprefix + '.fusions.isoforms.fa'):
        pass
    for tsv in ('.fusions.isoforms.counts.tsv', '.fusions.isoforms.read.map.tsv'):
        with open_output(outputprefix + tsv):
            pass
    with open_output(outputprefix + '.fusions.aaseq.tsv') as fh:
        fh.write('aaseq_id\taaseq\n')
    write_table([], outputprefix + '.fusions.tsv')

def align_to_synth_genome(genome, reads, output, additional_options):
    mm2_cmd = ['minimap2', '-ax', 'splice'] + additional_options + [genome, reads]
    samtools_filter_cmd = ('samtools', 'view', '-F', '2048', '-hb', '-')
    # the alignment is sorted into a temporary file and renamed when it is complete,
    # so an interrupted run leaves no bam that a later run takes for a finished one
    with fileOps.AtomicFileCreate(output) as tmp_bam:
        run_program([mm2_cmd, samtools_filter_cmd, ('samtools', 'sort', '-o', tmp_bam, '-')])
    index_bam(output)


CANONICAL_MOTIFS = {"GT/AG", "GC/AG", "AT/AC"}
# a non-canonical breakpoint junction must have this share of the reads crossing the breakpoint
NONCANONICAL_MIN_SHARE = 0.5


def _breakpoints_within(fusiontobp, chrom, start, end):
    "the breakpoints of a fusion contig that lie strictly inside an interval on it"
    return [bp for bp in fusiontobp.get(chrom, ()) if start < bp < end]


def is_primary(a):
    return a.is_mapped and not a.is_secondary and not a.is_supplementary


def _count_crossing_reads(aligns, fusiontobp, crossing):
    "each primary alignment counted against every breakpoint it spans"
    for a in aligns:
        if is_primary(a):
            for bp in _breakpoints_within(fusiontobp, a.reference_name, a.reference_start, a.reference_end):
                crossing[(a.reference_name, bp)] += 1


def count_breakpoint_reads(bam, fusiontobp):
    """(fusion contig, breakpoint) -> the number of reads aligned across that
    breakpoint.  A fusion of three genes has two of them, and a read can cross
    either or both"""
    crossing = {(contig, bp): 0 for contig, bps in fusiontobp.items() for bp in bps}
    with pysam.AlignmentFile(bam, 'rb') as aligns:
        _count_crossing_reads(aligns, fusiontobp, crossing)
    return crossing


def select_junctions(junctions, fusiontobp, crossing):
    """The rows of the junctions (intron-prospector BED6 records on the synthetic
    genome) to pass flair transcriptome: canonical ones with 2 or more reads, and for
    a fusion with no such junction across its breakpoint, the junctions across it with
    2 or more reads that are NONCANONICAL_MIN_SHARE of the reads crossing it.  A
    breakpoint inside an exon has no splice site, so its junction needn't be
    canonical, but the reads should support the same one: in MCF7, TAOK3--RPS2's 21 reads
    crossed its breakpoint at a dozen non-canonical junctions, and 3 sharing one
    made a fusion isoform."""
    junctions = [bed for bed in junctions if bed.score >= 2]
    good_sj, has_canonical_bp = [], set()
    for bed in junctions:
        # for synthetic alignment, all junctions should be '+'
        if bed.name.split('_')[-1] in CANONICAL_MOTIFS and bed.strand == '+':
            good_sj.append(bed.toRow())
            has_canonical_bp.update((bed.chrom, bp) for bp in
                                    _breakpoints_within(fusiontobp, bed.chrom, bed.chromStart, bed.chromEnd))
    for bed in junctions:
        if _supports_a_breakpoint(bed, fusiontobp, has_canonical_bp, crossing):
            good_sj.append(bed.toRow())
    return good_sj


def _supports_a_breakpoint(bed, fusiontobp, has_canonical_bp, crossing):
    """is this junction the support of a breakpoint no canonical junction crosses:
    NONCANONICAL_MIN_SHARE of the reads crossing that breakpoint.  A junction
    crossing two breakpoints of a three gene fusion is written once"""
    for bp in _breakpoints_within(fusiontobp, bed.chrom, bed.chromStart, bed.chromEnd):
        if ((bed.chrom, bp) not in has_canonical_bp
                and bed.score >= NONCANONICAL_MIN_SHARE * crossing.get((bed.chrom, bp), 0)):
            return True
    return False


Annotation = namedtuple('Annotation', ['genetoinfo', 'genetoname', 'chrom_to_gene_pos', 'gene_to_all_exons',
                                       'juncs_to_gene', 'intronLocs', 'intronToGenome', 'gene_to_paralogs'])


def _align_and_sort(mm2_cmd, filter_cmd, out_bam):
    "the alignment, filtered to chimeric records, sorted into out_bam"
    unsorted_sam = out_bam + '.unsorted.sam'
    run_program([mm2_cmd, filter_cmd], stdout=unsorted_sam)
    run_program([('samtools', 'sort', '-o', out_bam, unsorted_sam)])
    os.remove(unsorted_sam)


def align_reads_to_transcripts(genome, gtf_data, output, work, reads_fa, nreads, threads, min_fragment_size):
    "the chimeric alignments of reads_fa to the annotated transcripts, in OUTPUT.transcriptome_aligned.chim.bam"
    logging.info('aligning to transcriptome and getting chimeric reads')
    transcriptchimbam = output + '.transcriptome_aligned.chim.bam'
    annotated_bed = work + '.annotated_transcripts.bed'
    gtf_data_to_bed(annotated_bed, gtf_data, include_gene=True, name_sep='|')
    annotated_fa = work + '.annotated_transcripts.fa'
    get_sequence_from_bed(genome, annotated_bed, annotated_fa)

    logging.info(f'{nreads} reads to align to transcripts')
    mm2_cmd = ('minimap2', '-a', '-s', str(min_fragment_size), '-t', str(threads), '--secondary=no',
               annotated_fa, reads_fa)

    filter_cmd = ('samtools', 'view', '-hF', '0x104', '-e', '[SA] != ""')
    with fileOps.AtomicFileCreate(transcriptchimbam) as tmp_bam:
        _align_and_sort(mm2_cmd, filter_cmd, tmp_bam)
    os.remove(reads_fa)
    index_bam(transcriptchimbam)


def _chimeric_bam_provenances(genome, annot_gtf, genome_aligned_bam, min_fragment_size):
    """What the two chimeric BAMs are produced from, so that a later run reuses them
    only for the same reads, genome, annotation and fragment size.  Threads are left
    out: they change how long the alignment takes, not what it reports."""
    options = {'min_fragment_size': min_fragment_size}
    return (provenance(files=(genome_aligned_bam,), options=options),
            provenance(files=(genome_aligned_bam, genome, annot_gtf), options=options))


def make_chimeric_bams(genome, gtf_data, annot_gtf, genome_aligned_bam, output, work, threads, min_fragment_size,
                       transcriptome_alignment):
    """The chimeric reads of the genome alignment and of the alignment to annotated
    transcripts, each unless an earlier run left one made from the same inputs and
    options, from one pass over the genome alignment.  Returns the names of the reads
    aligned to transcripts, None if not."""
    genomechimbam = output + '.genome_aligned.chim.bam'
    transcriptchimbam = output + '.transcriptome_aligned.chim.bam'
    genome_prov, transcript_prov = _chimeric_bam_provenances(genome, annot_gtf, genome_aligned_bam,
                                                             min_fragment_size)
    # the BAMs are read by region, so one whose index was removed is made again
    make_chim = not reuse_file(genomechimbam, genome_prov, beside=('.bai',),
                               what="the genome alignment's chimeric reads")
    align_to_transcripts = transcriptome_alignment and not reuse_file(
        transcriptchimbam, transcript_prov, beside=('.bai',),
        what='the chimeric alignments to the annotated transcripts')
    transcriptome_reads_fa = work + '.transcriptome_reads.fa'
    transcriptome_reads = None
    if make_chim or transcriptome_alignment:
        logging.info('getting chimeric reads from genome')
        transcriptome_reads = scan_genome_alignment(genome_aligned_bam, min_fragment_size,
                                                    chim_bam=genomechimbam if make_chim else None,
                                                    reads_fa=transcriptome_reads_fa if align_to_transcripts else None)
        if make_chim:
            index_bam(genomechimbam)
            record_provenance(genomechimbam, genome_prov)
    if align_to_transcripts:
        align_reads_to_transcripts(genome, gtf_data, output, work, transcriptome_reads_fa,
                                   len(transcriptome_reads), threads, min_fragment_size)
        record_provenance(transcriptchimbam, transcript_prov)
    return transcriptome_reads


def parse_gtf(gtf_data):
    """From the parsed annotation (GtfData): gene -> GeneInfo, gene -> transcript ->
    exons, gene -> name, chrom -> genes' (start, end, strand, gene), and chrom -> an
    empty junction dict.  A gene spans its transcripts on the chromosome of its first
    one"""
    genetoinfo, genetoexons, genetoname = {}, {}, {}
    chrom_to_gene_pos, juncs_to_gene = {}, {}
    for transcript in gtf_data.transcripts:
        gene_id = transcript.gene_id
        if gene_id not in genetoinfo:
            genetoinfo[gene_id] = GeneInfo(transcript.chrom, transcript.start, transcript.end, transcript.strand)
            genetoname[gene_id] = transcript.gene_name if transcript.gene_name else gene_id
            juncs_to_gene.setdefault(transcript.chrom, {})
        info = genetoinfo[gene_id]
        # a transcript of the gene on another chromosome is left out of its bounds
        if transcript.chrom == info.chrom:
            info.start, info.end = min(info.start, transcript.start), max(info.end, transcript.end)
            info.tss.append(transcript.start if transcript.strand == '+' else transcript.end)
            if len(transcript.exons) > 0:
                genetoexons.setdefault(gene_id, {})[transcript.transcript_id] = [(e.start, e.end)
                                                                                 for e in transcript.exons]
    for gene_id, info in genetoinfo.items():
        chrom_to_gene_pos.setdefault(info.chrom, []).append(GenePos(info.start, info.end, info.strand, gene_id))
    for chrom in chrom_to_gene_pos:
        chrom_to_gene_pos[chrom] = sorted(chrom_to_gene_pos[chrom])
    return genetoinfo, genetoexons, genetoname, chrom_to_gene_pos, juncs_to_gene


def merge_exons(exons):
    "sorted exons merged where they overlap, as PosRanges"
    newexons = []
    laststart, lastend = -1, -1
    for s, e in exons:
        if s > lastend:
            if laststart != -1:
                newexons.append(PosRange(laststart, lastend))
            laststart, lastend = s, e
        else:
            lastend = max(lastend, e)
    if laststart != -1:
        newexons.append(PosRange(laststart, lastend))
    return newexons


def gene_exons_and_junctions(genetoexons, genetoinfo, juncs_to_gene):
    """gene -> its transcripts' exons merged, and each annotated junction -> its genes,
    filled into juncs_to_gene by chrom"""
    gene_to_all_exons = {}
    for gene in genetoexons:
        allexons = set()
        chrom = genetoinfo[gene].chrom
        for t in genetoexons[gene]:
            exons = [PosRange(*exon) for exon in sorted(genetoexons[gene][t])]
            allexons.update(set(exons))
            for x in range(len(exons) - 1):
                juncs_to_gene[chrom].setdefault(Junc(exons[x].end, exons[x + 1].start), set()).add(gene)
        gene_to_all_exons[gene] = merge_exons(sorted(list(allexons)))
    return gene_to_all_exons


class SpliceSiteLoc(NamedTuple):
    "a splice site or transcript end, at tpos in the transcript, with the genomic interval around it"
    tpos: int
    start: int
    end: int


def intron_locs(exons, strand):
    """transcript positions of a transcript's splice sites, with its two ends, each with
    the genomic interval around it: the intron, or 500 bases past an end"""
    myexons = [PosRange(*exon) for exon in sorted(exons)]
    mylocs = [SpliceSiteLoc(0, myexons[0].start - 500, myexons[0].start)]  # add start of transcript
    runningtot = 0
    for i in range(len(myexons) - 1):
        runningtot += len(myexons[i])  # add size of last exon
        mylocs.append(SpliceSiteLoc(runningtot, myexons[i].end, myexons[i + 1].start))  # add intron
    runningtot += len(myexons[-1])
    mylocs.append(SpliceSiteLoc(runningtot, myexons[-1].end, myexons[-1].end + 500))
    if strand == '-':
        # transcript positions are from the transcript's own 5' end
        mylocs = [loc._replace(tpos=runningtot - loc.tpos) for loc in mylocs]
    return sorted([loc.tpos for loc in mylocs]), {loc.tpos: PosRange(loc.start, loc.end) for loc in mylocs}


def read_annotation(gtf_data):
    "the annotation (GtfData) as id_chimeras uses it"
    genetoinfo, genetoexons, genetoname, chrom_to_gene_pos, juncs_to_gene = parse_gtf(gtf_data)
    logging.info('building the gene, exon and intron lookups')
    gene_to_all_exons = gene_exons_and_junctions(genetoexons, genetoinfo, juncs_to_gene)
    intronLocs, intronToGenome = {}, {}
    for g in genetoexons:
        strand = genetoinfo[g].strand
        for t in genetoexons[g]:
            intronLocs[t], intronToGenome[t] = intron_locs(genetoexons[g][t], strand)
    gene_to_paralogs = paralog_groups_for_genes(
        get_paralog_ref(os.path.realpath(__file__).split('flair_fusion')[0] + 'dgd_Hsa_all_v71.tsv'), genetoinfo)
    return Annotation(genetoinfo, genetoname, chrom_to_gene_pos, gene_to_all_exons, juncs_to_gene,
                      intronLocs, intronToGenome, gene_to_paralogs)


def _write_fusion_loci(bedout, prelim):
    "a preliminary fusion's loci, one row each, in fusion order"
    genes = tuple(piece.gene for piece in prelim.pieces)
    for piece in prelim.pieces:
        strand = '+' if piece.pos5 < piece.pos3 else '-'
        start, end = sorted((piece.pos5, piece.pos3))
        write_prelim_fusion_locus(bedout, PrelimFusionLocus(piece.gene, genes, piece.chrom, start, end,
                                                            strand, prelim.tss_dist, len(prelim.reads)))


def write_prelim_fusions(prelim_fusions, bedfile):
    "write the preliminary fusions' loci to bedfile and return their reads"
    fusionreads = set()
    with fileOps.AtomicFileOpen(bedfile) as bedout:
        _write_prelim_fusion_loci(prelim_fusions, bedout, fusionreads)
    return fusionreads


def _write_prelim_fusion_loci(prelim_fusions, bedout, fusionreads):
    "each preliminary fusion's loci, its reads added to fusionreads"
    for prelim in prelim_fusions.values():
        fusionreads.update(prelim.reads)
        _write_fusion_loci(bedout, prelim)


def _is_unwritten_fusion_read(a, fusionreads, seenreads):
    "is this a primary alignment of a fusion read whose sequence is not written yet"
    return (not a.is_secondary and not a.is_supplementary
            and a.query_name in fusionreads and a.query_name not in seenreads)


def _write_unseen_reads(out_fa, bamfile, fusionreads, seenreads):
    "the sequences of the fusion reads of bamfile that no earlier bam supplied"
    for a in bamfile:
        if _is_unwritten_fusion_read(a, fusionreads, seenreads):
            out_fa.write('>' + a.query_name + '\n' + a.get_forward_sequence() + '\n')
            seenreads.add(a.query_name)


def _write_reads_of_bam(out_fa, bam, fusionreads, seenreads):
    with pysam.AlignmentFile(bam, 'rb') as bamfile:
        _write_unseen_reads(out_fa, bamfile, fusionreads, seenreads)


def _write_reads_of_bams(out_fa, bams, fusionreads, seenreads):
    for bam in bams:
        _write_reads_of_bam(out_fa, bam, fusionreads, seenreads)


def write_fusion_reads(fusionreads, bams, fasta):
    "the sequences of fusionreads, from the first of the chimeric read bams containing each, to fasta"
    with fileOps.AtomicFileOpen(fasta) as out_fa:
        _write_reads_of_bams(out_fa, bams, fusionreads, set())


def make_synthetic_genome(annot_gtf, gtf_data, genome, prelim_bed, work):
    "the synthetic fusion genome and its annotation; False if it contains no fusion"
    logging.info('generating synthetic reference')
    make_synthetic_reference(gtf_data, annot_gtf, genome, prelim_bed, work)
    if os.path.getsize(work + '.synthetic_fusion_genome.fa') == 0:
        return False
    index_fasta(work + '.synthetic_fusion_genome.fa')
    return True


def _matched_and_inserted(a):
    "the bases an alignment matches and the bases it inserts"
    counts = a.get_cigar_stats()[0]
    return counts[pysam.CIGAR_OPS.CMATCH], counts[pysam.CIGAR_OPS.CINS]


def _matches_more_bases(nosplice, withsplice):
    "does the alignment without splicing match more bases with fewer insertions"
    nosplice_match, nosplice_insert = _matched_and_inserted(nosplice)
    withsplice_match, withsplice_insert = _matched_and_inserted(withsplice)
    return nosplice_match > withsplice_match and nosplice_insert < withsplice_insert


def _primary_alignments(bam):
    "read name -> its primary alignment in bam"
    with pysam.AlignmentFile(bam, 'rb') as bamfile:
        return {a.query_name: a for a in bamfile if is_primary(a)}


def _take_better_alignments(rname_to_read, bamfile):
    "each alignment of bamfile that no alignment is recorded for, or that improves on one"
    for a in bamfile:
        if is_primary(a) and (a.query_name not in rname_to_read
                              or _matches_more_bases(a, rname_to_read[a.query_name])):
            rname_to_read[a.query_name] = a


def choose_synthetic_alignments(withsplice_bam, nosplice_bam):
    """read -> its alignment to the synthetic genome: with splicing, or without when that
    matches more bases with fewer insertions"""
    rname_to_read = _primary_alignments(withsplice_bam)
    with pysam.AlignmentFile(nosplice_bam, 'rb') as bamfile:
        _take_better_alignments(rname_to_read, bamfile)
    return rname_to_read


def align_to_synthetic_genome(work, freadsname, min_fragment_size, threads):
    "WORK.synthetic_aligned.bam: each fusion read's better alignment to the synthetic genome"
    logging.info('aligning to synthetic fusion genome')
    synth_fa = work + '.synthetic_fusion_genome.fa'
    withsplice, nosplice = work + '.synthetic_aligned.withsplice.bam', work + '.synthetic_aligned.nosplice.bam'
    align_to_synth_genome(synth_fa, freadsname, nosplice,
                          ['-s', str(min_fragment_size), '-t', str(threads), '-un', '--secondary=no', '-G', '1000k'])
    align_to_synth_genome(synth_fa, freadsname, withsplice,
                          ['-s', str(min_fragment_size), '-t', str(threads), '--secondary=no', '-G', '1000k'])
    rname_to_read = choose_synthetic_alignments(withsplice, nosplice)
    with pysam.AlignmentFile(withsplice, 'rb') as template, \
            pysam.AlignmentFile(work + '.synthetic_aligned.unsorted.bam', 'wb', template=template) as outbam:
        for a in rname_to_read:
            outbam.write(rname_to_read[a])
    with fileOps.AtomicFileCreate(work + '.synthetic_aligned.bam') as tmp_bam:
        run_program([('samtools', 'sort', '-o', tmp_bam, work + '.synthetic_aligned.unsorted.bam')])
    index_bam(work + '.synthetic_aligned.bam')
    run_program([('rm', withsplice, withsplice + '.bai', nosplice, nosplice + '.bai',
                  work + '.synthetic_aligned.unsorted.bam')])


def _call_junctions(work, out_bed):
    "intron-prospector over the synthetic alignments, every junction it finds"
    ipcmd = ('intron-prospector', f'--genome-fasta={work}.synthetic_fusion_genome.fa',
             f'--intron-bed6={out_bed}', '-C', '0.0', '--sj-filter=all',
             f'{work}.synthetic_aligned.bam')
    run_program([ipcmd])

def write_synthetic_junctions(work):
    "WORK.synthetic_aligned.SJ.bed: the junctions of the synthetic alignments to pass flair transcriptome"
    logging.info('finding the splice sites of the synthetic alignments')
    with fileOps.AtomicFileCreate(f'{work}.synthetic_aligned.IPSJ.bed') as tmp_bed:
        _call_junctions(work, tmp_bed)

    # a fusion of three genes has a row per breakpoint on one contig: keeping one
    # position per contig left the junction across the first breakpoint unreported
    fusiontobp = {}
    for bed in BedReader(f'{work}.synthetic_breakpoint_loc.bed', numStdCols=3):
        fusiontobp.setdefault(bed.chrom, []).append(bed.chromStart)

    crossing = count_breakpoint_reads(f'{work}.synthetic_aligned.bam', fusiontobp)
    # rawScores: the score is intron-prospector's read count, kept as it is rather
    # than clamped to the 1000 of the BED convention, so it compares with the reads
    # counted across the breakpoint
    good_sj = select_junctions(BedReader(f'{work}.synthetic_aligned.IPSJ.bed', numStdCols=6, rawScores=True),
                               fusiontobp, crossing)

    with open(f'{work}.synthetic_aligned.SJ.bed', 'w') as out:
        for line in good_sj:
            out.write('\t'.join(line) + '\n')


def run_synthetic_transcriptome(work, sample_name, threads, frac_support, subset_filter, *,
                                run_dir, keep_intermediate):
    "flair transcriptome on the reads aligned to the synthetic fusion genome"
    # NOTE: only the chimeric reads supporting a fusion (fusionreads above) are
    # aligned to the synthetic genome, and this transcriptome call would throw out
    # any non-chimeric read anyway: with --fusion_breakpoints, count_sam_transcripts
    # only accepts an alignment that covers a fusion breakpoint (check_fusionbp).
    # Realigning all reads through flair fusion would need that changed as well.
    transcriptome_command = ['flair', 'transcriptome',
                             '--genome_aligned_bam', work + '.synthetic_aligned.bam',
                             '--genome', work + '.synthetic_fusion_genome.fa',
                             '--gtf', work + '.synthetic_reference_anno.gtf',
                             '--ss_window', '8',
                             '--generate_map',
                             '--quality', '0',
                             '--sjc_support', '2',
                             # comprehensive keeps the subset isoforms of a fusion's often 5' truncated reads
                             '--filter', subset_filter,
                             '--end_window', '300',
                             '--frac_support', str(frac_support),
                             '--no_align_to_annot',
                             '--fusion_breakpoints', work + '.synthetic_breakpoint_loc.bed',
                             '--sample_name', sample_name,
                             '--output', work + '.synthetic_aligned.flair',
                             '--threads', str(threads),
                             # its temporary files go in this run's directory, where they are
                             # removed or kept with the rest
                             '--temp_dir', run_dir]
    if keep_intermediate:
        transcriptome_command.append('--keep_intermediate')
    # only include junction if any where found
    junc_bed = work + '.synthetic_aligned.SJ.bed'
    if os.path.exists(junc_bed) and (os.path.getsize(junc_bed) > 0):
        transcriptome_command.extend(['--junction_bed', junc_bed])

    logging.info('generating fusion transcriptome')
    logging.debug(' '.join(transcriptome_command))
    run_program(transcriptome_command)


def _write_named_records(in_fa, out, names):
    "the records of in_fa whose name is in names"
    keeping = False
    for line in open(in_fa):
        if line[0] == '>':
            keeping = line[1:].rstrip() in names
        if keeping:
            out.write(line)


def filter_fasta(in_fa, out_fa, names):
    "the records of in_fa named in names, to out_fa"
    with open_fasta_output(out_fa) as out:
        _write_named_records(in_fa, out, names)


def filter_by_first_column(in_tsv, out_tsv, names, header=False):
    "the lines of in_tsv whose first column is in names, to out_tsv, after its header line if it has one"
    with open_output(out_tsv) as out:
        for i, line in enumerate(open(in_tsv)):
            if (header and i == 0) or line.split('\t', 1)[0] in names:
                out.write(line)


def write_final_fusions(output, work, genome, min_dist_between_breakpoints, genetoname, gtf_data):
    """the fusion isoforms in genome coordinates, as flair transcriptome writes its
    isoforms: bed, sequences, counts, reads, proteins, GTF and bigBed"""
    logging.info('converting coordinates from synthetic to genomic')
    iso_genes = convert_synthetic_isos(work + '.synthetic_aligned.flair.isoforms.bed', work + '.synthetic_breakpoint_loc.bed',
                                       compressed_path(output + '.fusions.isoforms.bed'), min_dist_between_breakpoints,
                                       AnnotsByChrom(gtf_data))

    fusion_beds = list(BedReader(compressed_path(output + '.fusions.isoforms.bed'), fixScores=True, bedClass=FlairBed))
    goodisos = {bed.name for bed in fusion_beds}
    filter_fasta(work + '.synthetic_aligned.flair.isoforms.fa', output + '.fusions.isoforms.fa', goodisos)
    filter_by_first_column(work + '.synthetic_aligned.flair.isoforms.counts.tsv',
                           output + '.fusions.isoforms.counts.tsv', goodisos, header=True)
    filter_by_first_column(work + '.synthetic_aligned.flair.isoforms.read.map.tsv',
                           output + '.fusions.isoforms.read.map.tsv', goodisos, header=True)
    filter_by_first_column(work + '.synthetic_aligned.flair.aaseq.tsv', output + '.fusions.aaseq.tsv',
                           {bed.aaseq_id for bed in fusion_beds if bed.aaseq_id is not None}, header=True)

    write_fusion_table(output, work, iso_genes, genetoname)

    bed_to_gtf(compressed_path(output + '.fusions.isoforms.bed'),
               compressed_path(output + '.fusions.isoforms.gtf'), is_flair_bed=True)

    with GenomeFasta(genome) as genome_fa:
        make_big_bed(genome_fa, output + '.fusions.isoforms')


def _preliminary_fusions(annot, usage, output, transcriptome_reads, *, min_support, max_loci,
                         max_dist_to_tss, max_partners, quality, transcriptome_alignment):
    """The preliminary fusions of the chimeric reads, from only the reads that needed
    aligning to transcripts, as a bam left by an earlier run may contain others.  A read
    aligned to the genome in one piece is left out, and with it a fusion from a deletion
    between genes closer than the genome aligner's maximum intron length, which aligns to
    the genome as one spliced read."""
    logging.info('finding preliminary fusions')
    return id_chimeras(output + '.genome_aligned.chim.bam', annot, min_support, usage,
                       max_loci=max_loci,
                       max_dist_to_tss=max_dist_to_tss, max_partners=max_partners,
                       transcriptome_bam=output + '.transcriptome_aligned.chim.bam' if transcriptome_alignment else None,
                       min_mapq=quality, transcriptome_reads=transcriptome_reads)


def _detect_in_run_dir(run_dir, usage, gtf_data, *, genome, annot_gtf, genome_aligned_bam, sample_name,
                       output, threads, min_fragment_size, min_support, max_loci, max_dist_to_tss,
                       min_dist_between_breakpoints, keep_intermediate, frac_support, subset_filter,
                       quality, transcriptome_alignment, max_partners):
    "the run itself, with its intermediate files under run_dir"
    work = run_dir + os.path.basename(output)
    transcriptome_reads = make_chimeric_bams(genome, gtf_data, annot_gtf, genome_aligned_bam, output, work,
                                             threads, min_fragment_size, transcriptome_alignment)
    annot = read_annotation(gtf_data)
    prelim_fusions = _preliminary_fusions(annot, usage, output, transcriptome_reads,
                                          min_support=min_support, max_loci=max_loci,
                                          max_dist_to_tss=max_dist_to_tss, max_partners=max_partners,
                                          quality=quality,
                                          transcriptome_alignment=transcriptome_alignment)
    fusionreads = write_prelim_fusions(prelim_fusions, output + '.fusions.prelim.bed')
    if os.path.getsize(output + '.fusions.prelim.bed') > 0:
        find_fusion_isoforms(fusionreads, annot_gtf, gtf_data, genome, output, work, sample_name, threads,
                             min_fragment_size, min_dist_between_breakpoints, frac_support, subset_filter,
                             transcriptome_alignment, annot.genetoname,
                             run_dir=run_dir, keep_intermediate=keep_intermediate)
    else:
        report_nofusions(output)
    usage.write(compressed_path(output + READ_USAGE_SUFFIX))
    report_result_count('fusion', count_records(compressed_path(output + '.fusions.tsv')) - 1,
                        remedy='check that the reads are stranded and aligned with minimap2 -ax splice, or '
                        'lower --min_support')


def detectfusions(*, genome, annot_gtf, genome_aligned_bam, sample_name, output, threads,
                  min_fragment_size, min_support, max_loci, max_dist_to_tss,
                  min_dist_between_breakpoints, keep_intermediate, temp_dir=None, frac_support=0.05,
                  subset_filter=DEFAULT_FILTER, quality=10, transcriptome_alignment=True, max_partners=1000,
                  read_discards=False):
    # fusion detection relies on stranded reads, as the help and docs state: a read's pieces
    # are ordered 5' to 3' by their position in the read
    # parsed once for everything that needs the annotation.  Without CDS records,
    # which nothing here uses, it takes a third less memory and time
    logging.info('loading annotation GTF')
    gtf_data = gtf_data_parser(annot_gtf, attrs=GtfAttrsSet.FLAIR, include_features=TRANSCRIPT_EXON_FEATURES)
    check_annotation(gtf_data, genome)
    # the intermediate files go in a directory of this run's own, removed at the end
    # unless they were requested.  The chimeric reads bams and the preliminary fusions
    # are beside the output, where a later run finds them
    run_dir = make_run_temp_dir(output, temp_dir)
    logging.info(f'temporary files in {run_dir}')
    with keep_or_remove(run_dir, keep_intermediate), ExitStack() as stack:
        discards = (stack.enter_context(ReadDiscardsWriter(compressed_path(output + READ_DISCARDS_SUFFIX)))
                    if read_discards else None)
        _detect_in_run_dir(run_dir, ReadUsage(sample=sample_name, discards=discards), gtf_data,
                           genome=genome, annot_gtf=annot_gtf, genome_aligned_bam=genome_aligned_bam,
                           sample_name=sample_name, output=output, threads=threads,
                           min_fragment_size=min_fragment_size, min_support=min_support,
                           max_loci=max_loci, max_dist_to_tss=max_dist_to_tss,
                           min_dist_between_breakpoints=min_dist_between_breakpoints,
                           keep_intermediate=keep_intermediate, frac_support=frac_support,
                           subset_filter=subset_filter, quality=quality,
                           transcriptome_alignment=transcriptome_alignment, max_partners=max_partners)


def find_fusion_isoforms(fusionreads, annot_gtf, gtf_data, genome, output, work, sample_name, threads,
                         min_fragment_size, min_dist_between_breakpoints, frac_support, subset_filter,
                         transcriptome_alignment, genetoname, *, run_dir, keep_intermediate):
    "the fusion isoforms of the preliminary fusions' reads, from the synthetic fusion genome"
    logging.info('obtaining fusion reads')
    freadsname = work + '.fusionreads.prelim.fa'
    chim_bams = [output + '.genome_aligned.chim.bam']
    if transcriptome_alignment:
        chim_bams.append(output + '.transcriptome_aligned.chim.bam')
    write_fusion_reads(fusionreads, chim_bams, freadsname)

    if not make_synthetic_genome(annot_gtf, gtf_data, genome, output + '.fusions.prelim.bed', work):
        report_nofusions(output)
        return
    align_to_synthetic_genome(work, freadsname, min_fragment_size, threads)
    write_synthetic_junctions(work)
    run_synthetic_transcriptome(work, sample_name, threads, frac_support, subset_filter,
                                run_dir=run_dir, keep_intermediate=keep_intermediate)
    write_final_fusions(output, work, genome, min_dist_between_breakpoints, genetoname, gtf_data)
