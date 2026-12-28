#! /usr/bin/env python3

import logging
from typing import NamedTuple
from flair import FlairError, FlairInputDataError, PosRange
from flair.bed_to_gtf import bed_to_gtf
from flair.cli_options import option_values
from flair.combined_map_tsv import CombinedMapWriter
from flair.counts_matrix_tsv import CountsRow, write_counts_matrix
from flair import read_usage
from flair.io_utils import GenomeFasta, open_sorted_bed, read_manifest_rows
from flair.read_usage import READ_USAGE_SUFFIX, ReadUsage
from flair.run_checks import (check_annotation, check_input_files, check_option_ranges, precheck,
                              report_result_count, count_records)
from flair.output_compress import (compressed_path, open_fasta_output, open_output, output_paths,
                                   resolved_input_path)
from flair.pycbio.hgdata.bed import BedBlock
from flair.flair_bed import FlairBedReader
from statistics import median
from flair.isoform_data import make_big_bed, get_sequence_for_exons, Gene, Isoform, Junc
from flair.predictProductivity import predict_productivity, translate
from flair.gtf_io import gtf_data_parser, GtfAttrsSet, TRANSCRIPT_EXON_FEATURES
from flair.annotation_data import AnnotsByChrom
from flair.gene_identification import get_gene_name_firstpass, group_by_splicing
from flair.convert_synthetic_to_genome_bed import piece_gene

# the programs a run executes, checked before it starts
PROGRAMS = ('bedToBigBed',)

# what a run writes, so that an input that is one of them is rejected before the run
# starts (precheck).  The bigBed is the one that does not take the compression suffix
OUTPUT_TEXT_SUFFIXES = (READ_USAGE_SUFFIX, '.combined.isoforms.bed', '.combined.isoforms.fa', '.combined.isoforms.gtf',
                        '.combined.isoforms.counts.tsv', '.combined.isoforms.map.tsv',
                        '.combined.genes.map.tsv', '.combined.aaseq.tsv')
OUTPUT_BINARY_SUFFIXES = ('.combined.isoforms.bb',)


def add_subparser(subparsers):
    desc = ("Combine FLAIR transcriptomes into one.  Each input is a flair BED, with the "
            "read support columns flair transcriptome, flair fusion and flair isoalleles write")
    parser = subparsers.add_parser('combine', help="Combine transcriptomes from multiple samples",
                                   description=desc)
    required = parser.add_argument_group('required named arguments')
    mutexc = required.add_mutually_exclusive_group(required=True)
    mutexc.add_argument('--manifest', type=str,
                        help="file naming the flair isoform BEDs to combine, one path a line, as in "
                        "path/to/isoforms.bed.  Blank lines and lines starting with '#' are skipped; "
                        "each BED once")
    mutexc.add_argument('--prefixes', type=str, action='append',
                        help="prefixes of the FLAIR transcriptomes to combine, each naming "
                        "PREFIX.isoforms.bed and including any directories; give several comma "
                        "separated, or repeat the option, or both")
    mutexc.add_argument('--isoform_beds', type=str, action='append',
                        help="paths of the flair isoform BEDs to combine; give several comma "
                        "separated, or repeat the option, or both")
    required.add_argument('-g', '--genome', required=True,
                          help='genome FASTA, read for the isoform sequences, the protein predictions and '
                          'the chromosome sizes of the bigBed')
    parser.add_argument('-f', '--gtf', dest='annot_gtf', metavar='GTF', default=None,
                        help='an annotation GTF.  With it, each combined isoform is given its gene, reference transcript, '
                        'CDS, productivity and protein from this annotation, as flair transcriptome gives them, whatever '
                        'annotation the samples were run with, so samples run with different annotations or FLAIR versions '
                        'can be combined, and the proteins are written to combined.aaseq.tsv.  Fusion isoforms keep the '
                        'samples\' genes.  Without it, the samples\' genes, CDS and productivity are used, isoforms from '
                        'different samples with different genes are an error, and isoforms have no protein ids')
    parser.add_argument('-o', '--output', default='flair',
                        help="prefix for output file (default: %(default)s)")
    parser.add_argument('--end_window', type=int, default=100,
                        help="window, in bases, for comparing ends of isoforms with the same intron chain (default: %(default)s)")
    parser.add_argument('--frac_support', type=float, default=0.05,
                        help="minimum share of its gene's reads for an isoform, in one sample, to be kept in the "
                        "combined transcriptome; taken from frac_support, column 17 of the input BEDs: an isoform "
                        "without it is an error (default: %(default)s)")
    parser.add_argument('--remove_single_exon', action='store_true',
                        help='remove all single exon isoforms')
    parser.add_argument('--max_ends', type=int, default=1,
                        help='how the ends of a splice junction chain are combined:\n'
                             '- 1: the chain gives one isoform, containing the isoforms of every group of '
                             'similar ends and their read support\n'
                             '- above 1: each group of similar ends gives an isoform of its own, when the '
                             'group passes --frac_support and --min_reads on its own, over the samples '
                             'in it, so ends are more precise and the support of a group that fails them '
                             'is dropped.  Where no group passes, the group with the most reads is kept, '
                             'so the chain still gives one isoform.  Any value above 1 gives the same '
                             'result\n'
                             '(default: %(default)s)')
    parser.add_argument('--min_reads', type=int, default=3,
                        help='min reads from all samples to call isoform; taken from read_support, column 16 of the '
                        'input BEDs: an isoform without it is an error (default: %(default)s)')
    parser.set_defaults(entry=combine_cmd)

def combine_cmd(args):
    check_option_ranges(args, fraction=('frac_support',), count=('end_window', 'min_reads'),
                        positive=('max_ends',))
    # the manifest names the BEDs, so it is checked before it is read
    check_input_files({'manifest': args.manifest})
    isoform_beds = parse_input(args.manifest, args.prefixes, args.isoform_beds)
    precheck(files={'isoform BED': isoform_beds, 'annotation GTF': args.annot_gtf},
             programs=PROGRAMS, genome=args.genome, isoform_beds=isoform_beds,
             outputs=output_paths(args.output, OUTPUT_TEXT_SUFFIXES, OUTPUT_BINARY_SUFFIXES))
    combine(manifest=args.manifest, prefixes=args.prefixes, isoform_beds=args.isoform_beds,
            genome=args.genome, annotation=args.annot_gtf, output=args.output, end_window=args.end_window,
            frac_support=args.frac_support,
            remove_single_exon=args.remove_single_exon, max_ends=args.max_ends,
            min_reads=args.min_reads)

def _longest_first(bed_list):
    """a sort key, reversed, for a sample's isoform: longest, then one without an
    allele's variants (flair isoalleles), whose CDS and productivity are the
    reference's, then most reads, then by sample"""
    bed = bed_list[0]
    return (bed.end - bed.start, bed.transcript_class != 'with_vars', bed.read_support, bed.samples, bed.start)


def _bed_edges(bed_list):
    "the start and end of each piece of one isoform, a fusion's pieces in fusion order"
    return [PosRange(bed.start, bed.end) for bed in bed_list]


def _within_window(group_edges, my_edges, endwindow):
    "whether every end of every piece is within endwindow of the first isoform's"
    return all(abs(first.start - mine.start) <= endwindow and abs(first.end - mine.end) <= endwindow
               for first, mine in zip(group_edges, my_edges))


def combineIsos(beds, endwindow):
    """the isoforms of one junction chain in groups of similar ends, each within
    endwindow of the first of its group at every end of every fusion piece.  Of the
    first, not of the isoform before it: measured against that one the groups chain
    transitively and a group's ends span arbitrarily more than endwindow, three
    isoforms at 0, +90 and +180 making one group whose ends are 180 apart"""
    beds.sort(key=lambda x: ([(y.start, y.end) for y in x], x[0].samples))
    isoendgroups = [[beds[0]]]
    group_edges = _bed_edges(beds[0])
    for bed_list in beds[1:]:
        my_edges = _bed_edges(bed_list)
        if _within_window(group_edges, my_edges, endwindow):
            isoendgroups[-1].append(bed_list)
        else:
            isoendgroups.append([bed_list])
            group_edges = my_edges
    return isoendgroups


def _check_distinct(paths, option):
    """each isoform BED is combined once, as a manifest's are (read_manifest_rows):
    a sample given twice has its read support counted twice in the combined
    isoforms and in its counts column"""
    repeated = sorted({path for path in paths if paths.count(path) > 1})
    if repeated:
        raise FlairInputDataError(f'{option} names the same isoform BED more than once: '
                                  f'{", ".join(repeated)}; combine each sample once')
    return paths


def parse_input(manifest, prefixes, input_beds):
    # requires that only one input is not None; prefixes and input_beds are their
    # options' values, one per time the option was given
    if manifest is not None:
        return [row[0] for row in read_manifest_rows(manifest, (1,), "the path of one sample's flair "
                                                     'isoform BED', {0: 'isoform BED'},
                                                     named='isoform BEDs')]
    elif prefixes is not None:
        return _check_distinct([resolved_input_path(prefix + '.isoforms.bed')
                                for prefix in option_values(prefixes)], '--prefixes')
    else:
        return _check_distinct(option_values(input_beds), '--isoform_beds')


def _has_allele_info(bed):
    "is this an isoform of an allele, from flair isoalleles"
    return bed.transcript_class == 'with_vars' or bed.allele_group is not None or bed.source_isoform is not None


def _check_support(bedfile, bed):
    """combine filters on read support and fractional support, so both columns must
    be set, as flair transcriptome and flair isoalleles write them."""
    for column, value in (('read_support (column 16)', bed.read_support),
                          ('frac_support (column 17)', bed.frac_support)):
        if value is None:
            raise FlairInputDataError(f"{bedfile}: isoform {bed.name} has no {column}; flair combine needs it to "
                                      f"filter on --min_reads and --frac_support")


def _check_one_sample(bedfile, bed):
    """combine adds an isoform's read_support to each sample its samples column names,
    so a BED of more than one sample, as combine's own output is, would give each of
    those samples the reads of all of them"""
    if len(bed.samples) > 1:
        raise FlairInputDataError(f"{bedfile}: isoform {bed.name} names {len(bed.samples)} samples, "
                                  f"{','.join(bed.samples)}; flair combine takes a BED of one sample, as flair "
                                  f"transcriptome, flair fusion and flair isoalleles write one.  Combine every "
                                  f"sample's BED in a single run rather than combining combined BEDs")


class SourceName(NamedTuple):
    "a combined isoform or gene named as it was in the samples it came from"
    samples: tuple
    name: str


class PieceJuncs(NamedTuple):
    """How one piece of an isoform is grouped with the same piece of another: isoforms
    are combined only where every piece matches.  A piece is the whole isoform unless
    it is a fusion, and fusion_sites is empty for a piece that is not one of a fusion."""
    pos_in_fusion: int | None
    chrom: str
    strand: str
    juncs: tuple
    fusion_sites: tuple = ()


class IsoformRecord(NamedTuple):
    """One BED record of one sample with the junction chain information an isoform is
    grouped by.  For a fusion this is one piece of the isoform."""
    juncs: PieceJuncs
    bed: object


def _check_repeated_name(bedfile, bed, rows):
    """A sample names each of its isoforms once, so rows of one name are the pieces
    of one fusion isoform, which pos_in_fusion (column 21) numbers from 0.  Any
    other repeated name is an error: taking those rows for a fusion writes one
    isoform as several BED rows, counts only the first row's read support and
    concatenates their sequences into one FASTA entry, none of it reported."""
    pieces = [record.bed for record in rows] + [bed]
    positions = [piece.pos_in_fusion for piece in pieces]
    if None in positions:
        raise FlairInputDataError(
            f"{bedfile}: isoform {bed.name} has {len(pieces)} rows, {positions.count(None)} of them with no "
            f"pos_in_fusion (column 21); a sample names each isoform once, and only the pieces of a fusion "
            f"isoform share a name.  Give flair combine each sample's own BED rather than several "
            f"concatenated, whose names repeat since every sample numbers its isoforms from FLT00000001")
    if len(set(positions)) != len(positions):
        raise FlairInputDataError(
            f"{bedfile}: fusion isoform {bed.name} has two pieces at position {bed.pos_in_fusion} of the "
            f"fusion; the pieces of one fusion are numbered from 0 in pos_in_fusion (column 21), so give "
            f"the BEDs of one flair fusion run")


def load_isos_by_id(bedfile):
    isotoinfo = {}
    mysamples = set()
    num_alleles = 0
    for bed in FlairBedReader(bedfile):
        _check_support(bedfile, bed)
        _check_one_sample(bedfile, bed)
        num_alleles += _has_allele_info(bed)
        # by strand too: a single-exon isoform and one antisense to it, with
        # similar ends, aren't the same isoform
        juncchaininfo = PieceJuncs(bed.pos_in_fusion, bed.chrom, bed.strand, bed.getGaps())
        # a fusion isoform's pieces share its name and can be on different
        # chromosomes, so the name alone identifies an isoform within a sample
        if bed.name in isotoinfo:
            _check_repeated_name(bedfile, bed, isotoinfo[bed.name])
        else:
            isotoinfo[bed.name] = []
        isotoinfo[bed.name].append(IsoformRecord(juncchaininfo, bed))
        mysamples.update(set(bed.samples))
    if num_alleles > 0:
        logging.warning(f"{bedfile}: {num_alleles} isoforms of alleles, from flair isoalleles.  flair combine drops "
                        f"the allele information, combining the alleles of an isoform into one isoform, with the CDS and "
                        f"productivity of an allele without variants where there is one (give -f to recompute them from "
                        f"the reference).  Their read_support, which is per allele, is summed over the alleles of an "
                        f"isoform, and their frac_support is the isoform's own, the same on each of its alleles, so "
                        f"--min_reads and --frac_support filter the isoform as they would without alleles")
    return isotoinfo, mysamples

def _fusion_junction_sites(bed, order, numpieces):
    """A fusion piece's splice sites at its fusion junctions, its 3' edge unless it is
    the last piece and its 5' edge unless it is the first: consecutive pieces' give
    the fusion junction between them"""
    sites = []
    if order < numpieces - 1:
        sites.append(bed.end if bed.strand == '+' else bed.start)
    if order > 0:
        sites.append(bed.start if bed.strand == '+' else bed.end)
    return tuple(sites)


def organize_isos_by_junc_chain(isotoinfo, intronchaintoisos):
    """isotoinfo's isoforms by junction chain: each piece's (position in fusion,
    chrom, strand, junctions), with a fusion piece's splice sites at its fusion
    junctions, so fusions sharing a piece but not the junction to their partner,
    as two 3' partners spliced to one 5' piece at different acceptors, are not
    taken for one isoform"""
    for iso_id, bed_records in isotoinfo.items():
        if len(bed_records) > 1:
            # the pieces of a fusion isoform, in fusion order.  Only pos_in_fusion
            # orders them: FlairBed defines no ordering, and sorting the records
            # whole ends the run with a TypeError where two compare equal before it
            bed_records.sort(key=lambda record: record.bed.pos_in_fusion)
            juncchaininfo = tuple(record.juncs._replace(
                fusion_sites=_fusion_junction_sites(record.bed, order, len(bed_records)))
                for order, record in enumerate(bed_records))
        else:
            juncchaininfo = tuple(record.juncs for record in bed_records)
        beds = tuple(record.bed for record in bed_records)
        if juncchaininfo not in intronchaintoisos:
            intronchaintoisos[juncchaininfo] = []
        intronchaintoisos[juncchaininfo].append(beds)

def _check_sample_once(samples_from, mysamples, bed_path):
    """A sample's isoforms are combined from one BED.  Two BEDs of one sample, the
    same path given twice or two paths whose rows name it, add its read support to
    its counts column twice and to the combined isoforms' read_support twice."""
    for sample in sorted(mysamples):
        if sample in samples_from:
            raise FlairInputDataError(f'{bed_path}: sample {sample}, which its samples column (column 22) '
                                      f'names, is also in {samples_from[sample]}; flair combine takes one '
                                      f'isoform BED for each sample')
        samples_from[sample] = bed_path


def load_isoforms_by_junc_chain(sampledata):
    intronchaintoisos = {}
    samples_from = {}
    for bed_path in sampledata:
        isotoinfo, mysamples = load_isos_by_id(bed_path)
        _check_sample_once(samples_from, mysamples, bed_path)
        organize_isos_by_junc_chain(isotoinfo, intronchaintoisos)
    return intronchaintoisos, sorted(samples_from)

def _group_support(group):
    """the support of one group of similar ends: the reads of every sample's isoform
    in it together, and the largest share of its gene's reads any of them has.  Also
    the order the fallback group is selected in, most reads first"""
    return (sum(bed_list[0].read_support for bed_list in group),
            max(bed_list[0].frac_support for bed_list in group))


def _group_passes(group, frac_support, min_reads):
    """whether a group of similar ends passes the thresholds on its own, filtered as
    a junction chain is: its reads over every sample at least --min_reads, its
    largest share at least --frac_support.  Not the first isoform's own support:
    that is the group's longest, which can be one sample's two reads where the
    group has a hundred"""
    reads, frac = _group_support(group)
    return (frac >= frac_support) and (reads >= min_reads)


def filter_groups(ends_to_iso_groups, max_ends, frac_support, min_reads):
    if max_ends == 1:
        groups_after_end_filtering = [ends_to_iso_groups[0], ]
        for group in ends_to_iso_groups[1:]:
            groups_after_end_filtering[0].extend(group)  # adding to main group
    else:
        groups_after_end_filtering = [group for group in ends_to_iso_groups
                                      if _group_passes(group, frac_support, min_reads)]
        if len(groups_after_end_filtering) == 0:
            # the chain passes as a whole, so it still gives one isoform: the group
            # with the most reads, ties by frac_support and then by the longest ends,
            # the order the groups are already in
            groups_after_end_filtering = [max(ends_to_iso_groups, key=_group_support), ]
    return groups_after_end_filtering

def _isoform_reads(bed_lists):
    "the reads supporting each of a junction chain's isoforms, one per sample it is in"
    return sum(bed_list[0].read_support for bed_list in bed_lists)


def _count_entering(usage, og_isos):
    "the samples' isoforms of one junction chain, and the reads supporting them"
    usage.entered(read_usage.COMBINING, len(og_isos), unit=read_usage.ISOFORM)
    usage.entered(read_usage.COMBINING, _isoform_reads(og_isos))


def _count_dropped(usage, og_isos, reason):
    "a junction chain's isoforms dropped as a whole, with the reads supporting them"
    usage.count(read_usage.COMBINING, reason, len(og_isos), unit=read_usage.ISOFORM)
    usage.count(read_usage.COMBINING, reason, _isoform_reads(og_isos))


def _count_kept(usage, og_isos, groups_after_end_filtering):
    """the isoforms of a junction chain that a combined isoform represents, the rest
    dropped by --frac_support or --min_reads, in one end group or over the chain"""
    kept = [bed_list for group in groups_after_end_filtering for bed_list in group]
    usage.left(read_usage.COMBINING, len(kept), unit=read_usage.ISOFORM)
    usage.left(read_usage.COMBINING, _isoform_reads(kept))
    usage.count(read_usage.COMBINING, read_usage.SUPPORT_BELOW_THRESHOLD,
                len(og_isos) - len(kept), unit=read_usage.ISOFORM)
    usage.count(read_usage.COMBINING, read_usage.SUPPORT_BELOW_THRESHOLD,
                _isoform_reads(og_isos) - _isoform_reads(kept))


def _is_fusion(bed_list):
    return len(bed_list) > 1 or bed_list[0].pos_in_fusion is not None


def _combined_sort_key(bed_list_group):
    "a combined isoform's place in the output: by the coordinates of its isoform, the group's first"
    return tuple((bed.chrom, bed.start, bed.end, bed.strand, tuple((blk.start, blk.end) for blk in bed.blocks))
                 for bed in bed_list_group[0])


def _genes_str(ref_gene_mappings):
    "genes for a message, a fusion partner without a gene as 'none'"
    return ','.join(g or 'none' for g in ref_gene_mappings) or 'novel'


def _ref_genes(bed_list_group):
    """the annotated genes the samples gave a combined isoform, () for none, an
    error if they gave different ones"""
    ref_gene_ids = {tuple(x[0].ref_gene_mappings) for x in bed_list_group if len(x[0].ref_gene_mappings) > 0}
    if len(ref_gene_ids) > 1:
        primary = bed_list_group[0][0]
        samples_genes = '; '.join(sorted(f"{','.join(x[0].samples)}: {_genes_str(x[0].ref_gene_mappings)}"
                                         for x in bed_list_group))
        if _is_fusion(bed_list_group[0]):
            advice = "These are fusion isoforms, whose genes flair fusion selected, which flair combine can't reconcile."
        else:
            advice = ("Give flair combine an annotation (-f) to give each isoform the gene flair transcriptome would, "
                      "or check that all samples were run with the same annotation.")
        raise FlairError(f"isoforms of the same splice junctions have different genes, at {primary.chrom}:{primary.start}-"
                         f"{primary.end} ({primary.strand}): {samples_genes}.  {advice}")
    return ref_gene_ids.pop() if ref_gene_ids else ()


def _check_ref_transcripts(bed_list_group):
    "an error if the samples gave a combined isoform different reference transcripts"
    transcripts = {x[0].ref_transcript_id for x in bed_list_group if x[0].ref_transcript_id is not None}
    if len(transcripts) > 1:
        primary = bed_list_group[0][0]
        samples_transcripts = '; '.join(sorted(f"{','.join(x[0].samples)}: {x[0].ref_transcript_id or 'none'}"
                                               for x in bed_list_group))
        raise FlairError(f"isoforms of the same splice junctions have different reference transcripts, at "
                         f"{primary.chrom}:{primary.start}-{primary.end} ({primary.strand}): {samples_transcripts}.  "
                         f"Give flair combine an annotation (-f) to give each isoform the reference transcript flair "
                         f"transcriptome would, or check that all samples were run with the same annotation and FLAIR version.")


def _novel_gene_keys(combined, novel):
    """gene keys for the combined isoforms without an annotated gene, by their
    indexes in combined: grouped into novel genes as flair transcriptome groups
    them (group_by_splicing), on each chromosome and strand"""
    by_chrom_strand = {}
    for i in novel:
        bed = combined[i][0][0]
        by_chrom_strand.setdefault((bed.chrom, bed.strand), {})[i] = \
            Isoform(bed.chrom, bed.strand, tuple(Junc(gap.start, gap.end) for gap in bed.getGaps()), bed.start, bed.end)
    keys = {}
    for (chrom, strand), isoforms in by_chrom_strand.items():
        for group in group_by_splicing(sorted(isoforms), isoforms):
            key = ('novel', min(group))
            for i in group:
                keys[i] = key
    return keys


def assign_gene_keys(combined):
    """The gene of each combined isoform, and of each partner of a fusion, as keys
    standing for combined genes, which depend only on the combined isoforms, not on
    the order of the samples.  An isoform with annotated genes is in the gene of
    them, and the others are grouped into novel genes as flair transcriptome
    groups them.  A fusion partner without an annotated gene is in the combined
    gene of its sample genes' other isoforms, the first of them if more than one.
    Returns a list of (gene key, partner gene keys), and a map of gene key -> set
    of (samples, sample gene id)"""
    gene_keys = [None] * len(combined)
    novel = []
    for i, bed_list_group in enumerate(combined):
        ref_genes = _ref_genes(bed_list_group)
        _check_ref_transcripts(bed_list_group)
        # a fusion is keyed below on its partners' genes, once those are known
        if not _is_fusion(bed_list_group[0]):
            if any(ref_genes):
                gene_keys[i] = ('ref', ref_genes)
            else:
                novel.append(i)
    for i, key in _novel_gene_keys(combined, novel).items():
        gene_keys[i] = key

    # sample genes -> the combined genes of their isoforms, the first by output order
    og_to_key = {}
    for i, bed_list_group in enumerate(combined):
        if not _is_fusion(bed_list_group[0]):
            for x in bed_list_group:
                og_to_key.setdefault(SourceName(x[0].samples, x[0].gene_id), gene_keys[i])

    key_to_og = {}
    result = []
    for i, bed_list_group in enumerate(combined):
        og_genes = sorted(SourceName(x[0].samples, x[0].gene_id) for x in bed_list_group)
        partner_keys = _partner_gene_keys(i, bed_list_group, og_to_key, key_to_og)
        if _is_fusion(bed_list_group[0]):
            # a fusion is the gene of its partners together, each keyed on its own
            # locus, so two fusions are one gene only where every partner is.  Its
            # annotated genes alone do not say which loci they are: a non-genic
            # partner is None among them, and two fusions of one annotated gene and
            # different non-genic partners would be one gene
            gene_keys[i] = ('fusion', tuple(partner_keys))
        key_to_og.setdefault(gene_keys[i], set()).update(og_genes)
        result.append((gene_keys[i], partner_keys))
    return result, key_to_og


def _from_sample_genes(og_to_key, og_genes, default):
    "the combined gene of the first of the sample genes with one"
    return next((og_to_key[g] for g in og_genes if g in og_to_key), default)


def _fused_gene_count(bed_list_group):
    "the number of genes the group's fusion isoforms are of, which they share"
    counts = {len(x[0].fused_genes) for x in bed_list_group}
    if len(counts) != 1:
        raise FlairInputDataError(
            f"the fusion isoforms {', '.join(sorted(x[0].name for x in bed_list_group))} are "
            f"grouped together but are of {', '.join(str(c) for c in sorted(counts))} genes; "
            "isoforms of one fusion name the same number of genes, so give the BEDs of one "
            "flair fusion run")
    return counts.pop()


def _partner_gene_keys(i, bed_list_group, og_to_key, key_to_og):
    """gene keys of the partners of fusion isoform i: its annotated gene, or the
    combined gene of its sample genes"""
    ref_genes = _ref_genes(bed_list_group)
    partner_keys = []
    for p in range(_fused_gene_count(bed_list_group)):
        og_partner = sorted(SourceName(x[0].samples, x[0].fused_genes[p]) for x in bed_list_group)
        if p < len(ref_genes) and ref_genes[p] is not None:
            partner_key = ('ref', (ref_genes[p],))
        else:
            partner_key = _from_sample_genes(og_to_key, og_partner, ('fusion', i, p))
        key_to_og.setdefault(partner_key, set()).update(og_partner)
        partner_keys.append(partner_key)
    return partner_keys


def fusion_genes(beds, annots_by_chrom):
    """The genes of a fusion isoform's pieces, beds, in fusion order, as flair fusion
    gives them (piece_gene): by the pieces' junctions and fusion-junction splice
    sites, then their exons, None for a non-genic piece, so samples' isoforms of the
    same pieces get the same genes"""
    beds = sorted(beds, key=lambda bed: bed.pos_in_fusion)
    return tuple(piece_gene(bed.chrom, bed.strand, bed.blocks, bed.pos_in_fusion, len(beds), annots_by_chrom)
                 for bed in beds)


def fusion_aaseq(beds, genome):
    """The protein of a fusion isoform, beds its pieces, if productive (PRO): each
    piece's part of the CDS (its thickStart to thickEnd), in fusion order, joined and
    translated, as flair fusion translated it on the pieces joined in its synthetic
    genome.  As flair transcriptome, None for any other productivity"""
    if beds[0].productivity != 'PRO':
        return None
    cds = ''
    for bed in sorted(beds, key=lambda bed: bed.pos_in_fusion):
        coding = [BedBlock(max(blk.start, bed.thickStart), min(blk.end, bed.thickEnd)) for blk in bed.blocks
                  if blk.start < bed.thickEnd and bed.thickStart < blk.end]
        cds += get_sequence_for_exons(genome, bed.chrom, bed.strand, coding)
    return translate(cds)


def set_genes_from_annotation(bed_list_group, annots_by_chrom, genome):
    """Give the isoforms of a combined isoform the gene, reference transcript, CDS
    and productivity flair transcriptome gives an isoform of its splice junctions,
    strand and ends (those of the combined isoform, the group's first), whatever
    the samples gave them, with its protein sequence as aaseq_id, for
    write_combined to number.  A fusion isoform's pieces get their genes as flair
    fusion gives them (fusion_genes), and keep the CDS and productivity flair fusion
    gave them, with their protein translated from that CDS (fusion_aaseq).  Returns
    whether a sample's genes differed"""
    primary = bed_list_group[0]
    if _is_fusion(primary):
        genes = fusion_genes(primary, annots_by_chrom)
        aaseq = fusion_aaseq(primary, genome)
        for bed in primary:
            bed.aaseq_id = aaseq
        return _set_sample_genes(bed_list_group, genes)
    bed = primary[0]
    annots = annots_by_chrom.get(bed.chrom)
    isoform = Isoform(bed.chrom, bed.strand, tuple(Junc(gap.start, gap.end) for gap in bed.getGaps()), bed.start, bed.end)
    gene_ids, transcript_id = get_gene_name_firstpass(isoform, annots)
    genes = tuple(gene_ids) if gene_ids else ()
    Gene(None, genes, bed.chrom, bed.strand).add_isoform(isoform)
    isoform.ref_transcript_id = transcript_id
    thick_start, thick_end, productivity, aaseq = predict_productivity(
        isoform, annots.start_codon_count, annots.gene_to_cds_starts, annots.transcript_to_nmd_except, genome)
    differing = _set_sample_genes(bed_list_group, genes)
    for bed_list in bed_list_group:
        sample_bed = bed_list[0]
        sample_bed.ref_transcript_id = transcript_id
        if sample_bed.transcript_class in ('basic', 'readthrough'):
            sample_bed.transcript_class = 'basic' if len(genes) <= 1 else 'readthrough'
    # as flair transcriptome writes them (convert_to_flair_bed), on the combined isoform
    bed.thickStart, bed.thickEnd, bed.productivity, bed.aaseq_id = thick_start, thick_end, productivity, aaseq
    return differing


def _set_sample_genes(bed_list_group, genes):
    """give every sample's isoform of a combined isoform, each of its pieces, genes
    as its ref_gene_mappings, logging the samples that gave others.  Returns
    whether any did"""
    differing = sorted({_genes_str(x[0].ref_gene_mappings) for x in bed_list_group
                        if tuple(x[0].ref_gene_mappings) != genes})
    if differing:
        bed = bed_list_group[0][0]
        logging.debug(f"combined isoform at {bed.chrom}:{bed.start}-{bed.end} ({bed.strand}) given gene "
                      f"{_genes_str(genes)}, samples gave {'; '.join(differing)}")
    for bed_list in bed_list_group:
        for sample_bed in bed_list:
            sample_bed.ref_gene_mappings = genes
    return len(differing) > 0


def get_iso_counts_per_sample(bed_list_group, new_iso_id, iso_to_samples_to_counts):
    for bed_list in bed_list_group:
        for sample in bed_list[0].samples:
            if sample not in iso_to_samples_to_counts[new_iso_id]:
                iso_to_samples_to_counts[new_iso_id][sample] = 0
            iso_to_samples_to_counts[new_iso_id][sample] += bed_list[0].read_support

def correct_bed_fields_write_out(bed_list_group, new_iso_id, new_gene_id, new_fused_genes, new_iso_to_og,
                                 genome, bed_fh, fa_fh, iso_to_samples_to_counts):
    # need to adjust: new FLAIR isoform ID, new FLAIR gene ID, sum read support, median frac support, samples,
    # also need to adjust fused_gene_ids if relevant
    # keep dictionary of new isos to OG isos (with sample)

    tot_read_sup = sum([x[0].read_support for x in bed_list_group])
    med_usage = median([x[0].frac_support for x in bed_list_group])
    all_samples = [x[0].samples for x in bed_list_group]
    all_samples = tuple(sorted(list(set([x for xs in all_samples for x in xs]))))

    new_iso_to_og[new_iso_id] = set([SourceName(x[0].samples, x[0].name) for x in bed_list_group])
    iso_to_samples_to_counts[new_iso_id] = {}
    get_iso_counts_per_sample(bed_list_group, new_iso_id, iso_to_samples_to_counts)

    primary_bed_list = bed_list_group[0]
    my_sequence = ''
    for bed in primary_bed_list:
        bed.samples = all_samples
        bed.score = tot_read_sup
        bed.read_support = tot_read_sup
        bed.frac_support = med_usage
        bed.name = new_iso_id
        bed.gene_id = new_gene_id
        bed.fused_genes = tuple(new_fused_genes)
        # a sample's own isoform name and allele, from flair isoalleles, which are not
        # copied to the combined isoform
        bed.source_isoform = bed.allele_group = None
        if bed.transcript_class == 'with_vars':
            bed.transcript_class = 'readthrough' if len([g for g in bed.ref_gene_mappings if g]) > 1 else 'basic'
        my_sequence += get_sequence_for_exons(genome, bed.chrom, bed.strand, bed.blocks)
        bed.write(bed_fh)
    fa_fh.write('>' + new_iso_id + '\n' + my_sequence + '\n')


def _write_aaseqs(fh, aaseq_to_id):
    "the amino acid sequences of the combined isoforms, by the id each was given"
    fh.write('aaseq_id\taaseq\n')
    for aaseq, aaseq_id in aaseq_to_id.items():
        fh.write(f'{aaseq_id}\t{aaseq}\n')


def _number_aaseq_ids(bed_list, aaseq_to_id, number_aaseqs):
    "the isoforms' protein ids, numbered across the samples, or dropped"
    for bed in bed_list:
        if number_aaseqs and bed.aaseq_id is not None:
            bed.aaseq_id = aaseq_to_id.setdefault(bed.aaseq_id, f'FLP{len(aaseq_to_id) + 1:08d}')
        else:
            # a sample's protein id: each sample numbers its own, so they
            # don't name the same protein across samples
            bed.aaseq_id = None


def _write_combined_isoforms(bed_fh, fa_fh, combined, gene_keys, new_gene, genome, number_aaseqs):
    """each combined isoform, numbered in coordinate order.  Returns the map of new
    isoform ids to the samples' ones, the counts by sample, the protein ids and each
    isoform's gene"""
    new_iso_to_og, iso_to_samples_to_counts, aaseq_to_id, iso_to_gene = {}, {}, {}, {}
    for i, (bed_list_group, (gene_key, partner_keys)) in enumerate(zip(combined, gene_keys)):
        new_gene_id = new_gene(gene_key)
        new_fused_genes = [new_gene(key) for key in partner_keys]
        _number_aaseq_ids(bed_list_group[0], aaseq_to_id, number_aaseqs)
        iso_to_gene[f'FLT{i + 1:08d}'] = new_gene_id
        correct_bed_fields_write_out(bed_list_group, f'FLT{i + 1:08d}', new_gene_id, new_fused_genes, new_iso_to_og,
                                     genome, bed_fh, fa_fh, iso_to_samples_to_counts)
    return new_iso_to_og, iso_to_samples_to_counts, aaseq_to_id, iso_to_gene


def write_combined(combined, genome, output, number_aaseqs=False):
    """Write the combined isoforms, numbered in coordinate order, as are their
    genes, so the ids don't depend on the order of the samples.  With
    number_aaseqs, their aaseq_ids are protein sequences (set_genes_from_annotation),
    numbered in the same order and written to the aaseq file; otherwise they have
    none.  Returns the maps of new isoform and gene ids to the samples' ones, and
    the counts by sample"""
    combined.sort(key=_combined_sort_key)
    gene_keys, key_to_og = assign_gene_keys(combined)
    key_to_new = {}

    def new_gene(key):
        if key not in key_to_new:
            key_to_new[key] = f'FLG{len(key_to_new) + 1:08d}'
        return key_to_new[key]

    with open_sorted_bed(compressed_path(output + '.combined.isoforms.bed')) as bed_fh, \
         open_fasta_output(output + '.combined.isoforms.fa') as fa_fh:
        new_iso_to_og, iso_to_samples_to_counts, aaseq_to_id, iso_to_gene = _write_combined_isoforms(
            bed_fh, fa_fh, combined, gene_keys, new_gene, genome, number_aaseqs)
    if number_aaseqs:
        with open_output(output + '.combined.aaseq.tsv') as fh:
            _write_aaseqs(fh, aaseq_to_id)
    new_gene_to_og = {new_id: key_to_og.get(key, set()) for key, new_id in key_to_new.items()}
    return new_iso_to_og, new_gene_to_og, iso_to_samples_to_counts, iso_to_gene


def write_map_file(combined_map_tsv, new_to_og):
    with CombinedMapWriter(combined_map_tsv) as writer:
        for new_id, sources in new_to_og.items():
            # sorted, since sources is a set and an unordered file cannot be diffed
            writer.writeSources(new_id, sorted(','.join(source.samples) + ':' + source.name
                                               for source in sources))

def write_map_files(output, new_iso_to_og, new_gene_to_og):
    write_map_file(compressed_path(output + '.combined.isoforms.map.tsv'), new_iso_to_og)
    write_map_file(compressed_path(output + '.combined.genes.map.tsv'), new_gene_to_og)

def iso_counts_row(new_id, gene_id, all_samples, samples_to_counts):
    counts = [str(samples_to_counts.get(sample, 0)) for sample in all_samples]
    return CountsRow(gene_id, new_id, counts)

def write_counts_file(output, all_samples, iso_to_samples_to_counts, iso_to_gene):
    "the counts matrix names the gene of each isoform in a column of its own"
    rows = [iso_counts_row(new_id, iso_to_gene[new_id], all_samples, samples_to_counts)
            for new_id, samples_to_counts in iso_to_samples_to_counts.items()]
    write_counts_matrix(compressed_path(output + '.combined.isoforms.counts.tsv'), all_samples, rows)

def _sorted_end_groups(og_isos, end_window):
    """one junction chain's isoforms grouped by ends, each group and then the groups
    longest ends first, with the highest support of any isoform and the total counts"""
    ends_to_iso_groups = combineIsos(og_isos, end_window)
    max_usage, tot_counts = 0, 0
    for bed_lists in ends_to_iso_groups:
        # For transcripts grouped by ends, sort by longest ends, ties by
        # support then sample, not by the order of the samples
        bed_lists.sort(key=_longest_first, reverse=True)
        max_usage = max((max_usage, max([x[0].frac_support for x in bed_lists])))
        tot_counts += sum([x[0].read_support for x in bed_lists])
    # sort all ends groups with longest ends first
    ends_to_iso_groups.sort(key=lambda x: _longest_first(x[0]), reverse=True)
    return ends_to_iso_groups, max_usage, tot_counts


def _kept_end_groups(ends_to_iso_groups, all_juncs, max_usage, tot_counts, *,
                     frac_support, max_ends, min_reads):
    "the end groups of one junction chain that pass the support filters"
    if all(len(juncs) == 0 for juncs in all_juncs):
        # single-exon isoforms all have the same, empty, junction chain: each
        # group of them with similar ends is an isoform of its own, which
        # max_ends mustn't merge, filtered on its own
        return [group for group in ends_to_iso_groups
                if _group_passes(group, frac_support, min_reads)]
    if max_usage >= frac_support and tot_counts >= min_reads:
        # sum all reads from all files, but do median usage from original usages
        # that way high counts files don't throw off the usage estimates
        return filter_groups(ends_to_iso_groups, max_ends, frac_support, min_reads)
    return []


def _add_combined_groups(combined, groups, annots_by_chrom, genome_fa):
    "the kept groups added to the combined isoforms, returning how many were given a gene"
    num_regened = 0
    for bed_list_group in groups:
        if annots_by_chrom is not None:
            num_regened += set_genes_from_annotation(bed_list_group, annots_by_chrom, genome_fa)
        combined.append(bed_list_group)
    return num_regened


def _combine_junc_chain(og_isos, all_juncs, combined, usage, annots_by_chrom, genome_fa, *,
                        end_window, frac_support, max_ends, min_reads):
    "one junction chain's isoforms grouped by ends and filtered, added to combined"
    ends_to_iso_groups, max_usage, tot_counts = _sorted_end_groups(og_isos, end_window)
    groups = _kept_end_groups(ends_to_iso_groups, all_juncs, max_usage, tot_counts,
                              frac_support=frac_support, max_ends=max_ends, min_reads=min_reads)
    _count_kept(usage, og_isos, groups)
    return _add_combined_groups(combined, groups, annots_by_chrom, genome_fa)


def combine(*, manifest, prefixes, isoform_beds, genome, output, end_window,
            frac_support, remove_single_exon, max_ends, min_reads, annotation=None):
    logging.info('parsing manifest')
    sampledata = parse_input(manifest, prefixes, isoform_beds)
    annots_by_chrom = None
    if annotation is not None:
        logging.info('loading annotation GTF')
        annot_gtf_data = gtf_data_parser(annotation, attrs=GtfAttrsSet.FLAIR,
                                         include_features=TRANSCRIPT_EXON_FEATURES)
        check_annotation(annot_gtf_data, genome)
        annots_by_chrom = AnnotsByChrom(annot_gtf_data)
    num_regened = 0

    logging.info('loading isoforms from individual samples')
    intronchaintoisos, allsamples = load_isoforms_by_junc_chain(sampledata)

    logging.info('combining isoforms')

    genome_fa = GenomeFasta(genome)
    combined = []
    usage = ReadUsage()
    for juncchaininfo in intronchaintoisos:
        all_juncs = [piece.juncs for piece in juncchaininfo]
        og_isos = intronchaintoisos[juncchaininfo]
        _count_entering(usage, og_isos)
        if not remove_single_exon or (len(all_juncs) > 1 or len(all_juncs[0]) > 0):
            num_regened += _combine_junc_chain(og_isos, all_juncs, combined, usage, annots_by_chrom,
                                               genome_fa, end_window=end_window, frac_support=frac_support,
                                               max_ends=max_ends, min_reads=min_reads)
        else:
            _count_dropped(usage, og_isos, read_usage.SINGLE_EXON_NOT_KEPT)

    new_iso_to_og, new_gene_to_og, iso_to_samples_to_counts, iso_to_gene = write_combined(
        combined, genome_fa, output, number_aaseqs=annots_by_chrom is not None)

    if num_regened > 0:
        logging.info(f'{num_regened} combined isoforms given a gene from the annotation different from '
                     f'one or more samples\' (listed with flair --log-level DEBUG)')
    write_map_files(output, new_iso_to_og, new_gene_to_og)

    write_counts_file(output, allsamples, iso_to_samples_to_counts, iso_to_gene)

    bed_to_gtf(compressed_path(output + '.combined.isoforms.bed'),
               compressed_path(output + '.combined.isoforms.gtf'), is_flair_bed=True)

    make_big_bed(genome_fa, output + '.combined.isoforms')
    genome_fa.close()

    usage.write(compressed_path(output + READ_USAGE_SUFFIX))
    report_result_count('combined isoform', count_records(compressed_path(output + '.combined.isoforms.bed')),
                        remedy='lower --min_reads or --frac_support, which an isoform must pass in one '
                        'sample to be kept')
