#! /usr/bin/env python3

import argparse
import logging
import numpy as np
import pysam
import vcfpy
import shutil
from flair import FlairError, FlairInputDataError
from flair.pycbio.sys import cli
from flair.io_utils import GenomeFasta, make_temp_dir, vcf_contig_order, write_vcf
from flair.run_checks import check_option_ranges, precheck
from flair.indel_vars_tsv import IndelVarsReader, IndelVarsWriter
from flair.process_pool import ProcessPool
from flair.region_spec import REGION_FORMAT_HELP, parse_regions

def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument('--bam', required=True, type=str,
                        help="bam file (this is your primary bam input, required)")
    parser.add_argument('-o', '--output', default='flair',
                        help="output prefix. default: 'flair'")
    parser.add_argument('-g', '--genome',
                        type=str, required=True, help='FASTA of reference genome')
    parser.add_argument('-t', '--threads', type=int, default=12,
                        help='number of threads (default: %(default)s)')

    parser.add_argument('--min_cov', type=int, default=6,
                        help='Minimum total read coverage of a site to call indels')
    parser.add_argument('--min_var_reads', type=int, default=3,
                        help='Minimum number of variant reads required to call an indel')
    parser.add_argument('--min_vaf_pct', type=int, default=10,
                        help='Minimum percentage of reads required to call indel (int 1-100, default=10)')
    parser.add_argument('--min_sj_dist', type=int, default=3,
                        help='Minimum number of basepairs an indel must be from a splice junction in the same read to be considered')
    parser.add_argument('--min_read_end_dist', type=int, default=6,
                        help='Minimum number of basepairs an indel must be from the end of the read to be considered')
    parser.add_argument('--density_dist', type=int, default=20,
                        help='distance from variant considered for density calculation')
    parser.add_argument('--density_count', type=int, default=4,
                        help='number of nearby variants required to be flagged as a dense region')
    parser.add_argument('--num_repeats_for_filtering', type=int, default=1,
                        help='Required number of repeats to flag indels in tandem repeat regions as sequencing errors. '
                        'Set this to 1 to remove all calls in tandem repeat regions, set it high if you are interested in getting calls for these regions.')
    parser.add_argument('--region_bed', type=str,
                        help='bed (3+) file of regions on which to call indels')
    parser.add_argument('--region', dest='regions', action='append', default=[],
                        help='region on which to call indels, as --region_bed does.  ' + REGION_FORMAT_HELP)
    parser.add_argument('--identify_indels', type=str, default='yes',
                        help="[yes/no], default:yes - specify yes if you want this caller to identify indels")
    parser.add_argument('--identify_snvs', type=str, default='no',
                        help="[yes/no], default:no - specify yes if you want this caller to identify SNVs")

    args = parser.parse_args()
    args.identify_indels = True if args.identify_indels == 'yes' else False
    args.identify_snvs = True if args.identify_snvs == 'yes' else False
    if not (args.identify_indels or args.identify_snvs):
        raise FlairInputDataError('specify --identify_indels yes, --identify_snvs yes, or both')
    return args


class RegionCoverage:
    """The reads covering each base of a region, by its 1-based position: the count
    with the base aligned, and the count including the reads with a deletion over it.
    Two arrays indexed by the offset from the region's first base, not an entry per
    covered base: a dict of them was tens of millions of entries, and a worker keeps
    one for each region it is given."""

    def __init__(self, r_start, r_end):
        self.r_start, self.r_end = r_start, r_end
        self.aligned = np.zeros(r_end - r_start + 1, dtype=np.int32)
        self.covered = np.zeros(r_end - r_start + 1, dtype=np.int32)

    def add_block(self, ref_pos, block_len, is_del):
        "count one CIGAR block's bases, the part of it inside the region"
        start, end = max(ref_pos, self.r_start), min(ref_pos + block_len - 1, self.r_end)
        if start <= end:
            lo, hi = start - self.r_start, end - self.r_start + 1
            self.covered[lo:hi] += 1
            if not is_del:
                self.aligned[lo:hi] += 1

    def at(self, pos):
        "the two counts at a position, [0, 0] where it is outside the region or no read covers it"
        if not self.r_start <= pos <= self.r_end:
            return [0, 0]
        i = pos - self.r_start
        return [int(self.aligned[i]), int(self.covered[i])]

    def covers(self, pos):
        "whether any read covers the position, with the base aligned or deleted"
        return self.at(pos)[1] > 0


def add_covered_pos(cigar, alignstart, coverage):
    "count one alignment's bases into coverage, and return its introns and query length"
    ref_pos, quer_pos = alignstart + 1, 0
    introns = []
    for block in cigar:
        if block[0] in {0, 7, 8}:  # match, consumes both
            coverage.add_block(ref_pos, block[1], False)
            ref_pos += block[1]
            quer_pos += block[1]
        elif block[0] in {1, 4}:  # consumes query ###1 is insertion
            quer_pos += block[1]
        elif block[0] in {2, 3}:  # consumes reference ##2 is deletion
            if block[0] == 3:  # intron
                introns.append((ref_pos, ref_pos + block[1]))
            elif block[0] == 2:  # actually count deletions towards coverage
                coverage.add_block(ref_pos, block[1], True)
            ref_pos += block[1]
    return introns, quer_pos

def check_dist_from_ends(min_read_end_dist, ref_start, ref_end, align_first, align_last):
    """Whether the variant is at least min_read_end_dist bases inside the alignment.
    Every position is 1-based: align_first and align_last are the alignment's first and
    last aligned base, and an SNV's ref_start and ref_end are both its changed base."""
    # NOTE: after testing, the distance from the end of the alignment tends to be more important than the distance from the actual read ends
    # it's not about the quality of the terminal read bases, it's about the quality of the end portion of the alignment (frequently it's about the combo of both)
    if ref_start >= align_first + min_read_end_dist and ref_end <= align_last - min_read_end_dist:
        return True
    return False

def check_dist_from_sj(min_sj_dist, ref_start, ref_end, introns):
    """Whether the variant is at least min_sj_dist bases from every splice junction.
    Every position is 1-based, as add_covered_pos builds the introns: i_start is the
    first intronic base and i_end the first exonic base after the intron."""
    for i_start, i_end in introns:
        if i_start - min_sj_dist <= ref_end <= i_start + min_sj_dist or i_end - min_sj_dist <= ref_start <= i_end + min_sj_dist:
            return False
    return True

def add_var_to_dict(pos_to_var, ref_pos, indel_key, flagged_bad):
    if ref_pos not in pos_to_var:
        pos_to_var[ref_pos] = {}
    if indel_key not in pos_to_var[ref_pos]:
        pos_to_var[ref_pos][indel_key] = [0, 0]
    pos_to_var[ref_pos][indel_key][0] += 1
    if flagged_bad:
        pos_to_var[ref_pos][indel_key][1] += 1

def add_indel_info(cigar, align_start, align_end, region, readseq, genome, introns, read_length, min_read_end_dist, min_sj_dist, pos_to_var):
    chrom, r_start, r_end = region
    # ref_pos counts 0-based, so at an indel it contains the 1-based position of the
    # anchor base before it, which is what VCF POS requires and what is written.  SNVs
    # key pos_to_var by the 1-based position of the changed base instead, so the two
    # kinds of entry are one base apart; get_cov_for_var_pos reconciles them
    ref_pos, quer_pos = align_start, 0
    # the alignment's first and last aligned base, 1-based, which is the system ref_pos
    # is on at an indel and the one the introns and the two checks use
    align_first, align_last = align_start + 1, align_end
    # here is where we can filter out indels that are too close to splice junctions or read ends
    for block in cigar:
        if block[0] in {0, 7, 8}:  # match, consumes both
            ref_pos += block[1]
            quer_pos += block[1]
        elif block[0] in {1, 4}:  # consumes query ###1 is insertion
            if block[0] == 1:  # insertion
                # an insertion is named by the read base before it, which an
                # insertion at the start of the read does not have
                if (quer_pos > 0) and (r_start <= ref_pos <= r_end):
                    flagged_bad = not (check_dist_from_ends(min_read_end_dist, ref_pos, ref_pos, align_first, align_last)
                                       and check_dist_from_sj(min_sj_dist, ref_pos, ref_pos, introns))
                    insertion_seq = readseq[quer_pos - 1:quer_pos + block[1]].upper()
                    add_var_to_dict(pos_to_var, ref_pos, ('INS', insertion_seq[0], insertion_seq), flagged_bad)
            quer_pos += block[1]
        elif block[0] in {2, 3}:  # consumes reference ##2 is deletion
            if block[0] == 2:
                if r_start <= ref_pos <= r_end:
                    flagged_bad = not (check_dist_from_ends(min_read_end_dist, ref_pos, ref_pos + block[1], align_first, align_last)
                                       and check_dist_from_sj(min_sj_dist, ref_pos, ref_pos + block[1], introns))
                    deletion_seq = genome.fetch(chrom, ref_pos - 1, ref_pos + block[1]).upper()
                    add_var_to_dict(pos_to_var, ref_pos, ('DEL', deletion_seq, deletion_seq[0]), flagged_bad)
            ref_pos += block[1]

def len_same_base(seq):
    # get number of chars that match first char
    if len(seq) == 1:
        return 1
    else:
        m = 1
        while m < len(seq) and seq[m] == seq[0]:
            m += 1
        return m

def check_homopoly(indel_type, indel_seq, indel_vaf, genome, chrom, pos):
    indel_seq = indel_seq[1:]
    if len(indel_seq) == len_same_base(indel_seq):
        # ONLY NEED TO CHECK RIGHT SIDE DUE TO MINIMAP ALIGNMENT CONVENTION
        if indel_type == 'DEL':
            rightseq = genome.fetch(chrom, pos + len(indel_seq), pos + len(indel_seq) + 5).upper()
        else:
            # the anchor base is one-based pos, so the first base after the
            # insertion point is zero-based pos, as check_repeat also reads it
            rightseq = genome.fetch(chrom, pos, pos + 5).upper()
        rightlen = len_same_base(rightseq)
        # the fetch is clamped at the end of the contig, so it can come back empty
        if (len(rightseq) > 0) and (rightseq[0] == indel_seq[0]):
            if rightlen >= 3:
                return True
            elif rightlen >= 2 and indel_vaf < 0.2:
                return True
    return False

def check_repeat(indel_type, indel_seq, genome, chrom, pos, num_repeats_for_filtering):
    if len(indel_seq) > 2:  # actual indel is more than 1bp, otherwise keep the preceding base for this check
        indel_seq = indel_seq[1:]
    elif indel_type == 'DEL':
        pos -= 1
    indel_len = len(indel_seq)
    if indel_type == 'DEL':
        rightseq = genome.fetch(chrom, pos + indel_len, pos + (indel_len * (num_repeats_for_filtering + 1))).upper()
    else:
        rightseq = genome.fetch(chrom, pos, pos + (indel_len * num_repeats_for_filtering)).upper()
    matches_repeats = []
    for i in range(num_repeats_for_filtering):
        if indel_seq == rightseq[indel_len * i:indel_len * (i + 1)]:
            matches_repeats.append(True)
        else:
            matches_repeats.append(False)
    if all(matches_repeats):
        return True
    return False

def add_ss_to_ref(introns, donor_counts, acceptor_counts):
    for i_start, i_end in introns:
        if i_start not in donor_counts:
            donor_counts[i_start] = 0
        donor_counts[i_start] += 1
        if i_end not in acceptor_counts:
            acceptor_counts[i_end] = 0
        acceptor_counts[i_end] += 1


def check_ss_dist_against_ref(pos, tot_cov, donor_counts, acceptor_counts, min_sj_dist, min_var_reads, min_vaf):
    # allowing min_var_reads and min_vaf to sub in for sj counts to estimate the user's error tolerance
    for i in range(pos - min_sj_dist, pos + min_sj_dist + 1):
        if (i in donor_counts and donor_counts[i] >= min_var_reads and donor_counts[i] / tot_cov > min_vaf) \
                or (i in acceptor_counts and acceptor_counts[i] >= min_var_reads and acceptor_counts[i] / tot_cov > min_vaf):
            return True
    return False

def get_snvs_from_bam(aligned_bases, read_seq, chrom, align_start, align_end, r_start, r_end, genome, read_length, introns, pos_to_var, min_read_end_dist, min_sj_dist):
    # get_aligned_pairs counts 0-based, while the introns and the two checks are
    # 1-based, as the indels that go through the same checks are: the SNV position
    # went in 0-based, which moved min_sj_dist one base on each side
    align_first, align_last = align_start + 1, align_end
    for quer_pos, ref_pos, base in aligned_bases:
        if base.islower():
            if r_start <= ref_pos <= r_end:
                pos = ref_pos + 1
                flagged_bad = not (check_dist_from_ends(min_read_end_dist, pos, pos, align_first, align_last)
                                   and check_dist_from_sj(min_sj_dist, pos, pos, introns))
                snv_alt = read_seq[quer_pos].upper()
                snv_ref = genome.fetch(chrom, ref_pos, ref_pos + 1).upper()
                add_var_to_dict(pos_to_var, pos, ('SNV', snv_ref, snv_alt), flagged_bad)

def get_indels_from_bam(region, bam_file, genome, min_read_end_dist, min_sj_dist, identify_indels, identify_snvs):
    chrom, r_start, r_end = region
    pos_to_cov = RegionCoverage(r_start, r_end)
    pos_to_var, donor_counts, acceptor_counts = {}, {}, {}
    c = 0
    with pysam.AlignmentFile(bam_file, 'rb') as bam:
        for a in bam.fetch(chrom, r_start, r_end):
            # a supplementary alignment is another part of a read already counted, so
            # counting it too gave the read several votes at a position, and two
            # parts that overlap gave it two at the same one; the depth, the allele
            # count and so the VAF were all above the number of reads
            if not (a.is_secondary or a.is_supplementary):
                c += 1
                introns, read_length = add_covered_pos(a.cigartuples, a.reference_start, pos_to_cov)
                add_ss_to_ref(introns, donor_counts, acceptor_counts)
                if identify_indels:
                    add_indel_info(a.cigartuples, a.reference_start, a.reference_end, region, a.query_sequence, genome, introns, read_length, min_read_end_dist, min_sj_dist, pos_to_var)
                if identify_snvs:
                    get_snvs_from_bam(a.get_aligned_pairs(with_seq=True, matches_only=True), a.query_sequence, chrom, a.reference_start, a.reference_end, r_start, r_end, genome, read_length, introns, pos_to_var, min_read_end_dist, min_sj_dist)
                # inside the not-secondary block, and logging rather than print: c only
                # advances here, so every secondary alignment after a multiple of 10000
                # reprinted the same line, on the stdout of a worker process
                if c % 10000 == 0:
                    logging.info(f"{region[0]}: {c} reads, at {a.reference_start}")
    return pos_to_cov, pos_to_var, donor_counts, acceptor_counts

def _indel_coverage(pos, pos_to_cov):
    """The coverage of an indel anchored at pos, from whichever of pos and pos + 1 is
    covered: the anchor base is pos while the inserted or deleted bases start at
    pos + 1, and at an exon edge one of the two is in the intron and has none.
    Verified against the alignments: a 2 bp deletion of chr12 25205729-25205730,
    1-based, is written as POS 25205728 REF CTT ALT C, which is what these keys
    produce."""
    # NOTE: account for insertion/deletion at edge of exon (introns have no coverage)
    covered = [pos_to_cov.at(p) for p in (pos, pos + 1) if pos_to_cov.covers(p)]
    if len(covered) == 0:
        # NOTE: this can happen if there is an insertion in the middle of an intron (unexpected, but minimap does it)
        return [0, 0]
    if len(covered) == 1:
        return covered[0]
    anchor, after = covered
    if abs(anchor[1] - after[1]) > 5 or abs(anchor[1] - after[1]) / anchor[1] > 0.1:
        return max(covered, key=lambda x: x[1])
    return anchor


def get_cov_for_var_pos(pos, pos_to_cov):
    """The coverage of an SNV at pos and the coverage of an indel anchored at pos.  An
    SNV changes the base at pos, so its coverage is that base's; one pair was selected
    over pos and pos + 1 and used for both kinds, which could measure an SNV's VAF
    against the next base."""
    return pos_to_cov.at(pos), _indel_coverage(pos, pos_to_cov)

def get_indel_filter_labels(indel_type, indel_seq, tot_cov, indel_reads, indel_vaf, genome, chrom, pos, donor_counts, acceptor_counts, min_sj_dist, min_var_reads, min_vaf, num_repeats_for_filtering):
    filters = []
    if not (indel_reads >= min_var_reads and indel_vaf >= min_vaf):
        filters.append('lq')
    if indel_type != 'SNV':
        if check_homopoly(indel_type, indel_seq, indel_vaf, genome, chrom, pos):
            filters.append('hp')
        elif check_repeat(indel_type, indel_seq, genome, chrom, pos, num_repeats_for_filtering):
            filters.append('tr')
    if check_ss_dist_against_ref(pos, tot_cov, donor_counts, acceptor_counts, min_sj_dist, min_var_reads, min_vaf):
        filters.append('sj')
    return filters

def filter_output_indel(pos_to_var_filtered, pos, pos_var_info, indel_type, ref_seq, var_seq, snv_cov, indel_cov,
                        genome, chrom, donor_counts, acceptor_counts, min_var_reads, min_vaf, min_sj_dist, num_repeats_for_filtering):
    tot_cov = snv_cov if indel_type == 'SNV' else indel_cov
    if tot_cov == 0:
        # the guard in process_var_pos counts reads with a deletion, which an SNV at
        # the position has none of, and --min_cov 0 admits a position with no reads
        return
    indel_reads, flagged_bad_reads = pos_var_info[(indel_type, ref_seq, var_seq)]
    indel_good_reads = indel_reads - flagged_bad_reads
    indel_vaf = indel_reads / tot_cov
    indel_good_vaf = indel_good_reads / tot_cov
    if indel_reads >= min_var_reads and indel_vaf >= min_vaf:
        filter_seq = var_seq if indel_type != 'DEL' else ref_seq
        filters = get_indel_filter_labels(indel_type, filter_seq, tot_cov, indel_good_reads, indel_good_vaf,
                                          genome, chrom, pos, donor_counts, acceptor_counts, min_sj_dist, min_var_reads, min_vaf, num_repeats_for_filtering)
        # out.write('\t'.join([str(x) for x in (chrom, pos, indel_type, ref_seq, var_seq, indel_reads, tot_cov, ','.join(filters))]) + '\n')
        if pos not in pos_to_var_filtered:
            pos_to_var_filtered[pos] = {}
        pos_to_var_filtered[pos][(ref_seq, var_seq)] = [chrom, pos, indel_type, ref_seq, var_seq, indel_reads, tot_cov, filters]

def process_var_pos(pos, pos_to_var_filtered, pos_to_var, pos_to_cov, genome, chrom, donor_counts, acceptor_counts, min_cov, min_var_reads, min_vaf, min_sj_dist, num_repeats_for_filtering):
    snv_cov, indel_cov = get_cov_for_var_pos(pos, pos_to_cov)
    # an SNV is measured against the reads with its base aligned, an indel against
    # those covering the site, the reads with a deletion over it included
    if indel_cov[1] >= min_cov:
        for indel_type, ref_seq, var_seq in pos_to_var[pos]:
            filter_output_indel(pos_to_var_filtered, pos, pos_to_var[pos], indel_type, ref_seq, var_seq,
                                snv_cov[0], indel_cov[1],
                                genome, chrom, donor_counts, acceptor_counts, min_var_reads, min_vaf, min_sj_dist, num_repeats_for_filtering)


def _var_coverage(tot_cov, region, temp_dir):
    "the read coverage of a variant, which every variant written has"
    if tot_cov <= 0:
        raise FlairError(
            f"{region_vars_path(temp_dir, region)}: a variant is recorded with "
            f"{tot_cov} reads of coverage; rerun flair, as the file is incomplete")
    return tot_cov


def region_vars_path(temp_dir, region):
    "the per region variants file; temp_dir ends in the separator"
    return temp_dir + '-'.join([str(x) for x in region]) + '.tsv'

def process_reads_for_region(args):
    temp_dir, bam_file, region, genome_file, min_cov, min_var_reads, min_vaf, min_read_end_dist, min_sj_dist, num_repeats_for_filtering, identify_indels, identify_snvs, density_dist, density_count = args
    with GenomeFasta(genome_file) as genome, \
            IndelVarsWriter(region_vars_path(temp_dir, region)) as out:
        pos_to_cov, pos_to_var, donor_counts, acceptor_counts = get_indels_from_bam(region, bam_file, genome, min_read_end_dist, min_sj_dist, identify_indels, identify_snvs)
        pos_to_var_filtered = {}
        for pos in pos_to_var:
            process_var_pos(pos, pos_to_var_filtered, pos_to_var, pos_to_cov, genome, region[0], donor_counts, acceptor_counts, min_cov, min_var_reads, min_vaf, min_sj_dist, num_repeats_for_filtering)
        for pos in pos_to_var_filtered:
            other_vars = 0
            for p2 in range(pos - density_dist, pos + density_dist + 1):
                if p2 != pos and p2 in pos_to_var_filtered:
                    other_vars += len(pos_to_var_filtered[p2])
            if other_vars >= density_count:
                for k in pos_to_var_filtered[pos]:
                    pos_to_var_filtered[pos][k][-1].append('dn')
            for k in pos_to_var_filtered[pos]:
                chrom, pos, indel_type, ref_seq, var_seq, indel_reads, tot_cov, filters = pos_to_var_filtered[pos][k]
                out.writeRow((chrom, pos, indel_type, ref_seq, var_seq, indel_reads,
                              tot_cov, filters))

def get_regions(region_specs, region_bed, genome_file):
    "the regions to call in, as (chrom, start, end): --region/--region_bed, or all chromosomes"
    regions = parse_regions(region_specs, region_bed)
    if regions is None:
        return get_regions_by_chrom(genome_file)
    return [(region.name, region.start, region.end) for region in regions]

def get_regions_by_chrom(genome_file):
    regions = []
    with GenomeFasta(genome_file) as genome:
        for chrom in sorted(list(genome.references)):
            regions.append((chrom, 0, genome.get_reference_length(chrom)))
    return regions

def generate_new_vcf_header(genome):
    new_header = vcfpy.Header()
    new_header.add_line(vcfpy.HeaderLine('fileformat', 'VCFv4.2'))
    new_header.add_line(vcfpy.HeaderLine('source', 'FLAIR indels'))
    for chrom in genome.references:
        new_header.add_line(vcfpy.ContigHeaderLine.from_mapping({'ID': chrom, 'length': genome.get_reference_length(chrom)}))
    new_header.add_line(vcfpy.FilterHeaderLine.from_mapping({'ID': 'sj', 'Description': 'too close to splice junction'}))
    new_header.add_line(vcfpy.FilterHeaderLine.from_mapping({'ID': 'hp', 'Description': 'homopolymer region'}))
    new_header.add_line(vcfpy.FilterHeaderLine.from_mapping({'ID': 'tr', 'Description': 'tandem repeat of adjacent sequence'}))
    new_header.add_line(vcfpy.FilterHeaderLine.from_mapping({'ID': 'dn', 'Description': 'dense repeat region, likely misalignment and/or low complexity region'}))
    new_header.add_line(vcfpy.FilterHeaderLine.from_mapping({'ID': 'lq', 'Description': 'variant is in a low quality region of supporting reads (near read ends or splice junctions)'}))
    new_header.add_line(vcfpy.FormatHeaderLine.from_mapping({'ID': 'GT', 'Number': 1, 'Type': 'String', 'Description': 'Genotype'}))
    new_header.add_line(vcfpy.FormatHeaderLine.from_mapping({'ID': 'DP', 'Number': 1, 'Type': 'Integer', 'Description': 'Read depth'}))
    new_header.add_line(vcfpy.FormatHeaderLine.from_mapping({'ID': 'AD', 'Number': 'R', 'Type': 'Integer', 'Description': 'Allelic depths for the ref and alt alleles in the order listed'}))
    new_header.samples = vcfpy.SamplesInfos(['SAMPLE'])
    return new_header


FORMAT_STRINGS = ['GT', 'DP', 'AD']


def _vcf_record(row, region, temp_dir):
    "one variant of a region's file as a VCF record"
    filters = list(row.filters) or ['PASS']
    alt_desc = vcfpy.Substitution(row.indel_type, row.var_seq)
    indel_vaf = round(row.indel_reads / _var_coverage(row.tot_cov, region, temp_dir), 3)
    gt = '0/1' if indel_vaf < 0.95 else '1/1'
    calls = [vcfpy.Call('SAMPLE', {'GT': gt, 'DP': row.tot_cov,
                                   'AD': [row.tot_cov - row.indel_reads, row.indel_reads]})]
    return vcfpy.Record(row.chrom, row.pos, [], row.ref_seq, [alt_desc], 100, filters, {},
                        FORMAT_STRINGS, calls)


def _vcf_records(regions, temp_dir):
    """the regions' variants as VCF records, in the order the regions are given and
    each region's in position order.  One region's records are in memory at a time: the
    whole genome's were built into a list and sorted into a second one."""
    for region in regions:
        rows = sorted(IndelVarsReader(region_vars_path(temp_dir, region)), key=lambda row: row.pos)
        for row in rows:
            yield _vcf_record(row, region, temp_dir)


def write_output_vcf(genome_file, output, regions, temp_dir):
    with GenomeFasta(genome_file) as genome:
        vcf_header = generate_new_vcf_header(genome)
        order = vcf_contig_order(vcf_header)
        in_order = sorted(regions, key=lambda r: (order.get(r[0], len(order)), r[0], r[1]))
        write_vcf(output + '.vcf', vcf_header, _vcf_records(in_order, temp_dir))

def get_indels():
    args = parse_args()
    check_option_ranges(args, percent=('min_vaf_pct',),
                        count=('min_cov', 'min_var_reads', 'min_sj_dist', 'min_read_end_dist',
                               'density_dist', 'density_count', 'num_repeats_for_filtering'),
                        positive=('threads',))
    precheck(files={'aligned reads BAM': args.bam, 'region BED': args.region_bed},
             genome=args.genome, alignments=(args.bam,))
    temp_dir = make_temp_dir(args.output)
    regions = get_regions(args.regions, args.region_bed, args.genome)

    packed = []
    for region in regions:
        packed.append((temp_dir, args.bam, region, args.genome, args.min_cov, args.min_var_reads, args.min_vaf_pct / 100,
                       args.min_read_end_dist, args.min_sj_dist, args.num_repeats_for_filtering,
                       args.identify_indels, args.identify_snvs, args.density_dist, args.density_count))

    try:
        if args.threads == 1:
            for p in packed:
                process_reads_for_region(p)
        else:
            with ProcessPool(args.threads) as pool:
                pool.run(process_reads_for_region, packed)
        write_output_vcf(args.genome, args.output, regions, temp_dir)
    finally:
        # also on failure: the directory is beside the output, where the next run
        # would read what this one left
        shutil.rmtree(temp_dir, ignore_errors=True)


def main():
    with cli.ErrorHandler():
        get_indels()


if __name__ == "__main__":
    main()
