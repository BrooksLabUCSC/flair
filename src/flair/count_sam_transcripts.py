#!/usr/bin/env python3

import argparse
import collections
import logging
import re
import sys
from math import inf
from typing import NamedTuple
import os
from contextlib import ExitStack
from dataclasses import dataclass, field
from flair.cli_retired import RetiredCheckParser
from flair.io_utils import run_program
from flair.run_logging import child_log_level_opt, configure_logging
import pysam
from flair import FlairError, FlairInputDataError, SeqRange
from flair.isoform_data import cigar_clipping, EndPair
from flair import read_usage
from flair.read_discards_tsv import ReadDiscardsWriter
from flair.read_ends_tsv import ReadEndsWriter
from flair.read_usage import ReadUsage
from flair.read_map_tsv import ReadMapWriter
from flair.transcript_counts_tsv import TranscriptCountsWriter
from flair.unique_bounds_tsv import FIVE_PRIME, THREE_PRIME, read_unique_bounds
from flair.pycbio.hgdata.bed import BedReader
from flair.pycbio.sys import cli


_COUNT_SAM_TRANSCRIPTS_SCRIPT = os.path.realpath(__file__)


def build_parser():
    parser = RetiredCheckParser(prog='count_sam_transcripts', description='''for counting transcript abundances after
            aligning reads to transcripts; for multiple mappers, only the best alignment
            for each read is used''')
    required = parser.add_argument_group('required named arguments')
    required.add_argument('-s', '--sam', type=argparse.FileType('r'), help='sam file or - for STDIN')
    required.add_argument('-o', '--output', default='counts.tsv', help='output file name')
    parser.add_argument('-i', '--isoforms', required=True,
                        help='isoforms bed file for the transcripts the reads are aligned to')
    parser.add_argument('--stringent', action='store_true',
                        help=f'''only count a read for a single-exon transcript where it covers more than
            half of it, and for a multi-exon transcript where each end of the read covers at least
            {SPLICE_SITE_FLANK} bases of the terminal exon, or, where the transcript has a unique
            sequence boundary, reaches at least {SPLICE_SITE_FLANK} bases past it.  With --trust_ends,
            each end of the read must also be within {TRUST_ENDS_WINDOW} bases of the corresponding
            end of the transcript''')
    parser.add_argument('--check_splice', action='store_true',
                        help=f'''allow a read at most {MAX_SPLICE_SITE_MISTAKES} mismatched, deleted or
            inserted bases in the {2 * SPLICE_SITE_FLANK} transcript bases around each splice site it
            covers.  Reads with high error rates, such as older direct RNA, fail this at a rate that
            rises with the number of splice sites''')
    parser.add_argument('--trust_ends', action='store_true',
                        help='specify if reads are generated from a long read method with minimal fragmentation')
    parser.add_argument('-t', '--threads', default=12, type=int,
                        help='number of threads to use')
    parser.add_argument('--generate_map',
                        help='''specify an output path for a txt file of which isoform each read is assigned to''')
    parser.add_argument('--soft_clipping_buffer', type=int, default=50,
                        help='''number of acceptable bases for transcriptome alignment to increase softclipping by''')
    parser.add_argument('--unique_bound',
                        help='text file with boundaries of unique sequence in isoforms that are a subset of other isoforms')
    parser.add_argument('--fusion_breakpoints',
                        help='''[OPTIONAL] fusion detection only - bed file containing locations of fusion breakpoints on the synthetic genome''')
    parser.add_argument('--allow_UTR_indels', default=False, action='store_true',
                        help='specify if want to allow reads to include indels in UTRs (more permissive for population variation + A to I editing)')
    parser.add_argument('--transcript_fasta',
                        help='fasta of the transcripts the reads are aligned to; with --allow_UTR_indels, a large '
                             'deletion in a terminal exon on a canonical splice motif is an intron the transcript '
                             'lacks, not tolerated')
    parser.add_argument('--trimmedreads',
                        help='[requires file path] specify if your reads are properly trimmed and you want to remove alignments '
                        'with too much softclipping at the ends (improves accuracy when possible). Provide a file of read to level of clipping when aligned to the genome.')
    parser.add_argument('--read_usage',
                        help='write why a read was counted for no transcript to this file, as the '
                             'stages and reasons of BrooksLabUCSC/flair#739.  The rows name no sample '
                             'or region: the program that runs this names them when it combines the files')
    parser.add_argument('--read_discards',
                        help='write a row per read counted for no transcript to this file, naming it.  '
                             'As with --read_usage, the rows name no sample or region')
    parser.add_argument('--output_endpos',
                        help='if desired, specify path to which to output the genomic position of all read ends after transcriptomic alignment')
    parser.add_argument('--no_extra_clipping', action='store_true',
                        help='only accept alignments with no soft clipping beyond the read\'s genomic clipping '
                             '(from --trimmedreads), rather than less than --soft_clipping_buffer.  A read extending '
                             'past a transcript\'s end is clipped there, and the read ends reported for it would '
                             'stop at the transcript\'s end')
    parser.add_argument('--stranded', action='store_true',
                        help='reads are in their sense orientation, so alignments to the reverse '
                             'complement of a transcript are not used')
    return parser


def parse_args():
    return cli.parseArgsWithLogging(build_parser(), defaultLevel=logging.INFO)


def check_args(args):
    if not os.path.exists(args.isoforms):
        raise FlairInputDataError(f"isoforms bed file from -i does not exist: {args.isoforms}")
    return args


# secondary alignments minimap2 reports per read (-N), ranked against the primary by
# get_best_transcript, so a read can go to a transcript it fits as well as its primary's
MINIMAP2_SECONDARY_ALIGNMENTS = 4
# bases on each side of a splice site in which an alignment's mismatches and
# indels are counted, by check_splicesites and check_fusionbp; also the bases a read
# must align into a terminal exon, so it covers that exon's splice site window
SPLICE_SITE_FLANK = 5
# mismatches, deleted bases and inserted bases allowed in a splice site's window
MAX_SPLICE_SITE_MISTAKES = 2
# bases on each side of a splice site in which an alignment's mismatches and indels
# rank it against others.  Wider than SPLICE_SITE_FLANK: aligned to a transcript
# whose splice site is a few bases off the read's, the read gets an indel the size
# of the shift, which minimap2 may place well away from the splice site
SPLICE_SITE_RANKING_FLANK = 25
TRUST_ENDS_WINDOW = 50
LARGE_INDEL_TOLERANCE = 25
# with allow_UTR_indels, a large indel in a terminal exon is only tolerated at least
# this far from the exon's splice site.  A read retaining the intron next to a
# terminal exon aligns to the spliced transcript with the intron as one large
# insertion, which minimap2 may place some way into the terminal exon
TERMINAL_INDEL_SPLICE_SITE_DIST = 50
# intron motifs, in the transcript's sense orientation: a large deletion in a terminal
# exon on one of these is a read spliced where the transcript isn't, not a skip of
# the reverse transcriptase across double-stranded RNA, which allow_UTR_indels is for
CANONICAL_SPLICE_MOTIFS = frozenset((('GT', 'AG'), ('GC', 'AG'), ('AT', 'AC')))

@dataclass
class IsoformInfo:
    """Per-transcript information parsed out of an isoforms BED (which is
    upstream-derived from a GTF via gtf_to_bed)."""
    transcript_to_exons: dict = field(default_factory=dict)
    transcript_to_bp_ss_index: dict = field(default_factory=dict)
    transcript_to_genomic_ends: dict = field(default_factory=dict)
    transcript_to_unique_bounds: dict = field(default_factory=dict)
    transcript_to_seq: dict = field(default_factory=dict)


def read_transcript_fasta(path):
    "a fasta's sequences by name"
    seqs, name = {}, None
    for line in open(path):
        line = line.rstrip('\n')
        if line.startswith('>'):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name is not None:
            seqs[name].append(line)
    return {name: ''.join(parts) for name, parts in seqs.items()}


def _breakpoint_positions(chrtobp, chrom, name, fusion_breakpoints):
    "the breakpoints of a fusion isoform's sequence, one between each pair of its genes"
    try:
        return chrtobp[chrom]
    except KeyError as ex:
        raise FlairInputDataError(
            f"{fusion_breakpoints}: no breakpoint for {chrom}, the sequence isoform {name} is on; "
            "it must name every sequence of the fusion isoforms BED, as the breakpoints "
            "flair fusion writes beside those isoforms do") from ex


def _breakpoint_ss_indexes(bed, breakpoint_positions):
    """the indexes of the splice sites at the fusion breakpoints, one per breakpoint an
    intron of the isoform contains and none for a breakpoint inside an exon.  A fusion
    of three genes has two breakpoints, and a read is counted for the isoform only
    where it covers every one of them.  Fusion transcripts are on the synthetic fusion
    genome, which make_synthetic_fusion_reference always builds on the plus strand, so
    the indexes need no flipping for the minus strand"""
    return tuple(i for i in range(len(bed.blocks) - 1)
                 for pos in breakpoint_positions
                 if bed.blocks[i].end <= pos <= bed.blocks[i + 1].start)


def _transcript_exons(info, name, unique_bound):
    "the exons of a transcript the unique bounds name, which must be in the isoforms BED"
    exons = info.transcript_to_exons.get(name)
    if exons is None:
        raise FlairInputDataError(f"{unique_bound}: no isoform named {name} in the isoforms BED; "
                                  "the two files are of different runs")
    return exons


def _read_unique_bounds(info, unique_bound):
    """each transcript's unique sequence boundaries as positions along the transcript,
    from the distances into its first and last exons flair transcriptome writes"""
    for name, bounds in read_unique_bounds(unique_bound).items():
        exons = _transcript_exons(info, name, unique_bound)
        boundsdict = {'left': None, 'right': None}
        if FIVE_PRIME in bounds:
            boundsdict['left'] = exons[0] - bounds[FIVE_PRIME]
        if THREE_PRIME in bounds:
            boundsdict['right'] = sum(exons[:-1]) + bounds[THREE_PRIME]
        info.transcript_to_unique_bounds[name] = boundsdict


def _read_breakpoints(fusion_breakpoints):
    """fusion contig -> the positions of its breakpoints, in file order.  A fusion of
    three genes has a row per breakpoint on one contig, so one position per contig
    described the last of them alone"""
    chrtobp = {}
    for bed in BedReader(fusion_breakpoints, numStdCols=3):
        chrtobp.setdefault(bed.chrom, []).append(bed.chromStart)
    return chrtobp


def read_isoforms_bed(*, isoforms, fusion_breakpoints=None, unique_bound=None, transcript_fasta=None):
    """Read the isoforms BED (and optional unique-bound TSV and transcript fasta) and
    build an IsoformInfo with exon block sizes, genomic ends, fusion-breakpoint
    splice-site indices, unique-sequence boundaries and sequences per transcript."""
    info = IsoformInfo()
    if transcript_fasta:
        info.transcript_to_seq = read_transcript_fasta(transcript_fasta)
    chrtobp = _read_breakpoints(fusion_breakpoints) if fusion_breakpoints else {}

    for bed in BedReader(isoforms, fixScores=True):
        name = bed.name
        blocksizes = [len(blk) for blk in bed.blocks]
        # the exons of a transcript are in its own 5' to 3' order
        info.transcript_to_exons[name] = blocksizes if bed.strand == '+' else blocksizes[::-1]
        info.transcript_to_genomic_ends[name] = SeqRange(name, bed.chromStart, bed.chromEnd, bed.strand)
        if fusion_breakpoints:
            positions = _breakpoint_positions(chrtobp, bed.chrom, name, fusion_breakpoints)
            info.transcript_to_bp_ss_index[name] = _breakpoint_ss_indexes(bed, positions)
    if unique_bound:
        _read_unique_bounds(info, unique_bound)

    return info


def covers_single_exon(covered, tlen):
    "a read is counted for a single-exon transcript if it covers more than half of it"
    return covered > (tlen / 2)


def covers_terminal_exon(exon_covered, end_dist, unique_bound_dist, trust_ends):
    """Does a read's end reach far enough into a terminal exon to be counted for the
    transcript: exon_covered of that exon's bases are covered, the read's end is
    end_dist from the transcript's end, and it reaches unique_bound_dist past the
    transcript's unique sequence boundary, None where there is none.

    Stated here for both the transcript alignment (check_firstlastexon) and the
    genome alignment of a read assigned without it (flair_quantify)."""
    if trust_ends:
        # the read end must be near the transcript end, and in its terminal exon: a
        # last exon shorter than TRUST_ENDS_WINDOW let a read stopping before it pass
        return (end_dist <= TRUST_ENDS_WINDOW) and (exon_covered >= SPLICE_SITE_FLANK)
    elif unique_bound_dist is not None:
        # the read end need only reach past the unique sequence boundary, rather
        # than also being closer to the transcript's end than to the exon's edge,
        # which dropped too many reads, above all with normalized ends
        return unique_bound_dist >= SPLICE_SITE_FLANK
    else:
        return exon_covered >= SPLICE_SITE_FLANK


def _unique_bound_dist(unique_bound, read_edge, left_end):
    "the bases a read's end reaches past a unique sequence boundary, None without one"
    if not unique_bound:
        return None
    return (unique_bound - read_edge) if left_end else (read_edge - unique_bound)


def check_firstlastexon(first_blocksize, last_blocksize, read_start, read_end, tlen, trust_ends, unique_bound_left, unique_bound_right):
    """Require the read to cover enough of both the first and last exons
    of a multi-exon transcript."""
    left_coverage = covers_terminal_exon(first_blocksize - read_start, read_start,
                                         _unique_bound_dist(unique_bound_left, read_start, True), trust_ends)
    right_coverage = covers_terminal_exon(read_end - (tlen - last_blocksize), tlen - read_end,
                                          _unique_bound_dist(unique_bound_right, read_end, False), trust_ends)
    return right_coverage and left_coverage


def check_stringent(exonpos, tlen, blockstarts, blocksizes, trust_ends, tname, transcript_to_unique_bounds):
    """Stringent-mode coverage test: single-exon transcripts need 50%
    coverage; multi-exon transcripts need their terminal exons covered."""
    # FIXME - could add back the 80% of the transcript rule - maybe as an option? needs further testing
    read_start, read_end = blockstarts[0], blockstarts[-1] + blocksizes[-1]
    first_blocksize, last_blocksize = exonpos[0], exonpos[-1]
    # covers enough bases into the first and last exons
    if len(exonpos) == 1:  # single exon transcript
        return covers_single_exon(read_end - read_start, tlen)
    else:
        if tname in transcript_to_unique_bounds:
            unique_bound_left = transcript_to_unique_bounds[tname]['left']  # can also be None
            unique_bound_right = transcript_to_unique_bounds[tname]['right']
        else:
            unique_bound_left, unique_bound_right = None, None
        return check_firstlastexon(first_blocksize, last_blocksize, read_start, read_end, tlen, trust_ends, unique_bound_left, unique_bound_right)


class TranscriptCoverage:
    """What one alignment of a read did at each position of the transcript: matched,
    in covered, and the query bases inserted after that position, in inserted.  The
    two are kept apart because a position can be both deleted and followed by an
    insertion, which one vector could not state: a deleted position counted as
    matched understates the divergence of the window it is in."""

    def __init__(self, startpos):
        # the transcript before the alignment's start is unmatched
        self.covered = [0] * startpos
        self.inserted = [0] * startpos
        self.aligned = False

    def add_matches(self, matchvals):
        "a CIGAR match block, 1 per matching transcript position and 0 per mismatch"
        self.covered.extend(matchvals)
        self.inserted.extend([0] * len(matchvals))
        self.aligned = True

    def add_unaligned(self, blen):
        "a deletion or a reference skip: transcript positions the read does not cover"
        self.covered.extend([0] * blen)
        self.inserted.extend([0] * blen)

    def add_insertion(self, blen):
        """query bases inserted after the last transcript position the alignment
        reached.  Bases inserted before its first match are clipping: no position of
        the transcript is between them and its start."""
        if self.aligned:
            self.inserted[-1] += blen

    def divergence(self, start, end):
        """inserted bases plus unmatched positions of the transcript in [start, end).
        The vectors end at the alignment's end: the transcript positions past that
        are unmatched, so a read reaching a base or two past a splice site does not
        pass it."""
        covered = self.covered[start:end]
        unmatched = sum(1 for x in covered if x == 0) + (end - start - len(covered))
        return sum(self.inserted[start:end]) + unmatched

    def splice_site_divergence(self, currpos, tlen, flank):
        """divergence within flank of the splice site at currpos.  Positions outside
        the transcript are left out: a negative start would read from the end of the
        vector, and for a first exon shorter than the flank the window came back
        empty, which scored zero mistakes and passed the junction."""
        return self.divergence(max(0, currpos - flank), min(tlen, currpos + flank))


def check_splicesites(coverage, exonpos, tstart, tend, tname):
    """The read's total divergence from the transcript near the splice sites it
    covers, summed over the sites.  None if any covered site has more than
    MAX_SPLICE_SITE_MISTAKES in its SPLICE_SITE_FLANK window, or the read covers no
    splice site.  The total, over the wider SPLICE_SITE_RANKING_FLANK window, ranks
    alignments, so a transcript whose splice sites match the read exactly is ranked
    above a near-identical one whose sites are a few bases off, wherever the aligner
    puts the indel that makes up the difference."""
    currpos = 0
    allerrors = []
    all_ss_res = ['notcov' for x in range(len(exonpos) - 1)]
    for i in range(len(exonpos) - 1):
        elen = exonpos[i]
        currpos += elen
        if tstart < currpos < tend:
            if coverage.splice_site_divergence(currpos, sum(exonpos), SPLICE_SITE_FLANK) > MAX_SPLICE_SITE_MISTAKES:
                all_ss_res[i] = 0
            else:
                all_ss_res[i] = 1
            # the same window of the transcript for every alignment of the read, what
            # one does not reach counted as unmatched, as the check above counts it.
            # Clipped to the alignment instead, [tstart, tend), an alignment stopping
            # a few bases past the junction was scored over those few bases alone and
            # so ranked above one covering the whole window and matching it
            allerrors.append(coverage.splice_site_divergence(currpos, sum(exonpos), SPLICE_SITE_RANKING_FLANK))
    # Does cover at least one SJ, does not fail to match any junctions it covers
    if 0 not in all_ss_res and 1 in all_ss_res:
        return sum(allerrors)
    return None


def _covers_splice_site(coverage, exonpos, tstart, tend, eindex):
    "does the alignment cover the splice site at eindex with few mistakes in its window"
    currpos = sum(exonpos[:eindex + 1])
    return (tstart < currpos < tend
            and coverage.splice_site_divergence(currpos, sum(exonpos), SPLICE_SITE_FLANK) <= MAX_SPLICE_SITE_MISTAKES)


def check_fusionbp(coverage, exonpos, tstart, tend, tname, transcript_to_bp_ss_index):
    """Require that the read's alignment covers each fusion breakpoint splice site of a
    fusion transcript with few mismatches in the window.  A transcript of three genes
    has two of them, and a read covering one is evidence of that pair, not of the
    transcript."""
    indexes = transcript_to_bp_ss_index.get(tname, ())
    return (len(indexes) > 0
            and all(_covers_splice_site(coverage, exonpos, tstart, tend, eindex) for eindex in indexes))


def _add_md_block(matchvals, block):
    "one MD block: a run of matching bases, or one mismatched base"
    if block.isnumeric():
        matchvals.extend([1] * int(block))
    else:
        matchvals.append(0)


def get_matchvals(md, *, stringent, check_splice, fusion_breakpoints):
    """Expand the MD tag into a per-reference-position vector of 1 (match)
    and 0 (mismatch), used later to score splice-site windows."""
    matchvals = []
    if stringent or check_splice or fusion_breakpoints:
        for block in re.findall(r'\d+|\D+', md):
            if block[0] != '^':
                _add_md_block(matchvals, block)
    return matchvals


def deletion_on_splice_motif(tseq, start, length):
    """Could a deletion of tseq[start:start + length] be an intron on a canonical splice
    motif, in the transcript's sense orientation, at any of the placements the aligner
    could equally have given it: in a repeat, the deletion slides along it, and the
    aligner's choice of where is arbitrary"""
    first = start
    while first > 0 and tseq[first - 1] == tseq[first - 1 + length]:
        first -= 1
    last = start
    while last + length < len(tseq) and tseq[last] == tseq[last + length]:
        last += 1
    return any((tseq[pos:pos + 2].upper(), tseq[pos + length - 2:pos + length].upper()) in CANONICAL_SPLICE_MOTIFS
               for pos in range(first, last + 1))


def _terminal_indel_bounds(exoninfo):
    """the transcript positions a large indel must be outside of to be tolerated: up
    to lb in the first exon and from rb in the last, TERMINAL_INDEL_SPLICE_SITE_DIST
    from their splice sites, so a deletion of or next to an internal exon can not
    count as a tolerated indel.  Both None without the exon structure"""
    if not exoninfo:
        return None, None
    return (max(exoninfo[0] - TERMINAL_INDEL_SPLICE_SITE_DIST, 0),
            min(sum(exoninfo), sum(exoninfo) - exoninfo[-1] + TERMINAL_INDEL_SPLICE_SITE_DIST))


def _deletion_detected(tendpos, blen, bounds, exoninfo, tseq):
    """is a large deletion at tendpos one the transcript does not tolerate: tolerated
    only wholly before the first bound or wholly after the second, so a deletion
    starting in the first exon but ending near its splice site, or past it, is not.
    With the transcript's sequence, one on a canonical splice motif is the read
    spliced where the transcript is not, and is not tolerated either"""
    lb, rb = bounds
    if not exoninfo:
        return True
    if not (tendpos + blen <= lb or tendpos >= rb):
        return True
    return (tseq is not None) and deletion_on_splice_motif(tseq, tendpos, blen)


def _insertion_detected(tendpos, bounds, exoninfo):
    "is a large insertion at tendpos outside the first and last exons, away from their splice sites"
    lb, rb = bounds
    return (not exoninfo) or not (tendpos <= lb or tendpos >= rb)


def process_cigar(matchvals, cigarblocks, startpos, exoninfo, tseq=None):
    """Iterate over the CIGAR operations of a transcript alignment to build a
    per-transcript-position coverage vector, collect query-side clipping,
    record alignment block positions, and flag large indels outside the
    terminal exons.  Given the transcript's sequence, tseq, a large deletion in a
    terminal exon on a canonical splice motif is flagged too: it is the read spliced
    where the transcript isn't (deletion_on_splice_motif)."""
    matchpos = 0
    # indexed by transcript position; startpos is 0-based (pysam reference_start)
    coverage = TranscriptCoverage(startpos)
    query_clipping = cigar_clipping(cigarblocks)
    tendpos = startpos
    blockstarts, blocksizes = [], []
    bounds = _terminal_indel_bounds(exoninfo)
    indel_detected = False
    for btype, blen in cigarblocks:
        if btype in (pysam.CMATCH, pysam.CEQUAL, pysam.CDIFF):
            coverage.add_matches(matchvals[matchpos:matchpos + blen])
            blockstarts.append(tendpos)
            blocksizes.append(blen)
            matchpos += blen
            tendpos += blen
        elif btype in (pysam.CDEL, pysam.CREF_SKIP):
            coverage.add_unaligned(blen)
            if (blen > LARGE_INDEL_TOLERANCE) and _deletion_detected(tendpos, blen, bounds, exoninfo, tseq):
                indel_detected = True
            tendpos += blen
        elif btype == pysam.CINS:
            coverage.add_insertion(blen)
            if (blen > LARGE_INDEL_TOLERANCE) and _insertion_detected(tendpos, bounds, exoninfo):
                indel_detected = True
    return indel_detected, coverage, query_clipping, blockstarts, blocksizes, tendpos


def check_transcript_in_annot(exondict, tname):
    """Look up exon structure for a transcript name, raising a descriptive
    error if the annotation and FASTA name sets differ."""
    try:
        exoninfo = exondict[tname]
    except KeyError as ex:
        raise FlairInputDataError(
            f"transcript {tname} of the annotation fasta is not in the isoforms file; the two must name "
            "the same transcripts: make the fasta from the annotation gtf with gtf_to_bed and "
            "bedtools getfasta") from ex
    except Exception as ex:
        # not an input error: reaching here means something other than a missing
        # transcript failed, so the stack is worth keeping
        raise FlairError(f"check_splice failed for transcript {tname}; this is an internal error, "
                         "please report it with the input that produced it") from ex
    return exoninfo


def check_stringent_and_splice(exoninfo, tname, coverage, tlen, blockstarts, blocksizes, tstart, tend,
                               transcript_to_bp_ss_index, transcript_to_unique_bounds,
                               *, stringent, check_splice, fusion_breakpoints, trust_ends):
    """Combined filter: an alignment must pass the stringent coverage, splice-site,
    and fusion-breakpoint checks that are enabled.  Returns the alignment's
    splice-site divergence (see check_splicesites), 0 when splice sites aren't
    checked, or None if it fails a check."""
    passes_stringent, splice_divergence, passes_fusion = True, 0, True
    if stringent or check_splice or fusion_breakpoints:
        # single exon genes always get checked
        passes_stringent = check_stringent(exoninfo, tlen, blockstarts, blocksizes,
                                           trust_ends, tname,
                                           transcript_to_unique_bounds) if stringent or len(exoninfo) == 1 else True
        # only run if spliced transcript
        if check_splice and len(exoninfo) > 1:
            splice_divergence = check_splicesites(coverage, exoninfo, tstart, tend, tname)
        passes_fusion = check_fusionbp(coverage, exoninfo, tstart, tend, tname, transcript_to_bp_ss_index) if fusion_breakpoints else True
    if passes_stringent and (splice_divergence is not None) and passes_fusion:
        return splice_divergence
    return None


def _mirror_intron_index(index, num_introns):
    """Intron index counted from the other end of the transcript.  A read covering no
    intron on one side has None there, and None it stays."""
    return None if index is None else (num_introns - 1) - index


def identify_corrected_ends(exoninfo, startpos, endpos, gtstrand, tname, output_endpos, tlen, query_clipping):
    """Locate the intron-relative position of a read's start/end on its best
    transcript so callers can translate transcript coords back to genome."""
    left_intron_index, left_dist, right_intron_index, right_dist = None, None, None, None
    left_end_dist, right_end_dist = None, None
    left_clipping, right_clipping = None, None
    if query_clipping:
        # clipping has already been flipped for strand before being passed into here
        left_clipping, right_clipping = query_clipping
    # Can only correct read ends if assigned to spliced transcript
    if len(exoninfo) > 1:
        currpos = 0
        for i in range(len(exoninfo) - 1):
            elen = exoninfo[i]
            currpos += elen
            if left_intron_index is None and startpos < currpos:
                left_intron_index = i
                left_dist = currpos - startpos
            if currpos < endpos:
                right_intron_index = i
                right_dist = endpos - currpos
        if left_intron_index == 0:
            left_end_dist = startpos
        if right_intron_index == len(exoninfo) - 2:
            right_end_dist = tlen - endpos
        if gtstrand == '-':
            num_introns = len(exoninfo) - 1
            left_intron_index, right_intron_index = (_mirror_intron_index(right_intron_index, num_introns),
                                                     _mirror_intron_index(left_intron_index, num_introns))
            left_dist, right_dist = right_dist, left_dist
            left_end_dist, right_end_dist = right_end_dist, left_end_dist
    else:
        left_end_dist = startpos
        right_end_dist = tlen - endpos
        if gtstrand == '-':
            left_end_dist, right_end_dist = right_end_dist, left_end_dist
    return (ReadEnd(left_intron_index, left_dist, left_end_dist, left_clipping),
            ReadEnd(right_intron_index, right_dist, right_end_dist, right_clipping))

class ReadEnd(NamedTuple):
    """where one end of a read is on a transcript, from identify_corrected_ends: the
    junction it is nearest, how far from it, how far from the transcript's own end,
    and the bases clipped there beyond the genome alignment's clipping.  The junction
    index and the distance to the transcript end are None where the end is not in a
    terminal exon."""
    junction_index: int
    junction_dist: int
    transcript_end_dist: int
    clipping: int


class TranscriptFit(NamedTuple):
    """how well one alignment of a read fits one transcript, which is what
    get_best_transcript ranks and return_best_transcript_stringent selects from."""
    splice_divergence: int
    align_score: int
    matched: int
    covered_juncs: int
    clipping: int
    tlen: int
    tname: str
    left_end: ReadEnd
    right_end: ReadEnd

    def ranking(self, *, by_juncs_first):
        """the fields in the order they rank an alignment, negated where more is
        better, the name last so that ties don't follow the order of the SAM.  With
        the splice sites checked, the junctions covered rank first and the divergence
        at them second: that total is over the junctions covered, so it compares
        alignments covering as many.  Without the check, an alignment to a transcript
        with an extra short exon the read lacks would be selected on junctions
        covered alone."""
        if by_juncs_first:
            return (-self.covered_juncs, self.splice_divergence, -self.align_score,
                    -self.matched, self.clipping, self.tlen, self.tname)
        return (-self.align_score, -self.matched, -self.covered_juncs,
                self.clipping, self.tlen, self.tname)

    def assignment(self):
        "the transcript the read is counted for, with where its ends are on it"
        return (self.tname, self.left_end, self.right_end)

    def within_clipping_buffer(self, soft_clipping_buffer):
        "is this alignment clipped less than the buffer at both of its ends"
        return (self.left_end.clipping < soft_clipping_buffer
                and self.right_end.clipping < soft_clipping_buffer)

    def ends_near(self, clipping_min):
        """is each end either clipped within 5 bases of the least clipped alignment's
        or at the transcript's own end, the 5 bases allowing for a suboptimal
        alignment near the ends"""
        return all(end.clipping <= least + 5 or _end_dist(end) <= 5
                   for end, least in ((self.left_end, clipping_min.left),
                                      (self.right_end, clipping_min.right)))


def _covered_splice_junctions(left_intron_index, right_intron_index):
    "number of splice junctions a read spans, 0 when it is inside a single exon"
    if (left_intron_index is None) or (right_intron_index is None):
        return 0
    return (right_intron_index + 1) - left_intron_index


def _end_dist(read_end):
    """distance from a read end to the transcript end; None, when the read end isn't
    in the transcript's terminal exon, is the farthest"""
    return inf if read_end.transcript_end_dist is None else read_end.transcript_end_dist


def _least_clipped(fits):
    """the clipping at each end of the least clipped alignment, which is the
    threshold the others are compared against.  The sum is broken by transcript name, since
    alignments tied on it can split it differently between the ends"""
    least = min(fits, key=lambda fit: (fit.left_end.clipping + fit.right_end.clipping, fit.tname))
    return EndPair(least.left_end.clipping, least.right_end.clipping)


def _end_sort_key(fit):
    "an alignment's distance to the transcript's ends, with its clipping, then its name"
    return (_end_dist(fit.left_end) + fit.left_end.clipping
            + _end_dist(fit.right_end) + fit.right_end.clipping, fit.tname)


def _best_fitting_ends(fits, outcomes):
    """of the alignments left, those whose ends are near the least clipped one's,
    with what the rest were left out for counted into outcomes"""
    clipping_min = _least_clipped(fits)
    passes_end_qual = [fit for fit in fits if fit.ends_near(clipping_min)]
    outcomes[read_usage.EXCESS_CLIPPING] += len(fits) - len(passes_end_qual)
    # of tied transcripts, such as paralogs, the same one is selected for every read,
    # whatever order minimap2 reported them in
    return sorted(passes_end_qual, key=_end_sort_key)


def _ranked_first(fits, key):
    "the alignments whose key is the least of those left, least being best"
    best = min(key(fit) for fit in fits)
    return [fit for fit in fits if key(fit) == best]


def return_best_transcript_stringent(passing_transcripts, genomicclipping, soft_clipping_buffer, outcomes,
                                     no_extra_clipping=False):
    """The transcripts the read is counted for, or None and the reason it is counted
    for none (read_usage)"""
    if no_extra_clipping and genomicclipping is not None:
        passing_transcripts = [fit for fit in passing_transcripts
                               if fit.left_end.clipping <= 0 and fit.right_end.clipping <= 0]
        if len(passing_transcripts) == 0:
            return None, read_usage.CLIPPING_BEYOND_GENOMIC
    # the read must have an alignment that is lightly clipped.  With no genomic
    # clipping to compare against, the least clipped alignment is selected below instead
    if genomicclipping is not None and not any(fit.within_clipping_buffer(soft_clipping_buffer)
                                               for fit in passing_transcripts):
        return None, read_usage.EXCESS_CLIPPING
    # the most splice junctions covered, then the least divergence from the transcript
    # at its splice sites, before ends and clipping, so a near-identical transcript
    # with splice sites a few bases off the read's cannot take precedence for a
    # closer end
    most_junctions = _ranked_first(passing_transcripts, lambda fit: -fit.covered_juncs)
    fits = _ranked_first(most_junctions, lambda fit: fit.splice_divergence)
    best = _best_fitting_ends(fits, outcomes)[0]
    if (genomicclipping is not None) and not best.within_clipping_buffer(soft_clipping_buffer):
        # the test above is of the read: the lightly clipped alignment that let it
        # through can be dropped by the checks between, leaving one clipped past the
        # buffer to be counted
        outcomes[read_usage.EXCESS_CLIPPING] += 1
        return None, read_usage.EXCESS_CLIPPING
    return [best.assignment(), ], None

def _clipping_within_buffer(stringent, genomicclipping, query_clipping, soft_clipping_buffer,
                            no_extra_clipping):
    """Is the alignment's soft clipping within the buffer?  Only without stringent is it
    checked here: a stringent assignment takes the clipping into the ends and checks it
    there, with them.  With the genomic clipping known, the clipping past it must be
    within the buffer, or be none with no_extra_clipping; without it, the buffer is
    doubled."""
    if stringent:
        return True
    if genomicclipping is None:
        return (query_clipping.left < soft_clipping_buffer * 2
                and query_clipping.right < soft_clipping_buffer * 2)
    if no_extra_clipping:
        return query_clipping.left <= 0 and query_clipping.right <= 0
    return query_clipping.left < soft_clipping_buffer and query_clipping.right < soft_clipping_buffer


def _add_passing_transcript(passing_transcripts, outcomes, tname, exoninfo, thist, tendpos, gtstrand,
                            output_endpos, query_clipping, matchvals, splice_divergence, stringent):
    "the alignment's fit to the transcript, unless stringent requires junctions it doesn't span"
    left_end_info, right_end_info = identify_corrected_ends(exoninfo, thist.startpos, tendpos, gtstrand,
                                                            tname, output_endpos, thist.tlen, query_clipping)
    # a read inside one exon of a spliced transcript covers no junction, and leaves one
    # or both indexes None
    covered_sj = _covered_splice_junctions(left_end_info.junction_index, right_end_info.junction_index)
    # stringent assignments must span all of a spliced transcript's junctions, which
    # calc_final_iso_support relies on.  The end checks should ensure it; this keeps a
    # gap in them from reaching there
    if stringent and len(exoninfo) > 1 and covered_sj != len(exoninfo) - 1:
        outcomes[read_usage.NOT_FULL_LENGTH] += 1
        return
    passing_transcripts.append(
        TranscriptFit(splice_divergence=splice_divergence, align_score=thist.alignscore,
                      matched=sum(matchvals), covered_juncs=covered_sj,
                      clipping=sum(query_clipping), tlen=thist.tlen, tname=tname,
                      left_end=left_end_info, right_end=right_end_info))


def filter_transcript_by_align_issue(passing_transcripts, outcomes, tname, indel_detected, exoninfo, thist,
                                     coverage, blockstarts, blocksizes, tendpos, info, stringent, check_splice,
                                     fusion_breakpoints, trust_ends, genomicclipping, soft_clipping_buffer,
                                     query_clipping, matchvals, gtstrand, output_endpos, no_extra_clipping=False):
    """One alignment of a read to one transcript, added to passing_transcripts where
    it qualifies.  Where it does not, what left it out is counted into outcomes, the
    read's own: a read has one row of the discards file, and what became of each of
    its alignments is the detail of that row (read_usage.alignments_label)."""
    if indel_detected:
        outcomes[read_usage.LARGE_INDEL] += 1
        return
    splice_divergence = check_stringent_and_splice(exoninfo, thist.name, coverage, thist.tlen, blockstarts, blocksizes,
                                                   thist.startpos, tendpos, info.transcript_to_bp_ss_index,
                                                   info.transcript_to_unique_bounds,
                                                   stringent=stringent, check_splice=check_splice,
                                                   fusion_breakpoints=fusion_breakpoints,
                                                   trust_ends=trust_ends)
    if splice_divergence is None:
        outcomes[read_usage.FAILED_SPLICE_CHECK] += 1
        return
    if not _clipping_within_buffer(stringent, genomicclipping, query_clipping, soft_clipping_buffer,
                                   no_extra_clipping):
        outcomes[read_usage.EXCESS_CLIPPING] += 1
        return
    _add_passing_transcript(passing_transcripts, outcomes, tname, exoninfo, thist, tendpos, gtstrand,
                            output_endpos, query_clipping, matchvals, splice_divergence, stringent)


def get_best_transcript(tinfo, info, genomicclipping,
                        *, stringent, check_splice, fusion_breakpoints, allow_UTR_indels,
                        trimmedreads, soft_clipping_buffer, output_endpos,
                        trust_ends, outcomes, no_extra_clipping=False):
    """Given all transcript alignments for a single read, apply the filtering checks
    and return the single best assignment, with None as the reason, or None and the
    reason the read is counted for no transcript (read_usage).  Of
    alignments tied on every ranking criterion, the one to the transcript whose
    name sorts first is returned, so tied reads, as of paralogs, all go to the same
    transcript."""
    # parse CIGAR + MD tag to ID transcript pos covered by alignment
    # get start + end of transcript on read, alignment block positions
    # also save soft/hard clipping at ends of read
    # filter out reads with long indels
    # generate list of 0s and 1s - transcript pos with match to query, val > 1 = insertion
    passing_transcripts = []
    for tname in tinfo:
        thist = tinfo[tname]
        # process MD tag here to query positions with mismatches
        # for MD tag, keep track of position of mismatch in all match positions
        exoninfo = check_transcript_in_annot(info.transcript_to_exons, tname)
        matchvals = get_matchvals(thist.md, stringent=stringent, check_splice=check_splice,
                                  fusion_breakpoints=fusion_breakpoints)
        terminal_exon_info = exoninfo if allow_UTR_indels else None
        indel_detected, coverage, query_clipping, blockstarts, blocksizes, tendpos = process_cigar(
            matchvals, thist.cigar, thist.startpos, terminal_exon_info, info.transcript_to_seq.get(thist.name))
        gtstrand = info.transcript_to_genomic_ends[tname].strand

        # correcting clipping values to subtract out genomic clipping
        if gtstrand == '-':
            query_clipping = EndPair(query_clipping.right, query_clipping.left)
        # FIXME: run without the genomic clipping input, as flair quantify runs it, the
        # clipping is checked less strictly; what that changes in the counts needs a
        # measurement
        if genomicclipping:
            query_clipping = EndPair(query_clipping.left - genomicclipping.left,
                                     query_clipping.right - genomicclipping.right)

        filter_transcript_by_align_issue(passing_transcripts, outcomes, tname, indel_detected, exoninfo, thist,
                                         coverage, blockstarts, blocksizes, tendpos, info, stringent, check_splice,
                                         fusion_breakpoints, trust_ends, genomicclipping, soft_clipping_buffer,
                                         query_clipping, matchvals, gtstrand, output_endpos, no_extra_clipping)

    if len(passing_transcripts) == 0:
        return None, read_usage.NO_TRANSCRIPT_PASSED
    if stringent:
        return return_best_transcript_stringent(passing_transcripts, genomicclipping, soft_clipping_buffer,
                                                outcomes, no_extra_clipping=no_extra_clipping)
    # without stringent, the top alignment is reported whether or not others tie it:
    # the junctions and the ends are what is corrected from it, not the transcript
    best = min(passing_transcripts, key=lambda fit: fit.ranking(by_juncs_first=check_splice))
    return [best.assignment(), ], None


class IsoAln(object):
    """Alignment fields needed to score one transcript alignment of one read."""
    def __init__(self, name=None, p=None, cigar=None, tlen=None, als=None, md=None):
        self.name = name
        self.startpos = p
        self.cigar = cigar
        self.tlen = tlen
        self.alignscore = als
        self.md = md


def repeated_read_id_error(read_id):
    "the error for an id that names two reads, wherever the repeat is found"
    return FlairInputDataError(
        f"read id {read_id} names more than one read of the alignments being counted. "
        "An id must name one read of a BAM: label each read with its sample or run before "
        "merging the runs, then align again")

def read_clipping(trimmedreads):
    """Each read's clipping at the ends of its genome alignment, by read id.  An id
    twice is two reads sharing a name, which would be judged by each other's clipping,
    so it is an error rather than the last line taking precedence."""
    readstoclipping = {}
    with open(trimmedreads) as fh:
        _read_clipping_rows(fh, readstoclipping)
    return readstoclipping


def _read_clipping_rows(fh, readstoclipping):
    "each row of an open clipping file, read into readstoclipping by read name"
    for line in fh:
        rname, left_clipping, right_clipping = line.rstrip().split('\t')
        if rname in readstoclipping:
            raise repeated_read_id_error(rname)
        readstoclipping[rname] = EndPair(int(left_clipping), int(right_clipping))

def _read_alignment(read, samfile):
    "one alignment of a read to a transcript, as get_best_transcript compares them"
    try:
        alignscore, mdtag = read.get_tag('AS'), read.get_tag('MD')
    except KeyError as ex:
        raise FlairInputDataError(
            f"alignment of '{read.query_name}' has no AS or MD tag; align with "
            "minimap2 --MD so that these are present") from ex
    return IsoAln(read.reference_name, read.reference_start, read.cigartuples,
                  samfile.get_reference_length(read.reference_name), alignscore, mdtag)


def _best_alignment(current, candidate):
    """Which of a read's alignments to one transcript is scored, where it has several:
    the highest scoring, and the first of equals.  minimap2 writes a supplementary
    alignment and can write a second secondary one to the same transcript, and the
    last one read was scored before, so the isoform a read was counted for depended
    on the order of the SAM."""
    if (current is None) or (candidate.alignscore > current.alignscore):
        return candidate
    return current


def _assign_read(rname, curr_transcripts, info, readstoclipping, transcript_to_reads, assign_options,
                 usage, outcomes):
    """the transcripts a finished read is counted for, added to transcript_to_reads,
    counting into usage, a ReadUsage, the reason for a read counted for none"""
    clipping = readstoclipping.get(rname)
    assignedts, reason = get_best_transcript(curr_transcripts, info, clipping, outcomes=outcomes, **assign_options)
    if not assignedts:
        usage.discard(read_usage.REALIGNMENT, reason, rname,
                      detail=read_usage.alignments_label(outcomes))
    else:
        for assignedt, gtstart, gtend in assignedts:
            transcript_to_reads.setdefault(assignedt, []).append((rname, gtstart, gtend))


def check_transcript_lengths(samfile, info, sam):
    """The sequences the reads were aligned to must be of the isoforms they are
    counted for: a different length is two coordinate systems, the terminal exon
    check measuring in the SAM reference length and the splice site checks in the
    BED block sizes."""
    for name, length in zip(samfile.references, samfile.lengths):
        exons = info.transcript_to_exons.get(name)
        if (exons is not None) and (sum(exons) != length):
            raise FlairInputDataError(
                f"{sam}: the sequence of {name} is {length} bases, against {sum(exons)} in the "
                "isoforms BED; align the reads to the sequences of the same isoforms")


def parse_sam(sam, info, readstoclipping, usage,
              *, stringent, check_splice, fusion_breakpoints, allow_UTR_indels,
              trimmedreads, soft_clipping_buffer, output_endpos,
              trust_ends, stranded=False, no_extra_clipping=False):
    """Iterate the SAM stream, group alignments per read, call get_best_transcript,
    and accumulate {transcript: [(read, gt_start, gt_end), ...]}.  With stranded,
    alignments to the reverse complement of a transcript are dropped.

    A read's alignments are taken to be together in the stream, as an aligner writes
    them, and that is checked: a name coming back after another read's alignments is
    two reads sharing an id.  The check keeps the names of this stream, which is the
    reads of one batch of loci, not of a sample.

    Why a read is counted for no transcript is counted into usage, a ReadUsage.  The
    reasons an alignment of a read is left out are not: a read has one row here, the
    reason it ended at, and the caller counts what entered this and what left it."""
    assign_options = dict(stringent=stringent, check_splice=check_splice,
                          fusion_breakpoints=fusion_breakpoints, allow_UTR_indels=allow_UTR_indels,
                          trimmedreads=trimmedreads, soft_clipping_buffer=soft_clipping_buffer,
                          output_endpos=output_endpos, trust_ends=trust_ends,
                          no_extra_clipping=no_extra_clipping)
    lastread = None
    finished = set()
    curr_transcripts = {}
    transcript_to_reads = {}
    # what became of this read's alignments, counted for its own row and cleared with
    # it, so nothing is retained beyond the read in hand
    outcomes = collections.Counter()
    samfile = pysam.AlignmentFile(sam, 'r')
    check_transcript_lengths(samfile, info, sam)

    def finish_read(rname):
        "the read in hand is complete: count it, then start the next one"
        if outcomes[read_usage.UNMAPPED] and not curr_transcripts:
            usage.discard(read_usage.REALIGNMENT, read_usage.UNMAPPED, rname)
        else:
            _assign_read(rname, curr_transcripts, info, readstoclipping, transcript_to_reads,
                         assign_options, usage, outcomes)

    for read in samfile:
        readname = read.query_name
        if lastread and readname != lastread:
            finish_read(lastread)
            curr_transcripts, outcomes = {}, collections.Counter()
            finished.add(lastread)
            if readname in finished:
                raise repeated_read_id_error(readname)
        # every record of a read, scored or not, so that a name returning after
        # another read's alignments is detected
        lastread = readname
        if not read.is_mapped:
            outcomes[read_usage.UNMAPPED] += 1
        elif stranded and read.is_reverse:
            # an alignment to the reverse complement of the transcript, counted into
            # the read's own row rather than reported per alignment
            outcomes[read_usage.ANTISENSE] += 1
        else:
            aln = _read_alignment(read, samfile)
            curr_transcripts[read.reference_name] = _best_alignment(curr_transcripts.get(read.reference_name), aln)
    if lastread:
        finish_read(lastread)

    return transcript_to_reads


def _write_transcript_counts(transcript_to_reads, countout, mapout, endout):
    for tname, counted in transcript_to_reads.items():
        countout.writeRow((tname, len(counted)))
        if mapout is not None:
            mapout.writeReads(tname, [read_name for read_name, _, _ in counted])
        if endout is not None:
            _write_read_ends(endout, tname, counted)


def _write_read_ends(endout, tname, counted):
    "where each read counted for the transcript starts and ends on it"
    for read_name, left, right in counted:
        endout.writeRow((read_name, tname,
                         left.junction_index, left.junction_dist, left.transcript_end_dist,
                         right.junction_index, right.junction_dist, right.transcript_end_dist))


def write_output(args, transcript_to_reads):
    """The counts file is the primary output; all three handles are closed here rather
    than left to interpreter shutdown, where an exception in the loop left a partial
    file with no error."""
    with ExitStack() as stack:
        countout = stack.enter_context(TranscriptCountsWriter(args.output))
        mapout = stack.enter_context(ReadMapWriter(args.generate_map)) if args.generate_map else None
        endout = stack.enter_context(ReadEndsWriter(args.output_endpos)) if args.output_endpos else None
        _write_transcript_counts(transcript_to_reads, countout, mapout, endout)


def build_count_sam_transcripts_cmd(*, output, sam='-', threads=4,
                                    isoforms, stringent=False, check_splice=False,
                                    trust_ends=False, generate_map=None,
                                    soft_clipping_buffer=50,
                                    unique_bound=None,
                                    fusion_breakpoints=None,
                                    allow_UTR_indels=False, trimmedreads=None,
                                    output_endpos=None, stranded=False, no_extra_clipping=False,
                                    transcript_fasta=None, read_usage_tsv=None, read_discards_tsv=None):
    """Build count_sam_transcripts.py argv.  The interpreter is this one, not a
    python3 from PATH: a child started by name fails with ModuleNotFoundError when
    the ambient python3 is not the one flair is installed in, which an unactivated
    environment or a scheduler that resets PATH gives (BrooksLabUCSC/flair#677)."""
    # FIXME: default values should be centralized
    cmd = [sys.executable, _COUNT_SAM_TRANSCRIPTS_SCRIPT, child_log_level_opt(),
           '--sam', str(sam), '-o', str(output)]
    if threads != 4:
        cmd += ['-t', str(threads)]
    cmd += ['-i', str(isoforms)]
    # each option in the order the command takes it, given only where it is set: a
    # switch alone, an option with a value, or nothing where the value is None
    for option, value in (('--stringent', stringent or None),
                          ('--check_splice', check_splice or None),
                          ('--trust_ends', trust_ends or None),
                          ('--generate_map', generate_map or None),
                          ('--soft_clipping_buffer',
                           None if soft_clipping_buffer == 50 else soft_clipping_buffer),
                          ('--unique_bound', unique_bound or None),
                          ('--fusion_breakpoints', fusion_breakpoints or None),
                          ('--allow_UTR_indels', allow_UTR_indels or None),
                          ('--transcript_fasta', transcript_fasta or None),
                          ('--trimmedreads', trimmedreads or None),
                          ('--output_endpos', output_endpos or None),
                          ('--read_usage', read_usage_tsv or None),
                          ('--read_discards', read_discards_tsv or None),
                          ('--stranded', stranded or None),
                          ('--no_extra_clipping', no_extra_clipping or None)):
        if value is True:
            cmd.append(option)
        elif value is not None:
            cmd += [option, str(value)]
    return cmd


def run_count_sam_transcripts(*, output, mm2_cmd=None, sam='-', threads=4,
                              isoforms, stringent=False, check_splice=False,
                              trust_ends=False, generate_map=None,
                              soft_clipping_buffer=50,
                              unique_bound=None,
                              fusion_breakpoints=None,
                              allow_UTR_indels=False, trimmedreads=None,
                              output_endpos=None, stranded=False, no_extra_clipping=False,
                              transcript_fasta=None, read_usage_tsv=None, read_discards_tsv=None):
    """Run count_sam_transcripts.py; if mm2_cmd given, pipe its stdout in as SAM."""
    cmd = build_count_sam_transcripts_cmd(
        output=output, sam=sam, threads=threads,
        isoforms=isoforms, stringent=stringent, check_splice=check_splice,
        trust_ends=trust_ends, generate_map=generate_map,
        soft_clipping_buffer=soft_clipping_buffer,
        unique_bound=unique_bound,
        fusion_breakpoints=fusion_breakpoints,
        allow_UTR_indels=allow_UTR_indels, trimmedreads=trimmedreads,
        output_endpos=output_endpos, stranded=stranded, no_extra_clipping=no_extra_clipping,
        transcript_fasta=transcript_fasta, read_usage_tsv=read_usage_tsv,
        read_discards_tsv=read_discards_tsv)
    pipeline = [mm2_cmd, cmd] if mm2_cmd else [cmd]
    run_program(pipeline)


def _run(args, usage):
    """The counting, inside the error handler, so an input error is reported as one line
    rather than as a traceback inside the diagnostics of the pipeline that runs this"""
    check_args(args)
    info = read_isoforms_bed(isoforms=args.isoforms, fusion_breakpoints=args.fusion_breakpoints,
                             unique_bound=args.unique_bound, transcript_fasta=args.transcript_fasta)
    readstoclipping = read_clipping(args.trimmedreads) if args.trimmedreads else {}
    transcript_to_reads = parse_sam(args.sam, info, readstoclipping, usage,
                                    stringent=args.stringent, check_splice=args.check_splice,
                                    fusion_breakpoints=args.fusion_breakpoints,
                                    allow_UTR_indels=args.allow_UTR_indels,
                                    trimmedreads=args.trimmedreads,
                                    soft_clipping_buffer=args.soft_clipping_buffer,
                                    output_endpos=args.output_endpos,
                                    trust_ends=args.trust_ends, stranded=args.stranded,
                                    no_extra_clipping=args.no_extra_clipping)
    write_output(args, transcript_to_reads)
    if args.read_usage:
        usage.write(args.read_usage)


def main():
    args = parse_args()
    configure_logging()
    with cli.ErrorHandler(), ExitStack() as stack:
        # written as each read is finished, so a run buffers no row
        discards = stack.enter_context(ReadDiscardsWriter(args.read_discards)) if args.read_discards else None
        _run(args, ReadUsage(discards=discards))


if __name__ == '__main__':
    main()
