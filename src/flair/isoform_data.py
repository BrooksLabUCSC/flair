"""Read/exon structures and junction utilities, shared across FLAIR modules."""

import functools
import hashlib
from collections import namedtuple
from flair import PosRange, FlairInputDataError
from flair.pycbio.hgdata.bed import Bed
from flair.flair_bed import FlairBed, get_strand_rgb
from flair.output_compress import compressed_path
from statistics import median
import pysam
from flair.io_utils import run_program
from flair.pycbio.sys import fileOps
import os.path as osp
import tempfile

# the IUPAC nucleotide codes to their complements, with U and the gap characters:
# https://www.bioinformatics.org/sms/iupac.html
COMPBASE = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'U': 'A',
            'R': 'Y', 'Y': 'R', 'S': 'S', 'W': 'W', 'K': 'M', 'M': 'K',
            'B': 'V', 'D': 'H', 'H': 'D', 'V': 'B', 'N': 'N',
            '.': '.', '-': '-'}

# CIGAR operations that align a base to the reference, and those that advance
# the reference position without an intron.
ALIGNED_CIGAR_OPS = (pysam.CIGAR_OPS.CMATCH, pysam.CIGAR_OPS.CEQUAL, pysam.CIGAR_OPS.CDIFF)
REF_CONSUMING_CIGAR_OPS = ALIGNED_CIGAR_OPS + (pysam.CIGAR_OPS.CDEL,)
# both kinds of clipping are counted: a secondary or supplementary alignment can be
# hard clipped where the primary one is soft clipped
CLIPPING_CIGAR_OPS = (pysam.CIGAR_OPS.CSOFT_CLIP, pysam.CIGAR_OPS.CHARD_CLIP)


def _end_clipping(cigar_ops):
    "the bases clipped at one end, over the clipping operations that start cigar_ops"
    clipped = 0
    for op, length in cigar_ops:
        if op not in CLIPPING_CIGAR_OPS:
            break
        clipped += length
    return clipped


class EndPair(namedtuple("EndPair", ("left", "right"))):
    """a value for each end of a read or an alignment, left and right in genome
    order: its clipping, its poly(A) tails or its internal priming"""
    pass


def cigar_clipping(cigar):
    """The bases clipped from the two ends of an alignment, as (left, right).  An end
    can contain a hard clip outside a soft clip, H S M S H, so the outermost operation
    alone undercounts it."""
    return EndPair(_end_clipping(cigar), _end_clipping(reversed(cigar)))


POLYA_MIN_FRAC = 0.6
POLYA_SEARCH_WINDOW = 5
POLYA_MIN_LEN = 10
# internal priming (internally_primed_end): as SQANTI3 calls it, at least
# INTPRIM_MIN_FRAC A in the INTPRIM_SEARCH_WINDOW bases of genome after a read's 3' end
# (check_intprim), or at least INTPRIM_ALIGNED_MIN_FRAC A in the last
# INTPRIM_SEARCH_WINDOW bases the read aligns to.  0.8 of the aligned bases is A at
# 0.4% of the WTC11 spliced isoforms' 3' ends in polyA peaks, half its single-exon ones'
INTPRIM_MIN_FRAC = 0.6
INTPRIM_ALIGNED_MIN_FRAC = 0.8
INTPRIM_SEARCH_WINDOW = 20

####
# basic types
####
class Junc(PosRange):
    """Splice junction interval (start, end), a type alias for PosRange."""
    pass


class Exon(namedtuple("Exon", ("start", "end", "name"))):
    def __new__(cls, start, end, name=None):
        assert start <= end
        if name is None:
            name = ''
        return super(Exon, cls).__new__(cls, start, end, name)

    def __len__(self):
        return self.end - self.start


def exons_to_juncs(exons):
    """Convert exon ranges to junctions"""
    return [Junc(exons[i].end, exons[i + 1].start)
            for i in range(len(exons) - 1)]


def merge_intervals(intervals):
    """Overlapping or adjoining (start, end) merged into disjoint ones in position
    order, so that the bases a set of ranges covers can be summed without counting
    a base twice."""
    merged = []
    for start, end in sorted(intervals):
        if merged and (start <= merged[-1].end):
            merged[-1] = PosRange(merged[-1].start, max(merged[-1].end, end))
        else:
            merged.append(PosRange(start, end))
    return tuple(merged)


def covered_bases(exons, intervals):
    """The bases of exons, which must be disjoint and in position order, that the
    disjoint intervals of merge_intervals cover."""
    return sum(max(0, min(end, exon.end) - max(start, exon.start))
               for exon in exons for start, end in intervals)


def get_bed_exons_from_juncs(juncs, start, end):
    if len(juncs) == 0:
        exon_starts = [0]
        exon_sizes = [end - start]
    else:
        exon_starts = [0] + [j.end - start for j in juncs]
        exon_sizes = ([juncs[0].start - start] + [juncs[i + 1].start - juncs[i].end
                                                  for i in range(len(juncs) - 1)] +
                      [end - juncs[-1].end])
    return exon_starts, exon_sizes


def get_bed_exons_from_exons(exons, start):
    "BED12 blockStarts and blockSizes; blockStarts are offsets from chromStart"
    exon_starts = [e.start - start for e in exons]
    exon_sizes = [e.end - e.start for e in exons]
    return exon_starts, exon_sizes


# the standard genetic code; '_' is a stop.  Two copies of this table were in the
# tree, in the former flair_isoalleles and predictProductivity, and they were identical
CODON_TABLE = {
    'ATA': 'I', 'ATC': 'I', 'ATT': 'I', 'ATG': 'M',
    'ACA': 'T', 'ACC': 'T', 'ACG': 'T', 'ACT': 'T',
    'AAC': 'N', 'AAT': 'N', 'AAA': 'K', 'AAG': 'K',
    'AGC': 'S', 'AGT': 'S', 'AGA': 'R', 'AGG': 'R',
    'CTA': 'L', 'CTC': 'L', 'CTG': 'L', 'CTT': 'L',
    'CCA': 'P', 'CCC': 'P', 'CCG': 'P', 'CCT': 'P',
    'CAC': 'H', 'CAT': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'CGA': 'R', 'CGC': 'R', 'CGG': 'R', 'CGT': 'R',
    'GTA': 'V', 'GTC': 'V', 'GTG': 'V', 'GTT': 'V',
    'GCA': 'A', 'GCC': 'A', 'GCG': 'A', 'GCT': 'A',
    'GAC': 'D', 'GAT': 'D', 'GAA': 'E', 'GAG': 'E',
    'GGA': 'G', 'GGC': 'G', 'GGG': 'G', 'GGT': 'G',
    'TCA': 'S', 'TCC': 'S', 'TCG': 'S', 'TCT': 'S',
    'TTC': 'F', 'TTT': 'F', 'TTA': 'L', 'TTG': 'L',
    'TAC': 'Y', 'TAT': 'Y', 'TAA': '_', 'TAG': '_',
    'TGC': 'C', 'TGT': 'C', 'TGA': '_', 'TGG': 'W',
}

# N and the IUPAC ambiguity codes.  A codon containing one of these is real data, not a
# defect, so it translates to X rather than ending the run
AMBIGUOUS_BASES = frozenset('NRYKMSWBVDH')


def translate_codon(codon):
    """One codon to its amino acid, '_' for a stop and 'X' when the codon contains an N
    or an IUPAC ambiguity code."""
    codon = codon.upper()
    aa = CODON_TABLE.get(codon)
    if aa is not None:
        return aa
    elif (len(codon) == 3) and all((b in AMBIGUOUS_BASES) or (b in 'ACGT') for b in codon):
        return 'X'
    else:
        raise FlairInputDataError(f"not a nucleotide codon: '{codon}'; sequences must be "
                                  "ACGT plus the IUPAC ambiguity codes")


def translate(seq):
    """A coding sequence to its protein, stop included as '_'.  The sequence must be a
    whole number of codons; a frame error is a defect, not an empty protein."""
    if (len(seq) % 3) != 0:
        raise FlairInputDataError(f"coding sequence of {len(seq)} bases is not a whole "
                                  "number of codons, so it cannot be translated")
    return ''.join(translate_codon(seq[i:i + 3]) for i in range(0, len(seq), 3))


def complement_base(base):
    try:
        return COMPBASE[base]
    except KeyError as ex:
        raise FlairInputDataError(f"not a nucleotide: '{base}'; sequences must be the IUPAC "
                                  f"codes ACGTURYSWKMBDHVN or a gap (. or -)") from ex


def get_reverse_complement(seq):
    "the reverse complement, upper case, of a sequence of IUPAC nucleotide codes"
    return ''.join([complement_base(base) for base in reversed(seq.upper())])


def get_sequence_for_exons(genome, chrom, strand, exons):
    """Transcript sequence, upper case on both strands.  The FASTA is soft-masked, so
    leaving the case alone made a sequence's case depend on its strand, and every
    comparison of these sequences is case sensitive."""
    trans_seq = ''.join([genome.fetch(chrom, e.start, e.end)
                         for e in exons]).upper()
    if strand == '-':
        trans_seq = get_reverse_complement(trans_seq)
    return trans_seq


def _write_chrom_sizes(fh, genome):
    "the genome's sequence names and lengths, as bedToBigBed takes them"
    for chrom in genome.references:
        fh.write(chrom + '\t' + str(genome.get_reference_length(chrom)) + '\n')


def _build_big_bed(genome, output_prefix, chrom_sizes):
    "the bigBed, through a temporary file, from the sizes written to chrom_sizes"
    with open(chrom_sizes, 'w') as fh:
        _write_chrom_sizes(fh, genome)
    # no -sort: the BED is written in position order already, so sorting it again
    # only costs a pass over it
    with fileOps.AtomicFileCreate(f'{output_prefix}.bb') as tmp_bb:
        run_program([('bedToBigBed', f'-as={osp.dirname(__file__)}/flair_bed.as', '-type=bed12+',
                      compressed_path(f'{output_prefix}.bed'), chrom_sizes, tmp_bb, '-tab')])


def make_big_bed(genome, output_prefix):
    """OUTPUT_PREFIX.bb from OUTPUT_PREFIX.bed, written through a temporary file, so
    an interrupted run leaves no partial bigBed and no chromosome sizes beside it"""
    with tempfile.TemporaryDirectory(prefix='flair.chrom.sizes.') as sizes_dir:
        _build_big_bed(genome, output_prefix, osp.join(sizes_dir, 'chrom.sizes'))

def add_blocks_from_readrec(bed, readrec):
    exon_starts, exon_sizes = get_bed_exons_from_juncs(readrec.juncs, readrec.start, readrec.end)
    for i in range(len(exon_starts)):
        blk_start = readrec.start + exon_starts[i]
        bed.addBlock(blk_start, blk_start + exon_sizes[i])

def convert_to_bed12(readrec):
    """Create and return a Bed object."""
    bed = Bed(readrec.chrom, readrec.start, readrec.end, readrec.name,
              score=readrec.score, strand=readrec.strand,
              thickStart=readrec.start, thickEnd=readrec.end,
              itemRgb=get_strand_rgb(readrec.strand, len(readrec.juncs)))
    add_blocks_from_readrec(bed, readrec)
    return bed

def convert_to_flair_bed(readrec, thickStart=None, thickEnd=None,
                         read_support=None, frac_support=None, productivity=None, samples=None, aaseq_id=None):
    if read_support is not None:
        readrec.score = read_support
    transcript_class = 'basic' if len(readrec.gene.gene_desc) <= 1 else 'readthrough'
    bed = FlairBed(readrec.chrom, readrec.start, readrec.end, readrec.name, score=readrec.score, strand=readrec.strand,
                   thickStart=thickStart, thickEnd=thickEnd,
                   gene_id=readrec.gene_id, ref_transcript_id=readrec.ref_transcript_id, ref_gene_mappings=readrec.gene.gene_desc,
                   read_support=read_support, frac_support=frac_support, productivity=productivity,
                   transcript_class=transcript_class, samples=samples, aaseq_id=aaseq_id)
    add_blocks_from_readrec(bed, readrec)
    return bed

def get_exons(readrec):
    """Return exons as list of Exon objects, computed from start, end, and juncs."""
    if not readrec.juncs:
        return [Exon(readrec.start, readrec.end)]
    exons = [Exon(readrec.start, readrec.juncs[0].start)]
    for i in range(len(readrec.juncs) - 1):
        exons.append(Exon(readrec.juncs[i].end, readrec.juncs[i + 1].start))
    exons.append(Exon(readrec.juncs[-1].end, readrec.end))
    return exons


def check_intprim(end_seq):
    """The number of A in end_seq, the INTPRIM_SEARCH_WINDOW bases of genome after a
    read end in the read's orientation, if they are at least INTPRIM_MIN_FRAC of it,
    which oligo-dT priming on those genomic A gives, otherwise 0.  The rule is
    adapted from SQANTI3's internal priming check (its perc_A_downstream_TTS, and the
    intra-priming filter at 60% A in the 20 bases after the TTS): Pardo-Palacios et
    al., SQANTI3: curation of long-read transcriptomes for accurate identification of
    known and novel isoforms, Nature Methods 2024, https://github.com/ConesaLab/SQANTI3"""
    if len(end_seq) < INTPRIM_SEARCH_WINDOW:
        return 0
    num_a = end_seq[:INTPRIM_SEARCH_WINDOW].count('A')
    return num_a if num_a >= INTPRIM_MIN_FRAC * INTPRIM_SEARCH_WINDOW else 0

def internally_primed_end(after_seq, aligned_seq, tail):
    """Is a read end internally primed, oligo-dT having primed on genomic A rather
    than on the transcript's poly(A) tail.  The sequences are in the read's
    orientation from that end: after_seq the genome after it, aligned_seq the last
    INTPRIM_SEARCH_WINDOW bases it aligns to; tail is the poly(A) tail clipped there.
    It is primed if the genome after it is A-rich (check_intprim) with no tail
    clipped, as a real tail is sequenced past genomic A and clipped, or if its last
    aligned bases are nearly all A (INTPRIM_ALIGNED_MIN_FRAC): the read aligned
    through a genomic A run and ends with it, and A clipped after it are the rest of
    the primer, not a tail."""
    if aligned_seq.count('A') >= INTPRIM_ALIGNED_MIN_FRAC * INTPRIM_SEARCH_WINDOW:
        return True
    return tail == 0 and check_intprim(after_seq) > 0

def _check_polyA(end_seq):
    """Check for a poly-base run using a rolling window."""
    if len(end_seq) < POLYA_SEARCH_WINDOW:
        return 0
    i = POLYA_SEARCH_WINDOW
    while i < len(end_seq) and end_seq[i - POLYA_SEARCH_WINDOW:i].count('A') / POLYA_SEARCH_WINDOW >= POLYA_MIN_FRAC:
        i += 1
    j = end_seq[:i].rfind('A') + 1
    if j < POLYA_MIN_LEN:
        return 0
    return j

class ReadRec:
    """Read alignment with location, junction, and metadata fields.

    Stores chrom, start, end, name, score, strand, and juncs directly.
    Exons are computed on demand from start, end, and juncs.
    A Bed record can be produced on demand via to_bed().

    Junction tuples are interned via a class-level cache so identical junction
    chains share a single tuple object; set_juncs, not an assignment, keeps that
    true after construction.
    """

    # keep on one copy of junction chain
    _juncs_cache = {}

    @classmethod
    def _intern_juncs(cls, juncs):
        return cls._juncs_cache.setdefault(juncs, juncs)

    @classmethod
    def clear_juncs_cache(cls):
        """Drop the interned junction chains.  Nothing else releases them, and a tuple
        cannot be weakly referenced, so the caller has to report when a set of chains is
        finished with; chains are only shared within a region anyway."""
        cls._juncs_cache.clear()

    def __init__(self, chrom, strand, juncs, start, end, name, *, score=None, polyA=None, intprim=None,
                 clipping=EndPair(0, 0)):
        self.chrom = chrom
        self.strand = strand
        self.juncs = self._intern_juncs(juncs)
        self.start = start
        self.end = end
        self.name = name
        self.score = score
        self.polyA = polyA  # an EndPair of the poly(A) tail lengths
        self.intprim = intprim  # (left, right): is each end internally primed (internally_primed_end)
        self.clipping = clipping  # bases soft or hard clipped from the alignment's (left, right)
        # set by junction correction: whether the junctions came from an annotation
        # match, whether correction changed them from the alignment's introns, and
        # its first or last one by more than the correction window, and, when none
        # changed, whether the alignment matches the genome around them
        # (annotation_precheck.splice_sites_cleanly_aligned); None when not checked
        self.junctions_from_annotation = False
        self.junctions_moved = False
        self.terminal_junctions_moved = False
        self.clean_splice_sites = None

    @property
    def exons(self):
        return get_exons(self)

    def set_juncs(self, juncs):
        """Set the junction chain, interned.  Every assignment after construction goes
        through this: a corrected chain is shared by as many reads as an aligned one,
        and assigning the tuple directly gave each read its own copy."""
        self.juncs = self._intern_juncs(tuple(juncs))

    def reset_from_exons(self, exons):
        """Update ReadRec from a list of Exon objects."""
        self.start = exons[0].start
        self.end = exons[-1].end
        self.set_juncs(exons_to_juncs(sorted(exons)))

    def correct_from_annotation(self, start, end, strand, juncs):
        """Update ReadRec with corrected coordinates from annotation match."""
        self.start = start
        self.end = end
        self.strand = strand
        self.set_juncs(juncs)

    def _get_both_intprim(read, genome, poly_tails):
        """whether each end, (left, right), is internally primed (internally_primed_end),
        the left end as the 3' end of a - strand read and the right of a + strand one"""
        chrom, start, end, window = read.reference_name, read.reference_start, read.reference_end, INTPRIM_SEARCH_WINDOW
        left_intprim, right_intprim = False, False
        if start >= window:
            left_intprim = internally_primed_end(get_reverse_complement(genome.fetch(chrom, start - window, start)),
                                                 get_reverse_complement(genome.fetch(chrom, start, min(end, start + window))),
                                                 poly_tails.left)
        if end + window <= genome.get_reference_length(chrom):
            right_intprim = internally_primed_end(genome.fetch(chrom, end, end + window).upper(),
                                                  genome.fetch(chrom, max(start, end - window), end).upper(),
                                                  poly_tails.right)
        return left_intprim, right_intprim

    def _detect_poly_tails(read):
        """Detect polyA tails in soft-clipped ends.

        Returns (left_polyA, right_polyA) where:
        - left_polyA > 0: poly-tail at left end (- strand indicator)
        - right_polyA > 0: poly-tail at right end (+ strand indicator)

        Both only polyA needs to be check, as BAM has the read reverse
        complement for for reverse alignmnets.
        """
        left_polyA, right_polyA = 0, 0
        read_seq = read.query_sequence
        if read.cigartuples[0][0] == pysam.CIGAR_OPS.CSOFT_CLIP:
            left_rev_comp = get_reverse_complement(read_seq[:read.cigartuples[0][1]])
            left_polyA = _check_polyA(left_rev_comp)
        if read.cigartuples[-1][0] == pysam.CIGAR_OPS.CSOFT_CLIP:
            right_seq = read_seq[-1 * read.cigartuples[-1][1]:]
            right_polyA = _check_polyA(right_seq)
        return EndPair(left_polyA, right_polyA)

    @staticmethod
    def _add_cigar_intron(intron_blocks, has_match, ref_pos, length):
        """Record an intron running from ref_pos to ref_pos + length.  With no
        aligned base since the previous intron, it extends that intron instead,
        since insertions and deletions between two N operations leave no exon
        between them.  An N before any aligned base is not an intron."""
        if has_match:
            intron_blocks.append(Junc(ref_pos, ref_pos + length))
        elif len(intron_blocks) > 0:
            intron_blocks[-1] = Junc(intron_blocks[-1].start, ref_pos + length)

    @classmethod
    def from_read(cls, read, *, genome=None):
        """Create a ReadRec from a pysam aligned read."""
        # FIXME switch to pycbio.hgdata.cigar
        align_start = read.reference_start
        ref_pos = align_start
        intron_blocks = []
        has_match = False
        for op, length in read.cigartuples:
            if op == pysam.CIGAR_OPS.CREF_SKIP:  # intron
                cls._add_cigar_intron(intron_blocks, has_match, ref_pos, length)
                has_match = False
                ref_pos += length
            elif op in REF_CONSUMING_CIGAR_OPS:
                ref_pos += length
                has_match = has_match or (op in ALIGNED_CIGAR_OPS)
        junc_direction = "-" if read.is_reverse else "+"
        juncs = tuple(intron_blocks)
        poly_tails = cls._detect_poly_tails(read)
        left_intprim, right_intprim = False, False
        if genome is not None:
            left_intprim, right_intprim = cls._get_both_intprim(read, genome, poly_tails)

        return cls(read.reference_name, junc_direction, juncs, align_start, ref_pos, read.query_name,
                   polyA=poly_tails, intprim=EndPair(left_intprim, right_intprim),
                   clipping=cigar_clipping(read.cigartuples))


class Gene:
    """A gene containing discovered isoforms."""

    def __init__(self, gene_id, gene_desc, chrom, strand):
        self.gene_id = gene_id
        if type(gene_desc) is str or type(gene_desc) is int:
            gene_desc = (str(gene_desc), )
        self.gene_desc = gene_desc
        self.chrom = chrom
        self.strand = strand
        self.isoforms = []

    def add_isoform(self, isoform):
        """Add an isoform to this gene and set the back-reference."""
        self.isoforms.append(isoform)
        isoform.gene = self
        isoform.gene_id = self.gene_id


@functools.lru_cache(maxsize=None)
def chrom_hash(chrom):
    """A chromosome name as a number for isoform name hashes.  Python's hash of a
    string changes from run to run, while hashes of numbers don't, so names stay the
    same between runs and between the processes of a parallel run."""
    return int(hashlib.md5(str(chrom).encode('utf-8')).hexdigest()[:15], 16)


class Isoform:
    # keep on one copy of junction chain
    _juncs_cache = {}

    @classmethod
    def _intern_juncs(cls, juncs):
        return cls._juncs_cache.setdefault(juncs, juncs)

    @classmethod
    def clear_juncs_cache(cls):
        """Drop the interned junction chains.  Nothing else releases them, and a tuple
        cannot be weakly referenced, so the caller has to report when a set of chains is
        finished with; chains are only shared within a region anyway."""
        cls._juncs_cache.clear()

    def __init__(self, chrom, strand, juncs, start=None, end=None, reads=None, gene=None, gene_id=None, ref_transcript_id=None):
        self.chrom = chrom
        self.strand = strand
        self.juncs = self._intern_juncs(juncs)
        self.start = start
        self.end = end
        self._name = None
        self._score = None
        self.reads = reads if reads is not None else []
        self.gene = gene
        self.gene_id = gene_id
        self.ref_transcript_id = ref_transcript_id
        # (start, end) before end normalization padding, set only when normalized
        self.unpadded_ends = None
        # (start, end) best supported by the reads, which the subset check uses,
        # set only when the isoform's ends are its furthest read ends
        self.best_ends = None
        # is its 3' best supported end a cluster of read ends, set with best_ends
        self.three_prime_clustered = None
        # for a single-exon isoform, the overlap cluster of reads whose end variant it is
        self.end_variant_cluster = None
        # is it a spliced isoform the subset filter removed, reported after all as
        # every isoform it is a subset of failed support (promote_backup_subsets)
        self.backup_subset = False
        # is it a single-exon cluster's variant at its longest supported read ends,
        # beside its clustered ones, which needs only single_exon_support reads in
        # a gene without spliced reads
        self.longest_supported = False
        self.end5confidence = None
        self.end3confidence = None

    @property
    def name(self):
        """An assigned name, otherwise a hash of the chromosome and of the junctions
        before the ends are known and the exons once they are, and for a single-exon
        isoform its strand, as both strands' reads give single-exon isoforms.  Without
        the chromosome, isoforms of the same coordinates on different chromosomes had
        one name, and so one isoform id, as single-exon spike-ins starting at 1"""
        if self._name is not None:
            return self._name
        chrom = (chrom_hash(self.chrom),)
        if self.start is None:
            return str(abs(hash(tuple(self.juncs) + chrom)))
        elif self.juncs == ():
            return str(abs(hash(tuple(self.exons) + (1 if self.strand == '+' else -1,) + chrom)))
        else:
            return str(abs(hash(tuple(self.exons) + chrom)))

    @name.setter
    def name(self, new_name):
        self._name = new_name

    @property
    def exons(self):
        if self.start is None:
            self.start = int(median(self.starts))
            self.end = int(median(self.ends))
        return get_exons(self)

    @property
    def starts(self):
        return [x.start for x in self.reads]

    @property
    def ends(self):
        return [x.end for x in self.reads]

    @property
    def num_reads(self):
        return len(self.reads)

    @property
    def score(self):
        if self._score is None:
            return len(self.reads)
        else:
            return min(self._score, 1000)

    @score.setter
    def score(self, new_score):
        self._score = new_score

    @property
    def genomic_length(self):
        if self.start is None or self.end is None:
            return None
        return self.end - self.start

    def set_juncs(self, juncs):
        "Set the junction chain, interned, as ReadRec.set_juncs does"
        self.juncs = self._intern_juncs(tuple(juncs))

    def reset_from_exons(self, exons):
        """Update Isoform from a list of Exon objects."""
        self.start = exons[0].start
        self.end = exons[-1].end
        self.set_juncs(exons_to_juncs(sorted(exons)))

    def get_sequence(self, genome):
        if self.start is None or self.end is None:
            return None
        return get_sequence_for_exons(genome, self.chrom, self.strand, self.exons)

    @classmethod
    def from_readrec(cls, readrec):
        return cls(readrec.chrom, readrec.strand, readrec.juncs)

    @classmethod
    def regroup(cls, iso, newstart=None, newend=None, newreads=None, newstrand=None):
        """Create a new Isoform by regrouping reads from an existing one."""
        if newstrand is None:
            newstrand = iso.strand
        return cls(iso.chrom, newstrand, iso.juncs, newstart, newend, newreads, iso.gene, iso.gene_id, iso.ref_transcript_id)
