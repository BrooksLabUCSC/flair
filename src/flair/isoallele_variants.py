"""The variants flair isoalleles puts in isoform sequences, and each read's allele and
haplotype at them.

Variants are keys (chrom, pos, ref, alt), pos 1-based as in a VCF.  A VCF record
passes with FILTER PASS or '.'.

Germline variants are the calls of the sample, or of the normal of a pair, phased
by the VCF that haplotagged the reads (WhatsHap, DeepVariant, HiPhase and the like),
which can contain them all or, when only some were phased, as only the hets, just
those:
  homozygous     in every sequence
  phased het     on the haplotype its phased genotype gives, H1 for the first allele
  unphased het   placed per isoform from its reads, or left out (place_unphased)

Somatic variants, of a pair only, are one of:
  tumor_vcf      the tumor's passing calls the phased VCF does not call, with at least
                 min_normal_depth normal reads informing the site; the rest are
                 excluded, as the normal can't show they aren't germline
  somatic_vcf    every passing call of a somatic caller's VCF, as it calls them
  --variant      only the variants given, whatever the VCFs contain
"""
import logging
import re
from collections import namedtuple
import pysam
from flair import FlairInputDataError
from flair.isoform_data import AMBIGUOUS_BASES

Variant = namedtuple('Variant', ('chrom', 'pos', 'ref', 'alt'))
OpenVcf = namedtuple('OpenVcf', ('path', 'reader'))

GermlineVariant = namedtuple('GermlineVariant', ('key', 'kind', 'haplotype', 'phase_set'))
HOMOZYGOUS, PHASED_HET, UNPHASED_HET = 'homozygous', 'phased het', 'unphased het'

# a read's haplotype without an HP tag
UNTAGGED = 'untagged'

# an indel read within this many bases of a called indel, of the same kind and
# length, has it: long reads don't always place an indel where the caller did
INDEL_WINDOW = 5

# the bases a REF or ALT may be built from: ACGT and the IUPAC ambiguity codes, which
# are what translate_codon accepts
_SEQUENCE_RE = re.compile(f'[ACGT{"".join(sorted(AMBIGUOUS_BASES))}]+', re.IGNORECASE)


def is_sequence_allele(allele):
    """Whether a VCF REF or ALT is a sequence of bases, which is what can be put in a
    transcript.  The alternatives are the spanning deletion '*', written at a record a
    deletion called elsewhere covers, a symbolic allele such as <DEL> or <NON_REF>,
    and a breakend such as ']chr1:100]A'."""
    return (allele is not None) and (_SEQUENCE_RE.fullmatch(allele) is not None)


# whether this process has reported an allele that is not a sequence.  A VCF has one
# per record a deletion called elsewhere spans, so a line each would be thousands
_reported_non_sequence = False


def _report_non_sequence(rec, allele):
    "report the first allele of this process that is not a sequence of bases"
    global _reported_non_sequence
    if not _reported_non_sequence:
        _reported_non_sequence = True
        logging.warning(f"{rec.chrom}:{rec.pos} {rec.ref}>{allele}: the allele is not a sequence of "
                        "bases, so it is left out of the variant sequences.  A spanning deletion ('*'), "
                        "a symbolic allele (<DEL>) and a breakend are all left out, each reported once")


def _sequence_alts(rec):
    """The (index, alt) of a record's alts that are sequences of bases, which is what
    can be put in a transcript.  A record whose REF is not one has no usable alt."""
    alts = rec.alts or ()
    if not is_sequence_allele(rec.ref):
        _report_non_sequence(rec, rec.ref)
        return []
    usable = []
    for i, alt in enumerate(alts):
        if is_sequence_allele(alt):
            usable.append((i, alt))
        else:
            _report_non_sequence(rec, alt)
    return usable


def passes(rec):
    "whether a VCF record's FILTER is PASS or '.'"
    filters = list(rec.filter.keys())
    return not filters or filters == ['PASS']


def _genotype(rec):
    gt = rec.samples[0].get('GT') if len(rec.samples) else None
    return tuple(gt) if gt else ()


def called_alts(rec):
    """the alts of a passing record its first sample's genotype contains; every alt for a
    VCF of no samples or genotypes"""
    if not passes(rec):
        return []
    gt = _genotype(rec)
    usable = _sequence_alts(rec)
    if not gt or None in gt:
        return [alt for _, alt in usable] if not gt else []
    return [alt for i, alt in usable if i + 1 in gt]


def open_vcf(path):
    "a VCF to fetch regions of: bgzipped with a tabix or csi index"
    try:
        return pysam.VariantFile(path)
    except (OSError, ValueError) as ex:
        raise FlairInputDataError(f'can\'t read VCF {path}: {ex}') from ex


def fetch(vcf, path, chrom, start, end):
    "the records of a region, none for a chromosome the VCF doesn't have"
    if chrom not in vcf.header.contigs:
        return []
    try:
        return list(vcf.fetch(chrom, start, end))
    except ValueError as ex:
        raise FlairInputDataError(f'{path} must be bgzipped and indexed (tabix -p vcf) to be read by region: '
                                  f'{ex}') from ex


def _record_phases(rec, gt, sample, phases):
    "the het alts of one record that its phased genotype calls, with their haplotype"
    for i, alt in _sequence_alts(rec):
        if i + 1 in gt and len(set(gt)) > 1:
            phases[(rec.pos, rec.ref, alt)] = (f'H{gt.index(i + 1) + 1}', sample.get('PS'))


def _phases(records):
    "(pos, ref, alt) -> (haplotype, phase set) of the phased genotypes of records"
    phases = {}
    for rec in records:
        gt, sample = _genotype(rec), rec.samples[0] if len(rec.samples) else None
        if not (sample is None or not sample.phased or not gt or None in gt):
            _record_phases(rec, gt, sample, phases)
    return phases


def _record_variants(rec, gt, phases):
    "the GermlineVariants of one record's alts that its genotype calls"
    out = []
    for i, alt in _sequence_alts(rec):
        if i + 1 in gt:
            key = Variant(rec.chrom, rec.pos, rec.ref, alt)
            phase = phases.get((rec.pos, rec.ref, alt))
            if len(set(gt)) == 1:
                out.append(GermlineVariant(key, HOMOZYGOUS, None, None))
            elif phase:
                out.append(GermlineVariant(key, PHASED_HET, *phase))
            else:
                out.append(GermlineVariant(key, UNPHASED_HET, None, None))
    return out


def germline_variants(records, phased_records=None):
    """The germline variants of the calls of a region, records, as GermlineVariant,
    phased by phased_records, the phased VCF's records of the region, or by their own
    genotypes when the calls are the phased VCF's.  A het genotype of two alts,
    phased, puts one on each haplotype."""
    records = list(records)
    phases = _phases(records if phased_records is None else phased_records)
    out = []
    for rec in records:
        gt = _genotype(rec)
        if passes(rec) and gt and None not in gt:
            out.extend(_record_variants(rec, gt, phases))
    return out


def called_variants(records):
    "the variants passing records call"
    return {Variant(rec.chrom, rec.pos, rec.ref, alt) for rec in records for alt in called_alts(rec)}


_VARIANT_RE = re.compile(r'(\S+):(\d+)\s*(?::?([ACGTNacgtn]+)>([ACGTNacgtn]+))?')


def parse_variant(text):
    """A --variant: 'chr7:140753336' -> ('chr7', 140753336, None, None), and
    'chr7:140753336A>T' or 'chr7:140753336:A>T' -> ('chr7', 140753336, 'A', 'T')"""
    m = _VARIANT_RE.fullmatch(text.strip())
    if not m:
        raise FlairInputDataError(f'--variant {text}: expected CHROM:POS or CHROM:POS:REF>ALT')
    chrom, pos, ref, alt = m.groups()
    return chrom, int(pos), ref and ref.upper(), alt and alt.upper()


def check_variant_in_genome(genome, key, text):
    """Verify that a --variant names a sequence of the genome, a position in it and
    the bases that are there.  CHROM:POS:REF>ALT was taken as given, so a variant of
    another assembly, or with its REF and ALT the wrong way round, matched no isoform
    and was reported nowhere."""
    if key.chrom not in genome.references:
        raise FlairInputDataError(f'--variant {text}: the genome has no sequence {key.chrom}; give the name the '
                                  'genome FASTA uses, which the isoform BED uses too')
    length = genome.get_reference_length(key.chrom)
    if not 1 <= key.pos <= length - len(key.ref) + 1:
        raise FlairInputDataError(f'--variant {text}: {key.chrom} is {length} bases, so it has no {len(key.ref)} '
                                  f'bases at {key.pos}; positions are 1-based, as a VCF writes them')
    at_pos = genome.fetch(key.chrom, key.pos - 1, key.pos - 1 + len(key.ref)).upper()
    if at_pos != key.ref.upper():
        raise FlairInputDataError(f'--variant {text}: the genome has {at_pos} at {key.chrom}:{key.pos}, not '
                                  f'{key.ref}; give the variant as CHROM:POS:REF>ALT with the genome\'s bases '
                                  'as REF, and check that the VCF and the genome are the same assembly')


def variant_keys(texts, vcf_paths, genome):
    """The --variant variants as Variant keys, each checked against the genome.
    CHROM:POS:REF>ALT is taken as given; CHROM:POS takes every alt that a record of one
    of the VCFs has at that position, and is an error if none has."""
    keys = []
    vcfs = [OpenVcf(path, open_vcf(path)) for path in vcf_paths if path]
    for text in texts:
        chrom, pos, ref, alt = parse_variant(text)
        if ref:
            key = Variant(chrom, pos, ref, alt)
            check_variant_in_genome(genome, key, text)
            keys.append(key)
        else:
            found = {Variant(rec.chrom, rec.pos, rec.ref, a) for path, vcf in vcfs
                     for rec in fetch(vcf, path, chrom, pos - 1, pos) if rec.pos == pos for a in rec.alts or ()}
            if not found:
                raise FlairInputDataError(f'--variant {text}: no VCF has a record at {chrom}:{pos}; give it as '
                                          'CHROM:POS:REF>ALT')
            keys.extend(sorted(found))
    for vcf in vcfs:
        vcf.reader.close()
    return sorted(set(keys))


def haplotype(read):
    "'H1', 'H2' and so on from the read's HP tag, or UNTAGGED if the phasing couldn't place it"
    return f'H{read.get_tag("HP")}' if read.has_tag('HP') else UNTAGGED


def phase_set(read):
    """the read's PS tag, the phase block its HP tag numbers the haplotypes of, or None
    where it has none.  HP 1 of one block and HP 1 of another are different
    haplotypes."""
    return read.get_tag('PS') if read.has_tag('PS') else None


class ReadAlleles:
    """A read's allele at variants: 'alt', 'ref' or None, when the read doesn't inform
    the variant (it doesn't reach it, has an intron or deletion over it, or a third
    base there).  For an SNV it's the read's base; for an indel, whether the read has
    an insertion or deletion of the same length within INDEL_WINDOW of it, counted
    only for a read aligned at least INDEL_WINDOW bases past the site both sides.
    The read's aligned bases are looked up once, however many variants."""

    def __init__(self, read):
        self.read = read
        self._ref_to_query = None

    def _bases(self):
        if self._ref_to_query is None:
            self._ref_to_query = {rpos: qpos for qpos, rpos in self.read.get_aligned_pairs(matches_only=True)}
        return self._ref_to_query

    def _read_bases(self, pos, length):
        "the read's bases aligned to the length reference bases from pos, None if it misses one"
        bases, qpos = self._bases(), []
        for i in range(length):
            q = bases.get(pos - 1 + i)
            if q is None:
                return None
            qpos.append(q)
        return ''.join(self.read.query_sequence[q] for q in qpos)

    def _substitution(self, pos, ref, alt):
        """A read's allele at a substitution of one or more bases: alt where its bases
        are the alt over the whole span, ref where they are the ref, None where it does
        not reach every base or has a third sequence.  An MNV, a substitution of
        more than one base, used to take the indel branch with a length of 0, which no
        CIGAR operation matches, and every read was called ref."""
        seq = self._read_bases(pos, len(ref))
        if seq is None:
            return None
        return 'alt' if seq == alt else 'ref' if seq == ref else None

    def allele(self, key):
        read = self.read
        _, pos, ref, alt = key
        if len(ref) == len(alt):
            return self._substitution(pos, ref, alt)
        kind, length = (1, len(alt) - len(ref)) if len(alt) > len(ref) else (2, len(ref) - len(alt))
        if read.reference_start > pos - 1 - INDEL_WINDOW or read.reference_end < pos + len(ref) + INDEL_WINDOW:
            return None
        rpos, covered = read.reference_start, False
        for op, oplen in read.cigartuples:
            if op in (0, 7, 8) and rpos <= pos < rpos + oplen:
                covered = True
            if op == kind and oplen == length and abs(rpos - pos) <= INDEL_WINDOW:
                return 'alt'
            if op in (0, 2, 3, 7, 8):
                rpos += oplen
        return 'ref' if covered else None
