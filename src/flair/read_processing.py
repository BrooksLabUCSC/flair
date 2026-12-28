"""Shared read-processing logic for FLAIR modules."""

import os
from collections import namedtuple
from flair import read_usage
from flair.read_discards_tsv import alignment_kind
from flair.io_utils import run_program
from flair.isoform_data import Isoform, cigar_clipping
from flair.pycbio.sys import fileOps


# the windows of a region to fetch its reads from: ranges, sorted SeqRanges that don't
# overlap, and starts_only, whether only the reads starting in them or all overlapping them
ReadWindows = namedtuple('ReadWindows', ('ranges', 'starts_only'))


def fetch_reads(bam_file, chrom, start, end, windows=None):
    """The alignments of bam_file overlapping chrom:start-end, or given windows,
    ReadWindows, only those of its ranges, each once, fetched over the ranges alone so
    the reads of the rest of the region are never read"""
    if windows is None:
        yield from bam_file.fetch(chrom, start, end)
        return
    for i, window in enumerate(windows.ranges):
        if windows.starts_only:
            # a partition's window: the reads starting in it, which no other window has
            min_start = window.start
        elif i > 0:
            # report regions' windows: the reads not fetched with the previous window.  The
            # windows are sorted and apart, so a read reaching this one that starts before
            # the previous one's end overlaps it, and was fetched with it, or with an earlier
            # window it also reaches
            min_start = windows.ranges[i - 1].end
        else:
            min_start = None
        for read in bam_file.fetch(window.name, window.start, window.end):
            if min_start is None or read.reference_start >= min_start:
                yield read


def should_process_read(read, region, min_quality, keep_sup, usage, allow_outside_range=False):
    """Whether an alignment is one the region's reads are corrected from, counting the
    reason into usage, a ReadUsage, where it is not.  A read is counted for the first
    reason that applies, the tests after it never reached."""
    if read.mapping_quality < min_quality:
        _not_taken_in(usage, read, read_usage.LOW_QUALITY, f'MAPQ {read.mapping_quality} below {min_quality}')
        return False
    if read.is_secondary:
        _not_taken_in(usage, read, read_usage.SECONDARY_ALIGNMENT)
        return False
    if read.is_supplementary and not keep_sup:
        _not_taken_in(usage, read, read_usage.SUPPLEMENTARY_ALIGNMENT)
        return False
    if read.reference_name != region.name:
        _not_taken_in(usage, read, read_usage.WRONG_REFERENCE, f'aligned to {read.reference_name}')
        return False
    if not (region.start <= read.reference_start and read.reference_end <= region.end) and not allow_outside_range:
        _not_taken_in(usage, read, read_usage.OUTSIDE_REGION,
                      f'aligned at {read.reference_name}:{read.reference_start}-{read.reference_end}')
        return False
    return True


def _not_taken_in(usage, read, reason, detail=''):
    """an alignment the region's reads are not corrected from, counted and named.  The
    row states which alignment of the read it is: its read may be used through another"""
    usage.discard(read_usage.INTAKE, reason, read.query_name, detail,
                  unit=read_usage.ALIGNMENT, aln=alignment_kind(read))


def _bedtools_getfasta(genome, input_bed, out_fa):
    "the BED's sequence written to out_fa, through a raw file bedtools writes first"
    raw_fa = out_fa + '.raw'
    bed_cmd = ('bedtools', 'getfasta', '-nameOnly', '-s', '-split',
               '-fi', genome,
               '-bed', input_bed,
               '-fo', raw_fa)
    run_program([bed_cmd])
    _strip_strand_suffix(raw_fa, out_fa)
    os.remove(raw_fa)


def get_sequence_from_bed(genome, input_bed, output_fa):
    """Sequence for each BED record, with the (strand) suffix bedtools appends to the
    name removed.  The file is written under a temporary name and renamed when it is
    complete, so a run that stops partway leaves no file a later run would read as a
    finished one."""
    with fileOps.AtomicFileCreate(output_fa) as tmp_fa:
        _bedtools_getfasta(genome, input_bed, tmp_fa)


def _strip_strand_suffix(in_fa, out_fa):
    "copy a FASTA, dropping the (strand) suffix bedtools appends to each record name"
    with open(in_fa) as in_fh, open(out_fa, 'w') as out_fh:
        for line in in_fh:
            out_fh.write(line.split('(')[0] + '\n' if line[0] == '>' else line)


def add_corrected_read_to_groups(corrected_read, sj_to_ends):
    """Add a corrected read to the junction-to-ends mapping.
    Key is (chrom, juncs) where juncs is () for single-exon reads.
    Single-exon strand is resolved later in group_se_by_overlap."""
    junc_key = (corrected_read.chrom, tuple(sorted(corrected_read.juncs)))
    if junc_key not in sj_to_ends:
        sj_to_ends[junc_key] = Isoform.from_readrec(corrected_read)
    sj_to_ends[junc_key].reads.append(corrected_read)


def generate_genomic_alignment_read_to_clipping_file(temp_prefix, bam_file, chrom, start, end, windows=None):
    """write each primary alignment's clipping at its two ends, given windows, ReadWindows,
    only of the reads in them (fetch_reads)"""
    c = 0
    with open(temp_prefix + '.reads.genomicclipping.tsv', 'w') as clipping_fh:
        for read in fetch_reads(bam_file, chrom, start, end, windows):
            # a record placed in the BAM but not aligned has no cigar, so it has no
            # clipping to report
            if (not read.is_secondary) and (not read.is_supplementary) and (read.cigartuples is not None):
                c += 1
                left_clipping, right_clipping = cigar_clipping(read.cigartuples)
                clipping_fh.write(read.query_name + '\t' + str(left_clipping) + '\t' + str(right_clipping) + '\n')
    return c, temp_prefix + '.reads.genomicclipping.tsv'
