#!/usr/bin/env python3
import argparse
import logging
from flair import PosRange
from flair.cli_help import FlairHelpFormatter
from flair.marked_isoforms_bed import bed_column_count, marked_isoforms_writer
from flair.interval_index import IntervalIndex
from flair.intron_retention import exon_retains_intron, is_retainable_intron
from flair.io_utils import bed_row_sort_key
from flair.pycbio.sys import cli, loggingOps
from flair.retained_introns_tsv import retained_introns_writer
from flair.pycbio.hgdata.bed import BedReader
from flair.run_checks import check_input_files
from flair.run_logging import configure_logging

def build_parser():
    desc = "Mark isoforms that retain an intron of another isoform of the same locus"
    parser = argparse.ArgumentParser(prog='mark_intron_retention', formatter_class=FlairHelpFormatter, description=desc)
    parser.add_argument('isoform_bed', help='isoforms in bed format')
    parser.add_argument('marked_bed', help='output bed, with intron retention marked in an extra column')
    parser.add_argument('intron_txt', help='output text file of the retained introns')
    loggingOps.addCmdOptions(parser, defaultLevel=logging.INFO)
    return parser


def _introns(isoform):
    "the introns of an isoform long enough to count, as (start, end) pairs"
    starts, sizes = isoform['starts'], isoform['sizes']
    ends = [start + size for start, size in zip(starts, sizes)]
    return [(ends[i], starts[i + 1]) for i in range(len(starts) - 1)
            if is_retainable_intron(ends[i], starts[i + 1])]


def _retains_intron(isoform, intron_start, intron_end):
    "does an exon of the isoform span the intron"
    return any(exon_retains_intron(start, start + size, intron_start, intron_end)
               for start, size in zip(isoform['starts'], isoform['sizes']))


def _mark_retained_introns(chrom, retaining, other, introncoords):
    "mark retaining if one of its exons spans an intron of other"
    for intron_start, intron_end in _introns(other):
        if _retains_intron(retaining, intron_start, intron_end):
            retaining['ir'] = True
            introncoords.add((chrom, intron_start, intron_end, retaining['strand']))


def _chrom_isoform_index(chrom_isoforms):
    """The isoforms of one chromosome indexed by their span.  A scan of every pair
    was quadratic in the isoforms of a chromosome, where only the overlapping ones
    can retain each other's introns."""
    index = IntervalIndex()
    for iso in chrom_isoforms:
        index.add(iso['range'].start, iso['range'].end, iso)
    index.build()
    return index


def _mark_chrom_intron_retention(chrom, chrom_isoforms, introncoords):
    "the isoforms of one chromosome against those overlapping them on the same strand"
    index = _chrom_isoform_index(chrom_isoforms)
    for iso0 in chrom_isoforms:
        for iso1 in index.overlap(iso0['range'].start, iso0['range'].end):
            if (iso0 is not iso1) and (iso0['strand'] == iso1['strand']):
                _mark_retained_introns(chrom, iso0, iso1, introncoords)


def _read_isoform(bed):
    "one isoform's blocks, strand and span, with its BED row to write back"
    return {'entry': bed.toRow(),
            'sizes': [len(blk) for blk in bed.blocks],
            'strand': bed.strand,
            'starts': [blk.start for blk in bed.blocks],
            'range': PosRange(bed.chromStart, bed.chromEnd),
            'ir': False}   # detection of intron retention event


def _read_isoforms(isoform_bed):
    """The BED's isoforms by chromosome, every row of it.  Kept in a list and
    compared by identity rather than keyed on the name: a BED may name two rows
    alike, and keying on the name kept only the last of them, which was then the
    only one compared and the only one written, leaving the output shorter than
    the input with nothing reported."""
    isoforms = {}
    for bed in BedReader(isoform_bed, fixScores=True):
        isoforms.setdefault(bed.chrom, []).append(_read_isoform(bed))
    return isoforms


def mark_intron_retention(isoform_bed, marked_bed, intron_txt):
    isoforms = _read_isoforms(isoform_bed)
    introncoords = set()
    for chrom, chrom_isoforms in isoforms.items():
        _mark_chrom_intron_retention(chrom, chrom_isoforms, introncoords)

    marked = sorted([(iso['entry'], iso['ir']) for chrom_isoforms in isoforms.values()
                     for iso in chrom_isoforms],
                    key=lambda entry_ir: bed_row_sort_key(entry_ir[0]))
    with marked_isoforms_writer(marked_bed, bed_column_count([e for e, _ in marked], isoform_bed)) as writer:
        for entry, retains_intron in marked:
            writer.writeIsoform(entry, retains_intron)

    # sorted, since introncoords is a set and an unordered file cannot be diffed
    with retained_introns_writer(intron_txt) as writer:
        for intron in sorted(introncoords):
            writer.writeRow(intron)


def _run(args):
    "the marking, inside the error handler so a failure is reported as one line"
    check_input_files({'isoform BED': args.isoform_bed})
    mark_intron_retention(args.isoform_bed, args.marked_bed, args.intron_txt)

def main():
    args = cli.parseArgsWithLogging(build_parser())
    configure_logging()
    with cli.ErrorHandler():
        _run(args)


if __name__ == "__main__":
    main()
