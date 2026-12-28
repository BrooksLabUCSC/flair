#!/usr/bin/env python3
import argparse
import logging
from typing import NamedTuple
from flair import FlairInputDataError, PosRange
from flair.cli_help import FlairHelpFormatter
from flair.gtf_io import gtf_record_parser, GtfAttrsSet
from flair.pycbio.sys import cli, loggingOps
from flair.pycbio.hgdata.bed import Bed, BedBlock
from flair.io_utils import open_sorted_bed
from flair.run_checks import check_input_files, report_result_count
from flair.run_logging import configure_logging

# with --include_gene, the column after the twelve standard ones contains the gene
GENE_ID_EXTRA_COL = 0


def build_parser():
    desc = ('converts a gtf to a bed; gtf exons need to be grouped by transcript and sorted '
            'by coordinate within a transcript')
    parser = argparse.ArgumentParser(prog='gtf_to_bed', formatter_class=FlairHelpFormatter, description=desc)
    parser.add_argument('gtf', type=str, help='annotated gtf')
    parser.add_argument('bed', type=str, help='output bed, gzipped if its name ends in .gz')
    parser.add_argument('--include_gene', action='store_true',
                        help='add a column naming the gene of each isoform')
    loggingOps.addCmdOptions(parser, defaultLevel=logging.INFO)
    return parser

def _run(args):
    "the conversion, inside the error handler so a failure is reported as one line"
    check_input_files({'annotation GTF': args.gtf})
    report_result_count('transcript', gtf_to_bed(args.bed, args.gtf, args.include_gene),
                        remedy='check that the GTF has transcript and exon lines, with GTF '
                        'attributes, gene_id "GENE"; transcript_id "TRANSCRIPT";')

def main():
    args = cli.parseArgsWithLogging(build_parser())
    configure_logging()
    with cli.ErrorHandler():
        _run(args)

def write_bed_row(include_gene, name_sep, iso_to_cds, prev_transcript, blockstarts, blocksizes, prev_gene, prev_chrom, prev_strand, fh):
    "one transcript's BED row, its blocks given in position order"
    blockcount = len(blockstarts)
    # the last block to start is not the last to end where a transcript has an exon
    # inside another, which _check_exons rejects; taking its end as the transcript's
    # wrote a BED whose blocks run past chromEnd
    tstart = blockstarts[0]
    tend = max(start + size for start, size in zip(blockstarts, blocksizes))
    if prev_transcript in iso_to_cds:
        cds_start, cds_end = iso_to_cds[prev_transcript]
    else:
        # the BED convention for a transcript with no CDS, rather than a thick range
        # over the whole transcript, which browsers draw as a full-length CDS
        cds_start, cds_end = tstart, tstart
    blocks = [BedBlock(blockstarts[i], blockstarts[i] + blocksizes[i]) for i in range(blockcount)]
    # the gene goes in a column of its own rather than into the name, which could only
    # be split again with a heuristic that is wrong for a gene id containing '_'.  One
    # extra column rather than a full FLAIR BED: bedtools rejects the empty fields of
    # the columns a FLAIR BED would add.  A caller that needs the gene in the name
    # instead, because it splits it back out itself, passes the separator to join with
    if include_gene and (name_sep is not None):
        name, extra_cols = prev_transcript + name_sep + prev_gene, ()
    else:
        name, extra_cols = prev_transcript, ((prev_gene,) if include_gene else ())
    Bed(prev_chrom, tstart, tend, name=name, score=1000, strand=prev_strand,
        thickStart=cds_start, thickEnd=cds_end, itemRgb='0', blocks=blocks,
        extraCols=extra_cols).write(fh)


class TranscriptInfo(NamedTuple):
    "where a transcript of the GTF is and the gene it belongs to"
    chrom: str
    strand: str
    gene_id: str


def _check_one_transcript(gtf, transcript_id, was, rec):
    """the exons of a transcript id must be of one transcript: the id repeated across
    genes, or across chromosomes, was written as one BED row with the exons of both,
    the second transcript's exons placed on the first's chromosome"""
    now = TranscriptInfo(rec.chrom, rec.strand, rec.gene_id)
    if was != now:
        raise FlairInputDataError(
            f"{gtf}: transcript_id {transcript_id} is used twice, on "
            f"{was.chrom} {was.strand} in gene {was.gene_id} and on "
            f"{now.chrom} {now.strand} in gene {now.gene_id}; "
            "a transcript id must name one transcript of the GTF")


class IsoInfo(NamedTuple):
    "a GTF's transcripts, by transcript id: where each is, its exons and its CDS"
    iso_to_info: dict
    iso_to_exons: dict
    iso_to_cds: dict


def get_iso_info(gtf):
    iso_to_cds = {}
    iso_to_exons = {}
    iso_to_info = {}
    for rec in gtf_record_parser(gtf, include_features={'exon', 'CDS'}, attrs=GtfAttrsSet.BASIC):
        if rec.feature == 'CDS':
            # both ends: GTF need not be coordinate sorted and the parser does not
            # sort CDS records, so taking the start from the first record seen put
            # thickStart inside the CDS whenever the lines were out of order
            if rec.transcript_id not in iso_to_cds:
                iso_to_cds[rec.transcript_id] = PosRange(rec.start, rec.end)
            else:
                cds = iso_to_cds[rec.transcript_id]
                iso_to_cds[rec.transcript_id] = PosRange(min(cds.start, rec.start),
                                                         max(cds.end, rec.end))
        elif rec.feature == 'exon':
            if rec.transcript_id not in iso_to_exons:
                iso_to_exons[rec.transcript_id] = []
                iso_to_info[rec.transcript_id] = TranscriptInfo(rec.chrom, rec.strand, rec.gene_id)
            else:
                _check_one_transcript(gtf, rec.transcript_id, iso_to_info[rec.transcript_id], rec)
            iso_to_exons[rec.transcript_id].append(PosRange(rec.start, rec.end))
    return IsoInfo(iso_to_info, iso_to_exons, iso_to_cds)

def iso_info_from_gtf_data(gtf_data):
    "get_iso_info's maps, from an already parsed GTF (GtfData)"
    iso_to_cds, iso_to_exons, iso_to_info = {}, {}, {}
    for transcript in gtf_data.transcripts:
        if len(transcript.exons) > 0:
            iso_to_info[transcript.transcript_id] = TranscriptInfo(transcript.chrom, transcript.strand,
                                                                   transcript.gene_id)
            iso_to_exons[transcript.transcript_id] = [PosRange(exon.start, exon.end)
                                                      for exon in transcript.exons]
            if len(transcript.cds_recs) > 0:
                iso_to_cds[transcript.transcript_id] = PosRange(min(cds.start for cds in transcript.cds_recs),
                                                                max(cds.end for cds in transcript.cds_recs))
    return IsoInfo(iso_to_info, iso_to_exons, iso_to_cds)


def check_exons(exons, transcript_id, chrom):
    """the exons of a transcript, in position order, must not overlap: an exon inside
    another gives a junction whose start is past its end, which every later step takes
    as a splice site"""
    for (start, end), (next_start, next_end) in zip(exons, exons[1:]):
        if next_start < end:
            raise FlairInputDataError(
                f"transcript {transcript_id} on {chrom} has exons {start + 1}-{end} and "
                f"{next_start + 1}-{next_end}, which overlap; the exons of a transcript are "
                "the parts of it that are spliced together, so they are separate")
    return exons


def _write_bed_rows(outfile, iso_info, include_gene, name_sep):
    "one row per transcript, its blocks in position order"
    iso_to_info, iso_to_exons, iso_to_cds = iso_info
    for transcript in iso_to_exons:
        chrom, strand, gene = iso_to_info[transcript]
        exons = check_exons(sorted(iso_to_exons[transcript]), transcript, chrom)
        blockstarts = [exon.start for exon in exons]
        blocksizes = [len(exon) for exon in exons]
        write_bed_row(include_gene, name_sep, iso_to_cds, transcript, blockstarts, blocksizes,
                      gene, chrom, strand, outfile)


def write_bed(outputfile, iso_info, include_gene, name_sep):
    "the transcripts, returning how many rows were written"
    with open_sorted_bed(outputfile) as outfile:
        _write_bed_rows(outfile, iso_info, include_gene, name_sep)
    return len(iso_info.iso_to_exons)


def gtf_to_bed(outputfile, gtf, include_gene=False, name_sep=None):
    "the transcripts of a GTF as BED, returning how many were written"
    return write_bed(outputfile, get_iso_info(gtf), include_gene, name_sep)


def gtf_data_to_bed(outputfile, gtf_data, include_gene=False, name_sep=None):
    """gtf_to_bed of an already parsed GTF (GtfData) containing exon records.  Without
    CDS records, each transcript's thickStart and thickEnd are its ends"""
    return write_bed(outputfile, iso_info_from_gtf_data(gtf_data), include_gene, name_sep)


if __name__ == "__main__":
    main()
