#!/usr/bin/env python3

import argparse
import logging
from flair.cli_help import FlairHelpFormatter
from typing import NamedTuple
from flair import FlairInputDataError
from flair.iso_usage_tsv import iso_usage_writer
from flair.counts_matrix_tsv import read_grouped_counts
from flair.pycbio.sys import cli, loggingOps
from flair.run_checks import check_input_files, check_option_ranges
from flair.run_logging import configure_logging


def build_parser():
    desc = """Calculates the usage of each isoform as a fraction of the total expression
    of the gene and compares this between samples.  It reads a flair quantify counts
    matrix, or the counts of flair spliceevents (each alternative of an event)."""

    parser = argparse.ArgumentParser(prog='diff_iso_usage', formatter_class=FlairHelpFormatter, description=desc)
    parser.add_argument('counts_matrix_tsv',
                        help='counts matrix TSV from flair quantify, or OUTPUT.spliceevents.counts.tsv '
                        'from flair spliceevents')
    parser.add_argument('colname1',
                        help='the name of the column of the first sample')
    parser.add_argument('colname2',
                        help='the name of the column of the second sample')
    parser.add_argument('outfile',
                        help='output filename containing the p-value associated with differential '
                        'isoform usage for each isoform, and that p-value adjusted for the isoforms tested '
                        '(Benjamini-Hochberg)')
    parser.add_argument('--min_expression', type=int, default=0,
                        help="an isoform with fewer than this many reads in the two samples together is not tested, "
                        "its p-values empty, though its reads count toward its gene's other isoforms.  Filtering on "
                        "the total, not on each sample, leaves the adjusted p-values valid, and testing fewer "
                        "isoforms that could never be significant gives more power (default: %(default)s)")
    loggingOps.addCmdOptions(parser, defaultLevel=logging.INFO)
    return parser

def sample_column_index(sample_columns, colname, counts_matrix_tsv):
    "index of a named sample column within a row's counts"
    if colname not in sample_columns:
        raise FlairInputDataError(
            f"{counts_matrix_tsv} has no sample column named {colname}; it has: "
            f"{' '.join(sample_columns)}")
    return sample_columns.index(colname)

class SampleCounts(NamedTuple):
    "a read count in each of the two samples being compared"
    first: int
    second: int


def iso_psi(iso_counts, other_counts):
    """each sample's PSI for one isoform, and the change, empty where it cannot be
    taken.  The change is taken before rounding, so it is the difference of the PSIs
    rather than of the three places they are written to"""
    psis = SampleCounts(*(iso / (iso + other) if iso + other > 0 else None
                          for iso, other in zip(iso_counts, other_counts)))
    delta_psi = round(psis.second - psis.first, 3) if None not in psis else ''
    return [round(psi, 3) if psi is not None else '' for psi in psis] + [delta_psi]

def gene_total_counts(gene_counts):
    "the gene's counts in each sample, of all its isoforms"
    return SampleCounts(sum(counts.first for counts in gene_counts.values()),
                        sum(counts.second for counts in gene_counts.values()))

def other_isoform_counts(gene_total, iso_counts):
    """the gene's counts without this isoform: its total less the isoform's, so a gene
    of many isoforms, or an event of many alternatives, is not summed again for each"""
    return SampleCounts(gene_total.first - iso_counts.first, gene_total.second - iso_counts.second)

def gene_usage_rows(gene, gene_counts, colname1, colname2, unreported=frozenset(), min_expression=0):
    """one row per isoform of a gene, but those of unreported, which count toward the
    other isoforms of the rest.  An isoform of fewer than min_expression reads in the
    two samples together is not tested"""
    import scipy.stats as sps
    rows = []
    gene_total = gene_total_counts(gene_counts)
    for iso, iso_counts in gene_counts.items():
        if iso not in unreported:
            rows.append(_usage_row(sps, gene, iso, iso_counts, gene_total, min_expression))
    return rows


def _usage_row(sps, gene, iso, iso_counts, gene_total, min_expression):
    "one isoform's row: its counts in the two samples, its gene's other isoforms', and the test"
    other_counts = other_isoform_counts(gene_total, iso_counts)
    # an isoform with no expression of its gene in one sample cannot be tested
    if (iso_counts.first + other_counts.first == 0 or iso_counts.second + other_counts.second == 0
            or sum(iso_counts) == 0 or sum(other_counts) == 0):
        return [gene, iso, ''] + list(iso_counts) + list(other_counts) + ['', '', '']
    elif sum(iso_counts) < min_expression:
        return ([gene, iso, ''] + list(iso_counts) + list(other_counts)
                + iso_psi(iso_counts, other_counts))
    else:
        return ([gene, iso, sps.fisher_exact([iso_counts, other_counts]).pvalue]
                + list(iso_counts) + list(other_counts) + iso_psi(iso_counts, other_counts))


# the p-value column of a usage row, and where add_adjusted_pvalues puts the
# adjusted one, directly after it
PVALUE_COLUMN = 2
ADJUSTED_PVALUE_COLUMN = 3


def add_adjusted_pvalues(rows):
    """put after each row's p-value its Benjamini-Hochberg adjusted one, over the
    rows tested, empty for a row of none"""
    import scipy.stats as sps
    tested = [i for i, row in enumerate(rows) if row[PVALUE_COLUMN] != '']
    adjusted = (dict(zip(tested, map(float, sps.false_discovery_control(
        [rows[i][PVALUE_COLUMN] for i in tested])))) if tested else {})
    for i, row in enumerate(rows):
        row.insert(ADJUSTED_PVALUE_COLUMN, adjusted.get(i, ''))
    return rows

def diff_iso_usage(counts_matrix_tsv, colname1, colname2, outfilename,
                   min_expression=0):
    grouped = read_grouped_counts(counts_matrix_tsv)
    col1 = sample_column_index(grouped.sample_columns, colname1, counts_matrix_tsv)
    col2 = sample_column_index(grouped.sample_columns, colname2, counts_matrix_tsv)

    counts = {}
    for row in grouped.rows:
        if row.gene_id not in counts:
            counts[row.gene_id] = {}
        counts[row.gene_id][row.isoform_id] = SampleCounts(row.counts[col1], row.counts[col2])

    rows = [row for gene in sorted(counts.keys())
            for row in gene_usage_rows(gene, counts[gene], colname1, colname2, grouped.unreported, min_expression)]
    with iso_usage_writer(outfilename, colname1, colname2) as writer:
        for row in add_adjusted_pvalues(rows):
            writer.writeRow(row)


def _run(args):
    "the comparison, inside the error handler so a failure is reported as one line"
    check_option_ranges(args, count=('min_expression',))
    check_input_files({'counts matrix': args.counts_matrix_tsv})
    diff_iso_usage(args.counts_matrix_tsv, args.colname1, args.colname2, args.outfile,
                   min_expression=args.min_expression)

def main():
    args = cli.parseArgsWithLogging(build_parser())
    configure_logging()
    with cli.ErrorHandler():
        _run(args)


if __name__ == '__main__':
    main()
