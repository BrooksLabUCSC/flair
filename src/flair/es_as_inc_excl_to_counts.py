#!/usr/bin/env python3
"""Attach counts to the skipped exon events es_as.py calls, writing the
es events.quant.tsv."""

import argparse
import sys
# flair is imported before numpy, since it sets OPENBLAS_NUM_THREADS
from flair.counts_matrix_tsv import read_sample_columns, read_counts_rows
from flair.es_events_tsv import EsEventsReader
from flair.event_quant_tsv import EventQuantWriter
from flair.cli_help import FlairHelpFormatter
from flair.pycbio.sys import cli
import numpy as np

def side_counts(data, isos):
    "the counts of one side of an event, summed over its isoforms"
    vals = np.asarray([data[iso] for iso in isos])
    return np.sum(vals, axis=0)

def write_es_events(counts_matrix_tsv, es_events_tsv):
    sample_names = read_sample_columns(counts_matrix_tsv)
    # int64, so a large count is written plainly rather than in scientific notation
    # and is not rounded at the 24 bit mantissa of float32
    data = {row.isoform_id: np.asarray(row.counts, dtype=np.int64)
            for row in read_counts_rows(counts_matrix_tsv)}

    with EventQuantWriter(None, sample_names, outFh=sys.stdout) as writer:
        for row in EsEventsReader(es_events_tsv):
            _write_event(writer, data, row)

def _write_event(writer, data, row):
    """One exon's event, from the isoforms the counts matrix has a row for.  es_as
    graphs every isoform of the BED, as it must to find the skipping junctions, while
    the alternative splice site and intron retention events are called from the
    quantified isoforms alone (call_diffsplice_events); an event called from
    unquantified isoforms has a side of all zeros and is no event of these counts"""
    inclusion = [iso for iso in row.inclusion_isos if iso in data]
    exclusion = [iso for iso in row.exclusion_isos if iso in data]
    # an exon needs an isoform on each side to be a skipping event
    if inclusion and exclusion:
        writer.writeSide('inclusion', row.exon, row.exon, side_counts(data, inclusion), inclusion)
        writer.writeSide('exclusion', row.exon, row.exon, side_counts(data, exclusion), exclusion)

def build_parser():
    parser = argparse.ArgumentParser(prog='es_as_inc_excl_to_counts', description=__doc__,
                                     formatter_class=FlairHelpFormatter)
    parser.add_argument('counts_matrix', help='the isoform counts matrix of flair quantify')
    parser.add_argument('es_events_tsv', help='the skipped exon events of es_as')
    return parser


def _run():
    "inside the error handler, so a failure is reported as one line"
    opts = build_parser().parse_args()
    write_es_events(opts.counts_matrix, opts.es_events_tsv)

def main():
    with cli.ErrorHandler():
        _run()


if __name__ == '__main__':
    main()
