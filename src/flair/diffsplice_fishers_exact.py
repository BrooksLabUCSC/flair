#!/usr/bin/env python3

import argparse
import logging
from flair.cli_help import FlairHelpFormatter
from flair import FlairInputDataError
from flair.diffsplice_fishers_tsv import diffsplice_fishers_writer
from flair.event_quant_tsv import EventQuantReader
from flair.pycbio.sys import cli, loggingOps
from flair.run_checks import check_input_files
from flair.run_logging import configure_logging

def build_parser():
    desc = "Fisher's exact test of two samples' inclusion and exclusion counts for each splicing event"
    parser = argparse.ArgumentParser(prog='diffsplice_fishers_exact', formatter_class=FlairHelpFormatter, description=desc)
    parser.add_argument('events_quant_tsv', help='event inclusion/exclusion counts from flair diffsplice')
    parser.add_argument('colname1', help='column name of the first sample to compare')
    parser.add_argument('colname2', help='column name of the second sample to compare')
    parser.add_argument('fishers_tsv', help='output TSV of the per-event test results')
    loggingOps.addCmdOptions(parser, defaultLevel=logging.INFO)
    return parser

def sample_column_index(reader, colname, events_quant_tsv):
    "index of a named sample column within a row"
    if colname not in reader.sample_columns:
        raise FlairInputDataError(
            f"{events_quant_tsv} has no sample column named {colname}; it has: "
            f"{' '.join(reader.sample_columns)}")
    return reader.columns.index(colname)


# an event's two rows, which are the two by two table the test is of
SIDE_PREFIXES = ('exclusion_', 'inclusion_')
EXCLUSION_PREFIX, INCLUSION_PREFIX = SIDE_PREFIXES


def feature_of(row):
    "the feature_id without its inclusion or exclusion prefix"
    return row.feature_id[row.feature_id.find('_') + 1:]


def _side_of(row):
    "the inclusion or exclusion prefix of a feature_id"
    return row.feature_id[:row.feature_id.find('_') + 1]


def check_event_sides(events, events_quant_tsv):
    """Each event has one inclusion row and one exclusion row.  scipy's fisher_exact
    takes a table of any number of rows without a word: an event with only one of
    its sides returned a p-value of 1, and one of three rows the p-value of a three
    by two table."""
    for feature in sorted(events):
        rows = events[feature]['entries']
        if sorted(_side_of(row) for row in rows) != list(SIDE_PREFIXES):
            raise FlairInputDataError(
                f"{events_quant_tsv}: event {feature} has {len(rows)} row{'' if len(rows) == 1 else 's'}, "
                f"{', '.join(row.feature_id for row in rows)}; each event has one "
                f"{INCLUSION_PREFIX} row and one {EXCLUSION_PREFIX} row, which are the two by two "
                f"table Fisher's exact test is of, so give the whole table of one flair diffsplice run")

def group_events(reader, col1, col2):
    """The rows of each event, with the two by two table the test needs.  Events are
    keyed by the feature the two sides share, which orders the output by chromosome name as a string."""
    events = {}
    for row in reader:
        feature = feature_of(row)
        if feature not in events:
            events[feature] = {'entries': [], 'counts': []}
        events[feature]['entries'].append(row)
        events[feature]['counts'].append([float(row[col1]), float(row[col2])])
    return events

def _read_events(reader, colname1, colname2, events_quant_tsv):
    "the table's columns and its events grouped by feature, for the two samples compared"
    col1 = sample_column_index(reader, colname1, events_quant_tsv)
    col2 = sample_column_index(reader, colname2, events_quant_tsv)
    return list(reader.columns), group_events(reader, col1, col2)

def _write_fishers(writer, events, sps):
    "each event's rows with the p-value of its feature's inclusion against exclusion"
    for feature in sorted(events.keys()):
        pval = sps.fisher_exact(events[feature]['counts']).pvalue
        for row in events[feature]['entries']:
            writer.writeRow(list(row) + [pval])

def diffsplice_fishers_exact(events_quant_tsv, colname1, colname2, fishers_tsv):
    # imported here rather than at module scope; scipy takes 0.7s to load and this
    # is the only use of it
    import scipy.stats as sps
    with EventQuantReader(events_quant_tsv) as reader:
        columns, events = _read_events(reader, colname1, colname2, events_quant_tsv)
    check_event_sides(events, events_quant_tsv)

    with diffsplice_fishers_writer(fishers_tsv, columns, colname1, colname2) as writer:
        _write_fishers(writer, events, sps)

def _run(args):
    "the test, inside the error handler so a failure is reported as one line"
    check_input_files({'events quantification TSV': args.events_quant_tsv})
    diffsplice_fishers_exact(args.events_quant_tsv, args.colname1, args.colname2, args.fishers_tsv)

def main():
    args = cli.parseArgsWithLogging(build_parser())
    configure_logging()
    with cli.ErrorHandler():
        _run(args)


if __name__ == "__main__":
    main()
