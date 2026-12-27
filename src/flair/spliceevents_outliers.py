#!/usr/bin/env python3
"""
Outlier samples of flair spliceevents' events: samples whose PSI of an event row is
far from the median of all samples', from OUTPUT.spliceevents.counts.tsv and
OUTPUT.spliceevents.totals.tsv.

NOTE: the outliers of starts and ends (tss and tts) are left out of the filtered
table, OUTPUT.spliceevents.outliers.filtered.tsv, on purpose: their events, from
read ends, give far too many false positive outliers.  They are still in the
table of every outlier.  When start and end events improve, add them to
SIMPLE_EVENTS and take them out of LEFT_OUT_EVENTS.
"""
import argparse
import logging
import math
from flair.cli_help import FlairHelpFormatter
from collections import defaultdict
from itertools import product
from statistics import median
from flair import FlairInputDataError
from flair.pycbio.sys import cli, loggingOps
from flair.run_checks import check_input_files, check_option_ranges
from flair import splicing_outliers_tsv
from flair.spliceevents_events import has_psi
from flair.splicing_events_tsv import SplicingEventsReader
from flair.splicing_outliers_tsv import splicing_outliers_writer
from flair.splicing_totals_tsv import SplicingTotalsReader
from flair.tsv_column_types import read_header_columns
from flair.run_logging import configure_logging

# a sample is an outlier when its PSI is at least MIN_DELTA_PSI from the median and
# more than MIN_DEVIATIONS deviations (half the interquartile range) from it, of at
# least MIN_SAMPLES samples with a PSI
MIN_DELTA_PSI = 0.1
MIN_DEVIATIONS = 3
MIN_SAMPLES = 5
# filtered outliers are this many deviations from the median
FILTERED_MIN_DEVIATIONS = 6
# an outlier of a complex exon skip or alternative splice site that a simpler event
# also explains is kept only if its deviation is this much better than that event's
BETTER_DEVIATION_FRACTION = 0.8
# the deviation of a sample whose event has no spread: the other samples' PSIs are
# identical, so the difference from the median divides by zero.  inf rather than a
# large number, which a reader would take for a measured ratio, and which sorts and
# compares as a measured ratio does
NO_DEVIATION = math.inf

OUTLIER_COLUMNS = list(splicing_outliers_tsv.COLUMNS)
# the denominator of each PSI, a row of the totals table
PSI_TOTALS = {'junc': 'event_reads', 'tot': 'locus_reads'}


def build_parser():
    desc = ('outlier samples of flair spliceevents events, whose PSI of an event is far from the '
            "median of all samples'")
    parser = argparse.ArgumentParser(prog='spliceevents_outliers', formatter_class=FlairHelpFormatter, description=desc)
    parser.add_argument('-i', '--input', required=True,
                        help='output prefix of flair spliceevents: reads its OUTPUT.spliceevents.counts.tsv '
                             'and OUTPUT.spliceevents.totals.tsv')
    parser.add_argument('-o', '--output', required=True,
                        help='output prefix: writes OUTPUT.spliceevents.outliers.tsv, every outlier, and '
                             f'OUTPUT.spliceevents.outliers.filtered.tsv, those more than {FILTERED_MIN_DEVIATIONS} '
                             'deviations from the median and not explained by a simpler event, without starts and '
                             'ends (tss, tts), whose outliers are mostly false positives.  An event needs '
                             f'{MIN_SAMPLES} samples with a PSI for an outlier of it to be called, so with fewer '
                             'samples both files contain only their header')
    parser.add_argument('--psi', choices=sorted(PSI_TOTALS), default='junc',
                        help="the PSI to call outliers of: 'junc', of the event's reads (PSIjunc), more sensitive, "
                             "or 'tot', of the reads covering its locus (PSItot), for strong overall events "
                             '(default: %(default)s)')
    parser.add_argument('--event_support', type=int, default=20,
                        help='minimum reads of a sample for its PSI of an event to be used, as flair '
                             'spliceevents --event_support (default: %(default)s)')
    loggingOps.addCmdOptions(parser, defaultLevel=logging.INFO)
    return parser


def input_paths(input_prefix):
    "the tables flair spliceevents wrote that this program reads, by what each is"
    return {'splicing events counts TSV': input_prefix + '.spliceevents.counts.tsv',
            'splicing events totals TSV': input_prefix + '.spliceevents.totals.tsv'}


def _event_rows(reader):
    "an open counts table's samples and its rows, each a dict of its columns"
    return (reader.sample_columns,
            [{col: getattr(row, col) for col in reader.columns} for row in reader])


def read_events(input_prefix, psi):
    """the event rows of the counts table (splicing_events_tsv), in table order, each a
    dict of its columns with its per-sample counts and the per-sample totals of its PSI
    (splicing_totals_tsv), and the samples"""
    counts_tsv = input_prefix + '.spliceevents.counts.tsv'
    if 'novel_junctions' not in read_header_columns(counts_tsv):
        raise FlairInputDataError(f'{counts_tsv} has no novel_junctions column: '
                                  'it is from an earlier flair spliceevents, rerun it')
    with SplicingEventsReader(counts_tsv) as reader:
        samples, rows = _event_rows(reader)
    with SplicingTotalsReader(input_prefix + '.spliceevents.totals.tsv') as reader:
        totals = {row.event: {s: getattr(row, s) for s in samples} for row in reader if row.total == PSI_TOTALS[psi]}
    event_rows = []
    for row in rows:
        # the 'other' row is the reads of an event's other ends or junctions
        if row['alternative'] != 'other':
            if row['event'] not in totals:
                raise FlairInputDataError(f"event {row['event']} of {counts_tsv} is not in "
                                          f'{input_prefix}.spliceevents.totals.tsv; both files must be '
                                          'from the same flair spliceevents run')
            row['counts'] = {s: int(row[s]) for s in samples}
            row['totals'] = totals[row['event']]
            event_rows.append(row)
    check_event_types({row['event_type'] for row in event_rows}, counts_tsv)
    return event_rows, samples


def _junctions(field):
    "a coordinate column's junctions, a list on the row"
    return frozenset(field)


def _row_junctions(row):
    "an event row's junctions: (included, excluded, outer)"
    return (_junctions(row['junctions_included']), _junctions(row['junctions_excluded']),
            _junctions(row['outer_junctions']))


def group_by_shared_junctions(rows):
    """event rows grouped by events sharing junctions, linked through each other, in
    table order: an outlier is only explained by an event of the same junctions.  An
    event of no junctions, a start or end, is alone"""
    parent = {}

    def find(x):
        while parent.setdefault(x, x) != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for row in rows:
        event = ('event', row['event'])
        for junc in set().union(*_row_junctions(row)):
            parent[find(('junc', junc))] = find(event)
    groups = defaultdict(list)
    for row in rows:
        groups[find(('event', row['event']))].append(row)
    return list(groups.values())


def row_outliers(row, samples, event_support):
    """the outliers of an event row: per sample with one, its outlier line"""
    import scipy.stats as sps  # 0.7s to load
    psis = {s: row['counts'][s] / row['totals'][s] for s in samples if has_psi(row['totals'], s, event_support)}
    if len(psis) < MIN_SAMPLES:
        return {}
    vals = list(psis.values())
    med, dev = median(vals), sps.iqr(vals) / 2
    outliers = {}
    for s, psi in psis.items():
        delta = abs(psi - med)
        if delta >= MIN_DELTA_PSI and ((dev == 0 and psi != med) or delta > dev * MIN_DEVIATIONS):
            outliers[s] = [row['event'], row['alternative'], row['event_type'], row['gene_id'], row['gene_name'],
                           row['additional_genes'], row['additional_gene_names'], s, round(med, 6), round(dev, 6), round(psi, 6),
                           len(vals), row['counts'][s], row['totals'][s], round(delta, 6),
                           round(delta / dev, 6) if dev != 0 else NO_DEVIATION]
    return outliers


def _by_deviation(lines):
    return sorted(lines, reverse=True, key=lambda x: x[::-1])


def _better_than(this, other):
    "is this outlier line's deviation enough better than the other's"
    return other[-1] / this[-1] < BETTER_DEVIATION_FRACTION


def _write_lines(writer, lines):
    for line in lines:
        writer.writeRow(line)


# the events whose outliers are all kept, and those whose outliers a simpler event
# may explain, compared after them.  Alternative splice sites overlapping first and
# last exons are already left out when the events are found
SIMPLE_EVENTS = ('es', 'afe', 'ale', 'ir', 'alt5ss', 'alt3ss')
COMPLEX_EVENTS = ('ces', 'alt5', 'alt3')
# NOTE: left out of the filtered outliers on purpose, for now: start and end
# events, from read ends, give far too many false positive outliers.  Move them
# to SIMPLE_EVENTS when they are better (see the module docstring)
LEFT_OUT_EVENTS = ('tss', 'tts')

KNOWN_EVENT_TYPES = SIMPLE_EVENTS + COMPLEX_EVENTS + LEFT_OUT_EVENTS


def check_event_types(event_types, where):
    """every event is of a type this program classifies.  Checked over the whole input
    before anything is written: checked per group of events instead, a type a newer
    flair spliceevents adds stopped the run part way through both output files, with
    the groups before it already in them under their final names"""
    unknown = sorted(set(event_types) - set(KNOWN_EVENT_TYPES))
    if unknown:
        raise FlairInputDataError(
            f"{where}: event types {', '.join(unknown)} are not ones spliceevents_outliers "
            f"classifies, which are {', '.join(KNOWN_EVENT_TYPES)}; it is older than the flair "
            f"spliceevents that wrote these events, so rerun it from this release")


def _explaining_site(inc, exc, site_juncs, end_juncs):
    """The outliers of the events that may explain an alternative splice site: those of
    site_juncs splicing the junctions it includes and at least one it excludes, which
    is the same choice of site, and the first or last exon alternatives whose junctions
    contain the ones it includes, which is the same choice of exon seen as a site.  A site
    of three or more choices has the others' junctions in exc, so the excluded junctions
    are tested one at a time rather than all together"""
    return ([outliers for key, by_juncs in site_juncs.items() if inc <= key and exc & key
             for outliers in by_juncs.values()]
            + [outliers for key, by_juncs in end_juncs.items() if inc <= key
               for outliers in by_juncs.values()])


def _explaining(eventtype, juncs, es_juncs, site_juncs, end_juncs):
    """A complex exon skip's or alternative splice site's own junctions, and the
    outliers of the events that may explain it: for a complex exon skip, the exon
    skips containing its junctions, its exons' for its exclusion row, and for an
    alternative splice site, _explaining_site"""
    inc, exc, outer = juncs
    if eventtype == 'ces':
        own = (inc or exc) | outer
        return own, [outliers for skip_juncs, outliers in es_juncs.items() if own <= skip_juncs]
    return inc | exc, _explaining_site(inc, exc, site_juncs, end_juncs)


def _index_simple_event(eventtype, juncs, outliers, es_juncs, site_juncs, end_juncs):
    "one simple event indexed by the junctions of the complex events it can explain"
    inc, _, outer = juncs
    if eventtype == 'es' and inc:
        es_juncs[inc | outer] = outliers
        for flanking, skipping in product(inc, outer):
            site_juncs.setdefault(frozenset((flanking, skipping)), {})[juncs] = outliers
    elif eventtype in ('afe', 'ale') and inc:
        end_juncs.setdefault(inc, {})[juncs] = outliers


def _index_simple_events(etype_to_sig, es_juncs, site_juncs, end_juncs):
    "the simple events indexed, and every one of their outliers kept"
    kept = []
    for eventtype in SIMPLE_EVENTS:
        for juncs, outliers in etype_to_sig.get(eventtype, {}).items():
            _index_simple_event(eventtype, juncs, outliers, es_juncs, site_juncs, end_juncs)
            kept.extend(outliers.values())
    return kept


def _kept_complex_outliers(eventtype, juncs, outliers, es_juncs, site_juncs, end_juncs):
    "the outliers of one complex event that no simpler event of its junctions explains"
    own, explaining = _explaining(eventtype, juncs, es_juncs, site_juncs, end_juncs)
    if not explaining:
        site_juncs.setdefault(own, {})[juncs] = outliers
        return list(outliers.values())
    return [line for s, line in outliers.items()
            if all(s not in other or _better_than(line, other[s]) for other in explaining)]


def _index_complex_events(etype_to_sig, es_juncs, site_juncs, end_juncs):
    "the complex events' outliers that no simpler event explains as well"
    kept = []
    for eventtype in COMPLEX_EVENTS:
        for juncs, outliers in etype_to_sig.get(eventtype, {}).items():
            kept.extend(_kept_complex_outliers(eventtype, juncs, outliers,
                                               es_juncs, site_juncs, end_juncs))
    return kept


def filter_outliers(etype_to_sig):
    """The outliers, more than FILTERED_MIN_DEVIATIONS out, of events sharing
    junctions, given by event type, then junctions (included, excluded, outer), then
    sample.  An outlier of a complex exon skip or alternative splice site is kept
    only when no simpler event of its junctions explains it as well, an exon skip, a
    first or last exon, or a complex event not explained itself: every such event has
    no outlier of the sample, or one this outlier's deviation is enough beyond
    (_better_than).  Starts
    and ends (LEFT_OUT_EVENTS) are left out, and an event type of none of the lists
    is an error"""
    check_event_types(etype_to_sig, 'the events given')
    # the exon skips' inclusion rows by their junctions, the events by the junctions an
    # alternative splice site they explain splices, an exon skip's flanking junction and
    # its skipping one, and the first and last exon alternatives by their junctions.  The
    # inclusion row, of the exon's junctions, is the one a complex exon skip's row of the
    # exon alone is
    es_juncs, site_juncs, end_juncs = {}, {}, {}
    kept = _index_simple_events(etype_to_sig, es_juncs, site_juncs, end_juncs)
    kept += _index_complex_events(etype_to_sig, es_juncs, site_juncs, end_juncs)
    return [line for line in _by_deviation(kept) if line[-1] > FILTERED_MIN_DEVIATIONS]


def _group_outlier_lines(rows, samples, event_support):
    "one group's outlier lines, and the same lines by event type, junctions and sample"
    lines, etype_to_sig = [], {}
    for row in rows:
        for s, line in row_outliers(row, samples, event_support).items():
            lines.append(line)
            etype_to_sig.setdefault(row['event_type'], {}).setdefault(_row_junctions(row), {})[s] = line
    return lines, etype_to_sig


def _write_outlier_groups(out, out_filtered, event_rows, samples, event_support):
    "each group of events sharing junctions: its outliers, and those filter_outliers keeps"
    for rows in group_by_shared_junctions(event_rows):
        lines, etype_to_sig = _group_outlier_lines(rows, samples, event_support)
        _write_lines(out, _by_deviation(lines))
        _write_lines(out_filtered, filter_outliers(etype_to_sig))


def spliceevents_outliers(input_prefix, output, psi, event_support):
    """Write every outlier of the events of input_prefix, and those filtered by
    filter_outliers, by group of events sharing junctions"""
    event_rows, samples = read_events(input_prefix, psi)
    # written atomically, so neither path appears until it is complete
    with splicing_outliers_writer(output + '.spliceevents.outliers.tsv') as out, \
            splicing_outliers_writer(output + '.spliceevents.outliers.filtered.tsv') as out_filtered:
        _write_outlier_groups(out, out_filtered, event_rows, samples, event_support)


def _run(args):
    "the outlier calling, inside the error handler so a failure is reported as one line"
    check_option_ranges(args, count=('event_support',))
    check_input_files(input_paths(args.input))
    spliceevents_outliers(args.input, args.output, args.psi, args.event_support)


def main():
    args = cli.parseArgsWithLogging(build_parser())
    configure_logging()
    with cli.ErrorHandler():
        _run(args)


if __name__ == '__main__':
    main()
