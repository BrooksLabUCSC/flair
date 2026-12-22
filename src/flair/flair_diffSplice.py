#! /usr/bin/env python3

import os
import os.path as osp
import sys
import logging
from flair import FlairInputDataError
from flair import read_usage
from flair.io_utils import keep_or_remove, make_run_temp_dir, run_program
from flair.read_usage import READ_USAGE_SUFFIX, ReadUsage
from flair.run_checks import check_option_ranges, precheck, report_result_count
from flair.batch_design import batch_is_estimable
from flair.conditions import select_condition_pair
from flair.counts_matrix_tsv import read_isoform_ids, describe_ids
from flair.drimseq_input import check_feature_ids_unique
from flair.drimseq_result_tsv import adjust_over_results, read_raw_results, write_results
from flair.event_quant_tsv import EventQuantReader
from flair.sample_info_tsv import read_sample_info, write_sample_info
from flair.pycbio.hgdata.bed import BedReader
from flair.pycbio.sys import fileOps
from flair.output_compress import compressed_path, output_compression, output_paths

pkgdir = osp.dirname(osp.realpath(__file__))
diffSplice_drimSeq = osp.join(pkgdir, "diffSplice_drimSeq.R")
call_diffsplice_events = osp.join(pkgdir, "call_diffsplice_events.py")
es_as = osp.join(pkgdir, "es_as.py")
es_as_inc_excl_to_counts = osp.join(pkgdir, "es_as_inc_excl_to_counts.py")

BED_NAME_COLUMN = 3
FEATURE_ID_COLUMN = 0

# the alternative splicing events called, in the order they are reported
EVENT_TYPES = ('es', 'alt5', 'alt3', 'ir')

# the programs a run executes, checked before it starts
PROGRAMS = ('Rscript',)

# what a run writes under a name of its own, so that an input that is one of them is
# rejected before the run starts (precheck).  The DRIMSeq tables are named for the two
# conditions, which are selected from the counts matrix after this check, so they are
# not here
OUTPUT_TEXT_SUFFIXES = (tuple(f'.{event}.events.quant.tsv' for event in EVENT_TYPES)
                        + (READ_USAGE_SUFFIX,))


def add_subparser(subparsers):
    desc = "Call alternative splicing events from isoforms and test them for differential usage"
    parser = subparsers.add_parser('diffsplice', help="Call and test alternative splicing events",
                                   description=desc)
    required = parser.add_argument_group('required named arguments')
    required.add_argument('--isoform_bed', type=str, required=True,
                          help='the isoforms the events are called in, a FLAIR isoform BED (the 25 columns '
                               'of flair transcriptome, flair combine and flair fusion); its isoform ids '
                               'must be those of the counts matrix')
    required.add_argument('--counts_matrix', type=str, required=True,
                          help='the isoform counts of the samples, the counts matrix flair quantify writes, '
                               'plain or gzipped; a matrix of genes rather than isoforms has no events to '
                               'call')
    required.add_argument('-o', '--output', type=str, required=True,
                          help='output file name base: each table and plot is written as '
                               '<output>.<name>, as every other subcommand writes its outputs')
    parser.add_argument('-t', '--threads', type=int, default=12,
                        help='number of threads for parallel DRIMSeq (default: %(default)s)')
    parser.add_argument('--test', action='store_true',
                        help='run DRIMSeq statistical testing')
    parser.add_argument('--min_samps_gene_expr', type=int, default=6,
                        help='DRIMSeq dmFilter min_samps_gene_expr: minimum number of samples that have '
                             'coverage over an AS event inclusion/exclusion; events with too few samples '
                             'are filtered out and not tested (default: %(default)s)')
    parser.add_argument('--min_samps_feature_expr', type=int, default=3,
                        help='DRIMSeq dmFilter min_samps_feature_expr: minimum number of samples expressing '
                             'the inclusion of an AS event; events with too few samples are filtered out '
                             'and not tested (default: %(default)s)')
    parser.add_argument('--min_gene_expr', type=int, default=15,
                        help='DRIMSeq dmFilter min_gene_expr: minimum number of reads covering an AS event '
                             'inclusion/exclusion; events with too few reads are filtered out and not '
                             'tested (default: %(default)s)')
    parser.add_argument('--min_feature_expr', type=int, default=5,
                        help='DRIMSeq dmFilter min_feature_expr: minimum number of reads covering an AS '
                             'event inclusion; events with too few reads are filtered out and not tested '
                             '(default: %(default)s)')
    parser.add_argument('--batch', action='store_true',
                        help='implies --test. DRIMSeq corrects for the batch of each sample, '
                             'as the sample info TSV beside the counts matrix gives it')
    parser.add_argument('--condition_a',
                        help='implies --test. The reference condition, as named in the counts matrix '
                             'columns; the comparison is --condition_b against this. With neither this '
                             'nor --condition_b given, the two conditions are taken in sorted order')
    parser.add_argument('--condition_b',
                        help='the condition compared against --condition_a')
    parser.add_argument('--temp_dir',
                        help='directory for temporary files; each run makes its own directory, named for the output, in it (default: $TMPDIR or the system temporary directory)')
    parser.add_argument('--keep_intermediate', action='store_true',
                        help="keep the run's own directory, which contains the event tables DRIMSeq was given "
                             "and its diagnostics, and whose path the run reports")
    parser.set_defaults(entry=diffsplice_cmd)

def diffsplice_cmd(args):
    if bool(args.condition_a) != bool(args.condition_b):
        # checked here as well as in select_condition_pair, which only runs when
        # testing is asked for; --condition_b alone would otherwise be ignored.
        # raise, not return 1: flair_cli discards the return value, so
        # flair diffsplice --condition_a X printed a line and exited 0 having
        # done no testing at all
        raise FlairInputDataError('--condition_a and --condition_b must both be given, '
                                  'or both left out to take the two conditions in sorted order')
    check_option_ranges(args, count=('min_samps_gene_expr', 'min_samps_feature_expr', 'min_gene_expr',
                                     'min_feature_expr'),
                        positive=('threads',))
    precheck(files={'isoform models BED': args.isoform_bed, 'counts matrix': args.counts_matrix},
             programs=PROGRAMS, outputs=output_paths(args.output, OUTPUT_TEXT_SUFFIXES))
    diff_splice(isoform_bed=args.isoform_bed, counts_matrix=args.counts_matrix,
                output=args.output, threads=args.threads, test=args.test,
                min_samps_gene_expr=args.min_samps_gene_expr,
                min_samps_feature_expr=args.min_samps_feature_expr,
                min_gene_expr=args.min_gene_expr, min_feature_expr=args.min_feature_expr,
                batch=args.batch, condition_a=args.condition_a, condition_b=args.condition_b,
                temp_dir=args.temp_dir, keep_intermediate=args.keep_intermediate)

def check_isoform_ids(isoform_bed, counts_matrix):
    """Every counted isoform must have a BED record, since the events are called from
    the BED and the counts attached to them by id.  Extra BED records are allowed; they
    contribute no counts."""
    bed_names = frozenset(bed.name for bed in BedReader(isoform_bed, fixScores=True))
    missing = [iso_id for iso_id in read_isoform_ids(counts_matrix)
               if iso_id not in bed_names]
    if len(missing) > 0:
        raise FlairInputDataError(
            f"{len(missing)} isoform ids in counts matrix {counts_matrix} have no record in "
            f"{isoform_bed}: {describe_ids(missing)}; pass the isoform BED that was quantified "
            "to produce this counts matrix")

def check_batch_modelled(sample_infos, counts_matrix):
    """--batch adds the batch of each sample to the DRIMSeq model, which can be fitted
    only when ~ condition + batch is of full rank: the samples of the comparison must
    be in more than one batch, and no batch may be determined by the condition or by
    the sample.  Without this check R stops in dmPrecision with "Design matrix not of
    full rank", which names neither the option nor the file to correct."""
    conditions = [si.condition for si in sample_infos]
    batches = [si.batch for si in sample_infos]
    if len(set(batches)) < 2:
        raise FlairInputDataError(f"--batch needs the samples of {conditions[0]} and {conditions[-1]} in more "
                                  f"than one batch; the sample info beside {counts_matrix} puts them all in "
                                  f"{batches[0]}.  Drop --batch, or give the batches in the flair quantify "
                                  "manifest and quantify again")
    if not batch_is_estimable(conditions, batches):
        raise FlairInputDataError(f"--batch needs each batch to contain samples of more than one condition; in "
                                  f"the sample info beside {counts_matrix} the batches "
                                  f"({', '.join(sorted(set(batches)))}) cannot be distinguished from the "
                                  f"conditions ({', '.join(sorted(set(conditions)))}), either because a batch "
                                  "contains one condition or because it contains one sample.  Drop --batch")

def diff_splice(*, isoform_bed, counts_matrix, output, threads, test, min_samps_gene_expr,
                min_samps_feature_expr, min_gene_expr, min_feature_expr, batch,
                condition_a, condition_b, temp_dir=None, keep_intermediate=False):
    # the two files are checked by the precheck of the subcommand, which states the
    # kind of file and what to do, so a check here would only differ in its wording
    check_isoform_ids(isoform_bed, counts_matrix)

    # the event tables DRIMSeq is given and its diagnostics, in a directory of this
    # run's own, removed at the end unless they were asked for
    workdir = make_run_temp_dir(output, temp_dir)

    with keep_or_remove(workdir, keep_intermediate):
        call_and_test_events(isoform_bed=isoform_bed, counts_matrix=counts_matrix, output=output,
                             workdir=workdir, threads=threads, test=test, batch=batch,
                             condition_a=condition_a, condition_b=condition_b,
                             min_samps_gene_expr=min_samps_gene_expr,
                             min_samps_feature_expr=min_samps_feature_expr,
                             min_gene_expr=min_gene_expr, min_feature_expr=min_feature_expr)


def report_event_counts(filebase):
    """The events of each type the run called, which are otherwise four tables to
    open.  Returns them, since the read usage counts them against what DRIMSeq tested"""
    counts = {event: count_events(compressed_path(f'{filebase}.{event}.events.quant.tsv'))
              for event in EVENT_TYPES}
    logging.info('events called: ' + ', '.join(f'{event} {count}' for event, count in counts.items()))
    report_result_count('splicing event', sum(counts.values()),
                        remedy='check that the isoform BED is the one the counts matrix was made from, '
                        'and that its genes have more than one isoform')
    return counts


def report_tested_events(reported):
    "what DRIMSeq reported for each event type, which an empty table does not state"
    for event in EVENT_TYPES:
        report_result_count(f'{event} event with differential usage', reported[event],
                            plural_what=f'{event} events with differential usage',
                            remedy='check that the conditions compared are the ones meant, or lower '
                            '--min_samps_gene_expr and --min_samps_feature_expr')


def call_and_test_events(*, isoform_bed, counts_matrix, output, workdir, threads, test, batch,
                         condition_a, condition_b, min_samps_gene_expr, min_samps_feature_expr,
                         min_gene_expr, min_feature_expr):
    "call the events of the isoforms and their counts, and test them when asked to"
    # the event tables are written beside the output prefix, as every other
    # subcommand writes its outputs
    filebase = output
    # the event callers are separate processes, so each is passed the compression setting;
    # the exon skipping one writes to stdout, so this process opens that file
    call_args = [isoform_bed, filebase, counts_matrix]
    if output_compression():
        call_args.append('--compress')
    call_events(call_diffsplice_events, call_args)
    # the exon skipping events are the input of the counting below and no output of
    # the run, so they go in the run's own directory rather than beside the output
    es_events_tsv = os.path.join(workdir, 'es.events.tsv')
    with open(es_events_tsv, 'w') as es_fh:
        call_events(es_as, [isoform_bed], stdout=es_fh)
    with fileOps.AtomicFileOpen(compressed_path(filebase + '.es.events.quant.tsv'), 'w') as quant_fh:
        call_events(es_as_inc_excl_to_counts, [counts_matrix, es_events_tsv], stdout=quant_fh)

    called = report_event_counts(filebase)

    # --condition_a and --batch imply --test, as each is only used in the testing
    # below: given without it, they were read and nothing was done with them
    if test or condition_a or batch:
        logging.info('DRIMSeq testing for each AS event type')
        # resolved here, not in the R script, so that diffexp and diffsplice choose
        # the same way and both names are always passed to R
        sample_infos = read_sample_info(counts_matrix)
        condition_a, condition_b = select_condition_pair([si.condition for si in sample_infos],
                                                         condition_a, condition_b, counts_matrix)
        if batch:
            check_batch_modelled([si for si in sample_infos if si.condition in (condition_a, condition_b)],
                                 counts_matrix)
        # the condition and batch of each sample, so that the R script does not have
        # to take them back out of the matrix column names
        formula_tsv = os.path.join(workdir, 'formula_matrix.tsv')
        write_sample_info(formula_tsv, sample_infos)
        ds_command = ['Rscript', diffSplice_drimSeq, '--threads', threads,
                      '--workdir', workdir,
                      '--condition_a', condition_a, '--condition_b', condition_b,
                      '--formula', formula_tsv,
                      '--min_samps_gene_expr', min_samps_gene_expr,
                      '--min_samps_feature_expr', min_samps_feature_expr,
                      '--min_gene_expr', min_gene_expr,
                      '--min_feature_expr', min_feature_expr]
        if output_compression():
            ds_command.append('--compress')
        if batch:
            ds_command += ['--batch']
        usage = ReadUsage()
        with open(workdir + '/ds.stderr.txt', 'w') as ds_stderr:
            raw_paths = {event: run_drimseq_event(ds_command, event, filebase, workdir, ds_stderr,
                                                  condition_a, condition_b)
                         for event in EVENT_TYPES}
        reported = write_drimseq_results(output=output, raw_paths=raw_paths, called=called,
                                         condition_a=condition_a, condition_b=condition_b,
                                         sample_infos=sample_infos, usage=usage)
        usage.write(compressed_path(output + READ_USAGE_SUFFIX))
        report_tested_events(reported)
    else:
        logging.info('no statistical test was run: give --condition_a and --condition_b, or --test, '
                     'to test the events with DRIMSeq')

def call_events(program, args, stdout=None):
    """Run one of the event callers.  Its own message is already on stderr, so an
    unhandled ProcessException would only add a traceback of the flair code that
    started it."""
    run_program([sys.executable, program] + args, stdout=stdout, name=osp.basename(program))

def drimseq_result_path(output, event, condition_a, condition_b):
    "the result file for one event type, as diffSplice_drimSeq.R names it"
    return compressed_path(f'{output}.drimseq_{event}_{condition_a}_v_{condition_b}.tsv')

def raw_result_path(workdir, event, condition_a, condition_b):
    """the result of every feature DRIMSeq fitted for one event type, as
    diffSplice_drimSeq.R names it in the run directory"""
    return compressed_path(os.path.join(workdir,
                                        f'{event}_{condition_a}_v_{condition_b}_drimseq_results.tsv'))

def run_drimseq_event(ds_command, event, filebase, workdir, ds_stderr, condition_a, condition_b):
    """DRIMSeq on one event type, returning the raw result table it wrote, or None when
    the type called no events."""
    matrixfile = compressed_path(f'{filebase}.{event}.events.quant.tsv')
    if empty_matrix(matrixfile):
        logging.info(f'{event} event matrix file empty, not running DRIMSeq')
        return None
    check_feature_ids_unique(matrixfile)
    cur_command = ds_command + ['--matrix', matrixfile, '--prefix', event]
    run_program(cur_command, stderr=ds_stderr, doing=f'on the {event} events',
                diagnostics_file=f'{workdir}/ds.stderr.txt')
    return raw_result_path(workdir, event, condition_a, condition_b)


def write_drimseq_results(*, output, raw_paths, called, condition_a, condition_b, sample_infos, usage):
    """The result table of each event type, always written, so that a run writes the
    four results it declares.  The p-values are adjusted over the tested features of
    the four types together, which are the events of this run, rather than within each
    type on its own.  Returns the events reported for each type."""
    samples = [si.sample_id for si in sample_infos
               if si.condition in (condition_a, condition_b)]
    results = {event: (read_raw_results(path, samples) if path is not None else [])
               for event, path in raw_paths.items()}
    adjusted = adjust_over_results(results)
    reported = {}
    for event in EVENT_TYPES:
        _count_tested_events(usage, event, called[event], results[event])
        reported[event] = write_results(drimseq_result_path(output, event, condition_a, condition_b),
                                        samples, adjusted[event])
    return reported


def _count_tested_events(usage, event, called, results):
    """The events of one type that DRIMSeq tested, against those given to it: the rest
    are what dmFilter left out, by --min_samps_gene_expr, --min_samps_feature_expr,
    --min_gene_expr and --min_feature_expr together.  Both counts are of events, each
    of which has a row for each of its two sides."""
    stage = read_usage.drimseq_stage(event)
    tested = len({result.gene_id for result in results})
    usage.entered(stage, called, unit=read_usage.EVENT)
    usage.count(stage, read_usage.FILTERED_BY_DRIMSEQ, called - tested, unit=read_usage.EVENT)
    usage.left(stage, tested, unit=read_usage.EVENT)

def count_events(event_quant_tsv):
    "the events of one type, each of which has one row per side rather than one row"
    with EventQuantReader(event_quant_tsv) as reader:
        return len({row.coordinate for row in reader})

def empty_matrix(event_quant_tsv):
    "true when an event type called no events, leaving a file of only its header"
    with EventQuantReader(event_quant_tsv) as reader:
        return next(iter(reader), None) is None
