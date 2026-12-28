#!/usr/bin/env python3
import argparse
import logging
from flair.cli_help import FlairHelpFormatter
from flair.pycbio.sys import cli, loggingOps
from flair.seq_lengths_tsv import seq_lengths_writer, seq_length_histogram_writer
from flair.io_utils import open_text_input
from flair.run_checks import check_input_files, report_result_count
from flair.run_logging import configure_logging

def _write_seq_length(writer, length_frequencies, name, seqlen):
    "one sequence's length row, and its contribution to the histogram"
    if name is not None:
        writer.writeRow((name, seqlen))
        length_frequencies[seqlen] = length_frequencies.get(seqlen, 0) + 1


def build_parser():
    desc = "Write the length of every sequence in a FASTA, and optionally a histogram of those lengths"
    parser = argparse.ArgumentParser(prog='fasta_seq_lengths', formatter_class=FlairHelpFormatter, description=desc)
    parser.add_argument('fasta', help='FASTA of sequences to measure')
    parser.add_argument('lengths_tsv', help='output TSV of sequence name and length')
    parser.add_argument('histogram_tsv', nargs='?', default='',
                        help='optional output TSV of length and the number of sequences of that length')
    loggingOps.addCmdOptions(parser, defaultLevel=logging.INFO)
    return parser

def _write_seq_lengths(fasta, writer, length_frequencies):
    "every sequence's length row, from the FASTA's open lines"
    seqlen = 0
    name = None
    for line in fasta:
        line = line.rstrip()
        if line.startswith('>'):
            _write_seq_length(writer, length_frequencies, name, seqlen)
            name, seqlen = line[1:], 0
        else:
            seqlen += len(line)
    # the last sequence: it used to be written without being counted, and an
    # empty file wrote a row of None 0
    _write_seq_length(writer, length_frequencies, name, seqlen)


def fasta_seq_lengths(fasta_file, lengths_tsv, histogram_tsv):
    "the length of each sequence, returning how many were written"
    length_frequencies = {}
    # the FASTA is read inside the writer, so a decompressor that fails part way
    # through it leaves no lengths file to be taken for a complete one
    with seq_lengths_writer(lengths_tsv) as writer:
        with open_text_input(fasta_file) as fasta:
            _write_seq_lengths(fasta, writer, length_frequencies)

    if histogram_tsv:
        with seq_length_histogram_writer(histogram_tsv) as writer:
            for length in sorted(length_frequencies):
                writer.writeRow((length, length_frequencies[length]))
    return sum(length_frequencies.values())


def _run(args):
    "the lengths, inside the error handler so a failure is reported as one line"
    check_input_files({'FASTA': args.fasta})
    written = fasta_seq_lengths(args.fasta, args.lengths_tsv, args.histogram_tsv)
    report_result_count('sequence', written,
                        remedy='check that the file is a FASTA, whose sequences start with >')

def main():
    args = cli.parseArgsWithLogging(build_parser())
    configure_logging()
    with cli.ErrorHandler():
        _run(args)


if __name__ == "__main__":
    main()
