"""The run temporary directory, manifest reading, genome FASTA checks, and
position sorted BED and VCF output."""

import logging
import os
import shutil
import tempfile
from contextlib import contextmanager
from typing import NamedTuple
import pipettor
import pysam
from flair import FlairError, FlairInputDataError, FlairToolError
from flair.output_compress import compressed_path
from flair.run_logging import debug_logging
from flair.pycbio.sys import fileOps

# chrom and start, which is Bed.genome_sort_key, kept stable so that rows at one
# position stay in the order they were written
BED_SORT_CMD = ('sort', '-s', '-k1,1', '-k2,2n')

# C collation and numeric parsing, so the order does not depend on the locale of
# whoever runs flair.  pipettor takes no environment, so this is set here, in the
# environment its children inherit.  LC_ALL, which POSIX gives precedence over
# every other LC_ variable, is set rather than the two it would override.
os.environ['LC_ALL'] = 'C'


def make_temp_dir(out_prefix):
    """The intermediate directory of a run, kept if it is already there, so a stage
    can reuse what an earlier run left.  A stage whose results depend on what the
    directory contains requires make_run_temp_dir instead, a new directory each run."""
    # FIXME: use TMPDIR unless directory explicitly specified
    temp_dir = out_prefix + ".intermediate"
    try:
        os.makedirs(temp_dir, exist_ok=True)
    except OSError as exc:
        raise OSError(f"creation of the directory '{temp_dir}' failed") from exc
    return temp_dir + '/'


def make_run_temp_dir(out_prefix, temp_dir=None):
    """Create a new directory for one run's temporary files, named for the output
    prefix, in temp_dir, or in the system temporary directory ($TMPDIR) if it is
    None.  Each run gets its own directory, so runs can share temp_dir."""
    base = temp_dir if temp_dir is not None else tempfile.gettempdir()
    try:
        os.makedirs(base, exist_ok=True)
        run_dir = tempfile.mkdtemp(prefix=os.path.basename(out_prefix) + '.', suffix='.intermediate', dir=base)
    except OSError as exc:
        raise OSError(f"creation of a temporary directory in '{base}' failed") from exc
    return run_dir + '/'


@contextmanager
def keep_or_remove(run_dir, keep):
    """Remove the run's temporary directory at the end, or report where it is when
    it was requested.  It goes on a failure too, so a run leaves nothing of its
    own."""
    try:
        yield run_dir
    finally:
        if keep:
            logging.info(f'intermediate files kept in {run_dir}')
        else:
            shutil.rmtree(run_dir, ignore_errors=True)


@contextmanager
def remove_on_failure(path, remove):
    """Remove a directory this run created when the run fails before writing a
    result, so that the rerun after a failure is not rejected for the directory
    being there.  remove is False for a directory the run was given rather than
    made, whose contents are not this run's to delete."""
    try:
        yield
    except Exception:
        if remove:
            shutil.rmtree(path, ignore_errors=True)
        raise


def _parse_manifest_line(where, line, field_counts, line_format, file_fields):
    "the fields of one manifest line, checked"
    fields = line.split('\t')
    if len(fields) not in field_counts or '' in fields:
        spaces = '; fields are separated by tabs, not spaces' if len(fields) == 1 and ' ' in line.strip() else ''
        raise FlairInputDataError(f'{where}: a manifest line is {line_format}, tab-separated{spaces}: {line!r}')
    for index, what in file_fields.items():
        if index < len(fields) and not os.path.exists(fields[index]):
            raise FlairInputDataError(f'{where}: {what} {fields[index]} does not exist')
    return fields


def _read_manifest_lines(fh, rows, path, field_counts, line_format, file_fields):
    "each line of an open manifest, parsed into rows; blank and '#' lines are left out"
    for lineno, line in enumerate(fh, 1):
        line = line.rstrip('\r\n')
        if (line.strip() != '') and not line.startswith('#'):
            rows.append(_parse_manifest_line(f'{path}:{lineno}', line, field_counts,
                                             line_format, file_fields))


def read_manifest_rows(path, field_counts, line_format, file_fields, *, named='samples'):
    """A manifest's rows, each a list of its tab-separated fields, for a line each but
    blank lines and '#' comments.  A line has one of field_counts fields, none of them
    empty, as line_format describes for errors; the fields at the indexes of
    file_fields, index -> what the file is, name files that must exist; and the first
    field is unique.  named is what that field names, for the messages about an empty
    manifest and a repeated one."""
    rows = []
    # plain or compressed, as every flair text input may be
    with fileOps.opengz(path) as fh:
        _read_manifest_lines(fh, rows, path, field_counts, line_format, file_fields)
    if len(rows) == 0:
        raise FlairInputDataError(f'{path}: manifest has no {named}')
    names = [row[0] for row in rows]
    duplicated = sorted({name for name in names if names.count(name) > 1})
    if duplicated:
        raise FlairInputDataError(f'{path}: {named} named more than once: {", ".join(duplicated)}')
    return rows


# a bgzip file is gzip with an extra field whose two id bytes are BC
GZIP_MAGIC = b'\x1f\x8b'
GZIP_FLAGS_OFFSET = 3  # the FLG byte of a gzip header
GZIP_FEXTRA = 0x04
BGZF_EXTRA_ID = b'BC'

def is_bgzip(fasta):
    "true when a compressed file is bgzip rather than plain gzip"
    with open(fasta, 'rb') as fh:
        header = fh.read(14)
    return ((len(header) == 14) and (header[:2] == GZIP_MAGIC)
            and bool(header[GZIP_FLAGS_OFFSET] & GZIP_FEXTRA) and (header[12:14] == BGZF_EXTRA_ID))

def check_genome_fasta(genome):
    """Check a genome FASTA before a run starts, rather than after the setup that
    precedes the first sequence fetch.  A compressed genome must be bgzip, since the
    sequence reader cannot index plain gzip, and must have its index, since the
    reader can only build one where it may write beside the genome."""
    if not os.path.exists(genome):
        raise FlairInputDataError(f'genome FASTA does not exist: {genome}')
    if not fileOps.isCompressed(genome):
        return
    if not (genome.endswith('.gz') or genome.endswith('.bgz')):
        raise FlairInputDataError(
            f'genome FASTA must be plain or bgzip compressed, not {genome}; '
            'recompress it with bgzip and index it with samtools faidx')
    if not is_bgzip(genome):
        raise FlairInputDataError(
            f'genome FASTA {genome} is plain gzip, which cannot be indexed for random '
            'access; recompress it with bgzip and index it with samtools faidx')
    missing = [genome + suffix for suffix in ('.fai', '.gzi')
               if not os.path.exists(genome + suffix)]
    if len(missing) > 0:
        raise FlairInputDataError(
            f"genome FASTA {genome} is missing {', '.join(missing)}; "
            f'index it with: samtools faidx {genome}')


def _program_names(cmds):
    "the programs of a pipettor command or pipeline, for a message"
    commands = [cmds] if isinstance(cmds[0], str) else cmds
    return ' | '.join(os.path.basename(command[0]) for command in commands)


def program_failed_msg(cmds, exc, *, name=None, doing=None, diagnostics_file=None):
    """A failed program's message: the program, what it was doing when the caller
    states it, and where its diagnostics are, captured by pipettor, in a file the
    caller redirected them to, or on the terminal.  The cause is not preserved across
    a process pool worker, so the diagnostics must be in the message itself to be
    reported at all.  name replaces the program's own, for a program started through
    the interpreter."""
    what = (name if name is not None else _program_names(cmds)) + ' failed'
    if doing is not None:
        what += ' ' + doing
    diagnostics = (exc.stderr or '').strip()
    if diagnostics != '':
        where = f'\n{diagnostics}'
    elif diagnostics_file is not None:
        where = f', its diagnostics are in {diagnostics_file}'
    else:
        where = ', its diagnostics are above'
    return what + where


def index_bam(bam):
    """samtools index, with the index installed when it is complete, so a run killed
    while indexing leaves no partial .bai beside a complete BAM for a later run or a
    genome browser to read."""
    with fileOps.AtomicFileCreate(bam + '.bai') as tmp_bai:
        run_program([('samtools', 'index', '-o', tmp_bai, bam)])


def index_fasta(fasta):
    """samtools faidx, with the indexes installed when they are complete (index_bam).
    A bgzip compressed FASTA takes a .gzi as well as a .fai."""
    with fileOps.AtomicFileCreate(fasta + '.fai') as tmp_fai:
        if fasta.endswith(('.gz', '.bgz')):
            with fileOps.AtomicFileCreate(fasta + '.gzi') as tmp_gzi:
                run_program([('samtools', 'faidx', '--fai-idx', tmp_fai, '--gzi-idx', tmp_gzi, fasta)])
        else:
            run_program([('samtools', 'faidx', '--fai-idx', tmp_fai, fasta)])


@contextmanager
def open_text_input(path):
    """Read a text file, plain or compressed.  A compressed one is decompressed by a
    program, whose failure opengz reports only when the file is closed, so a reader
    that leaves it open finishes 0 having read the part of a truncated or corrupt
    file that decompressed."""
    try:
        with fileOps.opengz(path) as fh:
            yield fh
    except pipettor.ProcessException as exc:
        raise FlairToolError(f'{path}: decompressing it failed, so only the part of it that '
                             f'decompressed was read; check that the file is complete.\n{exc}') from exc


def run_program(cmds, *, name=None, doing=None, diagnostics_file=None, **kwargs):
    """Run a program, or a pipeline of them, reporting a failure as a tool error with
    the program's own diagnostics, so that a traceback of the flair code that started
    it adds nothing.  With debug logging their stderr is inherited rather than
    captured, so that what a flair program run this way logs is printed as it runs.
    name, doing and diagnostics_file are those of program_failed_msg."""
    if debug_logging() and ('stderr' not in kwargs):
        kwargs['stderr'] = None
    try:
        pipettor.run(cmds, **kwargs)
    except pipettor.ProcessException as exc:
        raise FlairToolError(program_failed_msg(cmds, exc, name=name, doing=doing,
                                                diagnostics_file=diagnostics_file)) from exc


class GenomeFasta(pysam.FastaFile):
    """The genome, reporting a request for a sequence it does not have as an input
    error.  The reader signals a KeyError, which reports nothing about where the name
    came from, and the cause is almost always the genome being named differently
    from the alignments and the isoforms, chr1 against 1."""

    def fetch(self, *args, **kwargs):
        try:
            return super().fetch(*args, **kwargs)
        except KeyError as exc:
            raise FlairInputDataError(self._missing_seq_msg(kwargs.get('reference', args[0] if args else None))) from exc

    def get_reference_length(self, reference):
        try:
            return super().get_reference_length(reference)
        except KeyError as exc:
            raise FlairInputDataError(self._missing_seq_msg(reference)) from exc

    def _missing_seq_msg(self, seq_name):
        return (f"sequence '{seq_name}' is not in the genome FASTA {os.fsdecode(self.filename)}; the genome, "
                'the alignments and the isoforms must name their sequences the same way')


##
# Final BED output, sorted by position.
#
# A BED that flair writes for the user is sorted by chrom and start, so that a run is
# comparable with another and so that bedToBigBed and genome browsers get the order
# they expect.
#
# Rows that are all in memory are sorted with Bed.genome_sort_key.  A stream of rows
# goes through open_sorted_bed, which pipes them through sort in the same order.  A
# file joined from parts that are each sorted is put in order afterwards by
# sort_bed_file.
##

BED_CHROM_COLUMN = 0
BED_START_COLUMN = 1


def bed_row_sort_key(row):
    "position order of a BED row of strings, which is what Bed.genome_sort_key gives a record"
    return row[BED_CHROM_COLUMN], int(row[BED_START_COLUMN])

def _bed_sort_cmds(path):
    cmds = [BED_SORT_CMD]
    if fileOps.isCompressed(path):
        cmds.append(fileOps.compressCmd(path))
    return cmds

@contextmanager
def open_sorted_bed(path):
    """Writable file for BED rows, sorting them as they are written.  Compression
    follows the file name, as it does in opengz.  The rows are written under a
    temporary name in the same directory and installed under path when they are all
    written, as sort_bed_file and the TSV writers do, so a failed run leaves no part
    of a BED under the name of a whole one, and the directory of path is created if
    it does not exist."""
    with fileOps.AtomicFileCreate(path) as tmp_path:
        with pipettor.Popen(_bed_sort_cmds(path), mode='w', stdout=tmp_path) as fh:
            yield fh

def sort_bed_file(path):
    "Sort a BED that is already written, leaving it in the same place."
    cmds = _bed_sort_cmds(path)
    if fileOps.isCompressed(path):
        cmds.insert(0, fileOps.decompressCmd(path) + [path])
        stdin = None
    else:
        stdin = path
    with fileOps.AtomicFileCreate(path) as tmp_path:
        pipettor.run(cmds, stdin=stdin, stdout=tmp_path)


def vcf_contig_order(header):
    """Each contig's number in the order the header declares them, which tools reading
    a VCF check it against, rather than by name, which puts chr10 before chr2"""
    return {line.id: num for num, line in enumerate(header.get_lines('contig'))}


class VcfSortKey(NamedTuple):
    "a VCF record's position, ordered by the contig order the header declares"
    contig_order: int
    chrom: str
    pos: int


def _vcf_sort_key(order, record):
    return VcfSortKey(order.get(record.CHROM, len(order)), record.CHROM, record.POS)


def write_vcf(path, header, records):
    """Write VCF records, under the name compressed_path gives, with a tabix index
    beside a compressed one.  The records must already be in the order the header
    declares the contigs, which is checked as they are written: tabix rejects a file
    that is not.  The caller streams them, rather than building the whole genome's
    records into a list and a sorted copy of it."""
    # imported here rather than at module scope, so that a FLAIR install missing
    # this package still runs every other subcommand
    import vcfpy
    out_path = compressed_path(path)
    order = vcf_contig_order(header)
    # written under a temporary name and installed complete, as every other output
    # is: a run stopped while writing left a truncated VCF under its final name,
    # which a reader takes as the whole of it
    with fileOps.AtomicFileCreate(out_path) as tmp_path:
        with vcfpy.Writer.from_path(tmp_path, header) as writer:
            _write_vcf_records(writer, order, records, out_path)
    # of the installed file: tabix names the index from the file it reads
    if fileOps.isCompressed(out_path):
        pysam.tabix_index(out_path, preset='vcf', force=True)
    return out_path


def _write_vcf_records(writer, order, records, out_path):
    "write the records, stopping on the first that is out of order"
    previous = None
    for record in records:
        key = _vcf_sort_key(order, record)
        if (previous is not None) and (key < previous):
            raise FlairError(f"{out_path}: {record.CHROM}:{record.POS} comes after "
                             f"{previous.chrom}:{previous.pos}, "
                             "so the records are not in the order the VCF header declares the contigs; "
                             "sort them before calling write_vcf, and give it regions that do not overlap")
        writer.write_record(record)
        previous = key


def write_sorted_vcf(path, header, records):
    """Write VCF records in position order, under the name compressed_path gives, with
    a tabix index beside a compressed one.  Sorts them first: use write_vcf where the
    caller can produce them in order, since this keeps them all in memory twice."""
    order = vcf_contig_order(header)
    return write_vcf(path, header, sorted(records, key=lambda rec: _vcf_sort_key(order, rec)))
