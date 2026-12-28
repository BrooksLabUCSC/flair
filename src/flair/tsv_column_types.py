"""Column converters and header parsing shared by the flair TSV formats.

A converter is the (parse, format) pair a typeMap entry takes, so a column whose
text contains several values is a list on the row and is joined again on write.
Callers then never split or join a column themselves, and the separator is
stated once, here and in the format that uses it.
"""
import csv

from flair import FlairInputDataError, PosRange
from flair.pycbio.sys import fileOps


def _joined(values, sep):
    """The values of a list column, joined.  A plain string is rejected rather than
    joined character by character, which wrote GENEA as G,E,N,E,A."""
    if isinstance(values, str):
        raise FlairInputDataError(f"a list column was given the string {values!r}; it takes a list or "
                                  f"tuple, whose values are joined with {sep!r}")
    return sep.join(str(value) for value in values)

def separated_list_type(sep):
    "a column of strings joined by sep; the row contains the list of them"
    return (lambda value: [] if value == '' else value.split(sep),
            lambda values: _joined(values, sep))

def separated_int_list_type(sep):
    "the same for a column whose values are numbers"
    return (lambda value: [] if value == '' else [int(v) for v in value.split(sep)],
            lambda values: _joined(values, sep))


def _format_count(value):
    """a count is summed as a float, so 3.0 is written 3, the integer that is read
    back.  A value that is not a whole number is an error: the column is read as an
    integer, and rounding it would write a count no row of the run's input has"""
    if value != int(value):
        raise FlairInputDataError(f"a count column was given {value!r}, which is not a whole "
                                  "number; the column is read back as an integer")
    return str(int(value))


# a read count: parsed as an integer and written as one
countType = (int, _format_count)


# comma separated, the usual case: read names, isoform ids, filter tags
commaListType = separated_list_type(',')

# '; ' separated, used where the values themselves contain commas
semicolonSpaceListType = separated_list_type('; ')

# ';' separated counts, used by the columns that pack a pair of counts into one
# field
semicolonIntListType = separated_int_list_type(';')

# comma separated start-end ranges, as junctions or read ends; the row contains a tuple
# of (start, end) pairs
def _parse_range(pair):
    "one start-end range of a range list column"
    bounds = pair.split('-')
    if len(bounds) != 2:
        raise FlairInputDataError(f"a range list column has {pair!r}, which is not a "
                                  "start-end pair of coordinates")
    start, end = bounds
    return PosRange(int(start), int(end))


def _parse_ranges(value):
    return () if value == '' else tuple(_parse_range(pair) for pair in value.split(','))


rangeListType = (_parse_ranges, lambda ranges: ','.join(f'{start}-{end}' for start, end in ranges))


def read_header_columns(tsv):
    """The column names of a TSV, for a format whose columns are not known until the
    file is open, such as one with a column per sample.  Read through csv, as
    TsvReader reads it: a name containing a quote is written quoted, and splitting the
    line on tabs gave a name the readers of the same file do not have."""
    with fileOps.opengz(tsv) as fh:
        row = _first_csv_row(fh)
    if row is None:
        raise FlairInputDataError(f"{tsv}: file is empty, expected a header line")
    return row


def _first_csv_row(fh):
    "the first row of an open TSV, its UCSC style leading # taken off, None when empty"
    for row in csv.reader(fh, dialect=csv.excel_tab):
        # the leading # of a UCSC style header is not part of the name, as
        # TsvReader._dehashHeader also takes it, with the space that can follow
        if (len(row) > 0) and row[0].startswith('#'):
            row[0] = row[0][1:].strip()
        return row
    return None
