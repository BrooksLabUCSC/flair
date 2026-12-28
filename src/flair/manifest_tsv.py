"""The sample manifest that flair quantify and flair spliceevents take, a TSV read
as the other tables of a run are (pycbio.tsv).

Columns, in order:

  sample_id    the sample's name, named once in the manifest
  condition    the condition it was assigned
  batch        the batch it was assigned
  bam          its reads aligned to the genome, a sorted and indexed BAM

flair spliceevents also takes a two column form, sample_id and bam, which assigns
no condition or batch: a sample of that form has None for both, and has_conditions
is False.  flair quantify takes the four column form alone, since it writes the
condition and the batch of every counts column.

The header names the columns, so which form a manifest is in is read from it rather
than counted, and every row of one manifest has the same columns.  As in the other
tables, the header may begin with '#'.  After it, blank lines and lines beginning
with '#' are not rows, which is how a sample is commented out.
"""
import os
from collections import namedtuple
from flair import FlairInputDataError
from flair.pycbio.sys import fileOps
from flair.pycbio.tsv import TsvReader, TsvError
from flair.run_checks import check_sample_name
from flair.sample_info_tsv import SampleInfo

MANIFEST_COLUMNS = ('sample_id', 'condition', 'batch', 'bam')

# the columns of the two forms, the four column one of flair quantify and the two
# column one that assigns no condition or batch
WITH_CONDITIONS_COLUMNS = MANIFEST_COLUMNS
SAMPLE_AND_BAM_COLUMNS = ('sample_id', 'bam')


class ManifestSample(namedtuple('ManifestSample', MANIFEST_COLUMNS)):
    "one sample of a manifest, its condition and batch None in the two column form"
    __slots__ = ()

    @classmethod
    def from_row(cls, row, columns):
        "a row of a manifest of those columns, as ManifestReader reads it"
        if columns == SAMPLE_AND_BAM_COLUMNS:
            return cls(row.sample_id, None, None, row.bam)
        return cls(row.sample_id, row.condition, row.batch, row.bam)

    @property
    def has_conditions(self):
        "was this sample assigned a condition and a batch"
        return self.condition is not None

    def sample_info(self):
        "the SampleInfo written beside a counts matrix, for a sample assigned a condition"
        return SampleInfo(self.sample_id, self.condition, self.batch)


def _data_lines(fh):
    "the header, then the lines after it that are rows rather than blank or commented"
    for lineno, line in enumerate(fh, 1):
        if (lineno == 1) or ((line.strip() != '') and not line.startswith('#')):
            yield line


class ManifestReader(TsvReader):
    """Reads a sample manifest, checking that its header names one of the two forms.
    Iterating yields ManifestSample."""

    def __init__(self, manifest_tsv):
        # opened here rather than by TsvReader, since the rows it reads are the lines
        # of this file that are not blank or commented
        self._manifest_fh = fileOps.opengz(manifest_tsv)
        try:
            super().__init__(manifest_tsv, inFh=_data_lines(self._manifest_fh), defaultColType=str)
            self._columns = self._checked_columns(manifest_tsv)
        except TsvError as ex:
            # the only TSV error reading a header from an open file: it had no lines
            self.close()
            raise FlairInputDataError(
                f"{manifest_tsv}: manifest is empty; its first line names its columns, "
                f"{'\t'.join(WITH_CONDITIONS_COLUMNS)}") from ex
        except Exception:
            self.close()
            raise

    def _checked_columns(self, manifest_tsv):
        "the columns of the form this manifest is in"
        found = tuple(self.columns)
        if found not in (SAMPLE_AND_BAM_COLUMNS, WITH_CONDITIONS_COLUMNS):
            raise FlairInputDataError(
                f"{manifest_tsv}: a manifest's first line names its columns, "
                f"{'\t'.join(WITH_CONDITIONS_COLUMNS)}, or {'\t'.join(SAMPLE_AND_BAM_COLUMNS)} for "
                f"flair spliceevents; this one names: {', '.join(found)}")
        return found

    def close(self):
        super().close()
        if self._manifest_fh is not None:
            self._manifest_fh.close()
            self._manifest_fh = None

    def __iter__(self):
        try:
            for row in super().__iter__():
                yield ManifestSample.from_row(row, self._columns)
        except TsvError as ex:
            raise FlairInputDataError(
                f'{self.fileName}:{self.lineNum}: a manifest row has a field for each column its first line '
                f"names, {', '.join(self._columns)}, separated by tabs rather than spaces") from ex


def _check_sample(sample, manifest_tsv):
    "one manifest row: a name usable in the files it is written into, and its BAM there"
    check_sample_name(sample.sample_id, where=f'{manifest_tsv}: sample')
    for column, value in zip(sample._fields, sample):
        if value == '':
            raise FlairInputDataError(f'{manifest_tsv}: sample {sample.sample_id}: its {column} column is '
                                      'empty; every column of a manifest row has a value')
    if not os.path.exists(sample.bam):
        raise FlairInputDataError(f'{manifest_tsv}: sample {sample.sample_id}: bam file {sample.bam} does not exist')


def _check_named_once(samples, manifest_tsv):
    "a sample is named by one row, the files of a run being named for it"
    names = [sample.sample_id for sample in samples]
    duplicated = sorted({name for name in names if names.count(name) > 1})
    if duplicated:
        raise FlairInputDataError(f'{manifest_tsv}: samples named more than once: {", ".join(duplicated)}')


def _check_has_conditions(samples, manifest_tsv):
    "the two column form, which flair quantify does not take"
    if not samples[0].has_conditions:
        raise FlairInputDataError(
            f'{manifest_tsv}: flair quantify takes a manifest of '
            f"{'\t'.join(WITH_CONDITIONS_COLUMNS)}: it writes the condition and the batch of every "
            'counts column')


def read_manifest(manifest_tsv, *, require_conditions=False):
    """A manifest's samples, each checked: named once, named usably, every column
    given, and its BAM there.  require_conditions rejects the two column form."""
    with ManifestReader(manifest_tsv) as reader:
        samples = list(reader)
    if len(samples) == 0:
        raise FlairInputDataError(f'{manifest_tsv}: manifest has no samples')
    if require_conditions:
        _check_has_conditions(samples, manifest_tsv)
    _check_named_once(samples, manifest_tsv)
    for sample in samples:
        _check_sample(sample, manifest_tsv)
    return samples
