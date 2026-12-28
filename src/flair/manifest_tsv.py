"""The sample manifest that flair quantify and flair spliceevents take.

Columns, in order:

  sample_id    the sample's name, named once in the manifest
  condition    the condition it was assigned
  batch        the batch it was assigned
  bam          its reads aligned to the genome, a sorted and indexed BAM

flair spliceevents also takes a two column form, the sample id and its BAM, which
assigns no condition or batch: a row of that form has None for both, and
has_conditions is False.  Every row of one manifest has the same columns.

The file has no header, so the columns are positional and this module is where
their order is stated.  Blank lines and lines beginning with '#' are not rows
(io_utils.read_manifest_rows), which is how a manifest may name its columns in a
comment.
"""
from collections import namedtuple
from flair.sample_info_tsv import SampleInfo

MANIFEST_COLUMNS = ('sample_id', 'condition', 'batch', 'bam')

# the column counts of the two forms, the four column one of flair quantify and
# the two column one that names no condition or batch
WITH_CONDITIONS_COLUMNS = 4
SAMPLE_AND_BAM_COLUMNS = 2


class ManifestSample(namedtuple('ManifestSample', MANIFEST_COLUMNS)):
    "one sample of a manifest, its condition and batch None in the two column form"
    __slots__ = ()

    @classmethod
    def from_row(cls, row):
        "a manifest row of either form, as read_manifest_rows gives it"
        if len(row) == SAMPLE_AND_BAM_COLUMNS:
            sample_id, bam = row
            return cls(sample_id, None, None, bam)
        sample_id, condition, batch, bam = row
        return cls(sample_id, condition, batch, bam)

    @property
    def has_conditions(self):
        "was this sample assigned a condition and a batch"
        return self.condition is not None

    def sample_info(self):
        "the SampleInfo written beside a counts matrix, for a sample assigned a condition"
        return SampleInfo(self.sample_id, self.condition, self.batch)
