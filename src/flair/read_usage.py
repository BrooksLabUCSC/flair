"""Recording why a run used what it was given, or did not: BrooksLabUCSC/flair#739.

A stage is a point where a subcommand can discard what it is given.  Each one records
what it was given, ENTERED, what it passed on, LEFT, and the reason for each item in
between.  The whole vocabulary of stages and reasons is here rather than at the call
sites, so that two sites counting one discard name it alike.

A worker counts into its own ReadUsage and writes it, since the workers are forked;
the parent sums the files with combine_usage_files and writes the run's table.  The
design is dev/design/read-usage-accounting.md.
"""
import os
from collections import namedtuple
from flair.read_discards_tsv import ReadDiscardsReader, ReadDiscardsWriter
from flair.read_usage_tsv import ReadUsageReader, ReadUsageWriter

# what is counted.  An intake stage counts alignments, since a read has several and
# the secondary and supplementary ones are left out there; every stage after it counts
# reads, each of which reached it as one primary alignment
ALIGNMENT = 'alignment'
READ = 'read'
ISOFORM = 'isoform'
GENE = 'gene'
EVENT = 'event'

# the rows counting what a stage was given and what it passed on, rather than a reason
ENTERED = 'entered'
LEFT = 'left'

# flair transcriptome and flair spliceevents: the alignments a region was read from
# (read_processing.should_process_read).  An alignment fails at the first of these, so
# the reason recorded is the first that applies, not every one that would.  A secondary
# or supplementary alignment dropped here is not a read dropped: the read is counted
# through its primary alignment
INTAKE = 'intake'
LOW_QUALITY = 'low_quality'
SECONDARY_ALIGNMENT = 'secondary_alignment'
SUPPLEMENTARY_ALIGNMENT = 'supplementary_alignment'
WRONG_REFERENCE = 'wrong_reference'
OUTSIDE_REGION = 'outside_region'

# flair transcriptome and flair spliceevents: splice junction correction
# (read_correction)
CORRECTION = 'correction'
JUNCTION_CORRECTION_FAILED = 'junction_correction_failed'
SINGLE_EXON_NOT_KEPT = 'single_exon_not_kept'

# flair quantify: the alignments a batch of genes was read from (flair_quantify).
# in_an_earlier_batch and counted_for_a_fusion are not reads dropped: another batch,
# or count_fusions, counts them
BATCH_INTAKE = 'batch_intake'
NO_SEQUENCE = 'no_sequence'
OVER_NO_ISOFORM = 'over_no_isoform'
COUNTED_FOR_A_FUSION = 'counted_for_a_fusion'
IN_AN_EARLIER_BATCH = 'in_an_earlier_batch'

# flair quantify: the reads given an isoform from their genome alignment, the rest
# going to the realignment (flair_quantify.batch_reads)
DIRECT_ASSIGNMENT = 'direct_assignment'
NO_SINGLE_EXON_ISOFORM = 'no_single_exon_isoform'
REALIGNED = 'realigned'

# flair transcriptome and flair quantify: the reads aligned to transcript sequences
# (count_sam_transcripts)
REALIGNMENT = 'realignment'
UNMAPPED = 'unmapped'
ANTISENSE = 'antisense'
# no first-pass isoform has the read's junction chain, nor one the chain is a part
# of, so there is nothing for it to be realigned to (direct_assignment)
NO_ISOFORM_FITS = 'no_isoform_fits'
CLIPPING_BEYOND_GENOMIC = 'clipping_beyond_genomic'
EXCESS_CLIPPING = 'excess_clipping'
NO_TRANSCRIPT_PASSED = 'no_transcript_passed'

# why each of a read's alignments to a transcript was left out, which is a finer
# granularity than the reason the read ended at: a read has one row, and these are
# counted into its detail, since one row per alignment would not count as reads
LARGE_INDEL = 'large_indel'
NOT_FULL_LENGTH = 'not_full_length'
FAILED_SPLICE_CHECK = 'failed_splice_check'
ALIGNMENT_OUTCOMES = (LARGE_INDEL, NOT_FULL_LENGTH, FAILED_SPLICE_CHECK,
                      EXCESS_CLIPPING, ANTISENSE, UNMAPPED)


def alignments_label(outcomes):
    """what became of a read's alignments to transcripts, for the detail of the read's
    own row: the outcomes counted, most of them first"""
    if not outcomes:
        return ''
    total = sum(outcomes.values())
    named = ', '.join(f'{count} {outcome}' for outcome, count in
                      sorted(outcomes.items(), key=lambda kv: (-kv[1], kv[0])))
    return f'{total} transcript alignment' + ('' if total == 1 else 's') + ': ' + named


# flair transcriptome: the corrected reads grouped by junction chain and by overlap,
# and the groups given a gene.  Counted in reads, a group being dropped with them
GROUPING = 'grouping'
STRAND_UNRESOLVED = 'strand_unresolved'
INTERNALLY_PRIMED = 'internally_primed'
# flair spliceevents: an unspliced read that is a fragment of no annotated gene's
# first or last exon, which is all it can be counted for without junctions
NOT_A_TERMINAL_EXON_FRAGMENT = 'not_a_terminal_exon_fragment'

# flair transcriptome: the candidate isoforms built from the groups, each group giving
# an isoform for each of its end variants
CANDIDATE_ISOFORMS = 'candidate_isoforms'
SUPPORT_BELOW_THRESHOLD = 'support_below_threshold'

# flair transcriptome: the subsets the isoform filtering removed, reconsidered once
# the isoforms that contain them have their final support (promote_backup_subsets).
# A subset put back was counted and named as dropped by the isoform filtering, and
# restored states so
BACKUP_SUBSETS = 'backup_subsets'
RESTORED = 'restored'
SUPERSET_REPORTED = 'superset_reported'

# flair transcriptome: the reported isoforms, filtered on the support the realignment
# counted for each of them, which is the last of the run's filters
FINAL_SUPPORT = 'final_support'

# flair fusion: the chimeric reads, those whose alignment is in pieces in more than
# one place.  The stage counts those reads rather than every read of the input: a read
# aligned in one piece is no candidate for a fusion and is not counted here
CHIMERA_INTAKE = 'chimera_intake'
FOLDBACK = 'foldback'

# flair fusion: the chimeric reads grouped into fusions by the genes of their pieces,
# each fusion then filtered as a whole
FUSION_GROUPING = 'fusion_grouping'
NOT_A_FUSION_CANDIDATE = 'not_a_fusion_candidate'
BELOW_MIN_SUPPORT = 'below_min_support'
TOO_MANY_PARTNERS = 'too_many_partners'
NO_FUSION_CALLED = 'no_fusion_called'

# flair isoalleles: the reads flair quantify assigned to a gene's isoforms, grouped
# by haplotype and somatic set.  Each gene's variants excluded for too little normal
# depth are not counted here: OUTPUT.isoalleles.excluded.tsv names each of them
ALLELE_GROUPING = 'allele_grouping'
NOT_IN_THE_BAM = 'not_in_the_bam'

# flair diffexp: the genes and isoforms of the counts matrix, those with too few
# reads left untested rather than tested and reported as not significant
EXPRESSION_FILTERING = 'expression_filtering'
BELOW_MIN_EXPRESSION = 'below_min_expression'

# flair diffsplice: the alternative splicing events of each type, those DRIMSeq's
# dmFilter left untested.  A stage per event type, since an event of one type is not
# of another and a reader asks about one of them
DRIMSEQ_FILTERING = 'drimseq_filtering'
FILTERED_BY_DRIMSEQ = 'filtered_by_drimseq'
DRIMSEQ_EVENT_TYPES = ('es', 'alt5', 'alt3', 'ir')


def drimseq_stage(event):
    "the stage of one alternative splicing event type's DRIMSeq filtering"
    return f'{DRIMSEQ_FILTERING}_{event}'


# flair combine: the samples' isoforms of one junction chain, combined into the
# isoforms of the combined transcriptome.  Counted in the samples' isoforms, and in
# the reads supporting them, so that what is left is how much of the input the
# combined transcriptome represents
COMBINING = 'combining'

# flair transcriptome: the candidates compared with each other.  An isoform dropped
# here takes its reads with it, so the reads it contained are counted as well, under
# the same reason
ISOFORM_FILTERING = 'isoform_filtering'
IN_A_TERMINAL_EXON = 'in_a_terminal_exon'
CONTAINED_OR_LOW_EXPRESSION = 'contained_or_low_expression'
SUBSET_OF_ANOTHER_ISOFORM = 'subset_of_another_isoform'


# the reasons that name no read.  A handoff is not a read dropped: the read is
# counted by the stage or the program these pass it to.  superset_reported restates a
# loss the isoform filtering counted and named already, so naming it again would name
# one read twice
HANDOFF_REASONS = (REALIGNED, IN_AN_EARLIER_BATCH, COUNTED_FOR_A_FUSION, RESTORED)
UNNAMED_REASONS = HANDOFF_REASONS + (SUPERSET_REPORTED,)

# what a run's table is named, after its output file name base
READ_USAGE_SUFFIX = '.read_usage.tsv'

# and the file naming each read it did not use, written only when requested
READ_DISCARDS_SUFFIX = '.read_discards.tsv'

# the stages in the order a table lists them.  A run uses the stages of its own
# subcommand, so these are not the stages of any one run
# flair transcriptome filters its candidates before counting reads for what is left,
# and flair quantify realigns the reads it could not assign from their genome
# alignment; a run uses its own stages, so one order covers both
STAGE_ORDER = (INTAKE, CORRECTION, GROUPING, CANDIDATE_ISOFORMS, CHIMERA_INTAKE,
               FUSION_GROUPING, BATCH_INTAKE, DIRECT_ASSIGNMENT, ISOFORM_FILTERING,
               REALIGNMENT, BACKUP_SUBSETS, FINAL_SUPPORT, COMBINING,
               ALLELE_GROUPING, EXPRESSION_FILTERING,
               *(f'{DRIMSEQ_FILTERING}_{event}' for event in DRIMSEQ_EVENT_TYPES))


# one row of the table, the count of a (stage, reason, unit, gene) within a sample and
# a region
UsageRow = namedtuple('UsageRow', ('sample', 'region', 'stage', 'reason', 'unit', 'count', 'gene'))

# one row of the file naming the reads, the read and why it went no further.  aln is
# which alignment of the read it is, where the stage counts alignments
DiscardRow = namedtuple('DiscardRow', ('read', 'aln', 'sample', 'region', 'stage', 'reason', 'detail'))


def _stage_index(stage):
    return STAGE_ORDER.index(stage) if stage in STAGE_ORDER else len(STAGE_ORDER)


def ordered_rows(rows):
    """The rows grouped by sample and region, each group in the order it was first
    counted, which for the combined tables of a run's workers is the order of its
    regions.  Within a group the stages run in the order of STAGE_ORDER, a stage not
    named there after them in the order it was first counted, and each stage's rows
    run from what entered it, through its reasons in that same order, to what left
    it."""
    group_first, stage_first, reason_first = {}, {}, {}
    for i, row in enumerate(rows):
        group_first.setdefault((row.sample, row.region), i)
        stage_first.setdefault((row.sample, row.region, row.stage), i)
        reason_first.setdefault((row.sample, row.region, row.stage, row.reason), i)

    def row_key(row):
        group = (row.sample, row.region)
        within_stage = {ENTERED: 0, LEFT: 2}.get(row.reason, 1)
        return (group_first[group], _stage_index(row.stage), stage_first[group + (row.stage,)],
                within_stage, reason_first[group + (row.stage, row.reason)], row.unit, row.gene)
    return sorted(rows, key=row_key)


def isoform_label(isoform):
    """An isoform named for a person, for the detail of a discard: its place and how
    many junctions it has.  Its name is a hash of its structure, and an isoform
    dropped never reaches the ids a run reports, so neither names it to a reader.

    An isoform grouped by junction chain alone has no ends until they are clustered,
    and is named by its chromosome and its junctions."""
    juncs = len(isoform.juncs)
    count = 'single exon' if juncs == 0 else plural_junctions(juncs)
    if isoform.start is None or isoform.end is None:
        where = f'{isoform.chrom}:{isoform.juncs[0].start}' if juncs else isoform.chrom
        return f'{where}, ends not yet clustered, {count}'
    return f'{isoform.chrom}:{isoform.start}-{isoform.end}, {count}'


def plural_junctions(juncs):
    return f'{juncs} junction' + ('' if juncs == 1 else 's')


def region_name(region):
    "a region as the table names it, and an empty name for a stage that has none"
    return '' if region is None else f'{region.name}:{region.start}-{region.end}'


class ReadUsage:
    """The counts of one worker, or of a whole run with no workers.  Counted under one
    sample and one region, which the rows this writes name."""

    def __init__(self, sample=None, region=None, discards=None, item_unit=READ):
        """discards is a ReadDiscardsWriter to name each discarded read in, or None to
        count without naming, which keeps nothing per read.  item_unit is what the
        stages after an intake count: reads, or alignments where a run keeps the
        supplementary alignments and takes each of them through on its own."""
        self.sample = sample if sample is not None else ''
        self.region = region if isinstance(region, str) else region_name(region)
        self.item_unit = item_unit
        # (stage, reason, unit, gene) -> count, in the order the run met them, which
        # is the order the rows are written in
        self._counts = {}
        self._discards = discards

    def count(self, stage, reason, count=1, *, unit=None, gene=None):
        "add to the count of one reason in one stage; a reason that never applied is no row"
        if count:
            self._add(stage, reason, count, unit or self.item_unit, gene)

    def _add(self, stage, reason, count, unit, gene):
        key = (stage, reason, unit, gene if gene is not None else '')
        self._counts[key] = self._counts.get(key, 0) + count

    def _name(self, stage, reason, read, detail, aln):
        """name one discarded read, where the run requested the names.  A reason that
        passes the read on rather than dropping it names nothing: the read is counted
        by the stage or the program it goes to."""
        if self._discards is not None and reason not in UNNAMED_REASONS:
            self._discards.writeRow(DiscardRow(read, aln, self.sample, self.region,
                                               stage, reason, str(detail)))

    def discard(self, stage, reason, read, detail='', *, unit=None, aln=''):
        """One read a stage went no further with: counted, and named in the discards
        file where the run requested one.  The read is named once, for the reason it
        ended at.  An intake stage counts the alignment rather than the read, since
        the read may be counted through another of its alignments, and aln states which
        alignment the row is of."""
        self._add(stage, reason, 1, unit or self.item_unit, None)
        self._name(stage, reason, read, detail, aln)

    def discard_reads(self, stage, reason, read_names, detail=''):
        """Several reads a stage went no further with at once, such as the reads of a
        group dropped as a whole: counted together and named one by one"""
        read_names = list(read_names)
        if not read_names:  # a reason that never applied is no row, as in count
            return
        self._add(stage, reason, len(read_names), self.item_unit, None)
        for name in read_names:
            self._name(stage, reason, name, detail, '')

    def discard_count(self, stage, reason, count, names=None, detail=''):
        """Several a stage went no further with, counted together, and named one by one
        where the run requested the names.  names is called only then, for a caller
        whose names cost something to collect."""
        if not count:
            return
        self._add(stage, reason, count, self.item_unit, None)
        if self._discards is not None and names is not None:
            for name in names():
                self._name(stage, reason, name, detail, '')

    def add_discards(self, rows):
        "discards named by a child program, written with this one's sample and region"
        if self._discards is not None:
            for row in rows:
                self._discards.writeRow(DiscardRow(row.read, row.aln, self.sample, self.region,
                                                   row.stage, row.reason, row.detail))

    def names_reads(self):
        "whether this one names the reads it discards as well as counting them"
        return self._discards is not None

    def entered(self, stage, count, *, unit=None):
        """what a stage was given, counted in the unit the stage is about.  A row even
        at zero, so that a stage which ran states both of its ends"""
        self._add(stage, ENTERED, count, unit or self.item_unit, None)

    def left(self, stage, count, *, unit=None):
        "what a stage passed on, in the same unit as what entered it, a row even at zero"
        self._add(stage, LEFT, count, unit or self.item_unit, None)

    def discarded(self, stage, reason, isoform):
        """an isoform a stage dropped, and the reads it contained, which the run
        drops with it and which are named under the isoform"""
        self.count(stage, reason, 1, unit=ISOFORM)
        self.discard_reads(stage, reason, (read.name for read in isoform.reads),
                           detail=isoform_label(isoform))

    def add_rows(self, rows):
        """Add counts made elsewhere, such as in a worker whose results come back as
        objects rather than files.  The rows' own sample and region are left out: they
        are this one's."""
        for row in rows:
            self._add(row.stage, row.reason, row.count, row.unit, row.gene or None)

    def add_usage_file(self, read_usage_tsv):
        """Add the counts of a child program, which names no sample and no region of
        its own: they are this one's, which the program that ran the child has."""
        for row in ReadUsageReader(read_usage_tsv):
            self.count(row.stage, row.reason, row.count, unit=row.unit, gene=row.gene or None)

    def reasons_counted(self, stage, unit=None):
        "how many a stage counted under its reasons, apart from its entered and left"
        unit = unit or self.item_unit
        return sum(count for (a_stage, reason, a_unit, _), count in self._counts.items()
                   if a_stage == stage and a_unit == unit and reason not in (ENTERED, LEFT))

    def rows(self):
        """the counts as rows, the stages in the order of STAGE_ORDER and each stage's
        rows from what entered it, through its reasons, to what left it"""
        return ordered_rows([UsageRow(self.sample, self.region, stage, reason, unit, count, gene)
                             for (stage, reason, unit, gene), count in self._counts.items()])

    def write(self, read_usage_tsv, *, write_header=True):
        with ReadUsageWriter(read_usage_tsv, writeHeader=write_header) as writer:
            for row in self.rows():
                writer.writeRow(row)


def _summed_rows(rows):
    """the rows with those of one sample, region, stage, reason, unit and gene summed,
    in the order they first appear"""
    summed = {}
    for row in rows:
        key = (row.sample, row.region, row.stage, row.reason, row.unit, row.gene)
        summed[key] = summed.get(key, 0) + row.count
    return [UsageRow(sample, region, stage, reason, unit, count, gene)
            for (sample, region, stage, reason, unit, gene), count in summed.items()]


def combine_usage_files(read_usage_tsvs, missing_ok=False):
    """The rows of the workers' tables, summed and ordered as one table's rows are.
    With missing_ok, a file that is absent counts as no rows, for a caller whose
    workers reuse an intermediate of an earlier run that wrote no table."""
    rows = []
    present = [path for path in read_usage_tsvs if os.path.exists(path)] if missing_ok else read_usage_tsvs
    for read_usage_tsv in present:
        rows.extend(UsageRow(row.sample, row.region, row.stage, row.reason,
                             row.unit, row.count, row.gene)
                    for row in ReadUsageReader(read_usage_tsv))
    return ordered_rows(_summed_rows(rows))


def combine_discard_files(read_discards_tsv, read_discards_tsvs, missing_ok=False):
    """The workers' named discards as one file, joined rather than summed: a row is
    one read, and the workers' rows are of different reads.  With missing_ok, a file
    that is absent counts as no rows, as in combine_usage_files."""
    present = [path for path in read_discards_tsvs if os.path.exists(path)] if missing_ok else read_discards_tsvs
    with ReadDiscardsWriter(read_discards_tsv) as writer:
        for path in present:
            for row in ReadDiscardsReader(path):
                writer.writeRow(DiscardRow(row.read, row.aln, row.sample, row.region,
                                           row.stage, row.reason, row.detail))


def write_usage_rows(read_usage_tsv, rows):
    with ReadUsageWriter(read_usage_tsv) as writer:
        for row in rows:
            writer.writeRow(row)
