# Major user-visible changes

## [v3.x.xx]
* General
  * Output files are named consistently: lowercase, dots between the parts of a
    name, underscores within a part, plural `isoforms` wherever a file is about
    isoforms, and every counts matrix naming what it counts.  The renames, by
    module:

    | module | was | is |
    |---|---|---|
    | transcriptome | `OUT.isoform.counts.tsv` | `OUT.isoforms.counts.tsv` |
    | transcriptome | `OUT.isoform.read.map.tsv` | `OUT.isoforms.read.map.tsv` |
    | combine | `OUT.combined.isoform.counts.tsv` | `OUT.combined.isoforms.counts.tsv` |
    | combine | `OUT.combined.isoform.map.tsv` | `OUT.combined.isoforms.map.tsv` |
    | combine | `OUT.combined.gene.map.tsv` | `OUT.combined.genes.map.tsv` |
    | quantify | `OUT.counts.tsv` | `OUT.isoforms.counts.tsv` |
    | quantify | `OUT.tpm.tsv` | `OUT.isoforms.cpm.tsv` |
    | quantify | `OUT.sample_info.tsv` | `OUT.isoforms.sample_info.tsv` |
    | quantify | `OUT.SAMPLE.read.map.tsv` | `OUT.isoforms.SAMPLE.read.map.tsv` |
    | fusion | `OUT.fusions.isoform.counts.tsv` | `OUT.fusions.isoforms.counts.tsv` |
    | fusion | `OUT.fusions.isoform.read.map.tsv` | `OUT.fusions.isoforms.read.map.tsv` |
    | fusion | `OUT.prelimfusions.bed` | `OUT.fusions.prelim.bed` |
    | fusion | `OUT.genomealigned.chim.bam` | `OUT.genome_aligned.chim.bam` |
    | fusion | `OUT.transcriptomealigned.chim.bam` | `OUT.transcriptome_aligned.chim.bam` |
    | fusion | `OUT.syntheticAligned.*` | `OUT.synthetic_aligned.*` |
    | fusion | `OUT-syntheticFusionGenome.fa` | `OUT.synthetic_fusion_genome.fa` |
    | fusion | `OUT-syntheticReferenceAnno.gtf` | `OUT.synthetic_reference_anno.gtf` |
    | fusion | `OUT-syntheticBreakpointLoc.bed` | `OUT.synthetic_breakpoint_loc.bed` |
    | spliceevents | `OUT.spliceevents.PSIjunc.tsv` | `OUT.spliceevents.psi_junc.tsv` |
    | spliceevents | `OUT.spliceevents.PSItot.tsv` | `OUT.spliceevents.psi_tot.tsv` |
  * A subcommand or option name that an earlier release accepted is reported with
    the name that replaced it, instead of argparse's `unrecognized arguments`:
    `flair transcriptome --out_dir out` reports `--out_dir is now --output, a file
    name base rather than a directory`, and `flair collapse` reports that flair
    transcriptome builds transcript models from the aligned reads.  The old names
    are in no parser, so they are still not accepted, are not listed in the help,
    and do not make an abbreviation of a name that remains ambiguous.  They are
    listed in `src/flair/cli_retired.py`, with the standalone programs' old names,
    `bed_to_gtf --noCDS` and the three `count_sam_transcripts` options.
  * `--region` gives a region on the command line, wherever `--region_bed` takes a BED
    of them: flair transcriptome, flair spliceevents, flair_partition and
    identify_vars.  A region is written either one-based and closed, as a genome
    browser writes it, `chr12:25,205,001-25,210,000`, or zero-based and half-open, as
    a BED line, `chr12 25205000 25210000`.  The option may be repeated, and its
    regions are added to those of `--region_bed`.
  * flair transcriptome writes `OUT.regions.bed`, the regions it built transcripts in:
    with `--region`/`--region_bed`, the given regions after they were expanded over the
    reads and transcripts that overlap them.
  * flair spliceevents writes `OUT.spliceevents.regions.bed`, the regions it corrected
    reads in.  A `--region`/`--region_bed` region is now expanded over the reads that
    overlap it until nothing more overlaps, rather than once, so a gene's reads are all
    in one region however far they reach.
  * flair spliceevents corrects reads a cluster at a time, a cluster being the reads and
    annotated transcripts that overlap each other, from `flair_partition`, rather than
    cutting a chromosome in the intergenic gaps of the annotation, where reads crossed
    the cuts and their events past a cut were lost.  A cluster's reads are aligned to
    its own annotated transcripts, so results no longer depend on how the work is
    divided: `--partition_items`, which replaces `--partition` and groups clusters into
    tasks, gives the same tables at every setting, and 0 gives a task per chromosome.
    On A498's chr19, 328k reads and a GENCODE lift, this takes 48 seconds rather than
    72, reports every event row the intergenic cuts did, and adds the two rows they lost
    at a cut.  A `--region`/`--region_bed` region is expanded over the reads and the
    annotated transcripts that overlap it, rather than the reads alone, and a region
    with no reads or transcripts is reported and dropped.
  * `flair transcriptome --no_stringent` and `--no_check_splice` are removed, and
    passing either is an error that reports it (issue #706).  They let a read count
    toward an isoform it does not support, the first by dropping the requirement that
    the read be full-length on it, the second by dropping the check that it aligns
    accurately at the splice sites, which the rest of the module's logic requires.
  * flair transcriptome partitions the input into clusters of overlapping reads and
    annotated transcripts, and `--parallel_mode` is removed.  `bychrom` aligned a
    chromosome's reads to every transcript on it and `byregion` aligned a partition's
    to the partition's, so the two gave different isoforms: one of 2559 on A498's
    chr19, and six read counts.  A cluster contains every transcript its reads can reach,
    so the isoforms no longer depend on how the work is divided, and `--region` gives
    the whole-genome run's transcripts for the region.  bychrom was also the slower
    path: chr19 took 4m05s, against 49 seconds by cluster.  An isoform whose cluster
    has no annotated start codon now has no `productivity`, where a whole-chromosome
    partition would give it one from a gene megabases away.
  * `flair alleles` is removed, and `flair isoalleles` is rewritten.  Calling allele
    groups from the reads is replaced by haplotyping with an upstream tool, such as
    WhatsHap: `flair isoalleles` takes reads it haplotagged, its phased VCF and flair
    quantify's read maps, and splits each isoform's reads by haplotype, and in a tumor
    and normal pair by the somatic variants they have (from the tumor's calls, a
    somatic caller's, or `--variant`), with the sequence and protein of each group
    and a counts matrix of them.  Genes are processed in parallel batches, and the
    read maps are read by offset rather than loaded.
  * `flair quantify --compress` writes its read maps bgzipped, so they can be read by
    offset; they are still read by any gzip reader.
  * A plain-gzip read map is decompressed into a directory of its own, so that a
    tumor and normal pair whose maps have the same basename, as each sample's
    `flair.isoforms.read.map.tsv.gz` does, are read apart.  The second copy
    overwrote the first, and both indexes then read the second sample's rows at the
    first's offsets: reads were assigned to the wrong alleles and an isoform's row
    was dropped, with no error.
  * `diff_iso_usage` writes a `fisher_adj_pval` column, its Fisher p-values
    adjusted for the isoforms tested by Benjamini-Hochberg, after `fisher_pval`.
    `--min_expression` leaves isoforms of few reads in the two samples untested.
    Each isoform's other isoforms' counts are its gene's total less its own, rather
    than summed again per isoform, so genes and events of many isoforms are fast.
    `delta_PSI` is the difference of the two PSIs, taken before they are rounded to
    three places, rather than the difference of the rounded values, which was up to
    0.001 out: of PSIs 1/3 and 2/3 it is 0.333, not 0.334.  Its first two columns
    are `gene_id` and `isoform_id`, where they were `geneID` and `isoID`, and a
    p-value or a PSI that cannot be taken is an empty field, where it was `NA`:
    every FLAIR table writes an unknown value as an empty field.
  * `flair diffexp` and `diff_iso_usage` also read the counts of `flair
    spliceevents`, testing an event's alternatives as an isoform's usage within its
    gene.  diffexp runs DRIMSeq and its t-test alone on them, not DESeq2, and an
    event's `other` row counts toward the event but is not reported.  Conditions come from a sample info TSV beside
    the counts, as quantify writes one.
  * Isoform and gene ids are never split at an underscore.  `flair transcriptome`
    failed with a KeyError on an annotation whose transcript and gene ids both
    contain one, such as a GTF of HLA alleles; it now names the annotated transcripts
    it aligns reads to by transcript id alone.  `bed_to_gtf` rejects a BED not from
    flair unless given `--force`, which uses each name as its gene id too.
    `identify_gene_isoform`, `annotate_aaseq_with_uniprot`, the uninstalled
    `predict_aaseq_withvar.py` and `plot_isoform_usage --vcf` are gone.
  * fixed problems with some diffsplice_fishers_exact, and other
    auxiliary console script installs
  * flair now uses real subcommands, so `flair <subcommand> --help` and the
    subcommand list in `flair --help` describe what each one accepts.
  * The bigBed schema, `flair_bed.as`, declares `read_support` a `uint`, where it
    was a string that a genome browser filtered and sorted as text, so a filter of
    `read_support > 100` is now available on the bigBed.  `frac_support` and
    `pos_in_fusion` stay strings: each is empty where it is not computed, which a
    numeric bigBed field cannot be.
  * Command line documentation is generated from the programs themselves, so it
    can no longer drift from what they accept.  flair alleles and isoalleles are
    documented for the first time.
  * All subcommands now use the logging options; previously only flair align did.
  * A global option given after the subcommand is reported with the command written
    again, and the correction now keeps the option's value:
    `flair transcriptome --log-level DEBUG` reports
    `flair --log-level DEBUG transcriptome ...`, where it used to drop the DEBUG and
    name a correction that failed with `invalid validateLevel value: 'transcriptome'`.
  * `flair combine --manifest` reads its manifest as the other subcommands read
    theirs: blank lines and lines starting with `#` are skipped, a line names one
    isoform BED that must exist, the BEDs must differ, and a manifest naming none is
    an error.  A manifest with a comment or a trailing blank line used to report
    `isoform BED file does not exist:` with the comment or nothing after it, and an
    empty manifest wrote a full set of empty outputs and exited 0.
  * The sorted BED outputs are written under a temporary name and installed when the
    rows are all written, as the TSVs already were, so a failed run leaves no part of
    a BED under the name of a whole one.  A `-o` naming a directory that does not
    exist now creates it in every subcommand; `flair combine` used to fail there with
    a FileNotFoundError at its last step.
  * `flair diffsplice --batch` implies `--test`, as `--condition_a` does.  Without
    one of them the option was read and nothing was done with it.  `--batch` also
    now reports what to do when the samples compared are all in one batch, or each
    condition is in a batch of its own, where DRIMSeq stopped with
    `contrasts can be applied only to factors with 2 or more levels`.
  * `flair fusion --max_dist_to_tss` rejects a value below -1.  Such a value was
    taken as a real distance, which no fusion can be under, so the run reported no
    fusions and reported nothing; -1 remains the way to leave the distance unchecked.
  * Invalid input is reported as one line rather than a Python traceback: every
    installed command now reports errors this way, and the errors for mismatched
    annotation fasta and isoform names, alignments without AS or MD tags, and the
    option and input problems in junctions_from_sam and identify_vars state what to
    do about them.
  * `flair diffsplice` fails when a counts matrix isoform id has no record in
    `--isoform_bed`.  That combination used to produce empty results silently.
  * `flair diffexp` gained `--condition_a` and `--condition_b`, matching
    `flair diffsplice`.  `condition_a` is the reference that fold changes are
    measured against.
  * `flair diffexp` no longer fails in DESeq2 when a sample column name contains
    anything but letters, digits, dot and underscore, or starts with a digit.
    R was renaming those columns, so they stopped matching the formula matrix
    and SummarizedExperiment rejected the assay (#689).
  * `flair diffsplice` reports an error when no isoform in the BED is named in
    the counts matrix. It used to skip every isoform silently, writing empty
    alt3, alt5 and ir tables and an es table of zeros (#689).
  * A program flair runs that fails is now reported as one line with that program's
    own diagnostics, rather than a Python traceback of the flair code that started
    it.  The diagnostics were lost whenever the program ran in a worker process, which
    is every run at the default thread count.  The diffsplice event callers report
    their own errors this way too.
  * The annotation GTF is checked where each subcommand parses it: one with no
    transcripts, and one whose sequence names are not the genome's, are errors.  An
    annotation naming `CHR1` where the genome names `chr1` used to run to the end,
    with fewer isoforms and none of them named, and `flair combine -f` took any file
    at all.
  * A transcript or exon line with no `transcript_id` is reported as an input error
    naming the file and the line.  A GFF3, whose attributes are `ID=...;Parent=...`,
    matched none of the GTF attribute forms and failed with a Python traceback over a
    duplicate transcript id of `None`.
  * flair transcriptome, flair spliceevents and flair isoalleles check that each BAM
    they read by region has its index, as flair quantify checked its manifest's BAMs.
    An unindexed BAM used to fail in a worker as `samtools | samtools failed, its
    diagnostics are above`, with nothing above.
  * A counts matrix whose sample info file is missing is reported by naming the file
    that was looked for.  The message named the pre-3.1 `sample_condition_batch`
    column names as the remedy, which no matrix flair now writes uses.
  * flair combine, flair diffsplice and plot_isoform_usage report a file that is not a
    FLAIR isoform BED as flair quantify does, naming the columns it must have, rather
    than printing the pycbio exception and the row that failed.
  * `-o` names a file name base in every subcommand.  `flair diffexp` and
    `flair diffsplice` made a directory of that name and wrote their tables into it;
    each table is now written as `OUTPUT.<name>`, as every other subcommand writes
    its outputs.  `--overwrite_output` is gone with the directory, and reports that
    it is.
  * `--temp_dir` is accepted by every subcommand that writes temporary files,
    including `flair diffexp` and `flair diffsplice`, is never required, and defaults
    to `$TMPDIR`.  `--keep_intermediate` required it in `flair transcriptome` and
    `flair quantify` and was rejected with it in `flair spliceevents`; it now keeps
    the run's own directory, wherever that is, and the run reports the path.
  * `flair fusion` writes its intermediate files in a directory of the run's own, in
    `--temp_dir` or `$TMPDIR`, rather than beside the output, and `--keep_intermediate`
    keeps that directory and reports where it is, as the other subcommands do.  The
    chimeric reads bams and `OUTPUT.fusions.prelim.bed` are still beside the output,
    where a later run finds them.
  * Every output is written to a temporary file beside it and installed when it is
    complete, so an interrupted run leaves no partial output: the joined tables of
    flair transcriptome and flair spliceevents, the isoform GTF, the bigBed, the
    regions BED and the usage plots were written in place.  `flair spliceevents`
    writes `OUT.spliceevents.regions.bed` with its other outputs rather than before
    the run, so a stopped run leaves none of the set, and `flair combine` and `flair
    isoalleles` no longer leave an `OUT.chrom.sizes` beside the output.  The `.bai` of
    a BAM and the `.fai` of a FASTA that flair indexes are installed the same way, so
    a run killed while indexing leaves no partial index beside a complete file.
  * The read support of a `--junction_bed` junction is read as the file has it, where
    the BED score convention clamped it to 1000: a junction with more reads than that
    is now compared with `--junction_support` by its real count.
  * `flair combine --output` defaults to `flair`, where it defaulted to
    `flair.combined.isoforms` and every output appends `.combined.isoforms`, so a run
    without `-o` wrote `flair.combined.isoforms.combined.isoforms.bed`.  A default run
    now writes `flair.combined.isoforms.bed`.
  * Every subcommand rejects an input that is one of the files the run writes, naming
    it, rather than destroying it: combining a combined transcriptome in the directory
    holding it, or an `--output` prefix that an input was written under.  The check is
    made before the run starts, with the other input checks.
  * `--threads` defaults to 12 in every program that takes it.  It was 12 in two
    subcommands, 4 in six programs and 1 in `flair_partition`, so how much of a
    machine a run used depended on which subcommand it was.
  * `frac_support` is one fraction of one quantity: an isoform's reads over the reads
    of every isoform of its gene, spliced and single exon together.  A spliced
    isoform's was its share of the gene's spliced reads and a single exon one's its
    share of all of them, so the rows of one gene were on two scales with no column
    stating which.  `--frac_support` filters on that one fraction.
  * `flair combine` filters on `--frac_support`, the share of its gene's reads an
    isoform must have in one sample, under the name and on the scale `flair
    transcriptome` and `flair fusion` use for that quantity.  It was
    `--min_percent_usage`, a percentage of the same share: `--min_percent_usage 5`
    is `--frac_support 0.05`, the default of all three.
  * The isoforms counts file of `flair transcriptome` has one count column,
    `full_length_reads`.  `total_reads` was incremented on the same rows, the branch
    that would have differed raising instead, so the two were always equal.
  * `flair diffexp --min_expression` keeps a gene or isoform when the reads of at
    least one condition, summed over its samples, reach the threshold, which is what
    its help states.  It kept a row only when every sample of a condition reached it,
    so one low sample in each condition dropped a row however many reads it had.
  * `flair transcriptome` and `flair quantify` report how many of the reads they read
    they reported: "of 1013 reads read, 757 assigned to a reported isoform (75%)".
  * The BED of `flair spliceevents` scores an event over the 0 to 1000 a genome
    browser shades, where it was PSI times 100 and every event was in the bottom
    tenth of the range.
  * The outliers table of `spliceevents_outliers` has two columns, `alternative_reads`
    and `psi_total`, where one column had both numbers joined by a semicolon under
    the name `event_reads;total_locus_reads`, which named neither of them.
  * The event tables of `flair spliceevents` name their gene column `gene_id`,
    where it was `gene`: the counts, the two PSI tables, the totals and the two
    outliers tables, and every other FLAIR table names a column of FLAIR gene ids
    `gene_id`.  A counts table of an earlier 3.1 development version is read again
    once its header is changed.
  * The rest of that table's columns are named as the other tables are:
    `median_psi`, `dev_iqr_half`, `sample_psi`, `samples_with_psi` and
    `delta_psi_to_median`, where they were `medianPSI`, `dev(IQR/2)`, `sample_val`,
    `tot_not_NA_samples` and `delta_PSI_to_med`.  `dev_from_median`, which was
    `dev_from_med`, is `inf` where the other samples' PSIs are identical, in place
    of the sentinel 100000 that a reader took for a measured ratio.
  * An event's `other` reads are counted whatever their number, so the rows of an
    event sum to it.  They were dropped when no sample had `--feature_support` of
    them, which left the reported rows' PSIs summing to less than 1.
  * The programs FLAIR runs as subprocesses are started with the interpreter FLAIR
    itself runs under, rather than a `python3` from `PATH`, which failed with
    `ModuleNotFoundError: No module named 'flair'` in an unactivated environment or
    under a scheduler that resets `PATH` (issue #677).
  * The programs an install puts on PATH beside `flair` report a missing input by
    naming it, as a subcommand does, take the logging options of `flair` itself, and
    report what they produced.  `gtf_to_bed` given a BED, and `fasta_seq_lengths`
    given a GTF, wrote an empty output and reported nothing; both now warn.
  * A TSV that cannot be opened or read is reported in two lines wherever it is
    read.  pycbio's `TsvError` is a `NoStackError`, so a missing events table in
    `diffsplice_fishers_exact` is no longer 30 lines of Python traceback.
  * The read map's first column is named `isoform_id`, as every other FLAIR table
    names a column of isoform ids; it was `name`.  A read map of an earlier FLAIR is
    reported as such rather than read as an isoform called `name`.  `flair isoalleles`
    writes an isoform and one of its allele groups there, `isoform|group`.
  * The two DESeq2 tables of `flair diffexp` name their first column `gene_id` and
    `isoform_id`, where both called it `sample` and it contained neither.
  * The sample columns of the DRIMSeq table of `flair diffexp` are the counts
    matrix's own column names.  Each had an index appended, `A1_cond_batch_0`, which
    reached the user's table and could not be matched to the matrix.
  * A counts matrix with two columns of one sample name, or with a repeated
    `isoform_id`, is reported.  A repeated id was renamed to `id-2`, and the results
    were reported under an id that is in no other file.
  * A sample name containing a comma, a tab or a slash is rejected where it is given,
    in `--sample_name` and in a manifest.  A comma in a sample name was read back as
    two samples by a later run, which reported a BED of two samples.
  * The message naming a program that is not on PATH points at the installing page
    of the FLAIR documentation rather than at `docs/source/installing.rst`, a path
    a user who installed FLAIR from conda or PyPI does not have.
  * The `networkx` dependency is gone: nothing in FLAIR imports it, and every
    install was paying for it.
  * `flair diffexp` and `flair diffsplice` report what they found: the rows of each
    filtered table, and for diffsplice the events called of each type, warning when
    a test that ran reported nothing.  Both used to write their tables and report
    nothing at all.
  * `flair diffsplice` states that no statistical test was run when neither the
    conditions nor `--test` were given, where it used to write the four event tables
    and report nothing.
  * A `flair diffexp` or `flair diffsplice` run that fails before writing a result
    removes the output directory it made, so the rerun under the same `-o` is not
    rejected for the directory being there.  A directory given with
    `--overwrite_output` is left alone.
  * `flair spliceevents` takes a `flair quantify` manifest, the sample id, its
    condition, its batch and its BAM, and writes
    `OUTPUT.spliceevents.sample_info.tsv` beside its counts.  The conditions of a
    spliceevents counts table had to be written into that file by hand before
    `flair diffexp` would read it.
  * `flair diffexp`'s messages about the rows of a counts table name them for the
    table: an event alternative for a spliceevents table, an isoform for a quantify
    one.
  * flair fusion reuses the chimeric BAMs of an earlier run under the same output
    name only where they were made from the same reads, genome, annotation and
    options, which is recorded in a `.provenance.json` beside each of them.  A rerun
    with other reads used to report the earlier run's fusions for them: measured, a
    run given the three-gene fusion reads reported the two-gene fusion of the run
    before it, exit 0 and no warning.
  * flair spliceevents reuses a sample's corrected reads, with `--keep_intermediate`,
    only where the sample's BAM, the genome, the annotations, the junction files and
    the correction options are those they were corrected from.  A rerun with
    `--ss_window 50` used to report the default window's events.
  * Both report at `INFO` what they reuse and what they make again.
  * A run stopped with SIGTERM or SIGINT removes its temporary directory, as a failed
    run does.  It used to keep the reads and alignments of every partition,
    which is what a job scheduler stopping a run leaves.
  * A run reports its progress.  The default logging level is `INFO` rather than
    `WARNING`, which printed nothing at all until something failed: a run that
    took hours was silent, and finished, running and hung looked alike.  A run now
    reports its version and command line, each stage as it starts, each partition or
    batch as it finishes, with its region, its size and its time, and what it
    produced.  `--log-level WARNING` restores the old output.
  * Each log record is stamped with the time it was logged, and a warning with its
    level, so that a warning stands out in the progress of a long run.
  * The FLAIR programs a run starts, `flair_partition` and `count_sam_transcripts`,
    are given the run's logging level.  Their progress and their diagnostics could
    not be printed at any level before.  With debug logging their output is printed
    as they run rather than captured, so `--log-debug` now reaches every read
    `count_sam_transcripts` drops and the reason for it.
  * `count_sam_transcripts` reports an input error as one line, as the subcommands
    do, rather than as a Python traceback inside the diagnostics of the pipeline
    that runs it.
  * An error is reported whatever `--log-level` was given.  A run that failed with
    `--log-level CRITICAL` used to exit 1 with nothing printed, since the error was
    reported at the `ERROR` level (pycbio `cli.ErrorHandler`).
  * `es_as.py` raises when two isoforms of one gene are on different
    chromosomes or strands, instead of graphing both loci as one gene and
    calling skipped exons that are in neither.
  * A failing R script now fails the flair run.  The DESeq2 and DRIMSeq scripts
    set an error handler that printed a traceback and let Rscript exit 0, so
    flair reported success while producing no results (#689).
  * `flair diffsplice` rejects an event table containing a
    repeated feature_id, naming the file and the repeats; DRIMSeq reported this
    only as a failed stopifnot naming no file.
  * The `diffexp` and `diffsplice` R dependencies are now part of
    `misc/flair_conda_env.yaml`, and `misc/flair_diffexp_conda_env.yaml` is gone.
    The BioConda package still does not include them; `installing.rst` gives the
    `conda install` command to add them.
  * FLAIR requires python 3.13 through 3.14, dropping 3.12.
  * The conda `pysam` is now 0.24, matching what FLAIR requires.
  * FLAIR requires `intron-prospector` 1.6.  The conda `samtools` moves to
    1.25 with it: intron-prospector 1.6 links htslib 1.25, and samtools
    1.22.1 requires an htslib below that.
  * Reverse complement takes every IUPAC nucleotide code, with U and the gap
    characters, so a genome with degenerate bases no longer stops FLAIR
    with `KeyError: 'R'` (#715).  A character that is not a nucleotide now
    reports itself rather than raising KeyError.
  * `flair fusion` rejects fusions between paralogs with a GENCODE annotation.
    The bundled paralog table has unversioned Ensembl gene ids, so the
    versioned GENCODE ids never matched it and the check did nothing.
  * `flair fusion` no longer rejects fusions of genes whose names share their
    first 4 letters, which threw out unrelated genes with a common stem, as the
    known MCF7 fusion BCAS4--BCAS3.  Genes of one name, as a gene's X and Y
    copies, are still rejected, and paralogs by the paralog table.
  * `flair fusion` gives each chimeric read piece the shortest gene sharing exons
    with the one it matched, so a readthrough annotation gives way to the gene it
    contains.  Reads of the MCF7 fusion MTAP--CDKN2B-AS1 were split between MTAP
    and a readthrough lncRNA starting with MTAP's exons, and the fusion was
    reported twice with part of its support each time.
  * `flair fusion` leaves out fold-back reads, chimeric reads with pieces on
    opposite strands within 1 kb of each other: cDNA folded back on itself, not
    a fusion.  They made fusions of genes with their antisense or neighbouring
    opposite-strand genes, as SLC7A5--SLC7A5-AS1 and EXOC7--ZACN in MCF7.
  * `flair fusion` accepts a non-canonical junction across a fusion breakpoint
    only if it has at least half the reads crossing the breakpoint.  Any such
    junction with 2 reads used to do, so a few reads sharing a junction among
    many scattered ones made a fusion isoform, as TAOK3--RPS2 in MCF7 (3 of 21
    reads).  Canonical breakpoint junctions are unchanged.
  * `flair fusion --frac_support` sets the minimum fraction of a fusion's reads for
    a fusion isoform to be reported (default 0.05, as before).  A fusion with one
    dominant isoform excluded its minor ones: in MCF7, BCAS4--BCAS3 has isoforms with
    a BCAS3 exon upstream of the usual junction exon, with 2% of its reads.
  * `flair fusion --quality` (default 10) leaves out chimeric reads with a piece
    below that MAPQ in the genome alignment, whose partner could as well be
    elsewhere, as the multi-copy subtelomeric DDX11L genes in MCF7.  It applies to
    the genome alignments only, not to reads aligned to annotated transcripts.
  * `flair fusion --min_dist_between_breakpoints` measured the gap between minus
    strand pieces from the far end of one to the far end of the other, so
    readthrough on the minus strand got through when the two pieces' lengths took
    it past the minimum, as TMEM64--LINC01030 in MCF7 (90 kb apart).
  * `flair fusion` assigns a chimeric read piece to a gene only when its aligned
    bases overlap the gene's exons.  A piece inside a gene's introns, or spliced
    across its exons without aligning to them, is now a non-genic locus: in MCF7,
    pieces inside RPS29's introns made it a hub with 26 partners.
  * `flair fusion` leaves out reads chimeric in the alignment to annotated
    transcripts but aligned to the genome in one piece, where the transcript
    alignment puts consecutive sequence on two overlapping or duplicated genes.
    Given all reads rather than only the chimeric ones, this removed the 14
    false fusions that the transcript alignment added in SeraCare and UPK3B,
    ANAPC1P2 and NPEPPSP1--TBC1D3L in MCF7.  A partner piece the genome
    alignment leaves clipped still counts (MYO6--SENP6 in MCF7).  The `-b` help
    now requests all reads aligned with minimap2, and the
    `--min_dist_between_breakpoints` help explains finding fusions between
    close genes with a smaller minimap2 `-G`.
  * `flair fusion --max_dist_to_tss` now measures to the 5' gene's transcript
    starts upstream of a fusion's 5' end (or up to 500 bp downstream), not to any
    start: one downstream of the reads can't be their promoter.  The MCF7 calls are
    unchanged.  In SeraCare, whose reads are 1 kb fragments of longer spike-in RNAs,
    EGFR--SEPTIN14 had passed only through an EGFR start 1 kb downstream of its
    reads and is now rejected.  The help suggests a very high value or -1 for
    fragmented or 5' truncated reads: with -1, SeraCare finds all 16 spike-in
    fusions, ETV6--NTRK3 and EGFR--SEPTIN14 included.
  * `flair fusion --max_dist_to_tss` takes the nearer of two 5' ends of a fusion's
    reads: the most upstream one with 2 or more reads, which with 5' truncated
    reads is the one near the promoter, and now also the median one.  In MCF7,
    ESR1--CCDC170's reads mostly start at an annotated ESR1 TSS, but 3 start 14 kb
    upstream, 19 kb from the nearest annotated start upstream of them.
  * `flair fusion --no_transcriptome_alignment` finds fusions from the chimeric
    reads of the genome alignment only, without aligning reads to annotated
    transcripts: about 5 minutes on MCF7 and SeraCare against 10 and 9, at a
    third of the memory, but it misses partner pieces the genome alignment leaves
    clipped, often short 5' exons (MYO6--SENP6 in MCF7 falls from 16 reads to 2).
    With the changes below it still finds all 19 MCF7 reference fusions.
  * `flair fusion --max_partners` (default 1000) sets the number of partners a
    gene can have in one role, 5' gene, 3' gene or between them, before its
    fusions are rejected as promiscuous.  It was fixed at 4, counted over all
    roles, which in MCF7 rejected SULF2, in the 20q13 amplicon, with all its
    partners: ARFGEF2--SULF2 (336 reads) and SULF2--PRICKLE2 were found only
    through the alignment to annotated transcripts, where SULF2 had fewer.  The
    help suggests lowering it for genomes without rearrangements.
  * `flair fusion` failed with an invalid GTF record on an annotation sorted by
    position: minus strand exons were put in genomic order by reversing their
    order in the file, which only works for GENCODE's transcript order.
  * The `-b` and `-o` help of `flair fusion` state that the chimeric read bams of an
    earlier run with the same `-o` are reused, whatever `-b` is.
  * `flair fusion -t` is passed on to flair transcriptome on the synthetic fusion
    genome, which used its own default of 12 threads whatever `-t` was.
  * `flair fusion` aligns to annotated transcripts only the reads that can show a
    fusion the genome alignment misses: unmapped, chimeric, or with
    `--min_fragment_size` or more clipped at an end: 11% of the reads in MCF7 and
    1.5% in SeraCare, where all were aligned.  The calls are identical, and the runs
    take 10 and 9 minutes against 24 and 37.  The genome bam is read once, for the
    chimeric reads and these together, where it was read three times.
  * `flair fusion` no longer writes OUTPUT.fusionreads.fa, the sequences of the
    final isoforms' reads: OUTPUT.fusion.isoform.read.map.txt names them, and
    OUTPUT.fusionreads.prelim.fa contains the sequences of every preliminary fusion read.
  * Without `--keep_intermediate`, `flair fusion` removes its intermediate files,
    where it removed only those of flair transcriptome: the annotated transcripts
    (1 GB with GENCODE), the preliminary fusion reads, and the synthetic fusion
    genome with its annotation, breakpoints and alignments.  It keeps the fusion
    isoforms, their read map, OUTPUT.prelimfusions.bed and the chimeric read bams,
    which a later run with the same `-o` reuses.
  * `flair fusion` writes OUTPUT.fusions.tsv, a table of the fusions, most final
    reads first: the genes, the reads of the preliminary fusion and of its final
    isoforms, the number of isoforms, and the best supported breakpoint and isoform
    with their reads.  A breakpoint is each junction between consecutive loci, as
    chrom:pos(strand)--chrom:pos(strand), comma-separated for 3 or more loci.  Its preliminary reads aren't capped at 1000, as the score of
    OUTPUT.prelimfusions.bed is, whose last column now has them.
  * `flair fusion --filter`, as flair transcriptome's, keeps the subset fusion
    isoforms of truncated reads, by default none (nosubset).  For the most recall,
    give `--filter comprehensive --frac_support 0`: of a KIF5B--RET fusion's 123
    reads, mostly 5' truncated, its isoforms had 6, then 111.
  * `flair fusion` found no fusions with a RefSeq or Ensembl reference: it took only
    chromosomes named chr... as nuclear, to leave out unplaced scaffolds, so rejected
    every fusion on NC_000012.12 or 12.  Chromosomes are now recognised as UCSC,
    GENCODE, RefSeq and Ensembl name them, still leaving out mitochondria and unplaced
    scaffolds, and non-genic loci by their chrom:start-end form rather than a chr
    prefix.  The docs state that flair fusion is configured for human genomes.
  * `flair fusion` writes its isoforms as flair transcriptome does, all named
    OUTPUT.fusions.*: with the bed, fasta, GTF and bigBed, it now writes
    OUTPUT.fusions.isoform.counts.txt and OUTPUT.fusions.aaseq.tsv, the proteins
    of the productive isoforms, whose ids the bed's aaseq_id column now contains.
    The read map is renamed OUTPUT.fusions.isoform.read.map.txt (was
    OUTPUT.fusion.isoform.read.map.txt).
  * `flair fusion` drew a fusion piece the coding region doesn't reach as all
    coding, in the bed, GTF and bigBed: the 3' piece of an isoform whose stop
    codon is in its 5' piece, as 5 PTC isoforms in MCF7.
    Such a piece now has no coding region.
  * `flair fusion` gives each piece of a final fusion isoform its gene as flair
    transcriptome gives an isoform its gene, by the junctions and splice sites it
    shares with annotated genes, counting its splice sites at the fusion junctions,
    rather than taking the preliminary fusion's, which depended on where reads ended.
    A piece of only a first exon has its donor, and of genes a piece reads through,
    it has the one at its fusion junction.  A piece with no annotated junction or
    splice site gets the gene whose exons cover more than half of its own, and a
    piece in no gene's exons is a non-genic locus spanning the final pieces there,
    not the preliminary fusion's locus, which spanned all its reads and could be
    over 100 kb wider.  An isoform two of whose pieces are then of one gene is left
    out, as a rearrangement within a gene, which flair fusion doesn't call: a
    BPTF--BPTF call in SeraCare.  OUTPUT.fusions.tsv names fusions by their final
    isoforms' genes and non-genic loci.
  * `flair fusion` reads its GTF once, rather than four times, which takes 1 to 1.5
    minutes off a GENCODE run, but keeps it in memory: 6 GB at its peak for SeraCare,
    from 3 GB.
  * `flair fusion` groups chimeric reads into preliminary fusions by their loci as
    well as their genes.  Reads of one fusion whose pieces were given different
    genes, by where the reads ended, were split into several preliminary fusions,
    whose synthetic contigs had the same sequence, and realigning divided the reads
    between them at random: 87 reads at MAPQ 0 in MCF7, now 22.  Preliminary fusions
    whose loci overlap, padded as their synthetic contigs are, are now one, named by
    the genes most of its reads were given.  The chimeric reads of the genome
    alignment and of the alignment to annotated transcripts are taken together,
    `--min_support` counting both, each read's pieces from one alignment: those of
    the alignment to transcripts if they find a gene the genome alignment missed, as
    a 3-gene fusion's short middle exon, and explain as much of the read.
  * `flair fusion` accepts a preliminary fusion most of whose reads have pieces
    that abut at the fusion junction, though the rest overlap more: SMARCC1--EMCN
    in MCF7, where 14 of 36 reads' pieces abut and the others' SMARCC1 piece runs
    125 or 400 bases into the sequence their EMCN piece aligns.  Overlaps of more
    than 10 bases otherwise still reject a fusion: in MCF7 and SeraCare those are
    paralogs and pseudogenes the paralog table misses, template switches and RN7SL
    artifacts, and no reference fusions.
  * A run whose worker process is killed, as the OOM killer kills the worker with
    the largest cluster, now ends with an error rather than waiting indefinitely: the
    parallel subcommands run their tasks in a `ProcessPoolExecutor` over a fork
    context rather than a `multiprocessing.Pool`, which has no way to notice a worker
    that exits without returning a result.  A failed task now ends the run once the
    tasks already running have finished, rather than killing their workers, which left
    the minimap2 and samtools processes those workers had started running on after the
    run was gone.  An input error from a worker, such as a read id naming two reads,
    now reports as it does from a run of one thread, without the worker's traceback,
    in `flair quantify` as it already did in the partitioned subcommands.
  * An output file appears under its name only when it is complete.  The read maps of
    `flair quantify`, the FASTA of `flair transcriptome`, `flair combine`,
    `flair fusion` and `flair isoalleles`, and the tables written beside them are
    written under a temporary name in the same directory and renamed at the end, as
    the other tables already were.  A failed run left a truncated read map that
    `flair isoalleles` read as a whole one.
  * A single-exon isoform lying in an annotated single-exon gene is assigned to
    that gene.  The search read the four annotations nearest the isoform's end in a
    list sorted by start, so an annotation containing the isoform, with others
    starting between the two, was not seen and the isoform was put in a novel gene.
    The single-exon annotations are now indexed by range, as the spliced ones are.
  * Every subcommand writes `OUT.read_usage.tsv`, why it used what it was given or
    did not (BrooksLabUCSC/flair#739).  A row is a stage, a reason and a count: what
    entered each stage, what left it, and a reason for each item in between, per
    sample and region.  The unit is reads where a subcommand reads reads, and the
    isoforms, genes or events of the table it reads where it does not.  Nothing
    counts the input, so the table does not balance against it: what it gives is a
    chain, and what left one stage against what entered the next shows where reads
    are accounted for by nothing.  `flair transcriptome`, `flair quantify`,
    `flair spliceevents` and `flair fusion` also take `--read_discards`, which names
    every read they did not use in `OUT.read_discards.tsv`, one row each, for
    `grep`.  docs/source/understanding-results.rst is the manual page, with every
    reason and the option that changes it.

    Writing it found four discards that no output and no log line reported:
    internally primed reads in `flair transcriptome`, unspliced reads over no
    single-exon isoform in `flair quantify`, unspliced reads that are a fragment of
    no terminal exon in `flair spliceevents`, and chimeric reads that are no fusion
    candidate in `flair fusion`.  The summary line of a run now names what its count
    was of, since `of N reads read` counted neither the input nor, in
    `flair quantify`, the reads it had already dropped.
  * The 31 `logging.debug` calls that stated why a read was dropped are replaced by
    that table.  They were produced only by repeating a whole run at
    `--log-level DEBUG`, one line per read, and cost a formatted string per read at
    every log level.  What became of each of a read's alignments to a transcript is
    the detail of the read's own row, `3 transcript alignments: 2 not_full_length,
    1 failed_splice_check`, since a row per alignment would not count as reads.
  * Which isoform a read is counted for no longer depends on the order of the SAM,
    nor on where its alignment to a transcript stops (BrooksLabUCSC/flair#739):
    * a read's alignments to one transcript were kept by the last one read, so a
      supplementary alignment, or a second secondary alignment to that transcript,
      replaced the primary.  The highest scoring one is kept, the first of equals.
    * an insertion was added to the last covered transcript position whatever that
      position was, so a deleted position was scored as matched and the insertion
      dropped with it: `10M 2D 1I 10M` counted one mistake where there are three,
      and reads passed `--check_splice` that it should have rejected.
    * the splice site ranking window was clipped to the aligned part of the read, so
      an alignment stopping a few bases past a junction was scored over those bases
      alone and ranked level with one that covered the whole window and matched it.
      The window is the same for every alignment of the read, what an alignment does
      not reach counted as unmatched, as the `--check_splice` test counts it.
    * the clipping buffer admitted the read if any of its alignments was lightly
      clipped, and the checks between could drop that one, leaving one clipped past
      the buffer to be counted.  The alignment selected is checked against it.

    None of the four changes the counts of the test data.
  * A read `flair transcriptome` cannot realign, no first-pass isoform having its
    junction chain or that chain as a run of its own, is counted in the realignment
    stage as `no_isoform_fits`.  A log line reported how many there were and nothing
    else did.  Two reads that were counted as discarded and could still be counted
    for an isoform are counted once now: a read of a group dropped at grouping, as
    one of unresolved strand, is not realigned at all, and the reads of a junction
    chain below `--sjc_support` are passed to the realignment, which is how a
    truncated read is counted for the isoform its chain is part of.
  * `flair transcriptome --trust_strand` and `--directRNA` keep the strand of the
    reads: an annotated gene on the other strand that shares a junction, two genes
    overlapping with a shared intron, was taken as the isoform's gene and its strand
    replaced the reads'.  A junction is a pair of coordinates, so it is in both
    genes; the splice site search already took only genes on the read's strand.
  * A GTF whose transcripts the parse would drop or merge is reported rather than
    read: a transcript id used by two transcripts, exon lines with no transcript line
    or a transcript line with no exon lines, exons of one transcript that overlap,
    and a transcript line that does not span its own exons, which the range index and
    the region filter are built from while the annotation takes the span from the
    exons.  `gtf_to_bed` wrote the exons of two transcripts of one id as one row, the
    second's exons on the first's chromosome, and took the end of the row from the
    last block to start rather than the last to end.
  * The two GTF attribute parsers read one syntax.  A quoted value is read whole: a
    `;` or a `transcript_id` inside one was read as the attributes after it, and a
    `"` ended it.  `bed_to_gtf` escapes a `"` in a gene id or a FLAIR BED column, and
    both parsers take the escape off.  An attribute written `gene_id="G1"`, which is
    not GTF, is read by neither, where one read the id with the quotes still on it.
  * `bed_to_gtf` writes the frame of each CDS record, which a reader needs to
    translate it and which was always `.`, and chains it through the pieces of a
    fusion transcript.  Its UTR features are `five_prime_utr` and `three_prime_utr`,
    the GENCODE names, rather than `5UTR` and `3UTR`, which are in no specification.
    A start codon split by an intron has a record per piece, where it was written as
    the one or two bases in the first.  A thick range lying in an intron is no coding
    region, where it wrote a UTR on each side of nothing.  The count it reports is of
    isoforms: one two-exon coding row was reported as seven.
  * Two inputs that differ are reported rather than read: a `--unique_bound` naming
    an isoform the isoforms BED does not have, and a transcript whose sequence and
    whose BED differ in length, which the terminal exon check and the splice site
    checks would measure in two coordinate systems.
  * `OUT.firstpass.uniquebound.tsv`, kept with `--keep_intermediate`, has a header
    and a row per boundary, `isoform_id`, `side` (5 or 3) and `distance`, in place of
    `0_100,1_40` tokens packed into one field and parsed by hand in three places.
  * `bed_to_gtf` writes the CDS of a transcript whose coding region covers all of its
    exons.  A thick range equal to the transcript's bounds was taken for an absent
    CDS, which dropped the CDS, start codon and UTR records of a transcript with no
    UTR.  A BED from a FLAIR before 3.1, which wrote that range for a transcript with
    no coding region, is converted with `--no_cds`.
  * Intron retention is called by one rule, in `src/flair/intron_retention.py`, for
    `flair diffsplice`'s `ir` events and for `mark_intron_retention`'s marked BED.
    They had a rule each, so they reported different retentions of the same
    isoforms: `mark_intron_retention` required an intron of at least 100 bases and
    allowed an exon to fall 10 bases short at each end, while the `ir` events
    required strict containment of an intron of any length.  A gap under 100 bases is
    an alignment difference rather than a retention, so `flair diffsplice` no longer
    calls those, and it now calls a retention whose exon falls just short.
  * `diffsplice_fishers_exact` reports an event that does not have both its
    inclusion row and its exclusion row.  scipy's `fisher_exact` takes a table of any
    number of rows, so an event quant TSV with rows selected out of it returned a p-value of 1
    for a one-sided event, and the p-value of a three by two table for three rows.
  * `fasta_seq_lengths` reports a compressed FASTA that fails to decompress.  The
    decompressing program's failure is reported only when the file is closed, and the
    file was left open, so a truncated or corrupt FASTA gave a lengths file of the
    part that decompressed and an exit status of 0.
  * `mark_intron_retention` writes every row of its input.  Isoforms were keyed on
    their name, so where a BED named two rows alike all but the last were left out of
    the comparison and out of the marked BED, which was shorter than the input.
  * `bed_to_gtf --force` names the gene of a FLAIR BED row that has no gene id in
    column 13, which is what the error about that column already named as the remedy;
    `--force` was tested only after the error had been raised, so it changed nothing.
    Writing to standard output no longer passes `/dev/stdout` to an atomic writer,
    whose failure path called `os.unlink` on it, deleting `/dev/stdout` for a run as
    root.
  * A counts matrix or event counts TSV with a repeated feature id is reported.  The
    rows are read into a dict keyed on the id, so a repeat overwrote the row before
    it: that row was left out of the results and out of its group's total, and the
    group's other rows were tested against a total short of its counts.
  * `flair diffsplice`'s event callers take `--log-level` and `--log-debug` and
    report a missing input file by naming it, as the other programs do.
  * The joined output of a partitioned run keeps its header.  The first line of
    every part after the first was dropped without being read, so a part written with
    no header line gave its first row of data to be dropped instead, and an empty first part left
    the joined file with no header at all.
  * `flair transcriptome --region` naming a region with no input leaves no output
    files, where it left an empty `OUT.regions.bed` beside the error.
  * `plot_isoform_usage` sorts its stacked bars by each isoform's total across the
    samples rather than by its last sample's, packs isoform structures onto rows
    without overlapping them, and builds both figures before writing either, so a
    failure in the second leaves neither.
  * `bin/spliceevents_outliers` is installed, and the dangling `bin` links to the
    removed `identify_gene_isoform` and `junctions_from_sam` are gone.
  * `spliceevents_outliers` reports an unknown event type over the whole input before
    it writes anything.  Checked per group, a type a newer `flair spliceevents` added
    stopped the run part way through both output files, with the groups before it
    already written under their final names.
  * The dead `predictProductivity.translate_from_bed` is removed.  It had no caller,
    and it translated a fusion transcript's pieces in chromosome order rather than
    the order they are joined in.
* `junctions_from_sam` is removed.  It read only the alignments with no indel and no
  clipping, 35 of the 970 spliced alignments of the test BAM, and took the strand
  from an `XS:A:` tag that minimap2 does not write, so its junctions had a
  fraction of the read support and no strand.  Call junctions with
  [intron-prospector](https://github.com/diekhans/intron-prospector) and pass them
  with `--junction_bed`, or give STAR's `SJ.out.tab` to `--junction_star`, which is
  what the protocol documentation already recommends.
* `flair align` is removed.  It ran minimap2 and filtered its output, which no
  other module uses: flair transcriptome and flair fusion take a bam of all reads
  aligned to the genome.  Align with minimap2 as the docs show,
  `minimap2 -ax splice -s 40 -G 350k --MD --secondary=no`, with the options
  explained in the new docs section on aligning reads.  The tests align their
  reads with minimap2 directly, and
  `make test-alignments` checks their alignments, so a minimap2 that aligns them
  differently shows there first.
* flair transcriptome
  * `--region_bed` and `--region` build transcripts only in the given regions, such as
    the genes of interest, reading only those parts of the BAM.  Each region is
    expanded to include all the reads and annotated transcripts that overlap it, and
    then those overlapping the expanded region, until it stops growing, so it contains
    everything a whole-genome run would put with it and the transcripts of the genes
    it covers are that run's.  The expansion can reach into a gene next to the region,
    whose transcripts are reported too but may be wrong, as the reads supporting them
    that do not overlap the expanded region are never read.  Isoform ids are numbered
    within the run.  `flair_partition --region_bed/--region` does the same for a
    partition run on its own.
  * With `--filter comprehensive` or `ginormous`, the reads are realigned to the
    firstpass isoforms with 50 secondary alignments rather than 4: a truncated read
    aligns alike to its own subset isoform and every isoform containing it, and with
    4 its own was often not among them, so it was assigned to none.  Of a KIF5B--RET
    fusion's 123 reads, 74 were assigned among its isoforms, now 117.
  * Isoforms of the same coordinates on different sequences got the same isoform
    id: an isoform's name, by which ids are given, hashed its exons but not its
    chromosome.  In LRGASP WTC11 with spike-ins, single-exon ERCCs starting at 1
    shared ids (5 duplicated in PacBio, 4 in ONT).  The name now includes the
    chromosome, hashed so that names stay the same between runs.
  * Two isoforms of one name stop the run rather than one of them being dropped
    without a word.  An isoform's name is a hash of its chromosome and its exons,
    so this reports a defect in flair, where FLAIR 3.0.1 named an end variant
    after the column of the BED holding the exon count and lost the variants that
    collided (BrooksLabUCSC/flair#732); flair transcriptome names end variants
    apart, which `test/test_isoform_names.py` checks.  The names are also checked
    where they are given their `FLT` ids, so no two isoforms of a run can be
    written under one id.
  * About 3x faster: full WTC11 PacBio (3 million reads, GENCODE, 24 threads)
    went from 75 to 23 minutes and from 1,490 to 500 CPU minutes.  Setup before
    the partitions run is under 2 minutes (was 11); minimap2 threads stay within
    `--threads`, and the largest partitions run first.  Reads that match a
    first-pass isoform exactly are assigned without the final realignment, and
    reads no isoform can take are not realigned, which cuts the final
    realignment's minimap2 time 6-fold.  Reads are aligned to the annotation only
    when it can change their correction.
  * Isoform ends come from the reads assigned to each isoform in the final
    realignment, against transcripts padded so that reads running past an
    isoform's end are no longer rejected: more reads are assigned to isoforms.
    The densest cluster of read ends gives its mode.
  * Single-exon isoforms are reported at each clustered pair of read ends,
    whatever `--max_ends` is; single-exon isoforms that are 3' UTR fragments of a
    spliced transcript, and internally primed single-exon reads (an A-rich aligned
    end, or SQANTI3's 60% A after an untailed end), are removed.
  * A spliced isoform removed as a subset is reported after all when every
    isoform it is a subset of fails support and it has at least
    `--subset_backup_support` reads (default 10) covering its own sequence past
    what those isoforms contain; truncated reads of those isoforms are not its
    reads.  It keeps its own gene and reference transcript.
  * An isoform is a subset only of isoforms of its own gene, or of any gene's
    when its junctions reach past its gene's annotated junctions, as a fragment
    across a readthrough.  In WTC11, SRSF1's main transcript (1,042 reads) and
    BTG1-201 (88 reads) were removed as subsets of 1-read isoforms of
    overlapping readthrough genes, leaving their reads unassigned.
  * An isoform's unique sequence boundaries, past which its reads must reach,
    are those its own densest read ends reach past.  Isoforms retaining a
    terminal intron, whose reads had been discarded, are reported.
  * Isoforms are assigned to genes by junctions and splice sites, and novel genes
    are grouped by shared splicing.  Genes that match an isoform equally go to
    the one with more annotated transcripts, so a gene takes precedence over a readthrough
    of it, which is usually annotated with one or two.
  * Semi-canonical junction motifs (GC-AG, AT-AC) are weak strand evidence:
    without an annotation, the strand of a read whose junctions all have them
    comes from gene identification.  `--trust_junctions` accepts every input
    junction's strand instead.
  * `--trust_strand` applies to spliced reads too; `--directRNA` declares direct
    RNA input (it implies `--trust_strand` and allows no large UTR deletions).
  * Single-exon reads whose 3' end is in A-rich genome, 60% A in the 20 bases after
    it or 80% A in its last 20 aligned bases, are removed as oligo-dT primed on that
    A rather than on a poly(A) tail, which would otherwise make single-exon isoforms
    in introns and UTRs.  `--keep_internally_primed` keeps them, for reads not primed
    on poly(A), such as a random primed total RNA library: there is no mispriming to
    remove, and the check only drops reads of real transcript ends in A-rich sequence,
    non-polyadenylated transcripts among them.
  * Temporary files go in `--temp_dir`, by default $TMPDIR.
* flair combine
  * `-f/--gtf` gives each combined isoform its gene, reference transcript, CDS,
    productivity and protein from that annotation, as flair transcriptome would,
    whatever annotation or FLAIR version the samples were run with, and writes the
    proteins to `combined.aaseq.tsv`.  Samples whose transcriptomes gave the same
    junction chain different genes, which stopped combine, can be combined with it.
  * Without `--gtf`, isoforms that samples gave different genes or reference
    transcripts are an error that names the samples and their genes, and the
    samples' protein ids, which each sample numbers from 1, are dropped.
  * All the single-exon isoforms on a chromosome strand were combined into one
    isoform: they share the empty junction chain, whose end groups `--max_ends 1`
    merged.  Each group of single-exon isoforms with ends within `--end_window` is
    now its own isoform.  Isoforms on opposite strands are no longer combined.
  * `--end_window` defaults to 100 bases, where `--endwindow` defaulted to 200.  It
    is the window flair transcriptome compares ends in, and the two now match.
  * Isoforms without an annotated gene are grouped into novel genes as flair
    transcriptome groups them, by shared splicing, rather than through whichever
    sample genes were seen first.  Isoform and gene ids are numbered in genome
    order, and the map files are sorted, so the output no longer depends on the
    order of the samples.
  * Isoforms of alleles, from flair isoalleles, are combined without their allele
    information, with a warning.  The warning advised lowering `--frac_support` for
    them; it does nothing, since `frac_support` is the isoform's own and is the same
    on each of its alleles, and the alleles' `read_support` is summed before
    `--min_reads`.
  * Fusion isoforms are combined only if they share their fusion junctions too,
    not only each piece's own junctions: two fusions of one 5' piece with 3'
    partners spliced at different acceptors, as ATP1A1 with ZFP64 and with a
    non-genic chr20 locus in MCF7, were taken for one isoform with two sets of
    genes, an error.
  * With `--gtf`, the pieces of fusion isoforms get their genes as flair fusion gives
    them, so samples that gave a fusion isoform different genes no longer stop
    combine, and their proteins, translated from flair fusion's coding region, are
    written to `combined.aaseq.tsv`, which left them out.
  * An isoform found in many samples no longer stops combine making
    `combined.isoforms.bb`: its sample list, like its genes, can be longer than 255
    characters, bedToBigBed's limit for a string.
  * A BED whose `samples` column (column 22) names more than one sample is rejected,
    naming the isoform and its samples.  Combine's own output is such a BED: each
    isoform names every sample it came from and contains their summed reads, and
    combining it again gave each of those samples all of those reads, so an isoform
    of 20, 18 and 9 reads in three samples came back as 47 in each, 141 in place of
    47, with the run reporting nothing.  Combine every sample's BED in one run.
  * An isoform a sample's BED names twice is rejected, naming the file and the
    isoform.  Only the pieces of a fusion isoform share a name, numbered in
    `pos_in_fusion` (column 21); two rows of any other repeated name were taken for
    a fusion, writing one combined isoform as two BED rows, counting only the first
    row's read support, concatenating the two sequences into one FASTA entry and
    naming one source in the map file, none of it reported.  A concatenation of
    several samples' BEDs repeats names, since every sample numbers from
    `FLT00000001`, and it ended the run with `TypeError: '<' not supported between
    instances of 'FlairBed' and 'FlairBed'` where two such rows had the same
    junctions.  Two rows of one name on different chromosomes, which flair
    transcriptome before 10fe17f wrote for pseudoautosomal copies of an isoform, were
    read as two isoforms rather than as a fusion; they are now an error too, since
    only a BED of a flair that names isoforms without their chromosome has them.
  * A sample named by two input BEDs is rejected, and so is the same BED given twice
    to `--isoform_beds` or `--prefixes`, which a manifest already rejected.  Its read
    support was added to its counts column and to the combined isoforms twice, 226
    reads reported for 113.
  * With `--max_ends` above 1, a group of similar ends is kept when the group passes
    `--frac_support` and `--min_reads` over the samples in it, as the help states and
    as a group of single-exon isoforms was already kept.  It was filtered on the
    support of the group's longest isoform alone, so a group of 102 reads was dropped
    for its longest isoform's 2.  Where no group passes, the group kept is now the
    one with the most reads rather than the one with the longest ends.
  * The ends of a group are now within `--end_window` of the first isoform of the
    group.  Each isoform was compared to the one before it, so groups chained
    transitively and a group's ends spanned arbitrarily more than the window: three
    isoforms at 0, +90 and +180 made one group whose ends are 180 apart.
  * Two fusion isoforms that share an annotated partner and have different non-genic
    partners are different genes.  A fusion was keyed on its annotated genes, in
    which a non-genic partner is empty, so two fusions 2 Mb apart took one `FLG` and
    the counts matrix summed them under it.
* flair spliceevents
  * Is a flair subcommand, `flair spliceevents`, documented with the other modules;
    it was only runnable as `python flair_spliceevents.py`.  Its options are named
    as flair transcriptome's: `-f/--gtf` (was `--annot`), `--keep_supplementary`
    (`--keep_sup`) and `--no_align_to_annot` (`--noaligntoannot`).
    `--junc_support`, easily confused with `--junction_support`, is
    `--feature_support`: the reads a junction, splice site or end of an event needs.
    `--quality` sets the minimum mapping quality, which was fixed at 0.  Its defaults
    are flair transcriptome's: `--ss_window` 10 (was 15), `--junction_support` 2
    (was 1), `--quality` 1 and `--threads` 12 (was 4).
  * Corrects reads as flair transcriptome does, with the same code: the alignment to
    annotated transcripts (with transcriptome's reference, whose terminal exons reach
    their gene's furthest ends, and without aligning reads it couldn't change), then
    junction correction using the genome's splice motifs for strand.  It adds
    transcriptome's `--trust_strand` and `--trust_junctions`.  Single-exon reads are
    still left out.
  * With `--region_bed` or `--region`, only events inside the regions are reported:
    those whose junctions and exons all lie in a region, and the start, end, first
    and last exon events of genes whose annotated junctions all lie in one.  A gene
    the region only clipped got events from only its reads overlapping the region.
    Reads overlapping a region are corrected over their whole length: a region's
    annotation and junctions now cover the reads it fetches, so reads running past
    its end are not dropped.
  * A chromosome or region without annotated genes no longer stops the run when the
    regions' tables are combined.
  * A complex exon skip's (ces) inclusion counts every read including its exons.
    Reads counted before the first read skipping them were left out, so samples
    listed early in the manifest, or without skipping, had too low an inclusion,
    and some events were lost.
  * An event in only one sample with enough reads for a PSI is reported, if its PSI
    is at least `--junc_frac_of_event` from 0 and 1, as in a run of one sample.  It
    was left out, as its PSI couldn't differ from another sample's.
  * A complex exon skip's BED line of more than one included exon has the right
    number of blocks, which was always 3.  Its rows are written in the same order in
    every run.
  * Events and rows are named consistently, and every coordinate is the BED one,
    written 5' to 3' as `flair diffsplice` writes it, so an event of one locus is
    named alike by the two.  An event is `TYPE|CHROM:START-END(STRAND)`, its locus
    being the skipped exon for es and otherwise the outer bounds of its introns
    (was, for example, `es-of-chr1:300-400`, without strand, or
    `alt3-relTo-chr1:200(+)-G1`).
    The tables have separate `event` and `alternative` columns (were `eventname`,
    the row joined to the event, and `event`), and `event_type` (was `eventtype`); a
    row's alternative is `inc`, `exc`, `retained`, `spliced` or `other`, the exons
    included of a ces row, or the introns of an alternative splice site or first or
    last exon.  The coordinate columns are in the same coordinates, each list in
    transcription order, and AFE and ALE are afe and ale.  The BED lines are named
    `EVENT|ALTERNATIVE`.  spliceevents_outliers reads and writes the new columns.
    Tables of earlier versions aren't read.
  * A tss or tts taken from the reads' starts (tss on +, tts on -) was placed one
    base before them.
  * `--output_read_ends` and its OUTPUT.spliceevents.readends.bed are gone.  Each
    sample's corrected reads are passed from correction to event calling as a line
    per junction chain with its reads' ends, rather than a line per read with its
    name, a sixth of the size.
  * Alternative first and last exons (afe, ale) are distinguished from truncated reads over
    all samples together: an exon is a first exon only if at most 5% of the reads
    of its junctions have an exon before it (25% for a first exon of
    `--annot_basic`), and its reads are the event's only then.  An internal exon
    whose reads were all truncated in any one sample was taken for a first exon,
    and every truncated read of a gene was in its afe and ale totals.
  * Reads are given genes by flair transcriptome's gene identification, rather than
    spliceevents' own: by their junction chain, the junctions and splice sites they
    share with genes, then exon overlap, a gene's strand resolving a read of unknown
    strand.  Overlapping genes are distinguished as transcriptome distinguishes them, so on PC9
    reads of EEF1G and BSCL2 are no longer given an overlapping unnamed gene or a
    readthrough.  A read through two genes is given both, its events those of the
    gene `G1,G2`, and reads of no annotated gene, which were left out, are grouped
    over all samples into novel genes named for their locus, as transcriptome names
    them.
  * Events of splicing (es, ces, alt5, alt3, ir) are found among the junction
    chains linked by shared splice sites, not per gene, so overlapping genes and
    readthroughs no longer split an event's reads between genes.  A read's first
    exon and start (afe, tss) count with the gene it starts in, and its last exon
    and end (ale, tts) with the gene it ends in.  An event's PSItot is over all the
    strand's reads covering it.
  * Each splicing event is given its own gene: the one annotated with most of the
    introns of all its alternatives, each intron scoring 2 for a gene annotated with
    it, or failing that 1 for each of its splice sites the gene has, weighted by its
    share of the event's intron reads, a tie going to
    the gene of more annotated transcripts, or, sharing none, the gene of most of
    its reads.  Genes still tied are listed.  An event's gene had been
    the genes of all its reads, a list for 495 events of PC9's chr19.  The tables have a
    `novel_junctions` column, a row's introns that aren't annotated, a `gene_name`
    column, the annotation's name of the gene, and `additional_genes` and
    `additional_gene_names`, the other genes sharing an intron or splice site with a
    splicing event, as do the outliers.
  * Unspliced reads that are fragments of an annotated first or last exon count
    toward starts and ends (tss, tts): a read whose 5' end is in a last exon, or
    within 100 bases before it, adds its end to its gene's transcript ends, and one
    whose 3' end is in a first exon adds its start, with first and last exons of
    `--annot_basic` if given.  A read overlapping several genes' exons belongs to
    the one whose exons share the most bases with it, of its own strand with
    `--trust_strand`, else of either.  They were all left out.
  * Whole chromosomes are cut into partitions, and each partition's reads are
    corrected and its events found in parallel.  Reads are aligned to the annotated
    transcripts of their partition rather than of their chromosome.  On PC9's chr19
    this takes 8 minutes rather than 63, and 0.8 rather than 2.6 GB, and 95% of events
    are unchanged, the other 5% from the alignment to fewer transcripts: without it,
    99.9% are.  (The cuts were first placed in the intergenic gaps of the annotation,
    which reads crossed; see `--partition_items` above for how they are placed now.)
  * The genome-wide annotation of first and last exons was pickled into every
    region's task, 1.7 seconds each, which kept the threads waiting on the main
    process.  A 1% sample of PC9 over the whole genome now takes under 5 minutes
    rather than 18.
  * `--annot_basic` first and last exons were matched by position on any
    chromosome, so a first exon's splice site counted as annotated if another
    chromosome had one at the same position.
  * spliceevents_outliers compares an outlier with those of the events sharing its
    junctions, not of its gene, and reads only tables with `novel_junctions`.
    Starts and ends (tss, tts) are left out of its filtered outliers, as before,
    which is now documented: their outliers are mostly false positives.
  * spliceevents_outliers filters an alternative splice site's outlier that any of
    the events that may explain it explains as well.  It was kept when it beat one
    of them, so a complex exon skip without an outlier of the sample kept an alt5
    or alt3 that an exon skip explained.
    A complex exon skip is compared with an exon skip's inclusion row, the row it
    matches, not its exclusion row, which differ with `--psi tot`.
  * An event is found from its alternatives that are alternative, their part of the
    event's reads at least `--junc_frac_of_event` in some sample and at most 1 minus it
    in some sample, whatever the number of samples, and `--junc_frac_of_event` is 0.05
    (was 0.02).
    With more than one sample, an alternative had to differ across them by
    `--junc_frac_of_event`, however few its reads: 2 against 3 reads made an event,
    and an exon skipped in half the reads of every sample was none.  Whether an
    alternative differs between samples is left to what reads the tables, as
    spliceevents_outliers, whose outliers of the MET samples are the same.  On PC9's
    chr19 and chr17, 6949 events are now 7391: those of rare forms are gone and those
    alike in both samples found.
  * The skipping junctions of an exon skip, and the junctions of a first or last exon
    event, are selected as the event's alternatives are, alternative or main in the
    samples of `--event_support` reads.  They needed a PSI away from 0 and 1 in one
    sample, of any reads, so an exon included in every read of one sample and none of
    another was written with no junctions, and a first exon used alone in each sample
    stopped the run.  An event's main alternative is a row only for its part of the
    reads of a sample of `--event_support` reads, not of a sample of a few.  A first
    or last exon whose reads are spread over junctions too small alone includes them
    all, as its row's name has them; its included junctions were empty.
  * An event is written when its reads are at least `--event_frac_of_tot` of its locus
    reads in some sample.  It also needed a row, not counting an exon skip's
    exclusion, alternative as a part of the locus reads, which only ever dropped exon
    skips whose inclusion was under 5% of the locus reads, however many its reads, as
    an exon included in 92 and 37 reads.  On PC9's chr19 and chr17, 100 es and 40 ces
    events more.
  * An ir event's `other` row is the reads of the junctions both of whose splice sites
    are within 100 bases of its own, which don't retain it either and were left out of
    its total, so a junction sharing a site with a stronger one showed retention of
    45% for 8%.  A junction with under `--junc_frac_of_event` of all the reads over it
    in every sample, those of every junction overlapping it too, is no ir event: a
    copy of an intron shifted by a few bases, or a junction of few reads nested in a
    long intron, took the reads retaining its region as its own.  On PC9's chr19 and
    chr17, 922 ir events are now 850, and those of a junction under a tenth of an
    overlapping one's reads went from 96 to 38.
  * An event's main alternative is a row of its own when it has a tenth of the event's
    reads in some sample.  It was in the `other` row, as much as 97% of the event's
    reads.  On PC9's chr19 and chr17, 392 events had more than half their reads in
    `other`, now 11, all tss and tts, whose `other` gathers many small ends.
  * alt5, alt3, alt5ss and alt3ss alternatives need `--feature_support` reads, as
    other events' do: a junction of one read could make an event.
  * The starts, ends, first and last exons of an annotated gene of one exon, whose
    reads splice inside it, were reported only when its chromosome was neither cut
    nor given by `--region_bed`: the gene had no junctions to place it.  It is
    placed by its reads' junctions, as a novel gene.
  * Event calling is faster: on PC9's chr19, 63 rather than 71 seconds.  Each read's
    chain was compared with every other chain of its gene, for a filter of
    truncated read ends that was no longer applied.
  * With `--region_bed`, only the annotation of the regions is loaded, from `-f` and
    `--annot_basic`: for one locus of GENCODE, in 10 seconds and 0.2 GB rather than
    75 seconds and 3.5 GB.
  * `--annot_basic` is read as a GTF, not converted to BED and cut per region with
    bedtools.  A gene id containing `_`, as in older GENCODE releases' `_PAR_Y`
    genes, lost its annotated first and last exons, as the gene was taken from the
    transcript name.
  * The samples of a region are corrected in parallel, within the `--threads` budget,
    not one after another: a run on one gene used a single thread.
  * Its outputs are named OUTPUT.spliceevents.*, not OUTPUT.diffsplice.*, which
    were easily taken for flair diffsplice's.  The counts and PSI tables have an
    `event` column, the event each row belongs to, and OUTPUT.spliceevents.totals.tsv
    has each event's reads and the reads covering its locus per sample, the
    denominators of PSIjunc and PSItot.
  * An event's name ends with its gene, `TYPE|CHROM:START-END(STRAND)|GENE`, the
    genes comma-separated if tied, as the `gene` column.  The ends of a gene and a
    readthrough of it, as SEPTIN5's and SEPTIN5-GP1BB's, were two events of one
    name, which stopped the run.
  * With `--region_bed`, a region's reads are fetched only where they overlap its
    regions, not over the whole region extended over its reads, which a few reads
    running past a gene could stretch over a highly expressed neighbour: NUTM2B,
    stretched over SFTPA1, SFTPA2 and SFTPD in lung, took 30 seconds rather than 7.3
    hours.  The reads extending the regions are found in parallel.
  * Outlier calling moved out of flair spliceevents into the console script
    `spliceevents_outliers`, which reads OUTPUT.spliceevents.counts.tsv and
    totals.tsv, so its outliers can be called of either PSI (`--psi junc` or `tot`)
    without rerunning spliceevents.  `--check_outliers` is removed.  A sample's PSI
    is used when it has at least `--event_support` reads, as in the PSI tables,
    rather than more than that.
  * `--event_support 0` no longer stops the run with a division by zero at a sample
    with no reads of an event, the case of a pool of samples sequenced to different
    depths.  Such a sample has no PSI, as it already had none in the event calling,
    so its PSIjunc and PSItot columns are empty; `spliceevents_outliers` leaves it
    out of the median the same way.
  * `--temp_dir` names the directory for temporary files, as flair transcriptome,
    quantify and isoalleles take it, and each run makes its own directory in it or in
    `$TMPDIR`.  The temporary files went to `<output>.intermediate`, network storage
    for an output on it, and a failed run left them there.  They are removed whether
    the run succeeds or fails, unless `--keep_intermediate`, which still keeps them in
    `<output>.intermediate` for a rerun to correct only the samples whose corrected
    reads are not there, and which is now rejected together with `--temp_dir`.
  * `flair diffexp` runs with condition names that R rewrites, such as the cell line
    names MCF-7 and A-549.  DESeq2 builds its coefficient names with `make.names`, so
    the run stopped with `subscript contains invalid names` after DESeq had fitted.
    The DRIMSeq result tables of both subcommands also keep the sample ids of the
    sample info in their proportion columns, where DRIMSeq had rewritten them the same
    way.
  * `flair diffexp` and `flair diffsplice --batch` model the batch of each sample when
    `~ condition + batch` can be fitted, which is the rank of that design matrix rather
    than a count of condition and batch combinations.  Batches nested inside a
    condition, and a batch of its own for each sample, were both modelled and stopped
    the run in `checkFullRank` or `dmPrecision`.  diffexp now models the condition
    alone and reports why; `--batch` is rejected naming the batches and the conditions.
  * `flair diffexp` reports an error when no gene or isoform reaches
    `--min_expression`, naming the option, its value and the matrix, where DESeq2
    stopped inside `DESeqDataSet` on a message naming neither.
  * `flair diffexp` warns, rather than stopping, when no row's median count differs
    between the conditions by more than three reads.  Its t-test had nothing to test,
    and stopping discarded the DESeq2 and DRIMSeq results, which have their own
    filtering and would have been reported.
  * A QC plot that fails no longer discards `flair diffexp` results.  A variance
    stabilizing transformation that failed, usually too few genes, stopped the run
    after the gene tables were written and before the isoform ones, which were never
    written; it now warns and writes the QC plots it has.
  * `flair fusion` rejects a fusion whose locus is on a UCSC unplaced, unlocalized or
    alt sequence, `chrUn_GL000195v1`, `chr1_KI270706v1_random` or
    `chr6_GL000251v2_alt`, as it already rejected those named the RefSeq and Ensembl
    way.  Every name starting with `chr` passed, so the analysis-set genome the
    documentation recommends, which uses exactly those names, called fusions on them.
  * `flair diffsplice` counts events rather than table rows.  Each event has a row for
    each of its two sides, so the events called of each type, the events reported with
    differential usage, and the read usage table were all doubled.
  * `flair isoalleles` writes a sequence for each allele group an isoform's reads
    show, not for H1 and H2 whatever the reads are.  The untagged reads, which were
    counted in `counts.tsv`, now get their sequence, FASTA record, BED record and
    protein, as does a haplotype the HP tags number beyond H1 and H2.  H1 and H2
    records of an isoform with no tagged read, read support 0 and no sample, are no
    longer written.
  * `flair isoalleles` leaves out a VCF allele that is not a sequence of bases.  A
    spanning deletion (`*`), which DeepVariant writes at every record a deletion it
    called elsewhere covers, stopped the run on a plus-strand isoform and on a minus
    strand one silently became an N and an X residue; a symbolic allele (`<DEL>`) and
    a breakend did the same.
  * `flair isoalleles` groups a read by the phase block its HP tag numbers the
    haplotypes in.  A read tagged in a block other than the isoform's phased hets is
    untagged there, since its H1 is a different haplotype; such reads were grouped
    with the isoform's own and put a het of one block on the other's sequence.
  * `flair isoalleles` reads an equal-length multi-base substitution as a
    substitution.  It took the indel path with a length of 0, which no CIGAR
    operation matches, so every read was called reference and the variant reached no
    sequence.
  * `flair isoalleles` checks a `--variant CHROM:POS:REF>ALT` against the genome: a
    sequence the genome does not have, a position past its end, or a REF that is not
    the genome's bases is an error naming what is there.  Such a variant matched no
    isoform and was reported nowhere.
  * `flair isoalleles` names every protein FLPV and 16 hex digits of its sequence's
    SHA-1, so one sequence has one id whatever gene, allele group, sample or run
    produced it, which is how every FLAIR output names proteins.  The ids of the
    isoform set given to `--isoform_bed` are no longer reused: an unchanged protein
    kept the isoform's own FLP id, which the same protein in another gene did not,
    and the id the other replaced had no row in `aaseq.tsv` though it was written
    into `sequences.tsv` and the BED.  The hash is 16 digits, not 10: two proteins
    of a million collided in about one run of three at 40 bits.
  * `identify_vars` counts each read once: a supplementary alignment is another part
    of a read already counted, and counting it too put the depth, the allele count
    and the VAF above the number of reads.
  * `identify_vars` measures an SNV against the coverage of its own base.  One
    coverage was selected over the variant's position and the next and used for
    SNVs and indels both, so an SNV's VAF could be computed against the next base.
  * `identify_vars` compares an SNV's position with the splice junctions on the same
    base as an indel's.  The SNV's went in 0-based against 1-based introns, which
    moved `--min_sj_dist` one base on each side.
* Incompatibles
  * `gtf_to_bed --include_gene` adds a column naming the gene instead of appending
    it to the isoform name.  The annotation BED and FASTA that flair transcriptome
    builds are named by the transcript alone for the same reason.  A transcript id
    that appears under two genes is now an error.
  * The fusiongeneX isoform name prefix is gone; a FLAIR BED gives an isoform's
    position in a fusion in its `pos_in_fusion` column.
  * The counts matrix now starts with two id columns, `gene_id` then `isoform_id`,
    in place of the single `isoform_gene` column.  `flair quantify --with_gene` is
    gone, the gene is always named.  A matrix from an earlier FLAIR is rejected
    rather than split on an underscore, which was wrong for some gene ids.
    `flair combine` writes its counts file the same way.
  * `flair diffsplice` event ids now include the strand, as
    `chr1:100-200(+)` and `chr1:35556271(+)`, matching the event names
    `flair spliceevents` writes. Without it, an event at the same coordinates on
    both strands produced one feature_id twice and DRIMSeq rejected the whole
    file (#689). This changes the feature_id and coordinate columns of
    `diffsplice.alt3`, `diffsplice.alt5` and `diffsplice.ir` events.quant.tsv
    and the drimseq results made from them.  The es event ids gain the strand in
    the same form; they could not collide, since the two strands order the
    skipped exon's boundaries differently, but they did not state which strand
    that ordering meant.
  * Removed flair correct and collapse modules, the functionality is replaced
    by flair transcriptome.
  * Removed the identify_annotated_gene script.  It read and wrote PSL, which no
    flair command produces or accepts any more.
  * Remove flair align options that are no longer need without flair correct.
  * Logging options (--log-level, --log-stderr, --log-conf, --log-debug) and
    --version must now precede the subcommand: `flair --log-debug align ...`.
  * Options renamed for one name per concept and one meaning per short option.
    Old names are not accepted.
    * everywhere: --out_dir, --output_prefix to --output; --bed_paths to
      --isoform_beds; --bedisoforms and diffsplice --isoforms to --isoform_bed;
      --out_dir_force to --overwrite_output; --norm_ends to --normalize_ends
    * align: --filtertype to --filter_type; --minfragmentsize to
      --min_fragment_size; --maxintronlen to --max_intron_len; --nvrna to
      --native_rna
    * transcriptome: --se_support to --single_exon_support; --keep_sup to
      --keep_supplementary
    * combine: --endwindow to --end_window; --minpercentusage to
      --min_percent_usage; --remove_se to --remove_single_exon
    * fusion: --support to --min_support; --maxloci to --max_loci;
      --max_dist_to_TSS to --max_dist_to_tss; --min_dist_between_bp to
      --min_dist_between_breakpoints
    * diffexp: --exp_thresh to --min_expression
    * diffsplice: --drim1 to --drim4 to --min_samps_gene_expr,
      --min_samps_feature_expr, --min_gene_expr, --min_feature_expr, after the
      DRIMSeq dmFilter arguments they are passed to; --conditionA and
      --conditionB to --condition_a and --condition_b
    * isoalleles: --norm_bam to --normal_bam; --iso_read_map to --read_map;
      --iso_read_map_norm to --normal_read_map.  The options of flair alleles went
      with it, and isoalleles' own --allele_vcf, --allele_read_map and
      --allele_read_map_norm with the rewrite
  * Short options dropped where a letter meant two different options: -w, -p, -q,
    -e, -s, -i, -k, -m, -v and -of.  -b is now always the aligned BAM, -r the
    reads, -t threads, -g the genome, -f the annotation and -o the output.
  * Removed options that were accepted and never used: flair align --quiet and
    flair quantify --quality.
  * Removed `--allow_paralogs` from flair transcriptome and fusion, which only
    reported that it was not implemented.  A read aligning equally well to
    several transcripts, as to identical paralogs, is assigned to one of them, now
    the same one for every such read (by transcript name) rather than whichever
    minimap2 reported first, which could split a paralog pair's reads between
    them.
  * flair align now requires exactly one of --genome and --mm_index, rather than
    failing later when neither was given.
  * junctions_from_sam, fasta_seq_lengths, mark_intron_retention,
    identify_annotated_gene and diffsplice_fishers_exact now use standard option
    parsing and accept --help; bed_to_gtf --noCDS is now --no_cds.
  * annotate_aaseq_with_uniprot is now installed as a command.
  * `flair diffexp` no longer takes the two conditions from the first and last
    column of the counts matrix.  With `--condition_a` and `--condition_b` left
    out, the two conditions are used in sorted order.  For a counts matrix whose
    first and last columns are not the conditions in sorted order, the reference
    changes, which flips the sign of the reported fold changes and renames the
    output files `prefix_X_v_Y.tsv`.  Results are not comparable across this
    change; name the conditions to get a specific direction.
  * `flair diffexp` previously took the two conditions from the first and last
    column even when they were the same condition, as in a column order A,B,B,A,
    which filtered one condition twice and ignored the other.  Such runs gave
    wrong results and now give correct ones.
  * `diff_iso_usage` output columns are named after the two samples given rather
    than sample1 and sample2.
  * `flair quantify` writes `<output>.sample_info.tsv` beside the counts file,
    giving the condition and batch of each counts column, and the counts columns
    are now named after the sample alone rather than `sample_condition_batch`.
    `flair diffexp` and `flair diffsplice` read that file.  A counts matrix from
    an earlier FLAIR is still read by taking the fields out of the column names.
  * Because condition and batch are columns of their own, the id, condition and
    batch fields of the quantify manifest may now contain underscores.
  * `flair quantify --sample_id_only` is gone; the counts columns always name the
    sample alone, which is what it asked for.
  * `flair transcriptome --trust_ends` is removed: ends now come from the reads
    assigned to each isoform.
  * `flair transcriptome --filter bysupport` is replaced by `--filter <N>X`, which
    keeps a subset isoform with more than N times its supersets' reads;
    `bysupport` was `1.2X`.  The default is still `nosubset`.
  * `flair transcriptome --normalize_ends` now reports, for each spliced isoform,
    the ends it shares with the isoforms of its gene whose terminal splice sites
    are near its own.
  * `flair transcriptome --ss_window` defaults to 10 (was 15).
  * `count_sam_transcripts` no longer takes `--quality`, `--fusion_dist` or
    `--end_norm_dist`.
  * `flair quantify --tpm` is gone, and `<output>.isoforms.cpm.tsv` is written by
    every run.  The option wrote `<output>.isoforms.tpm.tsv`, which had counts per
    million, never transcripts per million: the counts were scaled to a million and
    not divided by the isoform's length.  That is what was intended, since a long
    read is not one transcript when reads are fragmented, so the file is now named
    for what it contains.  The `counts_to_tpm` program is gone: quantify writes the
    table itself (#718).
  * `flair diffsplice` adjusts the p-values of the four event types as one family.
    DRIMSeq is run once per type, so `adj_pvalue` was corrected within a type and the
    0.05 cut controlled the false discovery rate of four families rather than of the
    events the run tested.  The four `drimseq_<event>_A_v_B.tsv` tables are now written
    by flair from the raw DRIMSeq result of each type, which is kept in the run
    directory with `--keep_intermediate`.
  * `flair diffsplice` calls exon skipping events from the quantified isoforms alone,
    as it already called the other three types.  An event whose inclusion or exclusion
    side came only from isoforms the counts matrix has no row for was written with that
    side zero in every sample, and passed to DRIMSeq with the pseudocount.
  * `flair diffsplice` read usage counts `filtered_by_drimseq` as the events dmFilter
    left untested, which is what it is documented to be.  It was the events given to
    DRIMSeq less the significant ones, so every event tested and found not significant
    was counted as filtered.
  * `flair diffexp` applies its three-read median filter to the counts matrix rather
    than to the counts normalized by gene.  The normalization rescales each sample so
    its gene totals the gene's average, which in a gene whose depth differs between the
    conditions turned one read per sample into hundreds and passed the filter.
  * `flair diffexp` does not test a row whose replicates are constant in both
    conditions.  Such a comparison has no estimate of variability and scipy gives it a
    p-value of exactly 0, which was reported as the strongest result of the run; the
    rounding to integers in the normalization makes constant replicates common at low
    counts.
  * The DRIMSeq table of `flair diffexp` on a `flair spliceevents` counts table
    adjusts its p-values over the features it reports.  The `other` row of each event
    was part of DRIMSeq's family and dropped afterwards, so the adjusted values were
    corrected for rows the run states are not alternatives to test.

## [v3.0.0] 2025-11-31
* General
  * Bug fixes since v3.0.0b1

## [v3.0.0b1] 2025-11-27 (beta 1)
* General
  * Removed dependencies on pandas and rpy2.
  * Added proper logging throughout
* FLAIR align
  * Cleaned up output files - now outputs unfiltered BAM and filtered BED
* FLAIR correct
  * Changed orthogonal junction inputs - now specify whether your file is 
  a bed (--junction_bed) or whether it comes from STAR short-read RNA alignment (--junction_tab)
  * Now support detecting junctions directly from long read data: 
  run intronProspector to generate junction bed, input that via --junction_bed, 
  specify desired junction read support with --junction_support
  * Removed -g genome option, increases speed
  * Now produces sorted output files
* FLAIR collapse
  * cleaned up output files, now only gives: isoforms.bed, isoforms.gtf, isoforms.fa, isoform.read.map.txt
  * (experimental) added filter for removing reads with internal priming. 
  Options: --remove_internal_priming, --intprimingthreshold, --intprimingfracAs
  * allow CDS prediction in collapse with --predictCDS
  * removed genomic range option (too fragile). For parallelization, run FLAIR transcriptome
  * made gtf (annotation) parsing more robust, especially for unsorted files 
  * improved fractional support filtering (with --support < 1)
  * improved isoform haplotyping through longshot - this is being deprecated though, please use FLAIR variants
* FLAIR quantify
  * improved fraction of reads assigned to isoforms and recovered (better handling of ambiguous alignments)
  * improved processing of multiple samples so running requires less available memory and is faster
* FLAIR diffexp and diffsplice
  * recoded directly in R to improve performance
* New modules
  * FLAIR transcriptome
    * Combines the functions of correct and collapse
    * Runs directly from an aligned BAM file
    * Performs more effective parallelization (specify in --parallelmode)
  * FLAIR fusion
    * Detects gene fusions and fusion isoforms
    * Fusion detection accuracy is comparable to JAFFAL and CTAT-lr-fusion
    * Fusion isoform detection is much more accurate
  * FLAIR combine
    * Allows combining transcriptomes generated from different samples
    * Fusion isoforms can be combined with collapsed isoforms to form a full transcriptome
    * Manipulate filtering of single exon isoforms with --include_se
  * FLAIR variants
    * Allows detection of variant-aware transcripts through 
    identification of read clusters with shared variants
    * Uses variants detected either from WGS or from lr-RNA-seq. 
    We recommend Longshot.
    * Good for identifying splicing of specific variants
    * Can be used in conjunction with FLAIR diffexp or diff_iso_usage 
    to identify changes in variant-aware transcripts between samples/groups
* Added FLAIR protocol to improve guidance on running flair


## [v2.2.1] 2025-04-06
* Fixed case where --quality=0 default didn't work, as it tested for greater
  than the cutoff.
* Converted all Python code to use 4-space indentation.  Previously some code
  used tabs, other used 4-spaces.
* Added missing dependencies for plot_isoform_usage.


## [v2.2.0] 2025-05-06
* Returned diffexp and diffsplice as standard modules.  The BioConda
  environment does not include the dependencies for these modules
  and required software does not run on Apple Silicon (ARM64) systems.
* The flair combine functionality is now to a module.  The
  `flair_combine` program is run with `flair combine`.
* Changed default MAPQ minimum quality score to 0. This allows more reads to
  be used in identifying isoforms, which tends to improve the overall models
  with out adversely affecting the accuracy.
* GitHub releases include the Conda YAML files for building FLAIR
  environments.  Useful if the BioConda release has not been manually
  reviewed.
* The FLAIR Docker now includes all dependencies to run diffexp and diffsplice.
* Reorganized the installation documentation.
* Fixed flair_quantify --output_bam crash
* Other bug fixes

## [v2.1.2] 2025-04-17
* Address issue getting BioConda to work
* Bug fixes for collapse command line parsing


## [v2.1.1] 2025-04-10
* converted all programs to use console scripts to allow BioConda to work


## [v2.1.0] 2025-03-27
* Numerous bug fixes.
* Removed support for PSL format.
* Remove `flair 123` to run multiple modules at once.
* Compatibility with Python 3.12 
* Compatibility with Apple ARM64 systems.
* Deprecated `diffExp` and `diffSplice`, they will be removed in a future release.
  Let us know if you use this functionality.  Their dependencies are no longer
  part of the conda package, they can be added the conda environment with
  `misc/flair_diffexp_conda_env.yaml`.
