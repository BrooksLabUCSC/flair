.. _running-label:

Running FLAIR
^^^^^^^^^^^^^

``flair`` is one program and each analysis is a subcommand, as in
``flair transcriptome -o sample1 ...``.  The options below are global and come
before the subcommand.  A global option given after the subcommand is an error
that names it.

.. include:: cli/flair.rst

.. _logging-label:

What a run prints
=================

Every message goes to standard error, so the output files of a run and its log are
separate.  A record is stamped with the time it was logged, and a warning with its
level.

At the default level a run reports its version and command line, each stage as it
starts, each partition or batch as it finishes, and what it produced::

   2026-11-19 15:28:57 FLAIR 3.1.0: flair transcriptome -b reads.bam -g genome.fa ...
   2026-11-19 15:28:57 loading annotation GTF
   2026-11-19 15:28:57 running partitions
   2026-11-19 15:29:41 partition 1 of 3: chr20:35542020-35557634, 34 items, 43.9 s
   2026-11-19 15:30:02 7 isoforms
   2026-11-19 15:30:02 flair transcriptome took 0:01:05

The partition lines are the progress of a long run: a partition is a cluster of
reads and annotated transcripts, and no read crosses one, so the count is of the
work and not of the genome.

``--log-level`` takes the level names of the Python logging module.  ``WARNING``
prints only the warnings and the error that ends a run, ``DEBUG`` prints every
program FLAIR runs with its arguments and the diagnostics of the FLAIR programs a
run starts.  Why the reads of a run were used or not is not logged: it is the
table :ref:`read-usage-label` covers.  ``--log-debug`` sets both
``--log-level DEBUG`` and ``--log-stderr``, and its output is what to send with a bug
report::

   flair --log-debug transcriptome ... 2> run.log

An error is printed whatever level was given.

.. _rerun-label:

Running again under the same output prefix
==========================================

A run writes its outputs under the prefix given to ``-o``, replacing any file of
that name.  Files of an earlier run that this run does not write stay as they are:
a run with ``--generate_map`` followed by one without it leaves the first run's read
map beside the second run's isoforms, and isoform ids are assigned per run, so the
old map names this run's ids for other isoforms.  A run with ``--compress`` followed
by one without it leaves both ``OUTPUT.isoforms.bed.gz`` and
``OUTPUT.isoforms.bed``.  Use a new prefix for a run with different options, or
remove the old files first.

``flair fusion`` reuses the chimeric reads bams an earlier run under the same prefix
left, and ``flair spliceevents`` with ``--keep_intermediate`` the corrected reads in
``OUTPUT.intermediate``, each only where the reads, the genome, the annotation and the
options are those it was made from; each run reports what it reuses and what it makes
again.

A run that is stopped with SIGTERM or SIGINT, as a job scheduler and the terminal
send, removes its temporary directory as a failed run does.  SIGKILL cannot be
caught, so a run stopped with it leaves its temporary directory in ``--temp_dir`` or
``$TMPDIR``, named for the output prefix, to be removed by hand.

.. _compression-label:

Compression
===========

Any text file FLAIR reads may be gzipped, in any subcommand, determined by the file
name extension.  The genome needs random access, so a compressed genome must be
bgzip compressed and indexed::

   bgzip genome.fa
   samtools faidx genome.fa.gz

With ``--compress``, or ``-z``, the files FLAIR writes gain a ``.gz`` suffix: the
TSVs, the isoform BED, the GTF and the FASTA.  The FASTA is bgzip, so
``samtools faidx`` can index it.  BAM, bigBed and PDF files are not gzipped.

Reading and writing are independent: a run may read gzipped input and write plain
output, or the reverse.

Most of the additional programs name their output file rather than a prefix, so they
take no option: end the name in ``.gz`` and the output is gzipped, as with
``gtf_to_bed ANNOTATION.gtf ANNOTATION.bed.gz``.  Three cannot be gzipped this way.
``bed_to_gtf`` writes to standard output, so redirect it through ``gzip``::

   bed_to_gtf ISOFORMS.bed | gzip > ISOFORMS.gtf.gz

``spliceevents_outliers`` and ``plot_isoform_usage`` take ``-o`` as an output prefix
and build fixed names from it.

.. _library-options-label:

What a library requires
=======================

Which options a run needs depends on how the reads were made.  The default path is
oligo-dT primed cDNA whose poly(A) tails are still on the reads: a single-exon read
group takes its strand from the tails of its reads, and an unspliced read ending in
genomic A is taken to be primed inside a transcript.

.. list-table::
   :header-rows: 1
   :widths: 24 24 52

   * - library
     - options
     - why
   * - Kinnex, MAS-seq, other segmented cDNA
     - ``--stranded``
     - segmentation removes the poly(A) tail before alignment, so a single-exon read
       group has no tail to take a strand from.  A group that overlaps annotated
       single-exon transcripts of one strand takes theirs without the option; an
       unannotated single-exon locus is reported only with it
       (:ref:`strand-label`).  The option states that the reads are in their sense
       orientation, which is what segmentation leaves.
   * - direct RNA
     - ``--directRNA``
     - implies ``--stranded``, and accepts the large deletions in UTRs that reverse
       transcriptase leaves across double-stranded RNA
   * - random primed total RNA
     - ``--keep_internally_primed``
     - nothing was primed on poly(A), so the internal priming check only drops real
       transcript ends that lie in A-rich genome
   * - oligo-dT primed cDNA, tails on the reads
     - none
     - the default path

Whether the tails reached the aligner is a property of the BAM, and this counts the
alignments FLAIR reads a tail from, a clipped run of 10 or more A at an end::

   samtools view -F 0x904 sample.bam | awk '
       { total++ }
       match($6, /^[0-9]+S/) {
           n = substr($6, 1, RLENGTH - 1) + 0
           if (n >= 10 && substr($10, n - 9, 10) == "TTTTTTTTTT") { tailed++; next }
       }
       match($6, /[0-9]+S$/) {
           n = substr($6, RSTART, RLENGTH - 1) + 0
           if (n >= 10 && substr($10, length($10) - n + 1, 10) == "AAAAAAAAAA") tailed++
       }
       END { printf "%d of %d alignments have a clipped poly(A) tail\n", tailed, total }'

Near zero on a cDNA library means the tails were trimmed or segmented off, and
single-exon genes need ``--stranded``.  On FLAIR's own test reads, which keep their
tails, the count is 351 of 1013.

A run reports how many single-exon reads it dropped for want of a strand, and
``<output>.read_usage.tsv`` counts them by region under ``strand_unresolved``.  A
large number on a library of this kind is the reads of its single-exon genes.
