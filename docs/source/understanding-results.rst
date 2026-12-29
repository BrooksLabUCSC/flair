.. _understanding-results-label:

Understanding FLAIR results
^^^^^^^^^^^^^^^^^^^^^^^^^^^

A run reports what it produced, such as the isoforms of ``flair transcriptome`` or
the counts of ``flair quantify``.  It also writes a table of what became of the reads
that are not in that output: ``OUTPUT.read_usage.tsv``, where ``OUTPUT`` is the file
name base given to ``-o``.

Every subcommand writes it; ``flair diffsplice`` only when it tests.

The subcommands that read tables rather than reads count what those tables are of:
``flair combine`` the isoforms of each sample, and the reads supporting them, ``flair
diffexp`` the genes and isoforms of a counts matrix, and ``flair diffsplice`` the
alternative splicing events of each type.

.. _read-usage-label:

The read usage table
====================

A stage is a point where a subcommand can discard what it is given.  Each stage
records what entered it, what left it, and a reason for each read in between::

   sample  region                   stage               reason                      unit       count
   sample1 chr20:35542020-35592231  intake              entered                     alignment  90
   sample1 chr20:35542020-35592231  intake              left                        alignment  90
   sample1 chr20:35542020-35592231  correction          entered                     read       90
   sample1 chr20:35542020-35592231  correction          junction_correction_failed  read        6
   sample1 chr20:35542020-35592231  correction          left                        read       84
   sample1 chr20:35542020-35592231  grouping            entered                     read       84
   sample1 chr20:35542020-35592231  grouping            left                        read       84
   sample1 chr20:35542020-35592231  candidate_isoforms  entered                     read       84
   sample1 chr20:35542020-35592231  candidate_isoforms  left                        read       84
   sample1 chr20:35542020-35592231  isoform_filtering   entered                     isoform    13
   sample1 chr20:35542020-35592231  isoform_filtering   entered                     read       84
   sample1 chr20:35542020-35592231  isoform_filtering   subset_of_another_isoform   isoform     5
   sample1 chr20:35542020-35592231  isoform_filtering   subset_of_another_isoform   read        6
   sample1 chr20:35542020-35592231  isoform_filtering   left                        isoform     8
   sample1 chr20:35542020-35592231  isoform_filtering   left                        read       78

The columns are in :ref:`file-formats-label`.  Reading one stage:

* ``entered`` less the counts of its reasons is ``left``.  Above, 90 reads entered
  correction, 6 failed it, and 84 left it.
* a stage that discards isoforms counts both: the isoforms and the reads they
  contained, which the run drops with them.  Above, 5 of the region's 13 candidate
  isoforms were subsets of another, and 6 reads went with them.
* the intake stage of ``flair transcriptome``, ``flair spliceevents`` and ``flair
  quantify`` counts alignments.  A read has several, and the secondary and
  supplementary ones are left out there, so a count of them is not a count of reads
  dropped.  Every stage after it counts reads, each of which reached it as one
  primary alignment.  ``flair fusion`` starts at ``chimera_intake``, which counts
  reads, and ``flair combine``, ``flair diffexp`` and ``flair diffsplice`` start by
  counting isoforms, genes or events.
* the rows are per region, so a count for the whole run is a sum over the regions,
  and a region with an unexpected count can be run on its own.

Some reasons are not reads dropped
----------------------------------

A read passed from one stage to the next is a row of the stage it leaves, so that a
stage's entered less its reasons is still what left it.  These rows are handoffs:

* ``realigned``, in ``flair quantify``: the read was not assigned from its genome
  alignment, and is what enters the realignment stage.
* ``in_an_earlier_batch`` and ``counted_for_a_fusion``, in ``flair quantify``: another
  batch of genes, or the counting of fusion isoforms, counts the read.

The table does not balance against the input
--------------------------------------------

Nothing counts the reads of the input, which would cost a pass over each BAM, so the
table has no run-wide total and the used and discarded counts do not sum to the reads
given to the run.

What the table does give is a chain: what left one stage against what entered the
next.  Where those differ, the reads between them are accounted for by nothing, which
is visible as a gap rather than absorbed into a percentage.  The summary line a run
prints names what its own count was of, such as ``of 449 reads over the isoforms, 312
counted for an isoform``, and is not a fraction of the input either.

.. _read-discards-label:

Naming the reads
================

The counts say how many and why.  ``--read_discards`` also writes
``<output>.read_discards.tsv``, a row per read the run did not use: the read's name
first, then which alignment of the read the row is of, the sample, the region, the
stage, the reason, and a detail naming what the reason rests on: the mapping quality
it was below, the place and junction count of the isoform it was dropped with, or
what became of each of its alignments to a transcript.  An isoform dropped never reaches the ids a
run reports, so the detail names its place rather than an id that nothing else has.  The four subcommands that read reads take the
option: ``flair transcriptome``, ``flair quantify``, ``flair spliceevents`` and
``flair fusion``.

The other four do not.  ``flair combine``, ``flair diffexp`` and ``flair diffsplice``
read tables rather than reads, and what they drop is named in their own outputs.
``flair isoalleles`` does read a BAM, and counts reads at its ``allele_grouping``
stage, but names no read: what it leaves out is in its own outputs, such as the
variants of ``<output>.isoalleles.excluded.tsv``.

To find one read::

   grep m54284U_201123_202240/28902124/ccs output.read_discards.tsv

A read is named once per stage, for the reason it ended at there, so the rows of a
stage and reason count the same as that stage and reason in
``<output>.read_usage.tsv``.  A name repeats across samples and regions, which read
it in each, and across stages: a read whose junction correction failed is still
given to the realignment as well, so both can discard it.

The ``aln`` column is ``p``, ``s`` or ``S`` where the stage counts alignments, which
an intake stage does.  A read whose primary alignment is used still has a row there
for each secondary alignment left out, so those rows are not reads dropped.

Two kinds of reason name no read.  ``realigned``, ``in_an_earlier_batch``,
``counted_for_a_fusion`` and ``restored`` pass the read to another stage or program,
which counts it.  ``superset_reported`` restates a loss the isoform filtering counted
and named already.

The counts are written whatever the options are.  This file is not: a row per
discarded read of a whole library is a large file, where the counts are a few hundred
rows whatever the run.  :ref:`read-usage-region-label` is the way to look at one
locus.

.. _read-usage-reasons-label:

The reasons
===========

flair transcriptome and flair spliceevents
------------------------------------------

``flair spliceevents`` reads and corrects reads as ``flair transcriptome`` does, so
it has the ``intake``, ``correction`` and ``grouping`` stages and their reasons.  It
builds no isoforms, so the ``candidate_isoforms``, ``realignment``,
``isoform_filtering``, ``backup_subsets`` and ``final_support`` stages below, and the
reasons under them, are ``flair transcriptome`` alone.

.. list-table::
   :header-rows: 1
   :widths: 25 20 55

   * - Reason
     - Stage
     - What it is, and what changes it
   * - ``low_quality``
     - intake
     - MAPQ below ``--quality``.
   * - ``secondary_alignment``, ``supplementary_alignment``
     - intake
     - Not the read's primary alignment.  ``--keep_supplementary`` keeps the
       supplementary ones.
   * - ``wrong_reference``, ``outside_region``
     - intake
     - The alignment is not in the region being run.
   * - ``junction_correction_failed``
     - correction
     - A splice junction of the read is supported by no annotated junction and by too
       few other reads.  ``--junction_support``, ``--ss_window``, ``--junction_bed``,
       ``--junction_star`` and the annotation given with ``-f`` change what supports
       one.
   * - ``single_exon_not_kept``
     - correction
     - An unspliced read where single-exon reads are not kept.
   * - ``internally_primed``
     - grouping
     - An unspliced read ending in genomic A, taken to be primed inside a transcript
       rather than at its end.  ``--keep_internally_primed`` keeps these.
   * - ``strand_unresolved``
     - grouping
     - Neither the read's junctions nor an annotated gene gave the strand.  For a
       single-exon group, an annotated single-exon transcript it overlaps gives the
       strand; ``--stranded`` takes the strand of the alignment.  See
       :ref:`strand-label`.
   * - ``not_a_terminal_exon_fragment``
     - grouping
     - flair spliceevents only: an unspliced read that is a fragment of no annotated
       gene's first or last exon.  ``--annot_basic`` gives the annotation those exons
       are taken from.
   * - ``support_below_threshold``
     - candidate_isoforms
     - The reads of a junction chain, or of a cluster of single-exon reads, are fewer
       than ``--sjc_support`` or ``--single_exon_support``.  A junction chain's reads
       are passed to the realignment, which counts each of them for an isoform its
       chain is part of, so they are counted as ``realigned`` rather than named here;
       the isoforms are counted under this reason.  A single-exon cluster's reads are
       not realigned, so the cluster takes them with it and they are named.
   * - ``no_isoform_fits``
     - realignment
     - No isoform the run built has the read's junction chain, or has that chain as a
       run of its own, so there is nothing to realign the read to.  A read of an
       isoform the filter removed is named by that filter instead.
   * - ``subset_of_another_isoform``
     - isoform_filtering
     - The isoform's junctions are a run of a longer isoform's.  ``--filter``
       comprehensive or ginormous keeps these.  An isoform dropped here can be put
       back by ``--subset_backup_support``, which the backup_subsets stage states.
   * - ``restored``, ``superset_reported``
     - backup_subsets
     - Of the isoforms the subset filter removed, those put back once the isoforms
       containing them turned out to fail support, and those left dropped because one
       of those isoforms is reported.  ``--subset_backup_support 0`` turns the
       reconsideration off.
   * - ``no_transcript_passed``, ``clipping_beyond_genomic``, ``excess_clipping``,
       ``unmapped``
     - realignment
     - The read was realigned to the isoforms built from the reads and counted for
       none of them.  Its detail states what became of each of its alignments.
   * - ``support_below_threshold``
     - final_support
     - The isoform's reads, as the realignment counted them, are fewer than
       ``--sjc_support`` or ``--single_exon_support``, or its share of its gene's
       reads is below ``--frac_support``.  This is the last filter of a run, and what
       it drops is in no other output.
   * - ``in_a_terminal_exon``
     - isoform_filtering
     - A single-exon isoform starting inside the 3' terminal exon of a spliced
       isoform, so it is a fragment of that transcript's end.
   * - ``contained_or_low_expression``
     - isoform_filtering
     - A single-exon isoform inside another, without the reads to be reported
       separately.

flair fusion
------------

The stages count the chimeric reads, those whose alignment is in pieces in more than
one place.  A read aligned in one piece is no candidate for a fusion and is counted
by neither stage.

.. list-table::
   :header-rows: 1
   :widths: 25 20 55

   * - Reason
     - Stage
     - What it is, and what changes it
   * - ``low_quality``
     - chimera_intake
     - A piece of the read is aligned to the genome below ``--quality``.  The check
       is of the genome alignment only: aligned to transcripts, a read of a gene with
       several overlapping isoforms has a low MAPQ whatever its quality.
   * - ``foldback``
     - chimera_intake
     - The read's pieces fold back on themselves, which is an artifact rather than a
       fusion.
   * - ``not_a_fusion_candidate``
     - fusion_grouping
     - The read's pieces are in one gene, in more than ``--max_loci`` genes, or its
       5' gene is not annotated.
   * - ``below_min_support``
     - fusion_grouping
     - The reads of the gene pair are fewer than ``--min_support``.
   * - ``too_many_partners``
     - fusion_grouping
     - The fusion is as likely a misalignment, for any of: a gene of it is in more
       than ``--max_partners`` fusions in the same role, a gene appears in it twice,
       its genes are paralogs or share a name, one of them is an immunoglobulin gene
       (``IGK``, ``IGH``, ``IGL``, ``IGF``), or one of its loci is not on a nuclear
       chromosome.
   * - ``no_fusion_called``
     - fusion_grouping
     - The reads of the pair gave no breakpoint, such as when none of them reaches
       within ``--max_dist_to_tss`` of the 5' gene's start.

flair combine
-------------

.. list-table::
   :header-rows: 1
   :widths: 25 20 55

   * - Reason
     - Stage
     - What it is, and what changes it
   * - ``single_exon_not_kept``
     - combining
     - A single-exon isoform, where ``--remove_single_exon`` was given.
   * - ``support_below_threshold``
     - combining
     - The isoform's reads, summed over the samples it is in, are fewer than
       ``--min_reads``, or its share of its gene's reads is below ``--frac_support``
       in every one of them.  With ``--max_ends`` above 1 each group of similar ends
       is then tested on its own, except that the group with the longest ends is kept
       when no group passes.

flair isoalleles
----------------

.. list-table::
   :header-rows: 1
   :widths: 25 20 55

   * - Reason
     - Stage
     - What it is, and what changes it
   * - ``not_in_the_bam``
     - allele_grouping
     - The read map gives the read to one of the gene's isoforms and ``--bam`` does
       not contain it.  The read map and the BAM are of different runs, or the BAM
       was filtered after it was quantified.

A gene's own counts are in ``<output>.isoalleles.genes.tsv``, and each variant left
out for too little normal depth, with that depth, in
``<output>.isoalleles.excluded.tsv``.  Those are not counted in this table.

flair diffexp and flair diffsplice
----------------------------------

.. list-table::
   :header-rows: 1
   :widths: 25 20 55

   * - Reason
     - Stage
     - What it is, and what changes it
   * - ``below_min_expression``
     - expression_filtering
     - flair diffexp: neither condition's reads for the gene or isoform, summed over
       its samples, reach ``--min_expression``, so it is left untested rather than
       tested and reported as not significant.
   * - ``filtered_by_drimseq``
     - drimseq_filtering_es, _alt5, _alt3, _ir
     - flair diffsplice: DRIMSeq's dmFilter left the event untested, by
       ``--min_samps_gene_expr``, ``--min_samps_feature_expr``, ``--min_gene_expr``
       and ``--min_feature_expr`` together.  The counts are of the events given to
       DRIMSeq against those it tested, since the filtering is its own, so the four
       thresholds are one reason here.  An event it tested and found not significant
       is counted as left, not as filtered.  A stage per event type, since the
       question is usually about one of them.

flair quantify
--------------

.. list-table::
   :header-rows: 1
   :widths: 25 20 55

   * - Reason
     - Stage
     - What it is, and what changes it
   * - ``secondary_alignment``, ``supplementary_alignment``
     - batch_intake
     - Not the read's primary alignment.  ``--keep_supplementary`` keeps the
       supplementary ones.
   * - ``over_no_isoform``
     - batch_intake
     - The alignment overlaps none of the isoforms given with ``--isoform_bed``.  A
       transcriptome that does not cover the locus is the usual cause.
   * - ``no_sequence``
     - batch_intake
     - The BAM record has no read sequence, so the read cannot be realigned.
   * - ``in_an_earlier_batch``, ``counted_for_a_fusion``
     - batch_intake
     - Not reads dropped: another batch of genes, or the counting of fusions, counts
       them.
   * - ``no_single_exon_isoform``
     - direct_assignment
     - An unspliced read over no single-exon isoform.  Unspliced reads are never
       realigned, so there is nothing else for them to be counted for.
   * - ``unmapped``
     - realignment
     - minimap2 aligned the read to none of the batch's transcripts.
   * - ``no_transcript_passed``
     - realignment
     - The read aligned to a transcript but is not full length for it: it does not
       cover every junction and reach into the first and last exons.  This is the
       usual reason for a read counted in a genome browser and not by FLAIR.
   * - ``clipping_beyond_genomic``, ``excess_clipping``
     - realignment
     - The alignment to the transcript is clipped more than the read's genome
       alignment was.

.. _read-usage-region-label:

Run a region while investigating
================================

The table has a row per region, stage and reason, so a whole genome run writes
thousands of rows and a run of one locus writes tens.  When the question is about one
gene or one locus, run that region rather than reading the table of a whole run::

   flair transcriptome -b reads.bam -g genome.fa -f annotation.gtf \
       --region chr20:35,542,020-35,592,231 -o kras_check

``--region`` takes several, and ``--region_bed`` takes a file of them.  Both are
accepted by ``flair transcriptome`` and ``flair spliceevents``.  A region run is also
fast enough to repeat with a threshold changed, which is how to tell a filter that is
too strict from reads that were never going to be counted.

``flair quantify`` has no region option.  Give it an ``--isoform_bed`` of the
isoforms of interest instead, which limits the reads it takes in and the table it
writes.
