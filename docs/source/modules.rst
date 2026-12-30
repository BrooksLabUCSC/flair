.. _modules-label:

Modules
^^^^^^^

Each FLAIR analysis is a subcommand of ``flair``.  See :ref:`running-label`
for the options that come before the subcommand and for how compression
works.

Several samples compared on one transcriptome can be run two ways:

- ``flair transcriptome`` on each sample, then ``flair combine`` on the
  transcriptomes.  This is the recommended way: each sample is a run of its own, so
  large sets of samples run in less memory, and each isoform keeps the support of
  the sample it came from.
- ``flair transcriptome`` once on the merged BAMs of all samples, which reports
  isoforms whose reads are spread over several samples, too few in any one of them
  to be reported.  Merging requires read ids that are unique across the samples; see
  :ref:`alignment-label`.

.. figure:: img/flair_workflow_compartmentalized.svg


.. _alignment-label:

Aligning reads to the genome
============================

FLAIR's subcommands take reads aligned to the genome as a sorted, indexed BAM.

:ref:`flair-protocol-label` compares the aligners; the minimap2 options FLAIR
depends on are explained here.

The simplest alignment is minimap2 followed by ``samtools sort``, in one line:

.. code:: sh

   minimap2 -ax splice -s 40 -G 350k -t 25 --MD --secondary=no -Y genome.fa sample.fastq | samtools sort -o sample.genome_aligned.bam - && samtools index sample.genome_aligned.bam

The reads can be FASTA or FASTQ, gzipped or not.  Stranded reads with their poly(A)
tails still on give the most: the strand of a single exon isoform comes from the
poly(A) tail, and ``flair fusion`` requires stranded reads.  Unstranded reads, and
reads with the tails trimmed, are read as well.  How a read is stranded, and what
``--stranded`` changes, is in :ref:`strand-label`.

Options to consider:

``-ax splice``
    Spliced alignment of long reads, with SAM output. You can also use splice:hq with high-quality reads, although FLAIR has been tested with splice (optimized for lower-quality long-reads).
``-s 40``
    The minimum score of an alignment, roughly its length in matching bases: shorter
    pieces of a read are left unaligned.  For fusion detection, ``-s 40`` keeps shorter
    partner pieces, as a short 5' exon, and matches ``flair fusion``'s
    ``--min_fragment_size`` default.
``-G 350k``
    The longest intron.  Longer allows novel isoforms with long introns.  A fusion from
    a deletion between genes closer than this aligns as one spliced read, which flair
    fusion does not report: to find those, align with a smaller ``-G`` and lower flair
    fusion's ``--min_dist_between_breakpoints`` to match.
``--MD``
    Optional.  The tag records the reference base at each mismatch, so a variant
    caller or samtools can work from the BAM without the genome FASTA.  FLAIR does
    not read it here: the transcriptome alignments that need it are FLAIR's own, made
    with its own ``--MD``.
``--secondary=no``
    Leaves out secondary alignments.  FLAIR uses each read's primary alignment, and
    ``flair fusion`` its supplementary ones.
``-Y``
    Soft clips supplementary alignments, so that each has the whole read's sequence in
    the BAM.  Without it minimap2 hard clips them, leaving out the bases that are not
    part of that alignment.
``-t 25``
    Threads.
``-uf``
    For stranded reads, oriented 5' to 3' as their RNA: splice junctions are taken on
    the read's strand.  ``flair fusion`` requires stranded reads.
``--junc-bed annotation.bed``
    Not recommended: minimap2 moves a read's junctions onto the given ones, which
    leaves novel splicing unreported.

For human reads, the analysis set assembly
`GCA_000001405.15_GRCh38_no_alt_analysis_set <ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz>`__
has no alternate loci for reads to be drawn off onto; the reasons are in a `blog post
by Heng Li <https://lh3.github.io/2017/11/13/which-human-reference-genome-to-use>`__.
Nanopore cDNA reads can be oriented and trimmed with `Pychopper
<https://github.com/epi2me-labs/pychopper>`__ before alignment, which gives the
stranded reads above.

Which file to give FLAIR
------------------------

FLAIR reads the file of reads aligned to the genome, coordinate sorted, with its
index beside it.  It is not the basecaller's reads file, which contains no alignments,
and not a transcriptome aligned BAM, whose coordinates are a transcript's.

- minimap2: the ``samtools sort`` output above, once ``samtools index`` has indexed it
- `pbmm2 <https://github.com/PacificBiosciences/pbmm2>`__: the output of
  ``pbmm2 align --preset ISOSEQ --sort genome.fa sample.hifi_reads.bam sample.genome_aligned.bam``,
  which writes the index as well
- `dorado <https://github.com/nanoporetech/dorado>`__: ``dorado aligner`` sorts and
  indexes what it writes to ``--output-dir``; redirected to a file it writes an
  unsorted BAM, which samtools then sorts and indexes

``samtools view -H sample.genome_aligned.bam`` names the sort order in its ``@HD``
line, as ``SO:coordinate``.

Read ids
--------

An id must name one read of each BAM FLAIR reads.  Between samples ids may repeat:
``flair quantify`` counts each sample's BAM on its own and writes that sample its own
read map.

- running ``flair transcriptome`` on each replicate and combining the transcriptomes
  with ``flair combine`` requires nothing of the ids: a run reads one sample's BAM,
  and combine works on the transcriptomes rather than on reads
- merging replicates or runs into one BAM before ``flair transcriptome`` does: the ids
  must be unique across everything merged

Reads keep the names the instrument gave them, which differ between runs: an ONT
basecaller names each read with a UUID, and a PacBio HiFi read is named
``movie/zmw/ccs``, unique as long as the movie names are.  An id repeats when the same
reads are merged in twice, or when a step between the instrument and FLAIR renames or
renumbers reads.

``flair quantify --generate_map`` stops with an error naming the repeated ids: every
read of a sample passes through its read map, so that check covers the whole sample.
Elsewhere a repeat is detected only where both reads fall in one partition or batch,
so label the reads rather than relying on the check.
Labelling the reads of a BAM leaves its sort order alone, so only the index is
remade::

   samtools view -h sample.bam \
     | awk 'BEGIN{OFS="\t"} /^@/{print} !/^@/{$1=$1"_rep1"; print}' \
     | samtools view -b -o sample.rep1.bam -
   samtools index sample.rep1.bam

Annotation GTF
--------------

``-f``/``--gtf``, and ``--annot_basic``, take an annotation of the genome the reads
are aligned to, such as GENCODE's or Ensembl's, as a GTF, plain or gzipped.

- GTF attributes, ``gene_id "GENE"; transcript_id "TRANSCRIPT";``, not GFF3's
  ``ID=...;Parent=...``.  A GFF3 is converted first, with ``gffread -T`` or
  ``agat_convert_sp_gff2gtf.pl``.
- transcript lines as well as exon lines.  A file of exon lines alone, and a file with
  no transcripts at all, are errors.
- the sequence names of the genome and of the BAM: an annotation naming ``1`` where
  the genome names ``chr1`` is an error, rather than an annotation that matches
  nothing.
- ``start_codon`` lines where isoforms are to get a coding sequence: an isoform's CDS
  starts at the start codon of the annotated transcript it matches.



----

.. _transcriptome-label:

flair transcriptome
===================

Builds a transcriptome, as a BED, a GTF and a FASTA, from a BAM of reads aligned to
the genome, as :ref:`aligning reads to the genome <alignment-label>` describes.  An
isoform is reported when its reads reach the support thresholds, ``--sjc_support``,
``--single_exon_support`` and ``--frac_support``.
For when to count splicing events from reads with ``flair spliceevents`` instead,
see :ref:`choosing-analysis-label`.


**Outputs**

 - ``<output>.isoforms.bed``, ``<output>.isoforms.gtf`` and ``<output>.isoforms.fa``,
   the transcriptome, with ``<output>.isoforms.bb``, the BED as a bigBed
 - ``<output>.isoforms.counts.tsv``, each isoform's reads in this sample
 - ``<output>.aaseq.tsv``, each protein sequence once, by the id the isoforms have
 - ``<output>.isoforms.read.map.tsv``, each isoform's read names, with ``--generate_map``
 - ``<output>.regions.bed``, the regions the transcripts were built in

Options
-------

.. include:: cli/transcriptome.rst

.. rst-class:: module-detail

Partitioning
------------

Transcripts are built a cluster at a time, a cluster being the reads and annotated
transcripts that overlap each other, so no read and no transcript crosses one.  A
cluster's reads are aligned to its annotated transcripts, and its isoforms are built
from its reads alone, so the isoforms do not depend on how the work was divided over
the threads.  The clusters are written to ``<output>.regions.bed``.

.. rst-class:: module-detail

Restricting to specific regions
-------------------------------

``--region`` and ``--region_bed`` build transcripts only in the given regions, such
as the genes of interest, rather than over the whole genome.

- A region is one-based and closed, ``chr12:25,205,001-25,210,000``, or zero-based and
  half-open, ``chr12 25205000 25210000``.  ``--region`` may be repeated, and its
  regions are added to those of ``--region_bed``.
- A region is expanded over the reads and annotated transcripts that overlap it, until
  nothing more overlaps, so the transcripts reported are the same as a whole-genome
  run's.  The expansion can reach a gene next to the region, which is reported too; a
  gene that no overlaps connect to the regions is not reported.
- The expanded regions are written to ``<output>.regions.bed``.
- Isoform and gene ids are numbered within a run, so they are not the ids a whole-genome
  run gives the same transcripts.
- The BAM must be indexed.

.. rst-class:: module-detail

.. _strand-label:

Strand, and single exon reads
-----------------------------

A read's strand determines which transcripts it can be assigned to, and an alignment
does not give it: minimap2 reports the genomic strand of the alignment, which is the
strand of the library fragment, not of the transcript, unless the reads are
directional.

- A spliced read is stranded by its junctions.  An annotated junction, or an
  unannotated GT-AG, is strong evidence; a GC-AG or AT-AC junction is weak, and
  ``--trust_junctions`` takes every input junction's strand as given.
- A read whose junctions are only weak evidence takes the strand of the gene whose
  junction chain or exons it matches.  One matching no gene is dropped, and counted
  as ``strand_unresolved`` in ``<output>.read_usage.tsv``.
- An unspliced read has no strand of its own.  Its single-exon isoform's strand comes
  from the poly(A) tails of the reads grouped at the same locus.  Where none of them
  has a tail, as the reads of a Kinnex library do not, the strand comes from the
  annotated single-exon transcripts the group overlaps, when they are all on one
  strand.  A group left without a strand is dropped, and the run reports how many
  reads that was.
- ``--stranded``, which ``--directRNA`` implies, states that the reads are in their
  sense orientation.  Every read then keeps its alignment's strand, is corrected only
  with junctions on that strand, and is assigned only to transcripts on that strand.

``--stranded`` changes what happens to unspliced reads in two ways:

- Reads are grouped into single-exon isoforms by strand as well as by overlap, so a
  sense and an antisense transcript at one locus are both reported.  Without it, the
  reads of a locus are one group whichever strand they came from.
- The internal priming check reads the 3' end alone, the end the read's strand gives.
  Without a strand, either end in A-rich genome makes the read internally primed, so
  reads are dropped that ``--stranded`` keeps.  ``--keep_internally_primed`` keeps
  them in either case.

``flair quantify`` does not have ``--stranded``: an unspliced read there is counted
for the single-exon isoform it covers of either strand (:ref:`quantify-label`).

Which libraries require ``--stranded``, and how to tell from a BAM whether the reads
still have their poly(A) tails, is in :ref:`library-options-label`.


----

.. _fusions-label:

flair fusion
============

This identifies gene fusions and generates a fusion transcriptome.
To incorporate this fusion transcriptome in downstream analysis,
use ``flair combine`` to merge it with normal isoforms.

Its input is a BAM of all the reads aligned to the genome, as :ref:`aligning reads to the
genome <alignment-label>` describes, with ``-s 40`` to keep short partner pieces.

``flair fusion`` requires stranded reads, each oriented 5' to 3' as its RNA.
The 5' and 3' genes of a fusion come from the order of a read's pieces, so a
reversed read gives the fusion backwards, which is then rejected as having its
5' gene in antisense.  Fusions are missed in poorly stranded data, such as some
older PacBio data.

Each piece of a final fusion isoform gets its gene as ``flair transcriptome`` gives an
isoform its gene: by the annotated junctions and splice sites it shares with genes,
counting its splice sites at the fusion junctions, so a piece of only a gene's first
exon has its donor, and never by where reads end.  A piece with neither keeps the gene
of the preliminary fusion.  An isoform two of whose pieces are of one gene is left
out: ``flair fusion`` does not call rearrangements within a gene.

The fusion isoforms are built by ``flair transcriptome`` from the fusion reads, which are
often 5' truncated.  By default, as transcriptome's ``--filter nosubset``, an isoform
that is a part of another is dropped, and a truncated read counts for no isoform, so a
fusion can have many fewer final reads than preliminary ones: of a KIF5B--RET fusion's
123 reads, mostly 5' truncated, 6 were in its isoforms.  For the most recall, as for
reporting fusions, give ``--filter comprehensive``, every spliced subset isoform kept,
and ``--frac_support 0``, every isoform however few of the fusion's reads it has: that
fusion's isoforms then had 111 of its reads.

``flair fusion`` is configured for human genomes: its paralog table and its filters of
immunoglobulin genes and mitochondrial fusions are human.  It has been tested with
GENCODE, RefSeq and Ensembl references, and recognizes chromosomes as UCSC and GENCODE
(chr12), RefSeq (NC_000012.12) and Ensembl (12) name them, leaving out mitochondria and
unplaced scaffolds.

**Output**

sample.fusions.tsv
    Table of the fusions, most final reads first: the genes 5' to 3', those of its
    final isoforms, the reads of the preliminary fusion and of its final isoforms, the number of isoforms, the best
    supported breakpoint and isoform, and their reads.  A breakpoint is each junction
    between consecutive loci, in fusion order and comma-separated, as the last base of
    the 5' locus and the first base of the 3' one, 1-based,
    ``chrom:pos(strand)--chrom:pos(strand)``
sample.fusions.isoforms.bed
    The fusion transcriptome as a BED, a line per locus of a fusion isoform, with its
    position in the fusion in the ``pos_in_fusion`` column
sample.fusions.isoforms.gtf, sample.fusions.isoforms.bb
    The fusion transcriptome as GTF and bigBed
sample.fusions.isoforms.fa
    The fusion transcriptome as a FASTA
sample.fusions.isoforms.counts.tsv
    The reads of each fusion isoform, as ``flair transcriptome``'s isoforms.counts.tsv
sample.fusions.isoforms.read.map.tsv
    Each fusion isoform's read names
sample.fusions.aaseq.tsv
    The proteins of the productive fusion isoforms, by the ``aaseq_id`` of the BED
sample.fusions.prelim.bed
    The preliminary fusions' loci, with their reads and distances to a TSS
sample.genome_aligned.chim.bam, sample.transcriptome_aligned.chim.bam
    The chimeric reads of the genome alignment and of the alignment to annotated
    transcripts, reused by a later run with the same output name when the inputs it
    was given are those the file was made from, which is recorded in a
    .provenance.json beside it: ``-b`` and ``--min_fragment_size`` for the
    genome-aligned one, and those with ``-g`` and ``-f`` for the transcriptome
    one.  A run given anything else makes the file again, and reports which it
    reuses and which it makes again

The intermediate files, the synthetic fusion genome (sample.synthetic_fusion_genome.fa),
its annotation, the reads aligned to it (sample.synthetic_aligned.bam) and the flair
transcriptome output of that alignment, are written in a directory of the run's own, in
``--temp_dir`` or ``$TMPDIR``, and removed at the end.  ``--keep_intermediate`` keeps that
directory and reports where it is, for viewing fusion isoforms on the synthetic genome.

Options
-------

.. include:: cli/fusion.rst


----

.. _combine-label:

flair combine
=============

Combines FLAIR transcriptomes into one transcriptome.  The transcriptomes to combine
are named in one of three mutually exclusive ways: ``--manifest``, ``--prefixes`` or
``--isoform_beds``.

Manifest example, one BED file path per line, blank lines and lines starting with
``#`` skipped (absolute paths are recommended):

.. code:: text

    sample1.FLAIR.isoforms.bed
    sample2.FLAIR.isoforms.bed
    sample1.fusion.isoforms.bed
    sample2.fusion.isoforms.bed

Each input is a flair BED, as ``flair transcriptome``, ``flair fusion`` and ``flair isoalleles``
write it.  Its ``read_support`` (column 16) and ``frac_support`` (column 17) must be
set, since ``--min_reads`` and ``--frac_support`` filter on them; an isoform
without them is an error.  An annotation is given with ``-f``, as a GTF; an annotation
BED, such as gtf_to_bed writes, has neither the support columns nor the other flair
BED columns, and is rejected.  Each input is also one sample's BED, naming one sample
in its ``samples`` column (column 22).  A combined BED names every sample its isoforms
came from and contains their summed reads, so combining combined BEDs would give each of
those samples the reads of all of them; such a BED is rejected.  Combine every
sample's BED in a single run rather than in stages.

Isoforms of the same splice junctions and strand from different samples are combined
into one.  An annotation GTF (``-f``) is recommended.  Each combined
isoform then gets its gene, reference transcript, CDS and productivity from that
annotation, as ``flair transcriptome`` would give them, whatever annotation or FLAIR version
the samples were run with.  This lets samples run with different annotations be
combined.  The proteins are numbered anew, in ``combined.aaseq.tsv``.  Fusion isoforms
keep the samples' genes.  Without ``-f``, the samples' genes, CDS and productivity are
used, an isoform that samples gave different genes or reference transcripts is an
error, and isoforms have no protein ids, as each sample numbers its own.

Isoforms of alleles, from ``flair isoalleles``, can be combined, but without their allele
information: the alleles of an isoform are combined into one isoform, with a warning.
Their ``read_support`` is per allele, while their ``frac_support`` is the isoform's
share of its gene's reads, so ``--frac_support`` keeps or drops an isoform's
alleles together.  Either way, isoforms without an annotated gene are grouped into
novel genes as ``flair transcriptome`` groups them, and isoform and gene ids are numbered
in genome order, so they do not depend on the order of the samples.

``flair combine`` writes a counts file of the counts its samples' transcriptomes
already had.  For counts that are comparable between samples, run ``flair quantify``
on every sample against the combined transcriptome.

**Outputs**

 - ``<output>.combined.isoforms.bed``, ``.gtf``, ``.fa`` and ``.bb``, the combined
   transcriptome
 - ``<output>.combined.isoforms.counts.tsv``, each sample's reads for each combined
   isoform, as that sample's transcriptome counted them
 - ``<output>.combined.isoforms.map.tsv`` and ``<output>.combined.genes.map.tsv``,
   each combined id against the sample ids it came from, ``samples:id`` with the
   samples comma separated
 - ``<output>.combined.aaseq.tsv``, the proteins, numbered anew; written with ``-f``

Options
-------

.. include:: cli/combine.rst


----

.. _quantify-label:


flair quantify
==============

Counts the reads of each isoform in each sample, from the samples' reads aligned to
the genome, for a set of isoforms such as ``flair combine``'s.  Each read is counted
for at most one isoform, one it is full-length for, so the counts of different
samples, and of the isoforms of a gene, can be compared.

**Samples**

``--manifest`` is a TSV with a header, a row per sample, of four columns: its id, its
condition, its batch, and its reads aligned to the genome as a sorted, indexed BAM::

   sample_id	condition	batch	bam
   sample1	condition1	batch1	mydata/sample1.bam
   sample2	condition1	batch1	mydata/sample2.bam
   sample3	condition2	batch1	mydata/sample3.bam
   sample4	condition2	batch1	mydata/sample4.bam

The header may begin with ``#``; after it, lines starting with ``#`` and blank lines
are skipped, which is how a sample is commented out.  A header naming other columns,
a row of other than four fields, fields separated by spaces, a sample id given twice,
a missing or unindexed BAM, and a BAM with none of the isoforms' chromosomes (as
``chr1`` against ``1``) are errors.  A relative path in a manifest is read relative to the directory flair runs
in, not the manifest's directory, so absolute paths are safest.

**Isoforms**

``--isoform_bed`` is a FLAIR isoform BED, the 25 columns ``flair transcriptome``,
``flair combine`` and ``flair fusion`` write: an isoform's gene id is its 13th column.
A gene's isoforms must be on one chromosome and strand, and each isoform's name must
be unique in the set.  A set from an older ``flair combine`` can have a gene on both
strands: combine its samples again.  The pieces of a fusion isoform, sharing its name,
are counted as the fusion.

**How reads are counted**

A read counts for an isoform it is full-length for: aligned across all of the
isoform's splice junctions, with few mismatches and indels within 5 bases of each, and
into its first and last exons.  A read whose junctions are a contiguous run of a longer
isoform's is the shorter isoform's, not the longer one's, which it does not cover.

- A read whose junctions are exactly those of one isoform, aligned cleanly at its
  splice sites, is counted for it without realignment.
- Other spliced reads are aligned with minimap2 to the sequences of the isoforms of
  their locus and counted for the isoform their best alignment is full-length for.  A
  large deletion in an isoform's first or last exon, as reverse transcriptase skipping
  across double-stranded RNA leaves in a 3' UTR, is tolerated, unless it is on a GT-AG,
  GC-AG or AT-AC splice motif: a read spliced where the isoform is not is another
  isoform's.
- An unspliced read is counted for the single-exon isoform it covers more than half
  of whose ends are nearest its own, and never for a spliced isoform, as in ``flair
  transcriptome``.  An unspliced read's strand is not known, so a single-exon isoform of
  either strand can take it; see :ref:`strand-label`.
- A fusion's reads are its chimeric reads, those with a supplementary alignment or 40
  or more bases clipped at an end, aligned to its fused transcript, its pieces' exons
  in order: a read must be full-length across the fusion junctions too.  They are not
  counted for the fusion's partner genes as well.

Genes that overlap are counted together, and each read is considered once, so a read
fitting the isoforms of two overlapping genes is counted for the one it fits best,
not for both.  With ``--trust_ends``, a read also needs its ends within 50 bases of a
spliced isoform's, for protocols giving full-length molecules.  With
``--normalize_ends``, each spliced isoform is given, for counting, the furthest ends
of its gene's isoforms with terminal exons like its own, so reads are not lost to where
an isoform's ends were placed.

**Output**

``<output>.isoforms.counts.tsv`` opens with the two id columns, the gene and the isoform, and
has a column of read counts per sample, named by its id, a row per isoform of a gene:

.. code:: text

   gene_id	isoform_id	sample1	sample2	sample3	sample4
   FLG00000001	FLT00000001	21	12	10	10
   FLG00000001	FLT00000002	7	6	7	15

Each row is one isoform of one gene, named by the two leading id columns described
in :ref:`ids-label`.  A fusion isoform's gene is the fusion's.

The condition and batch of each column are in ``<output>.isoforms.sample_info.tsv``, written
beside the counts file, which ``flair diffexp`` and ``flair diffsplice`` read:

.. code:: text

   sample_id	condition	batch
   sample1	condition1	batch1
   sample2	condition1	batch1
   sample3	condition2	batch1
   sample4	condition2	batch1

Because these are columns of their own, the id, condition and batch fields may
contain any characters. A counts matrix from an earlier FLAIR, whose columns are
named ``sample_condition_batch``, is still read by taking the fields back out of the
column name.

The sample info file is found beside the counts matrix, by the matrix's name, so the
two are moved, renamed and copied together.  A matrix without one is read as a matrix
written before FLAIR 3.1, taking the condition and the batch from each column name,
and the error naming the missing file is reported only when some column name has no
underscore.  A sample id containing an underscore is split there, so keep the sample
info with the matrix.

``<output>.isoforms.cpm.tsv`` has the counts as counts per million: each count over the
sample's counted reads, times a million, so each column sums to a million.  A sample
with no reads counted has 0 throughout, with a warning.  These are counts per million
rather than transcripts per million: a long read is not one transcript, since reads are
fragmented, so no length normalization is done.  With
``--generate_map``, ``<output>.isoforms.<sample id>.read.map.tsv`` lists each sample's reads by
isoform, under a header, a row of an isoform's name and its reads' names,
comma-separated.  With ``--compress`` these are all written gzipped.

**Temporary files**

The reads realigned and minimap2's alignments are written to a directory of the
run's own in ``--temp_dir``, by default ``$TMPDIR`` or the system temporary directory,
which is best on a local disk, and removed when the run ends, even on failure, unless
``--keep_intermediate``.  ``-t`` sets how many batches of genes are counted at once,
and minimap2 is given the threads left idle as the run finishes.

Options
-------

.. include:: cli/quantify.rst



----

.. _diffexp-label:

flair diffexp
=============


``flair diffexp`` needs ``R`` and the R packages :ref:`installing-label` lists,
which the standard conda environment does not install.

Tests differential expression and differential usage between exactly two conditions
of 3 or more replicates each.  Name the two conditions with ``--condition_a`` and
``--condition_b``; ``--condition_a`` is the reference, so fold changes are reported
for ``--condition_b`` relative to it.  With neither given, the two conditions are
used in sorted order, which makes the control the reference when its name sorts
first, as with ctl and test.  Two R packages do the testing:

 - `DESeq2 <https://bioconductor.org/packages/release/bioc/html/DESeq2.html>`__, on
   genes and on isoforms, for differential expression.
 - `DRIMSeq <https://bioconductor.org/packages/release/bioc/html/DRIMSeq.html>`__, on
   isoforms only, for differential usage: whether an isoform's share of its gene
   changes between the conditions.

Without replicates, use the :ref:`diff_iso_usage <diff-iso-usage-label>` program.

**Splicing events**

``--counts_matrix`` may also be the counts of :ref:`flair spliceevents <spliceevents-label>`,
``OUTPUT.spliceevents.counts.tsv``.  Its rows are compared as an isoform's are within its
gene: an event's alternatives (``event`` and ``alternative``).  Only usage is tested, with
DRIMSeq and the t-test normalized by gene, since an event's reads are not a gene's
expression, so there are no DESeq2 tables.  An event's ``other`` row counts toward its
total, but is not tested.  In the outputs, the ``gene_id`` column contains the event and
the ``feature_id`` or ``isoform_id`` column ``event|alternative``.

``flair spliceevents`` writes that sample info file itself when its manifest names
the conditions, the four field form.  With the two field form it has none to write,
so write ``OUTPUT.spliceevents.sample_info.tsv`` beside the counts yourself, a header
and then a line per sample column, in the order of the columns:

.. code:: text

   sample_id	condition	batch
   sample1	ctl	batch1
   sample2	ctl	batch1
   sample3	test	batch1

Without it, the sample columns must be named ``sample_condition_batch``.

The matrix must name exactly two conditions: ``--condition_a`` and ``--condition_b``
select which of them is the reference, not which pair of several to compare.  With
more than two, cut the matrix and its sample info down to the two to compare.

**Outputs**

``--output`` is a file name base, as it is in every other subcommand, and each file
below is written as ``OUTPUT.<name>``, where ``A`` is ``--condition_a`` and ``B`` is
``--condition_b``.  Fold changes are reported for ``B`` relative to ``A``, so naming
the conditions the other way round negates them and renames these files.

 - ``genes_deseq2_A_v_B.tsv`` Filtered differential gene expression table.
 - ``genes_deseq2_QCplots_A_v_B.pdf`` QC plots, described in the `DESeq2 manual
   <https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html>`__.
 - ``isoforms_deseq2_A_v_B.tsv`` Filtered differential isoform expression table.
 - ``isoforms_deseq2_QCplots_A_v_B.pdf`` QC plots
 - ``isoforms_drimseq_A_v_B.tsv`` Filtered differential isoform usage table
 - ``isoforms_sig_exp_change_norm_by_gene.tsv`` Isoforms whose usage changes, from
   a t-test on counts normalized by gene.

The tables before filtering, and the R scripts' own diagnostics, are written to a
directory of the run's own in ``--temp_dir``, ``$TMPDIR`` by default, which is
removed at the end unless ``--keep_intermediate`` is given.

The columns of the four tables, each row being one gene or one isoform of the row
the matrix was built from:

 - the two DESeq2 tables: ``gene_id`` or ``isoform_id``, ``baseMean``,
   ``log2FoldChange`` of B against A, ``lfcSE``, ``pvalue`` and ``padj``, the
   adjusted p-value DESeq2 filtered on.
 - the DRIMSeq table: ``feature_id``, ``gene_id``, a column per sample of the two
   conditions, named as the counts matrix names them, then ``lr``, DRIMSeq's
   likelihood ratio, and ``adj_pvalue``.
 - ``isoforms_sig_exp_change_norm_by_gene.tsv``: ``gene_id``, ``isoform_id``,
   ``delta_usage``, the change in the isoform's share of its gene, B minus A,
   between -1 and 1, and ``adj_pval``, Holm-Sidak adjusted and written to six
   significant digits; only rows below 0.05 are written.


Options
-------

.. include:: cli/diffexp.rst


Notes
-----

DESeq2 and DRIMSeq are written for short read experiments, which have many reads for
each expressed gene.  The lower coverage of long reads gives more false positives.

For example, this counts table of two groups, s and v, of three samples each:

.. code:: text

    gene   s1    s2      s3      v1      v2      v3
       A    1     0       2       0       4       2
       B  100    99     101     100     104     102

Gene A averages 1 read in group s and 2 in group v, and its counts range from 0 to
4.  Gene B varies by as much, from 99 to 104, and is not called differentially
expressed, because that variation is small beside its counts.

FLAIR keeps a gene whose reads, summed over the samples of one group, reach
``--min_expression``, so a gene of a few reads can be reported as significant.

The results tables are filtered to rows below p 0.05 and ordered by p-value.  The
tables before filtering are in the run's own directory, which
``--keep_intermediate`` keeps.

----

.. _diffsplice-label:

flair diffsplice
================

``flair diffsplice`` needs ``R`` and the R packages :ref:`installing-label` lists,
which the standard conda environment does not install.

Calls alternative splicing events from isoforms and their counts.  Four event types
are called:

 - intron retention (ir)
 - alternative 3' splice site (alt3)
 - alternative 5' splice site (alt5)
 - exon skipping, a cassette exon (es)

With 3 or more samples per condition, ``--test`` runs DRIMSeq on the events, which
tests each event's usage between the two conditions.  Its own options are below.

Without replicates, the event tables are tested with the
:ref:`diffsplice_fishers_exact <diffsplice-fishers-exact-label>` program instead.

**Outputs**

``--output`` is a file name base, as it is in every other subcommand, and each file
below is written as ``OUTPUT.<name>``:

 - ``alt3.events.quant.tsv``
 - ``alt5.events.quant.tsv``
 - ``es.events.quant.tsv``
 - ``ir.events.quant.tsv``

If DRIMSeq was run, where ``A`` is ``--condition_a`` and ``B`` is ``--condition_b``:

 - ``drimseq_alt3_A_v_B.tsv``
 - ``drimseq_alt5_A_v_B.tsv``
 - ``drimseq_es_A_v_B.tsv``
 - ``drimseq_ir_A_v_B.tsv``

The event tables DRIMSeq was given and its own diagnostics are written to a
directory of the run's own in ``--temp_dir``, ``$TMPDIR`` by default, which is
removed at the end unless ``--keep_intermediate`` is given.

All four are written whichever events were called: an event type that called nothing, or
whose events DRIMSeq found nothing significant in, leaves a file of only its header.

Each row is one side of one event: ``feature_id``, ``gene_id``, the event the two
sides belong to, a column per sample of the two conditions, named as the counts
matrix names them, then ``lr``, DRIMSeq's likelihood ratio, and ``adj_pvalue``.  The
adjustment is Benjamini-Hochberg over the events of all four types together, which
are the events the run tested, rather than within each type; only rows at or below
0.05 are written.

Options
-------

.. include:: cli/diffsplice.rst


Notes
-----

The results tables are filtered to rows below p 0.05 and ordered by p-value.  The
tables before filtering are in the run's own directory, which
``--keep_intermediate`` keeps.

For a complex splicing example, note the 2 alternative 3' splice sites, 3
intron retention, and 4 exon skipping events in the following set of
isoforms that ``flair diffSplice`` would call and the isoforms that are
considered to include or exclude the each event:

.. figure:: img/toy_isoforms_coord.svg

.. code::

   a3ss_feature_id       coordinate                    sample1 sample2 ... isoform_ids
   inclusion_chr1:80(+)   chr1:80-400(+)_chr1:80-450(+)     75.0    35.0    ... a,e
   exclusion_chr1:80(+)   chr1:80-400(+)_chr1:80-450(+)     3.0     13.0    ... c
   inclusion_chr1:500(+)  chr1:500-650(+)_chr1:500-700(+)   4.0     18.0    ... d
   exclusion_chr1:500(+)  chr1:500-650(+)_chr1:500-700(+)   70.0    17.0    ... e

.. code::

   ir_feature_id             coordinate        sample1 sample2 ... isoform_ids
   inclusion_chr1:500-650(+)  chr1:500-650(+)    46.0    13.0    ... g
   exclusion_chr1:500-650(+)  chr1:500-650(+)    4.0     18.0    ... d
   inclusion_chr1:500-700(+)  chr1:500-700(+)    46.0    13.0    ... g
   exclusion_chr1:500-700(+)  chr1:500-700(+)    70.0    17.0    ... e
   inclusion_chr1:250-450(+)  chr1:250-450(+)    50.0    31.0    ... d,g
   exclusion_chr1:250-450(+)  chr1:250-450(+)    80.0    17.0    ... b

.. code::

   es_feature_id             coordinate        sample1 sample2 ... isoform_ids
   inclusion_chr1:450-500(+)  chr1:450-500(+)    83.0    30.0    ... b,c
   exclusion_chr1:450-500(+)  chr1:450-500(+)    56.0    15.0    ... f
   inclusion_chr1:200-250(+)  chr1:200-250(+)    80.0    17.0    ... b
   exclusion_chr1:200-250(+)  chr1:200-250(+)    3.0     13.0    ... c
   inclusion_chr1:200-500(+)  chr1:200-500(+)    4.0     18.0    ... d
   exclusion_chr1:200-500(+)  chr1:200-500(+)    22.0    15.0    ... h
   inclusion_chr1:400-500(+)  chr1:400-500(+)    75.0    35.0    ... e,a
   exclusion_chr1:400-500(+)  chr1:400-500(+)    56.0    15.0    ... f

The ``coordinate`` column and the feature ids contain a junction's BED coordinates, the
zero-based start and the end, written 5' to 3', so on the minus strand the first
number is the larger: ``chr12:25215560-25215436(-)``.  ``flair spliceevents`` names an
event the same way, so an event of one locus is written alike in both, though the two
analyses are separate and an event of one is not always an event of the other.

----

.. _spliceevents-label:

flair spliceevents
==================

For when to count splicing events from reads rather than build isoforms, see
:ref:`choosing-analysis-label`.

``flair spliceevents`` counts alternative splicing events in each sample directly
from its reads aligned to the genome, without building isoforms first, so it suits
fragmented or degraded libraries and datasets of variable quality, which flair
transcriptome assembles less well.  Its events resemble ``flair diffsplice``'s, but they are
counted from reads, while diffsplice derives them from isoforms and their counts, so
the two are separate analyses, not steps of one.  Reads are corrected against the annotation, and
optionally short-read junctions, as ``flair transcriptome`` corrects them, and assigned to
genes as ``flair transcriptome`` assigns them: to annotated genes, a read through two genes
to both, and reads of no annotated gene, over all samples, to novel genes named for
their locus.  Unspliced reads count only as fragments, for starts and ends: one
whose 5' end lies in an annotated last exon, or within 100 bases past its splice
site, is a 3' fragment, whose end counts as one of the gene's transcript ends, and
one whose 3' end lies in an annotated first exon, or within the same 100 bases of its
splice site, is a 5' fragment, whose start counts as a start.  A
read overlapping several genes' exons is the fragment of the one whose exons share the
most bases with it, if it's at that gene's first or last exon; a tie leaves it out.
Without ``--stranded``, the genes of both strands count, as an unspliced read's
strand is not known.  The first and last exons are those of ``--annot_basic``, if
given.  Other unspliced reads are left out.  It finds these events:

 - exon skipping (es), and complex exon skipping (ces): a skipping junction against
   every way the reads include the exons between its ends, several exons, or one
   exon with alternative splice sites
 - alternative 5' and 3' splice sites (alt5, alt3), and alternative 5' and 3'
   splice sites shared by a group of junctions (alt5ss, alt3ss)
 - intron retention (ir): a junction's reads against the reads with an exon across it,
   and in its ``other`` row the reads of junctions both of whose splice sites are
   within 100 bases of its own, which do not retain it either.  A junction with under
   ``--junc_frac_of_event`` of all the reads over it in every sample, those of every
   junction overlapping it too, is none, as a shifted copy of an intron or a junction
   of few reads nested in a long one, whose retained reads are the long intron's
 - alternative first and last exons (afe, ale): only exons whose junction reads,
   over all samples together, rarely have an exon before (or after) them count, as
   a truncated read makes an internal exon look like a first or last one
 - alternative transcription starts and ends (tss, tts)

Each event has a row for each of its alternatives, such as an exon's inclusion and
exclusion, and an ``other`` row for its reads that fit none of them.  An event is
found from its alternatives of at least ``--feature_support`` reads in some sample
that are alternative: their part of the event's reads at least
``--junc_frac_of_event`` in some sample, and at most 1 minus it in some sample, the
same one or another, so one used alone in a sample and not at all in another is.
How that part differs between samples is left to what reads the tables, as
spliceevents_outliers.  An event's main
alternative, too common to be alternative, is a row too when it has a tenth of the
event's reads in some sample, and the reads of the rest are its ``other`` row.

The events of splicing (es, ces, alt5, alt3, alt5ss, alt3ss, ir) are found among
reads linked by shared splice sites, whatever their genes, so overlapping genes and
readthroughs do not split an event's reads.  Each is then given the gene annotated
with most of its introns, those of all its alternatives, the ``other`` row's too:
each intron scores 2 for a gene annotated with it, or failing that 1 for each of its
splice sites the gene has, weighted by the intron's share of the reads of all the
event's introns, so a rare alternative counts little.  A tie goes to the gene of
more annotated transcripts, so a gene rather than a readthrough of it.  Genes still
tied are all given, comma-separated.
An event sharing no intron or splice site with the annotation, as in a novel gene,
gets the gene of most of its reads.  First and last exons and starts and ends are
found per gene: a read's first exon and start with the gene it starts in, its last
exon and end with the gene it ends in.

An event is named ``TYPE|CHROM:START-END(STRAND)|GENE``, its locus being its skipped
exon for es, and otherwise the outer bounds of its introns, in BED coordinates written
5' to 3' as ``flair diffsplice`` writes them, so on the minus strand the first number
is the larger, and its gene, as the ``gene_id`` column, the genes
comma-separated if tied, so the events of two genes of one locus, as the ends of a gene
and a readthrough of it, are distinguished.  Each row is one alternative of its event, named by
what sets it apart from the event's other rows: ``inc`` and ``exc`` for es and
``exc`` for ces, the exons
included of a ces's other rows, ``retained`` and ``spliced`` for ir, the introns of
each alternative of alt5, alt3, alt5ss, alt3ss, afe and ale, the position of each
end of tss and tts, and ``other``.  Introns and exons are written as the junction
columns write them, in BED coordinates, and an end as the coordinate of its base.
For example, an exon skip and an alternative 3' splice site::

   es|chr12:25215560-25215436(-)|ENSG00000133703.12    inc
   alt3|chr1:200-350(+)|G1                             200-300

The tables' coordinate columns use the same coordinates, each list in transcription
order.  An event's PSI, percent spliced in, is the share of the reads at its locus
that have one of its alternatives, and is computed two ways: over the event's own
reads (PSIjunc), which is more sensitive, and over all reads covering the event's
locus (PSItot), which favors events that are strong overall.  A sample needs
``--event_support`` reads of an event for a PSI.

With ``--region`` or ``--region_bed``, only events inside the regions are reported:
those whose junctions and exons all lie in a region, whose reads all overlap it, and
the start, end, first and last exon events of genes whose annotated junctions (a novel
gene's reads' junctions) all lie in one, so a region around a gene's annotated exons,
or only its spliced part, reports them.  An event reaching past a region is left out,
not reported from part of its reads, so nothing next to a region is wrong, only
missing.
A region is expanded over the reads and annotated transcripts that overlap it, until
nothing more overlaps, so a gene's reads are all in one region however far they reach.
Its reads are corrected over their whole length, wherever the region ends, and the
expanded regions are written to ``OUTPUT.spliceevents.regions.bed``.  The samples of a
region are corrected in parallel.  ``--region`` takes a region as one-based and closed,
``chr12:25,205,001-25,210,000``, or zero-based and half-open, ``chr12 25205000
25210000``, and may be repeated.

Reads are corrected a cluster at a time, a cluster being the reads and annotated
transcripts that overlap each other, so no read and no transcript crosses one.  A
cluster's reads are aligned to its annotated transcripts, not the chromosome's, and
every read of an event is counted in the cluster that reports it.

Clusters are grouped into partitions of about 1000 reads and annotated transcripts,
run in parallel, one task each.  ``--partition_items`` sets the count, and 0 gives a
partition per chromosome.  It sets how much work a task is and changes no result.

The manifest is a TSV with a header, a row per sample: the sample's id and the path
to its sorted and indexed BAM file::

   sample_id	bam
   sample1	sample1.genome_aligned.bam
   sample2	sample2.genome_aligned.bam

It may instead be a ``flair quantify`` manifest, the same four columns: the sample id,
its condition, its batch and the BAM file.  The conditions are written beside the
counts table as ``OUTPUT.spliceevents.sample_info.tsv``, which is what ``flair
diffexp`` reads to compare the events of two conditions::

   sample_id	condition	batch	bam
   sample1	ctl	batch1	sample1.genome_aligned.bam
   sample2	test	batch1	sample2.genome_aligned.bam

The header states which of the two forms a manifest is in, and every row has the
columns it names.

**Outputs**

 - ``OUTPUT.spliceevents.counts.tsv``, the reads of each event row in each sample,
   with the row's ``event``, ``alternative``, ``event_type``, ``gene_id`` and
   ``gene_name``, the annotation's name of the gene, empty if it has none,
   ``additional_genes`` and ``additional_gene_names``, the other annotated genes
   sharing an intron or splice site with a splicing event, best scoring first, to
   find all the events that could be a gene's, and its
   ``junctions_included``, ``junctions_excluded``, ``outer_junctions`` and
   ``exons``, and ``novel_junctions``, the row's introns that are not annotated:
   those its reads splice, the skipping junctions of an exon skip's exclusion.  An
   event of an annotated gene can have novel alternatives, so these, rather than
   the gene, find novel splicing
 - ``OUTPUT.spliceevents.psi_junc.tsv`` and ``OUTPUT.spliceevents.psi_tot.tsv``, the
   rows' PSIs, empty where a sample has too few reads
 - ``OUTPUT.spliceevents.totals.tsv``, each event's reads (``event_reads``) and the
   reads covering its locus (``locus_reads``) in each sample, the PSIs' denominators
 - ``OUTPUT.spliceevents.bed``, the event rows for a genome browser, named
   ``EVENT|ALTERNATIVE`` and scored by their median PSIjunc
 - ``OUTPUT.spliceevents.regions.bed``, the regions reads were corrected in

**Temporary files**

Each partition's corrected reads and the alignments they come from are written to a
directory of the run's own in ``--temp_dir``, by default ``$TMPDIR`` or the system
temporary directory, which is best on a local disk, and removed when the run ends,
even on failure.  With ``--keep_intermediate`` they are kept in
``OUTPUT.intermediate`` instead, where a rerun with ``--keep_intermediate`` reads the
corrected reads it finds rather than correcting those samples again.  Given both, the
run reports that ``--temp_dir`` is not used and keeps the files in
``OUTPUT.intermediate``.

A sample's corrected reads are reused only where the sample's BAM, the genome, the
annotations, the junction files and the correction options are those they were
corrected from, which is recorded in a .provenance.json beside each file.  A rerun
with other options corrects those samples again, and reports which files it reuses
and which it makes again.

Outlier samples, whose PSI of an event is far from the other samples', can be found
from these tables with the :ref:`spliceevents_outliers <spliceevents-outliers-label>`
script.

Options
-------

.. include:: cli/spliceevents.rst

----

.. _isoalleles-label:

flair isoalleles
================

Splits each isoform's reads by haplotype, and in a tumor and normal pair by the
somatic variants they have, and gives the sequence and protein of each group: for
example, isoform 1's reads in the tumor on haplotype H1, on H2, and on H2 with
a somatic KRAS G12V. The haplotypes come from an upstream phasing tool, such as
WhatsHap, which tags each read with its haplotype; ``flair isoalleles`` does not call or
phase variants itself.

**Before running it**

1. Build the isoforms and count the reads with FLAIR as usual. Every sample needs
   a read map from ``flair quantify --generate_map``, made with the same isoform bed
   given here (``<output>.isoforms.<sample>.read.map.tsv``)::

     flair quantify --manifest MANIFEST.tsv -g GENOME.fa --isoform_bed ISOFORMS.bed --generate_map -o QUANT

2. Phase the germline variants and haplotag the reads, as with WhatsHap, giving a
   phased VCF and a BAM whose reads have HP (haplotype) and PS (phase set) tags.
   WhatsHap is not in the conda environment; see :ref:`whatshap-install-label`.
   In a pair, phase the normal's germline variants and haplotag both the tumor and the
   normal reads with them, so H1 and H2 mean the same in both::

     whatshap phase --ignore-read-groups -o NORMAL.phased.vcf.gz --reference GENOME.fa NORMAL.vcf.gz NORMAL.bam TUMOR.bam
     tabix -p vcf NORMAL.phased.vcf.gz
     whatshap haplotag --ignore-read-groups -o TUMOR.haplotagged.bam --reference GENOME.fa NORMAL.phased.vcf.gz TUMOR.bam
     whatshap haplotag --ignore-read-groups -o NORMAL.haplotagged.bam --reference GENOME.fa NORMAL.phased.vcf.gz NORMAL.bam

   The VCFs given to ``flair isoalleles`` must be bgzipped and indexed (``tabix -p vcf``).

3. If only some of the germline variants were phased, as when the phasing tool was
   given only the heterozygous calls, also give all of them, unphased, with
   ``--germline_vcf``. Every passing call there is a germline variant, phased by
   ``--phased_vcf`` where it can be. Without it, the homozygous variants would be
   missing from the sequences, and in a pair a tumor call the normal makes but did not
   phase could be taken for somatic.

**One sample**

Each isoform's reads are split by haplotype, H1, H2 or untagged, and each group with
reads gets a sequence with its germline variants::

  ``flair isoalleles`` --isoform_bed ISOFORMS.bed -g GENOME.fa \
      --bam SAMPLE.haplotagged.bam --read_map QUANT.isoforms.SAMPLE.read.map.tsv \
      --phased_vcf SAMPLE.phased.vcf.gz -o SAMPLE

**A tumor and normal pair**

``--bam`` and ``--read_map`` are the tumor's, ``--normal_bam`` and ``--normal_read_map``
the normal's, and ``--phased_vcf`` the normal's phased germline variants. The tumor's
reads are also split by the somatic variants they have. The somatic variants come
from exactly one of:

``--tumor_vcf TUMOR.vcf.gz``
    The tumor's own variant calls, from the same caller as the normal's. A passing
    tumor call that the normal does not call is somatic if at least
    ``--min_normal_depth`` (default 10) normal reads inform the site. With fewer, the
    normal cannot show the variant is not germline, as in an exon the normal barely
    expresses, so it is left out and listed in ``excluded.tsv``.
``--somatic_vcf SOMATIC.vcf.gz``
    The calls of a dedicated somatic caller, such as ClairS or DeepSomatic. Every
    passing call is somatic, as the caller called it, with no further filter.
``--variant CHROM:POS:REF>ALT`` (may be given more than once)
    Only these variants are somatic, whatever the VCFs call. Use it for a known
    driver that the normal also calls, as when tumor cells are in the normal sample,
    which would otherwise be taken as germline. ``CHROM:POS`` alone takes every alt a
    VCF has at that position. The sequences then contain no other somatic variant, and a
    given variant with few normal reads is warned of.

::

  ``flair isoalleles`` --isoform_bed ISOFORMS.bed -g GENOME.fa \
      --bam TUMOR.haplotagged.bam --read_map QUANT.isoforms.TUMOR.read.map.tsv --sample_name TUMOR \
      --normal_bam NORMAL.haplotagged.bam --normal_read_map QUANT.isoforms.NORMAL.read.map.tsv --normal_name NORMAL \
      --phased_vcf NORMAL.phased.vcf.gz --germline_vcf NORMAL.vcf.gz --tumor_vcf TUMOR.vcf.gz -o PAIR

``--germline_vcf NORMAL.vcf.gz`` is only needed when ``NORMAL.phased.vcf.gz`` contains
just some of the normal's calls (see above). With ``--tumor_vcf``, a tumor call is
somatic only if it is none of the normal's germline calls.

**How reads are grouped**

- A read's haplotype is its HP tag, H1 or H2, or ``untagged`` when the phasing
  could not place it. A phasing that numbers more haplotypes, H0 or H3, gives those
  groups too.
- A read's PS tag names the phase block its HP tag numbers the haplotypes of. Where
  an isoform's phased hets are all in one block, a read tagged in another is untagged
  on that isoform, since its H1 is a different haplotype, and the reads moved are
  reported in ``warnings.tsv``.
- Germline variants: homozygous ones are in every sequence, and phased hets on their
  haplotype. The untagged group's sequence, and that of a haplotype beyond H1 and H2,
  has the homozygous variants alone, no phased het being on it. An unphased het is put on the haplotype with at least
  ``--carrier_min`` (0.9) of the isoform's tagged reads that have it, of at least
  ``--min_tagged`` (10); otherwise the reference base is kept, with a warning.
- Somatic sets, in a pair: the somatic variants a read has make its set, numbered
  per gene by reads, most first (S1, S2, ...), so variants on one molecule are one
  set and those of different subclones different sets. A read's group is its
  haplotype and set, such as ``H2-S1``. A read that does not inform every somatic site
  defining its isoform's sets, by not reaching it or by a deletion over it, may have
  the one it misses, so its group is ``H2-S?``, which is counted but gets no sequence.
- ``flair quantify`` assigns a read to a spliced isoform only if it reaches a few bases
  into the first and last exons, so every assigned read covers the internal exons
  but not all of the terminal exons, such as UTRs. Somatic sites in the internal exons
  or next to the splice sites define the sets. A somatic site further into a terminal
  exon is added to a group's sequence only if the group's reads that reach it all
  have it, and at least one does (``terminal_sites.tsv``). An isoform with no other
  somatic site has its terminal ones define the sets.
- Each sequence's CDS starts at the isoform's annotated start codon and runs to the
  first stop in the variant sequence, so nonsense, frameshift and stop-lost variants
  move its end. Its productivity follows ``flair transcriptome``'s rules.
- Each protein is named ``FLPV`` and 16 hexadecimal digits of its sequence's SHA-1,
  so one sequence has one id whatever gene, allele group, sample or run produced it,
  which is how every FLAIR output names proteins (:ref:`ids-label`). The ids of the
  isoform set given to ``--isoform_bed`` are not reused, so an allele's protein has a
  new id even where it is the isoform's reference protein. ``protein_change`` in
  ``<output>.isoalleles.sequences.tsv`` is ``none`` for that case, and
  ``<output>.isoalleles.aaseq.tsv`` gives the sequence of every id written, to join
  against the isoform set's own ``aaseq.tsv``.
- Only isoforms with reads get sequences, and only the groups with reads, so an
  isoform whose reads are all untagged has one ``untagged`` sequence and no H1 or H2.
  Fusion isoforms are left out.

**Outputs**

- ``OUTPUT.isoalleles.counts.tsv``: a counts matrix, a row per isoform and group,
  ``gene_id`` the isoform and ``isoform_id`` ``isoform|group``, a column per sample, so
  ``diff_iso_usage`` and ``flair diffexp`` compare groups' usage within an isoform
- ``OUTPUT.isoalleles.fa``, ``.bed``, ``.bb``: the sequences, ``isoform|group``, as a
  FASTA and a flair BED with each one's CDS, productivity, protein, reads and samples
- ``OUTPUT.isoalleles.aaseq.tsv``: each protein once, by id
- ``OUTPUT.isoalleles.sequences.tsv``: per sequence, its variants, productivity,
  protein, its change from the isoform's own protein and, for a somatic group, from
  the same haplotype's
- ``OUTPUT.isoalleles.variants.tsv``, ``.somatic_sets.tsv``, ``.excluded.tsv``,
  ``.terminal_sites.tsv``, ``.warnings.tsv``: the variants used, the somatic sets, the
  tumor-only calls left out, the terminal-exon decisions, and the warnings
- ``OUTPUT.isoalleles.genes.tsv``: per gene and sample, the share of its spliced reads
  that ``flair quantify`` assigned, which is small in long genes of many 5'-truncated reads
- with ``--generate_map``, ``OUTPUT.isoalleles.<sample>.read.map.tsv``, and with
  ``--label_bams``, ``OUTPUT.isoalleles.<sample>.bam``, whose reads name their isoform
  and group in the ``IA`` tag (in IGV, group alignments by tag IA)

The read maps are not loaded whole: each worker reads only the rows of its batch of
genes, by their offsets, from a plain or bgzipped map (``flair quantify`` writes them
bgzipped under ``--compress``), or a copy of a gzipped one in ``--temp_dir``.

Options
-------

.. include:: cli/isoalleles.rst
