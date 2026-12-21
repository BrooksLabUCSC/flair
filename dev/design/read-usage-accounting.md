# Read usage accounting

Why a read was used or not used, recorded rather than logged.
BrooksLabUCSC/flair#739.

## The problem

A FLAIR run reports how many reads it used and gives no account of the rest.  A run
that reports a quarter of its reads looks like a run that reports all of them, and a
low quality library, a threshold set wrong and an incomplete annotation look alike.

What exists now:

- `run_logging.count_reads_read` and `report_reads_used`, called by flair
  transcriptome and flair quantify alone.  One line, two numbers, no reason.
- 25 `logging.debug` calls that each state a reason, one line per read.  Unusable at
  scale, produced only when the whole run is repeated at `--log-level DEBUG`, and
  formatted on every read whether or not debug logging is on, since the f-string is
  built before the call.
- Three lines in `identify_prelim_fusions` that do aggregate by reason.  The form this
  design generalizes, written in one module for that module alone.

The quantify line is also wrong as it stands.  It prints `of N reads read` where N is
`direct + num_realign`, counted after `_in_this_batch` has excluded the reads over no
isoform locus and after `batch_reads` has discarded, with nothing recorded, every
unspliced read that matched no single-exon isoform.

## Stages

A stage is a point where a subcommand can discard what it is given.  Each stage
records what entered it, what left it, and the reasons for the difference.

The stages are per subcommand, and the unit is not reads everywhere:

| subcommand | unit | stages |
|---|---|---|
| transcriptome | read | intake, correction, annotation match, isoform filtering |
| quantify | read | batch intake, direct assignment, realignment |
| fusion | read | chimera intake, fold-backs, fusion grouping |
| spliceevents | read | intake, correction, strand resolution |
| combine | isoform | end grouping, support filtering |
| isoalleles | read per allele group | to be enumerated against the code |
| diffexp | gene, isoform | expression filtering |
| diffsplice | event, isoform | sample count filtering |

The reasons already stated in the code, which the tables take over:

- intake, `read_processing.should_process_read`: MAPQ below `--quality`, secondary,
  supplementary, wrong reference, outside the region.  A read fails at the first of
  these, so the recorded reason is the first, not every one that would apply.
- correction, `read_correction`: junction correction failed, single-exon where
  single-exon reads are not kept.
- realignment and annotation match, `count_sam_transcripts`: unmapped, antisense,
  soft clipping beyond the genomic clipping, excess soft clipping, large indel, not
  full length, stringent or splice check failed, no transcript passed.
- isoform filtering, `flair_transcriptome` and `gene_identification`: support below
  the threshold, strand unresolved, single-exon starting in a 3' terminal exon,
  contained or low expression, subset of another isoform.
- fusion, `identify_prelim_fusions`: a piece below MAPQ, fold-back, support below
  `--min_support`.

`spliceevents_reads.py:157` discards a whole group of reads and does not count them.
That site needs a count before it can be a row.

## Reads and isoforms are different losses

Isoform filtering discards an isoform and its reads with it.  The read was usable and
the isoform it supported was not.  A table that mixes that with a read the code
rejected is read wrongly, so the unit column separates them: a row counting isoforms
and a row counting the reads those isoforms contained are two rows.

## Attribution: the region, not the locus

A read discarded before gene identification has no gene.  Such a row names the
region it was read from.

The region is a constant of the worker task, available at every discard point
(`region.name`, `batch['chrom']`), so a worker writes rows already labelled and the
parent combines the files as it combines the intermediate BEDs.  A locus would cost
an interval search per discarded read and is ambiguous in both of the cases that
matter: a read over two overlapping genes has two, and an intergenic read has none.
Intersecting a region table with genes afterwards is one bedtools call.

Two places have no region.  Fusion's chimera identification iterates over the whole
BAM with no partition, so its rows name the chromosome of the read's pieces.  combine, diffexp
and diffsplice read tables rather than reads.

## The tables do not close

Nothing counts the input, so used plus discarded does not equal what was given to the
run.  This is deliberate: counting the input costs a pass over each BAM.

What follows from it:

- Every stage reports its own entered and left.  There is no run-wide total.
- The gap between one stage's left and the next stage's entered is what nothing
  accounts for.  Printed as a chain, the gap is visible rather than absorbed into a
  percentage.
- No summary states a fraction of the input unless something counted the input.  The
  existing line is reworded to name the denominator it has.

## The files

`read_usage_tsv.py`, in the style of `read_map_tsv.py`.

Summary, always written:

| column | |
|---|---|
| sample | the sample, one table per run with many samples |
| region | the region the rows were counted in, empty where there is none |
| stage | |
| reason | empty on the rows counting what entered and what left |
| unit | read, isoform, gene, event |
| count | |
| gene | where the stage has one |

Per item, written only when requested, in the manner of `--generate_map`: the read
name, the stage, the reason it ended at, and a detail column for the value that
determined it, such as the MAPQ.

The read name is the first column because the use of this file is `grep readname`,
not a join against the read map.  One row per read per stage keeps that grep short.

Rows are written as the reads are read, not collected and written at the end: a
worker of a deep library over a large locus would otherwise hold a row per discarded
read.  Without the option nothing per read is held at all.

A read discarded by one stage can be discarded by another: a read whose junction
correction failed is still given to the realignment, so both name it.  One row per
read per stage is the rule, not one row per read.

`count_sam_transcripts` is run as a child program, so it writes its own rows to a file
the caller names, as it does for the read map, and the caller combines them.

One row per read, with the outcome it ended at.  The reasons that discarded each of a
read's transcript alignments are a second granularity, written only with the option:
a read with four alignments must not produce five rows that something then counts.

## Order of work

1. transcriptome and quantify: the tables, the stage chain, the reworded summary.
2. fusion and spliceevents.
3. combine, isoalleles, diffexp and diffsplice.

The 25 `logging.debug` calls are replaced as each stage is implemented, not kept
beside the tables: two statements of one fact drift apart, and the calls cost a
formatted string per read at every log level.
