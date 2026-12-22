.. _ids-label:

FLAIR gene and isoform identifiers
==================================

FLAIR assigns its own identifiers to the genes, isoforms and protein sequences it
defines.  :ref:`file-formats-label` gives the files they are written in.

.. list-table::
   :header-rows: 1
   :widths: 20 20 60

   * - Identifier
     - Example
     - Description
   * - gene id
     - ``FLG00000001``
     - Identifies a gene, annotated or novel.
   * - isoform id
     - ``FLT00000001``
     - Identifies one isoform of one gene.
   * - amino acid sequence id
     - ``FLP00000001``
     - Identifies one protein sequence. Isoforms that translate to the same
       sequence share an id. An isoform with no coding prediction has none, and
       neither has any isoform of a ``flair combine`` run without ``-f``.
   * - amino acid sequence id, ``flair isoalleles``
     - ``FLPV3b570c9677189539``
     - Identifies one protein sequence, as ``FLP`` does. ``flair isoalleles``
       names a protein from the sequence itself, so the id is the same in every
       run.

Each is a three letter prefix and eight digits. The ``flair isoalleles`` protein id
is ``FLPV`` and 16 hexadecimal digits.

The numbers are unique within one FLAIR run, not across runs. Two runs over the same
reads can give the same gene or isoform different numbers, so an id is only
meaningful alongside the output it was written with. ``flair combine`` numbers
afresh, so an id in a combined transcriptome is unrelated to the id the same isoform
had in the per-sample transcriptome it came from.

The numbers are not the order of the rows. Each output is sorted by coordinate and
numbered in another order: ``flair transcriptome`` numbers its isoforms in the order
its partitions produced them, and ``flair combine`` numbers each combined isoform by
the coordinates of its first piece and then writes every piece in its own place, so a
fusion's second piece has a number out of order. Read an id from the row it is on
rather than counting rows.

Without ``-f``, ``flair combine`` writes no protein ids and no
``combined.aaseq.tsv``, although its isoforms keep the CDS and productivity their
samples gave them: each sample numbers its own proteins, so a sample's ``FLP`` id
would state nothing about the combined output. Give ``-f`` to have the proteins
predicted from the annotation and numbered for the combined output.

Each output names its own proteins, one id to a sequence: two isoforms of one
output that translate to the same protein share its id, and an id of one output
states nothing about another's. ``flair isoalleles`` follows this with ids of its
own, and reuses none of the ids of the isoform set it was given. It builds each from
the SHA-1 of the protein, rather than numbering them, because its genes are
processed in parallel by several workers, which cannot share a counter. So its ids,
alone among FLAIR's, are the same in every run and across runs: the same protein has
the same ``FLPV`` id whatever gene, allele group, sample or run produced it. To tell
whether an allele's protein is the isoform's reference protein, read the
``protein_change`` column of ``<output>.isoalleles.sequences.tsv``, which is ``none``
where it is unchanged; to match one against the proteins of the isoform set, join the
two ``aaseq.tsv`` files on the sequence.

A fusion isoform has an isoform id and a gene id of its own. The genes it joins keep
their own gene ids, listed in transcript order.

Derived identifiers
-------------------

Three identifiers FLAIR derives are named for what they are made of, so their ids have
parts, with a separator that the component ids cannot contain:

.. list-table::
   :header-rows: 1
   :widths: 25 30 45

   * - What
     - Form
     - Where
   * - an allele of an isoform
     - ``FLT00000001|H1``
     - the counts matrix, BED, FASTA and read map of ``flair isoalleles``
   * - a splicing event
     - ``es|chr1:100-200(+)|ENSG00000188243.13``
     - the ``event`` column and the BED name of ``flair spliceevents``, whose BED
       name adds ``|alternative``
   * - a fusion
     - ``ERGIC3--KRAS``
     - the ``fusion`` and ``gene_ids`` columns of ``flair fusion``'s table

A row of a ``flair spliceevents`` counts table is named ``event|alternative`` where
a counts matrix names an isoform, since that is what the row counts.

Releases before FLAIR 3 joined the two with an underscore,
``ENST00000225792.10_ENSG00000108654.15``. That cannot be split reliably, since gene
ids contain underscores of their own, so FLAIR no longer writes or reads it.
``bed_to_gtf`` reads the gene column only with ``--is_flair_bed``; without it, every
BED is rejected unless given ``--force``, which uses each isoform name as its gene id
too.
