"""Shared filter + junction-correction + grouping for FLAIR pipelines."""

import logging

from flair import read_usage
from flair.annotation_precheck import splice_sites_cleanly_aligned
from flair.isoform_data import Junc, ReadRec
from flair.read_processing import should_process_read, add_corrected_read_to_groups, fetch_reads


def _correct_from_annot_match(read, readrec, match, aligned_juncs, *, annots, genome, sj_to_ends,
                              junction_corrector, trust_strand, check_motifs):
    """Correct a read that aligned to an annotated transcript, from the annotation, or
    from intron support where the match would drop junctions the alignment has.
    Returns whether the read was corrected; it is not when the transcript has no
    junctions, or when trust_strand and the gene is on the other strand."""
    tid, startindex, startdist, endindex, enddist = match
    # alignment targets are named by transcript id, unique across genes
    gene = annots.transcript_to_gene[tid]
    exons = annots.transcript_to_exons[(tid, gene)]
    annot_juncs = [Junc(exons[x].end, exons[x + 1].start) for x in range(len(exons) - 1)]
    if len(annot_juncs) == 0 or (trust_strand and annots.gene_to_strand[gene] != readrec.strand):
        return False
    newstart = annot_juncs[startindex].start - startdist
    newend = annot_juncs[endindex].end + enddist
    juncs = tuple(annot_juncs[startindex:endindex + 1])
    from_introns = (len(juncs) < len(readrec.juncs)
                    and junction_corrector.correct_readrec(readrec, trust_strand,
                                                           genome if check_motifs else None))
    if from_introns:
        logging.debug(f"annotation match would drop read junctions, corrected from intron support: {readrec.name}")
    else:
        readrec.correct_from_annotation(newstart, newend, annots.gene_to_strand[gene], juncs)
    _add_corrected_spliced_read(read, readrec, aligned_juncs, genome, sj_to_ends,
                                junction_corrector.flank_window, from_annotation=not from_introns)
    return True


def _add_corrected_spliced_read(read, readrec, aligned_juncs, genome, sj_to_ends, window, from_annotation):
    """Flag whether correction moved the read's junctions from its alignment's
    introns, and its first or last junction by more than window, and if none
    moved, whether the alignment matches the genome around them; then group it"""
    juncs = tuple((j.start, j.end) for j in sorted(readrec.juncs))
    aligned = tuple((j.start, j.end) for j in sorted(aligned_juncs))
    readrec.junctions_from_annotation = from_annotation
    readrec.junctions_moved = juncs != aligned
    readrec.terminal_junctions_moved = not (
        len(juncs) > 0 and len(aligned) > 0
        and all(abs(a - b) <= window for a, b in zip(juncs[0] + juncs[-1], aligned[0] + aligned[-1])))
    if not readrec.junctions_moved and genome is not None:
        readrec.clean_splice_sites = splice_sites_cleanly_aligned(read, juncs, genome)
    add_corrected_read_to_groups(readrec, sj_to_ends)


def _correct_and_group_read(read, *, read_to_annot_transcript, annots,
                            junction_corrector, sj_to_ends, genome,
                            keep_single_exon, trust_strand, check_motifs, usage):
    """Correct a single read's splice junctions and add it to sj_to_ends groups,
    reporting whether it joined one and counting the reason into usage, a ReadUsage,
    where it did not.

    Spliced and single-exon reads are fundamentally different:
    - Spliced: junctions corrected from annotation or intron support, strand from correction
    - Single-exon: no correction, strand resolved later in group_se_by_overlap

    Given the genome and check_motifs, a spliced read whose junctions are only
    supported by introns that are weak strand evidence (unannotated, without a
    GT-AG motif) gets UNKNOWN_STRAND, to be resolved by gene identification.

    With trust_strand, a spliced read keeps the strand of its alignment: an
    annotated transcript match on the other strand is not used, and junctions are
    corrected only from introns on the read's strand.

    keep_single_exon=False drops single-exon reads (both reads without juncs
    and reads matching annotated single-exon transcripts).
    """
    readrec = ReadRec.from_read(read, genome=genome)
    aligned_juncs = readrec.juncs

    # annotated spliced: correct junctions and strand from annotation.  A read spliced
    # inside an annotated exon, as at an intron in a 3' UTR, aligns to the transcript
    # with that intron as a deletion, which allow_UTR_indels tolerates in a terminal
    # exon, and the match gives it fewer junctions than its alignment has.  Such a
    # read is corrected from intron support, keeping a real intron, and only failing
    # that, from the annotation, the junction more likely an alignment artifact.  A
    # short exon the genome alignment missed gives the match more junctions, which
    # is what it corrects
    match = read_to_annot_transcript.get(read.query_name)
    if (match is not None) and _correct_from_annot_match(read, readrec, match, aligned_juncs,
                                                         annots=annots, genome=genome,
                                                         sj_to_ends=sj_to_ends,
                                                         junction_corrector=junction_corrector,
                                                         trust_strand=trust_strand,
                                                         check_motifs=check_motifs):
        return True

    # unannotated spliced: correct junctions and strand from intron support
    if readrec.juncs:
        if junction_corrector.correct_readrec(readrec, trust_strand, genome if check_motifs else None):
            _add_corrected_spliced_read(read, readrec, aligned_juncs, genome, sj_to_ends,
                                        junction_corrector.flank_window, from_annotation=False)
            return True
        usage.discard(read_usage.CORRECTION, read_usage.JUNCTION_CORRECTION_FAILED, readrec.name)
        return False

    # single-exon: no correction, strand resolved later in group_se_by_overlap
    if keep_single_exon:
        add_corrected_read_to_groups(readrec, sj_to_ends)
        return True
    usage.discard(read_usage.CORRECTION, read_usage.SINGLE_EXON_NOT_KEPT, readrec.name)
    return False


def filter_correct_group_reads(*, bam_file, region, read_to_annot_transcript,
                               annots, junction_corrector, genome,
                               quality, keep_sup, sj_to_ends, usage,
                               allow_outside_range=False,
                               keep_single_exon=True, trust_strand=False, check_motifs=True, windows=None):
    """Filter reads, correct splice junctions, and group by junction chain.  Given
    windows, ReadWindows, only the reads in them (fetch_reads).
    sj_to_ends is mutated in place.  The alignments read, those the filter passed and
    those the correction grouped are counted into usage, a ReadUsage, with the reason
    for each one that went no further."""
    fetched, corrected, grouped = 0, 0, 0
    for read in fetch_reads(bam_file, region.name, region.start, region.end, windows):
        fetched += 1
        if should_process_read(read, region, quality, keep_sup, usage, allow_outside_range):
            corrected += 1
            grouped += _correct_and_group_read(read,
                                               read_to_annot_transcript=read_to_annot_transcript,
                                               annots=annots,
                                               junction_corrector=junction_corrector,
                                               sj_to_ends=sj_to_ends,
                                               genome=genome,
                                               keep_single_exon=keep_single_exon,
                                               trust_strand=trust_strand,
                                               check_motifs=check_motifs,
                                               usage=usage)
    usage.entered(read_usage.INTAKE, fetched, unit=read_usage.ALIGNMENT)
    usage.left(read_usage.INTAKE, corrected, unit=read_usage.ALIGNMENT)
    # item_unit, since with --keep_supplementary each alignment of a split read is
    # corrected and grouped on its own and the stages after this count alignments
    usage.entered(read_usage.CORRECTION, corrected)
    usage.left(read_usage.CORRECTION, grouped)
