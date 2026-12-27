"""
The table of final fusions, OUTPUT.fusions.tsv: per fusion, its preliminary and final
read counts, its isoforms, and its best supported breakpoint and isoform, sorted by
final reads.
"""
from collections import defaultdict
from typing import NamedTuple
from flair.flair_bed import FlairBedReader
from flair.output_compress import compressed_path, open_output
from flair.prelim_fusion_bed import prelim_fusion_loci
from flair.read_map_tsv import ReadMapReader

class FusionRow(NamedTuple):
    "one fusion's row of the fusion table, the field names its column names"
    fusion: str
    gene_ids: str
    prelim_reads: int
    final_reads: int
    isoforms: int
    top_breakpoint: str
    top_breakpoint_reads: int
    top_isoform: str
    top_isoform_reads: int


FUSION_TABLE_COLUMNS = FusionRow._fields


def prelim_read_counts(prelim_bed):
    "fusion (its synthetic contig name) -> its reads in the preliminary fusions"
    return {locus.fusion_name: locus.reads for locus in prelim_fusion_loci(prelim_bed)}


def isoform_contigs(synthetic_isoforms_bed):
    "isoform -> the synthetic fusion contig it is on"
    return {bed.name: bed.chrom for bed in FlairBedReader(synthetic_isoforms_bed)}


def isoform_read_counts(read_map):
    "isoform -> its number of reads"
    return {row.isoform_id: len(row.reads) for row in ReadMapReader(read_map)}


class FusionPiece(NamedTuple):
    """One piece of a fusion isoform, from a row of the fusion isoforms BED.  The field
    order is also the fusion order, so sorting a fusion's pieces puts them 5' to 3'."""
    pos_in_fusion: int
    chrom: str
    start: int
    end: int
    strand: str


def isoform_pieces(fusion_isoforms_bed):
    "isoform -> its FusionPieces"
    pieces = defaultdict(list)
    for bed in FlairBedReader(fusion_isoforms_bed):
        pieces[bed.name].append(FusionPiece(bed.pos_in_fusion, bed.chrom, bed.chromStart,
                                            bed.chromEnd, bed.strand))
    return pieces


def piece_junction(piece5, piece3):
    """the junction of a 5' piece and the 3' piece after it, as chrom:pos(strand) of the
    5' piece's last base and of the 3' piece's first base, 1-based, joined by --"""
    donor = piece5.end if piece5.strand == '+' else piece5.start + 1
    acceptor = piece3.start + 1 if piece3.strand == '+' else piece3.end
    return f'{piece5.chrom}:{donor}({piece5.strand})--{piece3.chrom}:{acceptor}({piece3.strand})'


def isoform_breakpoints(pieces):
    "an isoform's junctions between consecutive loci, in fusion order, comma-separated"
    pieces = sorted(pieces)
    return ','.join(piece_junction(pieces[k], pieces[k + 1]) for k in range(len(pieces) - 1))


def fusion_row(genes, isos, prelim_reads, iso_contig, iso_reads, iso_pieces, genetoname):
    """a fusion's row of the table, from its final isoforms, with the preliminary
    reads of the synthetic contigs they are on"""
    bp_reads = defaultdict(int)
    for iso in isos:
        bp_reads[isoform_breakpoints(iso_pieces[iso])] += iso_reads[iso]
    top_iso = min(isos, key=lambda iso: (-iso_reads[iso], iso))
    top_bp = min(bp_reads, key=lambda bp: (-bp_reads[bp], bp))
    contigs = {iso_contig[iso] for iso in isos}
    return FusionRow('--'.join(genetoname.get(g, g) for g in genes), '--'.join(genes),
                     sum(prelim_reads.get(contig, 0) for contig in contigs),
                     sum(iso_reads[iso] for iso in isos), len(isos), top_bp, bp_reads[top_bp],
                     top_iso, iso_reads[top_iso])


def fusion_rows(prelim_reads, iso_contig, iso_genes, iso_reads, iso_pieces, genetoname):
    "the table's rows, a fusion for each set of final genes, most final reads first"
    by_genes = defaultdict(list)
    for iso in iso_pieces:
        by_genes[iso_genes[iso]].append(iso)
    rows = [fusion_row(genes, isos, prelim_reads, iso_contig, iso_reads, iso_pieces, genetoname)
            for genes, isos in by_genes.items()]
    return sorted(rows, key=lambda row: (-row.final_reads, row.fusion))


def _write_rows(out, rows):
    "the header and the rows of the fusion table"
    out.write('\t'.join(FUSION_TABLE_COLUMNS) + '\n')
    for row in rows:
        out.write('\t'.join(str(x) for x in row) + '\n')


def write_table(rows, tsv):
    with open_output(tsv) as out:
        _write_rows(out, rows)


def write_fusion_table(output, work, iso_genes, genetoname):
    """OUTPUT.fusions.tsv, from the run's preliminary fusions and final isoforms, with
    iso_genes, isoform -> its final genes (convert_synthetic_isos).  work is the prefix
    of the run's intermediate files, which the isoforms on the synthetic genome are"""
    rows = fusion_rows(prelim_read_counts(output + '.fusions.prelim.bed'),
                       isoform_contigs(work + '.synthetic_aligned.flair.isoforms.bed'), iso_genes,
                       isoform_read_counts(compressed_path(output + '.fusions.isoforms.read.map.tsv')),
                       isoform_pieces(compressed_path(output + '.fusions.isoforms.bed')),
                       genetoname)
    write_table(rows, output + '.fusions.tsv')
