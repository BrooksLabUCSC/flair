"""Conversion of a BED to a GTF, in particular which thick range is a coding region"""
import os
import pytest
from flair import FlairInputDataError
from flair import bed_to_gtf as bed_to_gtf_module
from flair.bed_to_gtf import bed_to_gtf


def _rows(tmp_path, bed_row):
    "the GTF rows written from one BED row, each split into its columns"
    bed = tmp_path / 'in.bed'
    bed.write_text(bed_row)
    gtf = tmp_path / 'out.gtf'
    written = bed_to_gtf(query=str(bed), outputfile=str(gtf), force=True)
    return written, [line.split('\t') for line in gtf.read_text().split('\n') if line]


def _bed_row(chrom_start, chrom_end, thick_start, thick_end):
    "a two-exon BED12 row on the + strand"
    blocks = (chrom_end - chrom_start) - 900
    return '\t'.join(('chr1', str(chrom_start), str(chrom_end), 'tx1', '0', '+',
                      str(thick_start), str(thick_end), '0', '2', f'500,{blocks - 500},',
                      f'0,{(chrom_end - chrom_start) - (blocks - 500)},')) + '\n'


def _features(tmp_path, bed_row):
    "the features of the GTF written from one BED row"
    bed = tmp_path / 'in.bed'
    bed.write_text(bed_row)
    gtf = tmp_path / 'out.gtf'
    bed_to_gtf(query=str(bed), outputfile=str(gtf), force=True)
    return [line.split('\t')[2] for line in gtf.read_text().split('\n') if line]


def test_a_coding_region_covering_the_whole_transcript_is_written(tmp_path):
    # the CDS of a transcript with no UTR has exactly the transcript's bounds, which
    # used to be read as an absent coding region
    features = _features(tmp_path, _bed_row(1000, 3000, 1000, 3000))
    assert features.count('CDS') == 2
    assert features.count('start_codon') == 1
    assert 'five_prime_utr' not in features and 'three_prime_utr' not in features


def test_a_thick_range_of_no_length_is_not_a_coding_region(tmp_path):
    features = _features(tmp_path, _bed_row(1000, 3000, 1000, 1000))
    assert 'CDS' not in features
    assert features == ['gene', 'transcript', 'exon', 'exon']


def test_a_coding_region_within_the_transcript_has_a_utr_each_side(tmp_path):
    features = _features(tmp_path, _bed_row(1000, 3000, 1100, 2900))
    assert features.count('CDS') == 2
    assert features.count('five_prime_utr') == 1 and features.count('three_prime_utr') == 1


def test_a_thick_range_inside_an_intron_is_not_a_coding_region(tmp_path):
    # the range covers no base of the transcript, so it is no CDS, and a UTR on each
    # side of it was a transcript whose untranslated regions are around nothing
    _, rows = _rows(tmp_path, _bed_row(1000, 3000, 1600, 1700))
    assert [row[2] for row in rows] == ['gene', 'transcript', 'exon', 'exon']


def test_the_count_reported_is_of_isoforms(tmp_path):
    # the records of one coding BED row are the transcript, two exons, two CDS, the
    # UTRs and the start codon, which was reported as that many isoforms
    written, rows = _rows(tmp_path, _bed_row(1000, 3000, 1100, 2900))
    assert (written, len(rows)) == (1, 9)


def test_a_cds_record_states_the_frame_to_read_it_in(tmp_path):
    # the first CDS starts a codon, frame 0; the second takes up where it left off
    _, rows = _rows(tmp_path, _bed_row(1000, 3000, 1100, 2900))
    cds = [row for row in rows if row[2] == 'CDS']
    assert [row[7] for row in cds] == ['0', '2']


def test_a_start_codon_split_by_an_intron_is_written_in_two_pieces(tmp_path):
    # thickStart two bases before the end of the first exon: one base of the codon is
    # in the next exon, and the codon was written as the two bases of the first
    bed_row = '\t'.join(('chr1', '1000', '3000', 'tx1', '0', '+', '1498', '2900', '0', '2',
                         '500,600,', '0,1400,')) + '\n'
    _, rows = _rows(tmp_path, bed_row)
    codons = [(int(row[3]), int(row[4])) for row in rows if row[2] == 'start_codon']
    assert codons == [(1499, 1500), (2401, 2401)]


def _flair_bed_row(gene_id):
    "a flair BED row of twenty five columns, its gene id column 13"
    return '\t'.join(('chr1', '1000', '2000', 'FLT00000001', '0', '+', '1000', '1000', '0',
                      '1', '1000,', '0,', gene_id, '', '', '5', '0.5', 'NGO', 'basic',
                      '', '', 's1,', '', '', '')) + '\n'


def test_force_names_the_gene_for_a_flair_bed_row_without_one(tmp_path):
    # --force is what the message about a missing gene id names as the remedy; it was
    # tested only after that message had been raised, so it changed nothing
    bed = tmp_path / 'in.bed'
    bed.write_text(_flair_bed_row(''))
    gtf = tmp_path / 'out.gtf'
    written = bed_to_gtf(query=str(bed), outputfile=str(gtf), force=True, is_flair_bed=True)
    assert written == 1
    assert 'gene_id "FLT00000001"' in gtf.read_text()


def test_a_flair_bed_row_without_a_gene_is_an_error_without_force(tmp_path):
    bed = tmp_path / 'in.bed'
    bed.write_text(_flair_bed_row(''))
    with pytest.raises(FlairInputDataError, match='has no gene id in column 13'):
        bed_to_gtf(query=str(bed), outputfile=str(tmp_path / 'out.gtf'), is_flair_bed=True)


def test_a_flair_bed_rows_own_gene_is_used(tmp_path):
    bed = tmp_path / 'in.bed'
    bed.write_text(_flair_bed_row('FLG00000007'))
    gtf = tmp_path / 'out.gtf'
    bed_to_gtf(query=str(bed), outputfile=str(gtf), force=True, is_flair_bed=True)
    assert 'gene_id "FLG00000007"' in gtf.read_text()


def test_a_stream_output_is_never_unlinked(tmp_path, monkeypatch):
    """AtomicFileCreate's failure path unlinks the path it was given, and
    atomicTmpFile returns a /dev path unchanged, so a failed run as root deleted
    /dev/stdout"""
    bed = tmp_path / 'in.bed'
    bed.write_text(_bed_row(1000, 2000, 1000, 1000))
    unlinked = []
    monkeypatch.setattr(os, 'unlink', lambda path: unlinked.append(path))
    monkeypatch.setattr(bed_to_gtf_module, '_write_gene_records',
                        lambda *args: (_ for _ in ()).throw(RuntimeError('boom')))
    with pytest.raises(RuntimeError):
        bed_to_gtf(query=str(bed), outputfile='/dev/stdout', force=True)
    assert unlinked == []
