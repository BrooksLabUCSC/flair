"""
FLAIR BED record that is used to pass extra fields.
"""
from flair import FlairInputDataError
from flair.pycbio import PycbioDataError
from flair.pycbio.hgdata.bed import Bed, BedException, BedReader, defaultIfNone
from flair.pycbio.hgdata.autoSql import strArraySplitNone, strArrayJoin

# the standard BED columns, which the flair columns follow
STD_BED_COLUMNS = 12


def parse_str_or_none(s):
    return None if len(s) == 0 else s


def round_or_none(value, ndigits):
    "round a value, leaving a missing one missing"
    return None if value is None else round(value, ndigits)


def get_strand_rgb(strand, junclen):
    if junclen == 0:
        return "99,99,99"
    elif strand == '+':
        return "27,158,119"
    else:
        return "217,95,2"


class FlairBed(Bed):
    """
    BED class that passes along flair-derived attributes.

    This enforces the transcript_id and name columns having the same value
    """
    __slots__ = ("gene_id", "ref_transcript_id", "ref_gene_mappings", "read_support",
                 "frac_support", "productivity", "transcript_class", "fused_genes", "pos_in_fusion", "samples", "source_isoform", "allele_group", "aaseq_id")

    def __init__(self, chrom, chromStart, chromEnd, name=None, *, score=None, strand=None,
                 thickStart=None, thickEnd=None, itemRgb=None, blocks=None,
                 gene_id=None, ref_transcript_id=None, ref_gene_mappings=None,
                 read_support=None, frac_support=None, productivity=None, transcript_class='basic',
                 fused_genes=(), pos_in_fusion=None, samples=(), aaseq_id=None, source_isoform=None, allele_group=None):
        super().__init__(chrom=chrom, chromStart=chromStart, chromEnd=chromEnd,
                         name=name, score=score, strand=strand, thickStart=thickStart, thickEnd=thickEnd,
                         itemRgb=itemRgb, blocks=blocks, numStdCols=STD_BED_COLUMNS)
        self.gene_id = gene_id
        self.ref_transcript_id = ref_transcript_id
        self.ref_gene_mappings = [] if ref_gene_mappings is None else list(ref_gene_mappings)
        self.read_support = read_support
        self.frac_support = frac_support
        self.productivity = productivity
        self.transcript_class = transcript_class
        self.fused_genes = fused_genes
        self.pos_in_fusion = pos_in_fusion
        self.samples = samples
        self.aaseq_id = aaseq_id
        self.source_isoform = source_isoform
        self.allele_group = allele_group
        if itemRgb is None:
            self.itemRgb = self._get_rgb()

    def _get_rgb(self):
        PRODUCTIVITY_COLORS = {"PRO": "103,169,207", "PTC": "239,138,98", "NST": "0,0,0", "NGO": "0,0,0"}
        if self.transcript_class == 'fusion':
            return '179,46,29'
        elif self.transcript_class == 'readthrough':
            return '135,56,181'
        elif self.productivity is not None:
            return PRODUCTIVITY_COLORS[self.productivity]
        else:
            return get_strand_rgb(self.strand, max(self.blockCount - 1, 0))

    def addBlock(self, start, end):
        super().addBlock(start, end)
        if self.itemRgb == "99,99,99":  # color that is dependent on having few blocks
            self.itemRgb = self._get_rgb()

    @property
    def transcript_id(self):
        return self.name

    @transcript_id.setter
    def transcript_id(self, value):
        self.name = value

    @property
    def numColumns(self):
        """Returns the number of columns in the BED when formatted as a row."""
        return super().numColumns + len(self.__slots__)

    def toRow(self, *, rawScores=False):
        row = super().toRow(rawScores=rawScores)
        row.extend([defaultIfNone(self.gene_id, ''),
                    defaultIfNone(self.ref_transcript_id, ''),
                    strArrayJoin(self.ref_gene_mappings),
                    defaultIfNone(self.read_support, ''),
                    defaultIfNone(round_or_none(self.frac_support, 4), ''),
                    defaultIfNone(self.productivity, ''),
                    self.transcript_class,
                    strArrayJoin(self.fused_genes),
                    defaultIfNone(self.pos_in_fusion, ''),
                    strArrayJoin(self.samples),
                    defaultIfNone(self.source_isoform, ''),
                    defaultIfNone(self.allele_group, ''),
                    defaultIfNone(self.aaseq_id, '')
                    ])
        return row

    @classmethod
    def _parse(cls, row, fixScores=None, rawScores=False):
        base = Bed.parse(row[:STD_BED_COLUMNS], numStdCols=STD_BED_COLUMNS,
                         fixScores=fixScores, rawScores=rawScores)
        bed = cls(base.chrom, base.chromStart, base.chromEnd,
                  name=base.name, score=base.score, strand=base.strand,
                  thickStart=base.thickStart, thickEnd=base.thickEnd,
                  itemRgb=base.itemRgb, blocks=base.blocks)
        # unpacked in __slots__ order, which is the order toRow writes them
        (gene_id, ref_transcript_id, ref_gene_mappings, read_support, frac_support,
         productivity, transcript_class, fused_genes, pos_in_fusion, samples,
         source_isoform, allele_group, aaseq_id) = row[STD_BED_COLUMNS:]
        bed.gene_id = parse_str_or_none(gene_id)
        bed.ref_transcript_id = parse_str_or_none(ref_transcript_id)
        bed.ref_gene_mappings = tuple(strArraySplitNone(ref_gene_mappings))
        bed.read_support = int(read_support) if read_support != '' else None
        bed.frac_support = float(frac_support) if frac_support != '' else None
        bed.productivity = parse_str_or_none(productivity)
        bed.transcript_class = transcript_class
        bed.fused_genes = tuple(strArraySplitNone(fused_genes))
        bed.pos_in_fusion = int(pos_in_fusion) if pos_in_fusion != '' else None
        bed.samples = tuple(strArraySplitNone(samples))
        bed.source_isoform = parse_str_or_none(source_isoform)
        bed.allele_group = parse_str_or_none(allele_group)
        bed.aaseq_id = parse_str_or_none(aaseq_id)
        return bed

    @classmethod
    def parse(cls, row, numStdCols=None, fixScores=None, rawScores=False):  # numStdCols is only here for compatibility with BedReader
        needed_cols = STD_BED_COLUMNS + len(cls.__slots__)
        if len(row) != needed_cols:
            raise BedException(f"a flair BED row has {needed_cols} columns, found {len(row)}: {row}")
        try:
            return cls._parse(row, fixScores=fixScores, rawScores=rawScores)
        except Exception as ex:
            raise BedException(f"parsing of BED row failed: {row}") from ex

    def get_named_extra_attrs(self):
        """the extra columns that have a value, as (name, value) in column order.
        transcript_class is written whatever its value, as every row has one"""
        values = (('ref_transcript_id', self.ref_transcript_id),
                  ('ref_gene_mappings', strArrayJoin(self.ref_gene_mappings) if self.ref_gene_mappings else None),
                  ('read_support', self.read_support),
                  ('frac_support', round(self.frac_support, 4) if self.frac_support is not None else None),
                  ('productivity', self.productivity),
                  ('transcript_class', self.transcript_class),
                  ('fused_genes', strArrayJoin(self.fused_genes) if self.fused_genes else None),
                  ('pos_in_fusion', self.pos_in_fusion),
                  ('samples', strArrayJoin(self.samples) if self.samples else None),
                  ('source_isoform', self.source_isoform),
                  ('allele_group', self.allele_group),
                  ('aaseq_id', self.aaseq_id))
        return [(name, value) for name, value in values
                if (value is not None) or (name == 'transcript_class')]


def FlairBedReader(bed_file, *, fixScores=False):
    """The isoforms of a FLAIR isoform BED, reporting a file that is not one as an
    input error naming the columns it must have, rather than as the pycbio exception
    and the row that failed."""
    try:
        yield from BedReader(bed_file, bedClass=FlairBed, fixScores=fixScores)
    except PycbioDataError as exc:
        raise FlairInputDataError(f'{bed_file} is not a FLAIR isoform BED, of the 25 columns flair transcriptome '
                                  f'and flair combine write.  A flair transcriptome run writes its isoforms as '
                                  f'<prefix>.isoforms.bed; <prefix>.regions.bed is the regions it covered') from exc
