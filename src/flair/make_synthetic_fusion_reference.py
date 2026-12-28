import argparse
from dataclasses import dataclass
from typing import NamedTuple
from flair import FlairInputDataError
from flair.io_utils import GenomeFasta
from flair.isoform_data import get_reverse_complement
from flair.gtf_io import gtf_data_parser, gtf_write_row, GtfAttrsSet, TRANSCRIPT_EXON_FEATURES
from flair.prelim_fusion_bed import prelim_fusion_loci
from flair.pycbio.sys import fileOps

# Makes a synthetic genome of fusion contigs, each the loci of a preliminary fusion
# joined in fusion order, with an annotation of the fusion genes' transcripts on them
# and the breakpoint positions between the loci.


@dataclass
class FusionGene:
    """A fusion gene's extent over every locus it is in, and over its transcripts
    (read_transcripts).  The bounds are genomic and in genomic order whatever the
    gene's strand: a locus of a minus strand gene is reversed, not its gene."""
    chrom: str
    start: int
    end: int
    strand: str

    def extend(self, start, end):
        self.start, self.end = min(self.start, start), max(self.end, end)


def read_breakpoints(chimbp):
    """From the preliminary fusions bed: fusion -> its loci (gene, chrom, 5' bound, 3' bound)
    in order, gene -> its FusionGene over all its loci, and gene -> an empty
    transcript dict"""
    allBP, fgenes, transcripts = {}, {}, {}
    for locus in prelim_fusion_loci(chimbp):
        gene, chrom, strand = locus.gene, locus.chrom, locus.strand
        start, end = locus.start, locus.end
        if strand == '+':
            allBP.setdefault(locus.fusion, []).append((gene, chrom, start, end))
        else:
            allBP.setdefault(locus.fusion, []).append((gene, chrom, end, start))
        transcripts.setdefault(gene, {})
        if gene not in fgenes:
            fgenes[gene] = FusionGene(chrom, start, end, strand)
        else:
            fgenes[gene].extend(start, end)
    return allBP, fgenes, transcripts


class ChromSizes:
    "chrom sizes of the genome, an error for a sequence the genome doesn't have"
    def __init__(self, genome, genome_path, anno_path):
        self.sizes = dict(zip(genome.references, genome.lengths))
        self.genome_path, self.anno_path = genome_path, anno_path

    def get(self, chrom):
        size = self.sizes.get(chrom)
        if size is None:
            raise FlairInputDataError(f"sequence '{chrom}' in annotation {self.anno_path} is not in genome {self.genome_path}; "
                                      "supply an annotation and genome from the same assembly, using the same sequence names")
        return size


def read_transcripts(gtf_data, fgenes, transcripts, chrom_sizes):
    """Fill in the fusion genes' extents from the annotation (GtfData), their
    transcripts' span padded by 500 bases, and their transcripts' exons and 5' start
    codons, in genomic order"""
    for transcript in gtf_data.transcripts:
        genename = transcript.gene_id
        if genename in fgenes:
            # the 500 base padding is contained in the sequence; a gene near either end has less room than that
            fgenes[genename].extend(max(0, transcript.start - 500),
                                    min(chrom_sizes.get(transcript.chrom), transcript.end + 500))
            features = [(exon.start, exon.end, 'exon') for exon in transcript.exons]
            if transcript.start_codon is not None:
                features.append((transcript.start_codon.start, transcript.start_codon.end, 'start_codon'))
            # in genomic order whatever the order of the GTF: minus strand exons were put in
            # genomic order by reversing their file order, which only works for an annotation
            # listing them in transcript order, as GENCODE does.  A position-sorted GTF gave
            # transcripts ending before they started, and flair transcriptome failed on them
            transcripts[genename][transcript.transcript_id] = sorted(features)


def locus_bounds(order, numloci, gene, leftbound, rightbound, fgenes, chrom_size):
    """A locus's 5' and 3' bounds on its chromosome, the 5' gene's taken to the gene's 5'
    end and the 3' gene's to its 3' end"""
    if order == 0:  # 5' gene, correct end to 5' end of gene
        leftbound = fgenes[gene].start if leftbound < rightbound else fgenes[gene].end
    elif order == numloci - 1:
        rightbound = fgenes[gene].end if leftbound < rightbound else fgenes[gene].start
    # the breakpoint BED is padded by 1000 and clamped only at the low end, and a
    # gene's extent is taken over those bounds, so either can run past the
    # chromosome.  genome.fetch then returns a short sequence while the locus is
    # taken to be the nominal length, which shifts every later locus and every
    # breakpoint against the FASTA written.  Clamped after the gene's own end is
    # taken, which is where the bound past the chromosome came back in
    return max(0, min(leftbound, chrom_size)), max(0, min(rightbound, chrom_size))


def synthetic_exons(exons, order, leftbound, rightbound, startLoc):
    """A transcript's exons in a locus, in fusion contig coordinates; start codons only for
    the 5' gene"""
    chunk = []
    if leftbound < rightbound:  # positive strand transcript
        for start, end, feature in exons:
            if start >= leftbound and end <= rightbound and (order == 0 or feature == 'exon'):
                chunk.append(ChunkFeature((start - leftbound) + startLoc, (end - leftbound) + startLoc, feature))
    else:  # negative strand transcript
        for start, end, feature in reversed(exons):
            if start >= rightbound and end <= leftbound and (order == 0 or feature == 'exon'):
                chunk.append(ChunkFeature((leftbound - end) + startLoc, (leftbound - start) + startLoc, feature))
    return chunk


def build_fusion(loci, fgenes, transcripts, genome, chrom_sizes):
    """A fusion contig's locus labels, sequences, start positions and, per locus, transcript
    -> its exons there"""
    labels, sequence, allstartloc, allisochunks = [], [], [], []
    startLoc = 0
    for order, (gene, thisChr, leftbound, rightbound) in enumerate(loci):
        leftbound, rightbound = locus_bounds(order, len(loci), gene, leftbound, rightbound, fgenes,
                                             chrom_sizes.get(thisChr))
        if leftbound < rightbound:
            sequence.append(genome.fetch(thisChr, leftbound, rightbound))
        else:
            sequence.append(get_reverse_complement(genome.fetch(thisChr, rightbound, leftbound)))
        labels.append('..'.join([str(x) for x in [gene, thisChr, leftbound, rightbound]]))
        allisochunks.append({tname: synthetic_exons(exons, order, leftbound, rightbound, startLoc)
                             for tname, exons in transcripts[gene].items()})
        allstartloc.append(startLoc)
        # the sequence written, not the nominal span, so the breakpoint offsets state
        # where the loci are in the contig whatever the genome returned
        startLoc = startLoc + len(sequence[-1])
    return labels, sequence, allstartloc, allisochunks


class ChunkFeature(NamedTuple):
    "one GTF feature of a transcript, at its position in the synthetic contig"
    start: int
    end: int
    feature: str


def multi_exon_isoforms(allisochunks):
    "[transcript, exons] of each locus's distinct transcripts with more than one exon there"
    finalisochunks = []
    for isochunks in allisochunks:
        seen = []
        for iso, chunk in isochunks.items():
            if chunk != [] and len([x for x in chunk if x.feature == 'exon']) > 1 and chunk not in seen:
                finalisochunks.append([iso, chunk])
                seen.append(chunk)
    return finalisochunks


def write_fusion(outs, fusion, labels, sequence, allstartloc, finalisochunks, isocount):
    "write a fusion contig, its breakpoints and annotation; returns the next transcript number"
    out, annoOut, bpOut = outs
    fusionname = '--'.join(labels)
    geneid = '--'.join(fusion)
    fusionchrname = '--'.join(['..'.join(x.split('*')) for x in fusion])
    out.write('>' + fusionchrname + '\n')
    out.write(''.join(sequence) + '\n')
    for s in range(1, len(fusion)):
        bpOut.write('\t'.join([fusionchrname, str(allstartloc[s]), str(allstartloc[s]), 'breakpoint-' + str(s) + '--' + fusionname]) + '\n')
    gtf_write_row(annoOut, fusionchrname, 'SYNTHFUSION', 'gene', 0, len(''.join(sequence)), None, '+', None,
                  gene_id=geneid)
    for iso, isoexons in finalisochunks:
        transcriptid = str(isocount) + '-' + iso
        isocount += 1
        gtf_write_row(annoOut, fusionchrname, 'SYNTHFUSION', 'transcript', isoexons[0].start, isoexons[-1].end, None, '+', None,
                      gene_id=geneid, transcript_id=transcriptid)
        for exon in isoexons:
            gtf_write_row(annoOut, fusionchrname, 'SYNTHFUSION', exon.feature, exon.start, exon.end, None, '+', None,
                          gene_id=geneid, transcript_id=transcriptid)
    return isocount


def _write_fusions(out_files, allBP, fgenes, transcripts, genome, chrom_sizes):
    "each fusion's contig, annotation and breakpoint, its isoforms numbered through the file"
    isocount = 1
    for fusion in allBP:
        labels, sequence, allstartloc, allisochunks = build_fusion(allBP[fusion], fgenes, transcripts,
                                                                   genome, chrom_sizes)
        isocount = write_fusion(out_files, fusion, labels, sequence, allstartloc,
                                multi_exon_isoforms(allisochunks), isocount)


def make_synthetic_reference(gtf_data, anno_path, genome_path, chimbp, prefix):
    """The synthetic fusion genome of the preliminary fusions in chimbp, its
    annotation from gtf_data (a GtfData, parsed from anno_path) and its breakpoints,
    as prefix.synthetic_fusion_genome.fa, .synthetic_reference_anno.gtf and
    .synthetic_breakpoint_loc.bed"""
    allBP, fgenes, transcripts = read_breakpoints(chimbp)
    genome = GenomeFasta(genome_path)
    chrom_sizes = ChromSizes(genome, genome_path, anno_path)
    read_transcripts(gtf_data, fgenes, transcripts, chrom_sizes)

    # each file appears under its name only once it is complete, so a run that stops
    # partway leaves none of them for a later run to read
    with fileOps.AtomicFileOpen(prefix + '.synthetic_fusion_genome.fa') as out, \
            fileOps.AtomicFileOpen(prefix + '.synthetic_reference_anno.gtf') as annoOut, \
            fileOps.AtomicFileOpen(prefix + '.synthetic_breakpoint_loc.bed') as bpOut:
        _write_fusions((out, annoOut, bpOut), allBP, fgenes, transcripts, genome, chrom_sizes)


def main():
    parser = argparse.ArgumentParser(description='make synthetic fusion reference')
    parser.add_argument('-c', '--chimbp', action='store', help='bed file of fusion breakpoints')
    parser.add_argument('-g', '--genome', action='store', dest='g', help='path to genome')
    parser.add_argument('-a', '--anno', action='store', dest='a', help='path to anno.gtf')
    parser.add_argument('-o', '--output', action='store', help='output file prefix')
    args = parser.parse_args()
    gtf_data = gtf_data_parser(args.a, attrs=GtfAttrsSet.FLAIR, include_features=TRANSCRIPT_EXON_FEATURES)
    make_synthetic_reference(gtf_data, args.a, args.g, args.chimbp, args.output)


if __name__ == '__main__':
    main()
