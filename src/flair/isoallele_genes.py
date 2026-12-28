"""One gene's isoform alleles, for flair isoalleles: its reads' groups, by haplotype
and somatic set, and the sequence and protein of each group of each isoform.

Each sample's reads over the gene are read once (_scan_sample): the reads flair
quantify assigned to one of the gene's isoforms (the sample's read map) give their
haplotype, from the HP tag, and their alleles at the isoform's candidate somatic
sites and unphased germline hets, and in a pair the normal's reads give the depth at
each candidate somatic site.

Somatic sites, per isoform (site_class): flair quantify assigns a read to a
multi-exon isoform only if it is aligned SPLICE_SITE_FLANK bases into the first and
last exons, so every assigned read covers the internal exons and the terminal
exons next to their splice sites ('guaranteed'), but only some reach the rest of the
terminal exons, such as UTRs ('terminal').  The guaranteed sites define the
somatic sets; if an isoform has none, its terminal sites do.  An isoform's other
terminal sites are added to a group's sequence if the group's reads that reach the
site all have it, and at least one does (terminal_sites.tsv).

A read's group is its haplotype (H1, H2 or untagged) and the set of defining
somatic sites it has, numbered per gene by reads, most first: H2-S1.  A read
that doesn't inform every defining site of its isoform may have the one it misses,
so its set isn't known: its group is H2-S? and gets no sequence.
"""
import collections
import copy
import io
import pysam
from typing import NamedTuple
from flair import PosRange, read_usage
from flair.count_sam_transcripts import SPLICE_SITE_FLANK
from flair.read_usage import ReadUsage
from flair.isoallele_sequences import (build_transcript, call_cds, exon_index, frameshift_residue, protein_change,
                                       protein_id, variant_label)
from flair.isoallele_variants import (HOMOZYGOUS, PHASED_HET, UNTAGGED, ReadAlleles, called_variants, fetch,
                                      phase_set,
                                      germline_variants, haplotype)

GUARANTEED, TERMINAL = 'guaranteed', 'terminal'
# the haplotypes a phased het is placed on; a read's HP tag can name others, which a
# sequence of the homozygous variants alone is written for
PHASED_HAPLOTYPES = ('H1', 'H2')
UNKNOWN_SET = 'S?'


def exonic(iso, key):
    "whether a variant lies wholly inside one of the isoform's exons"
    return exon_index(sorted((b.start, b.end) for b in iso.blocks), key.pos, key.ref) is not None


def site_class(iso, key):
    """GUARANTEED if every read flair quantify assigns to the isoform covers a variant,
    TERMINAL if only those reaching far enough into a terminal exon do, None if it
    isn't in an exon.  A single-exon isoform needs only half its length covered, so all
    of its sites are terminal."""
    start, end = key.pos - 1, key.pos - 1 + len(key.ref)
    blocks = sorted(PosRange(b.start, b.end) for b in iso.blocks)
    i = next((j for j, block in enumerate(blocks) if block.start <= start and end <= block.end), None)
    if i is None:
        return None
    if len(blocks) == 1:
        return TERMINAL
    if 0 < i < len(blocks) - 1:
        return GUARANTEED
    if i == 0:  # leftmost exon: guaranteed only next to its splice site, on its right
        return GUARANTEED if start >= blocks[0].end - SPLICE_SITE_FLANK else TERMINAL
    return GUARANTEED if end <= blocks[-1].start + SPLICE_SITE_FLANK else TERMINAL


class SampleCoverage(NamedTuple):
    "one sample's reads over the gene: spliced, spliced and assigned, and assigned"
    spliced: int
    assigned_spliced: int
    assigned: int


class ProteinEntry(NamedTuple):
    "one protein, with the names of the isoform alleles that encode it"
    aaseq: str
    names: list


class GeneOutput:
    "the rows of every output, of one gene or a batch of genes"

    TABLES = ('counts', 'sequences', 'somatic_sets', 'variants', 'excluded', 'warnings', 'terminal_sites', 'genes')

    def __init__(self):
        for table in self.TABLES:
            setattr(self, table, [])
        self.fasta = []
        self.bed = []
        # sample -> why its reads were grouped or not (read_usage), summed by the
        # parent, since a batch of genes is processed in a worker
        self.usages = {}
        self.proteins = {}  # protein id -> ProteinEntry
        self.labels = collections.defaultdict(list)  # sample -> [(read, isoform|group)]


ReadInfo = collections.namedtuple('ReadInfo', ('isoform', 'haplotype', 'phase_set', 'alleles'))


def _primary_reads(bam, chrom, start, end):
    "the primary alignments of the region, in the order the bam gives them"
    for read in bam.fetch(chrom, start, end):
        if not (read.is_secondary or read.is_supplementary or read.is_unmapped):
            yield read


def _count_site_depth(read, alleles, depth, depth_sites):
    "the depth sites this read spans and gives an allele at"
    for key in depth_sites:
        if read.reference_start < key.pos + len(key.ref) and key.pos - 1 < read.reference_end \
                and alleles.allele(key) is not None:
            depth[key] += 1


def _is_spliced_on_exons(read, strand, exons):
    "is the read spliced, on the gene's strand, and aligned over one of its exons"
    return (read.is_reverse == (strand == '-')
            and any(op == pysam.CIGAR_OPS.CREF_SKIP for op, _ in read.cigartuples)
            and any(s < e2 and s2 < e for s, e in read.get_blocks() for s2, e2 in exons))


def _scan_sample(ctx, sample, region, isoforms, candidates, hets, depth_sites):
    """One pass over a sample's reads in the gene's region: each read assigned to one of
    the isoforms as ReadInfo, its alleles at the isoform's candidate somatic sites and
    unphased hets; the reads informing each of depth_sites; and the gene's spliced
    reads and those assigned, for genes.tsv.  Also returns the assigned reads not in
    the bam."""
    chrom, start, end = region
    assigned = ctx.map_readers[sample].assigned(isoforms)
    strand = collections.Counter(i.strand for i in isoforms.values()).most_common(1)[0][0]
    exons = sorted({(b.start, b.end) for i in isoforms.values() for b in i.blocks})
    sites_of = {name: [k for k in candidates if exonic(iso, k)] + [h for h in hets if exonic(iso, h)]
                for name, iso in isoforms.items()}
    reads, depth, seen = {}, collections.Counter(), set()
    spliced = assigned_spliced = 0
    for read in _primary_reads(ctx.bams[sample], chrom, start, end):
        alleles = ReadAlleles(read)
        _count_site_depth(read, alleles, depth, depth_sites)
        name = read.query_name
        if _is_spliced_on_exons(read, strand, exons):
            spliced += 1
            assigned_spliced += name in assigned
        iso = assigned.get(name)
        if (iso is not None) and (name not in seen):
            seen.add(name)
            reads[name] = ReadInfo(iso, haplotype(read), phase_set(read),
                                   {k: alleles.allele(k) for k in sites_of[iso]})
    coverage = SampleCoverage(spliced, assigned_spliced, len(assigned))
    return reads, depth, coverage, len(set(assigned) - seen)


def _somatic_candidates(ctx, region, germline):
    "the gene's somatic variants before the normal depth check, by ctx.somatic_mode"
    chrom, start, end = region
    if ctx.somatic_mode == 'variant':
        return [k for k in ctx.variant_keys if k.chrom == chrom and start < k.pos <= end]
    if ctx.somatic_mode == 'somatic_vcf':
        return sorted(called_variants(fetch(ctx.somatic_vcf, ctx.somatic_vcf_path, chrom, start, end)))
    if ctx.somatic_mode == 'tumor_vcf':
        normal_calls = {g.key for g in germline}
        return sorted(called_variants(fetch(ctx.tumor_vcf, ctx.tumor_vcf_path, chrom, start, end)) - normal_calls)
    return []


def _isoform_phase_sets(isoforms, germline):
    "the phase blocks each isoform's exonic phased hets are phased in"
    return {name: {g.phase_set for g in germline
                   if g.kind == PHASED_HET and g.phase_set is not None and exonic(iso, g.key)}
            for name, iso in isoforms.items()}


def _warn_other_phase_blocks(gene_id, reads_by_sample, phase_sets, read_haplotype, out):
    "the reads left untagged on an isoform because they were tagged in another phase block"
    other = collections.Counter((info.isoform, sample) for sample, reads in reads_by_sample.items()
                                for info in reads.values()
                                if info.haplotype != UNTAGGED and read_haplotype(info) == UNTAGGED)
    for (iso, sample), n in sorted(other.items()):
        blocks = ','.join(map(str, sorted(phase_sets[iso])))
        out.warnings.append([gene_id, iso, 'reads of another phase block',
                             f'{sample}: {n} reads are tagged in a phase block other than {blocks}, which the '
                             'isoform\'s hets are phased in; their HP tag numbers a different haplotype, so they '
                             'are untagged here'])


def _place_unphased(ctx, key, iso_name, reads_by_sample, read_haplotype):
    """An unphased het's haplotype on one isoform, from the isoform's tagged reads, in
    every sample, that carry it: the haplotype of at least ctx.carrier_min of them, of
    at least ctx.min_tagged in all.  None if the reads can't place it."""
    alt_reads = collections.Counter(h for reads in reads_by_sample.values() for info in reads.values()
                                    for h in (read_haplotype(info),)
                                    if info.isoform == iso_name and h != UNTAGGED
                                    and info.alleles.get(key) == 'alt')
    tagged = sum(alt_reads.values())
    # the counter is empty when no tagged read has the alt, which --min_tagged 0
    # would otherwise take as enough, leaving min() nothing to select from
    if (len(alt_reads) > 0) and (tagged >= ctx.min_tagged):
        top, n = min(alt_reads.items(), key=lambda x: (-x[1], x[0]))
        if n / tagged >= ctx.carrier_min:
            return top
    return None


def _gene_variant_calls(ctx, region):
    """the gene's germline variants and its somatic candidates; a somatic call is not
    also reported as germline"""
    phased = fetch(ctx.phased_vcf, ctx.phased_vcf_path, *region)
    if ctx.germline_vcf is None:
        germline = germline_variants(phased)
    else:
        germline = germline_variants(fetch(ctx.germline_vcf, ctx.germline_vcf_path, *region), phased)
    candidates = _somatic_candidates(ctx, region, germline)
    candidate_set = set(candidates)
    # a somatic variant is not also germline, as a --variant the normal calls
    return [g for g in germline if g.key not in candidate_set], candidates


def _scan_samples(ctx, region, isoforms, candidates, hets):
    """every sample's reads by name, the depth of the somatic sites, each sample's
    coverage, and its reads that the bam does not contain"""
    reads_by_sample, coverage, missing = {}, {}, {}
    depth = collections.Counter()
    for sample in ctx.samples:  # the normal first, in a pair: its depth determines the somatic sites
        depth_sites = candidates if sample == ctx.normal else []
        reads, sample_depth, coverage[sample], missing[sample] = _scan_sample(
            ctx, sample, region, isoforms, candidates, hets, depth_sites)
        reads_by_sample[sample] = reads
        depth.update(sample_depth)
    return reads_by_sample, depth, coverage, missing


def _somatic_with_normal_depth(ctx, gene_id, candidates, depth, isoforms, out):
    """the tumor-only calls with enough normal reads to rule germline out; the rest are
    excluded and reported"""
    somatic = []
    for key in candidates:
        if depth[key] >= ctx.min_normal_depth:
            somatic.append(key)
        else:
            out.excluded.append([gene_id, variant_label(key), depth[key],
                                 ','.join(n for n, i in isoforms.items() if exonic(i, key)),
                                 f'tumor-only call with {depth[key]} normal reads (< {ctx.min_normal_depth}): '
                                 'germline can\'t be ruled out'])
    return somatic


def _report_gene_coverage(ctx, gene_id, coverage, missing, out):
    "a row of each output sample's spliced and assigned reads, and its reads not in the bam"
    for sample in ctx.output_samples:
        spliced, assigned_spliced, n_assigned = coverage[sample]
        share = round(assigned_spliced / spliced, 3) if spliced else ''
        out.genes.append([gene_id, sample, spliced, assigned_spliced, share, n_assigned])
        if missing[sample]:
            out.warnings.append([gene_id, '', 'reads not in bam',
                                 f'{sample}: {missing[sample]} assigned reads not found in the bam'])


def _defining_sites(gene_id, isoforms, somatic, out):
    """each isoform's somatic sites that define its sets, and its other terminal ones:
    the guaranteed sites where it has them, the terminal ones where it has none"""
    defining, terminal = {}, {}
    for name, iso in isoforms.items():
        classes = {k: site_class(iso, k) for k in somatic}
        guaranteed = [k for k, c in classes.items() if c == GUARANTEED]
        term = [k for k, c in classes.items() if c == TERMINAL]
        defining[name], terminal[name] = (guaranteed, term) if guaranteed else (term, [])
        if not guaranteed:
            for key in term:
                out.terminal_sites.append([gene_id, name, variant_label(key), '', '', '',
                                           'defines sets (the isoform has no guaranteed somatic site)'])
    return defining, terminal


def _somatic_sets(gene_id, reads_by_sample, carried, out):
    """the somatic site combinations the reads carry, each given an id in order of the
    reads supporting it"""
    set_reads = collections.Counter(s for reads in reads_by_sample.values() for info in reads.values()
                                    for s, uncovered in (carried(info),) if s and not uncovered)
    set_ids = {s: f'S{i}' for i, (s, _) in enumerate(sorted(set_reads.items(), key=lambda x: (-x[1], x[0])), 1)}
    for s, sid in set_ids.items():
        out.somatic_sets.append([gene_id, sid, ','.join(variant_label(k) for k in s), set_reads[s]])
    return set_ids, {sid: s for s, sid in set_ids.items()}


def _count_read_groups(ctx, gene_id, reads_by_sample, group, out):
    """(isoform, group) -> its reads by sample, and the groups each isoform has, with a
    warning for the reads that do not cover the sites defining their isoform's sets"""
    group_reads = collections.defaultdict(collections.Counter)  # (isoform, group) -> {sample: reads}
    groups_seen = collections.defaultdict(set)
    for sample, reads in reads_by_sample.items():
        partial = collections.Counter()
        for read, info in reads.items():
            g = group(info)
            group_reads[(info.isoform, g)][sample] += 1
            groups_seen[info.isoform].add(g)
            partial[info.isoform] += g.endswith(UNKNOWN_SET)
            if ctx.keep_labels:
                out.labels[sample].append((read, f'{info.isoform}|{g}'))
        for iso, n in sorted(partial.items()):
            if n:
                out.warnings.append([gene_id, iso, 'reads missing somatic sites',
                                     f'{sample}: {n} reads assigned to the isoform don\'t cover every somatic site '
                                     'that defines its sets, so their set isn\'t known: they are in -S? groups, '
                                     'which get no sequence'])
    for (iso, g), counts in sorted(group_reads.items()):
        out.counts.append([iso, f'{iso}|{g}', [counts[s] for s in ctx.output_samples]])
    return group_reads, groups_seen


def _count_read_usage(out, coverage, missing, reads_by_sample):
    """Each sample's reads that flair quantify assigned to this gene's isoforms, and
    those of them the bam does not contain, which are the reads no allele group can
    contain (read_usage)"""
    for sample, reads in reads_by_sample.items():
        usage = out.usages.setdefault(sample, ReadUsage(sample=sample))
        usage.entered(read_usage.ALLELE_GROUPING, coverage[sample].assigned)
        usage.count(read_usage.ALLELE_GROUPING, read_usage.NOT_IN_THE_BAM, missing[sample])
        usage.left(read_usage.ALLELE_GROUPING, len(reads))


def _report_variants(ctx, gene_id, isoforms, germline, somatic, set_ids, depth, out):
    "a row of each germline variant on a haplotype and of each somatic variant"
    for g in germline:
        if g.kind in (HOMOZYGOUS, PHASED_HET):
            in_isos = [n for n, i in isoforms.items() if exonic(i, g.key)]
            if in_isos:
                out.variants.append([gene_id, ','.join(in_isos), variant_label(g.key), f'germline {g.kind}',
                                     g.haplotype or 'both', g.phase_set if g.phase_set is not None else ''])
    for key in somatic:
        in_isos = [n for n, i in isoforms.items() if exonic(i, key)]
        sids = [sid for s, sid in set_ids.items() if key in s]
        out.variants.append([gene_id, ','.join(in_isos), variant_label(key), 'somatic', ','.join(sids) or 'no reads',
                             f'normal reads {depth[key]}' if ctx.normal is not None else ''])


def process_gene(ctx, gene_id, isos, out):
    """One gene's tables, sequences and warnings, added to out (GeneOutput).  ctx is the
    worker's open files and settings (flair_isoalleles.WorkerContext)."""
    region = (isos[0].chrom, min(i.chromStart for i in isos), max(i.chromEnd for i in isos))
    isoforms = {i.name: i for i in isos}
    germline, candidates = _gene_variant_calls(ctx, region)
    hets = [g.key for g in germline if g.kind not in (HOMOZYGOUS, PHASED_HET)]

    reads_by_sample, depth, coverage, missing = _scan_samples(ctx, region, isoforms, candidates, hets)
    if ctx.somatic_mode == 'tumor_vcf':
        somatic = _somatic_with_normal_depth(ctx, gene_id, candidates, depth, isoforms, out)
    else:
        somatic = candidates
    _report_gene_coverage(ctx, gene_id, coverage, missing, out)

    defining, terminal = _defining_sites(gene_id, isoforms, somatic, out)

    def carried(info):
        "the defining sites a read has, sorted, and whether it misses one"
        sites = defining[info.isoform]
        return (tuple(sorted(k for k in sites if info.alleles.get(k) == 'alt')),
                any(info.alleles.get(k) is None for k in sites))

    set_ids, sets_by_id = _somatic_sets(gene_id, reads_by_sample, carried, out)
    phase_sets = _isoform_phase_sets(isoforms, germline)

    def read_haplotype(info):
        """The read's haplotype on its isoform, untagged where it was tagged in another
        phase block: HP 1 of one block is a different haplotype from HP 1 of the next,
        so grouping the two together put a het of one block on the other's sequence.
        Where the isoform's hets are in several blocks, or in none, the tag stands as
        it is and the several-blocks warning is the only report."""
        blocks = phase_sets[info.isoform]
        if (info.haplotype == UNTAGGED) or (info.phase_set is None) or (len(blocks) != 1):
            return info.haplotype
        return info.haplotype if info.phase_set in blocks else UNTAGGED

    def group(info):
        hap = read_haplotype(info)
        sites, uncovered = carried(info)
        if uncovered:
            return f'{hap}-{UNKNOWN_SET}'
        return f'{hap}-{set_ids[sites]}' if sites else hap

    _warn_other_phase_blocks(gene_id, reads_by_sample, phase_sets, read_haplotype, out)
    group_reads, groups_seen = _count_read_groups(ctx, gene_id, reads_by_sample, group, out)
    _count_read_usage(out, coverage, missing, reads_by_sample)

    low_depth = [k for k in somatic if ctx.normal is not None and depth[k] < ctx.min_normal_depth]
    for name, iso in isoforms.items():
        if groups_seen[name]:  # an isoform with no reads gets no sequence
            _isoform_sequences(ctx, gene_id, name, iso, germline, reads_by_sample, terminal, sets_by_id,
                               groups_seen[name], group, read_haplotype, group_reads, low_depth, out)

    _report_variants(ctx, gene_id, isoforms, germline, somatic, set_ids, depth, out)


def _place_phased_het(g, alleles, blocks):
    "a phased het on the haplotype it is called on, and its phase block"
    if g.haplotype in alleles:
        alleles[g.haplotype].append(g.key)
    if g.phase_set is not None:
        blocks.add(g.phase_set)


def _place_unphased_het(ctx, g, gene_id, name, alleles, reads_by_sample, read_haplotype, out):
    "an unphased het on the haplotype its reads place it on, or on neither"
    placed = _place_unphased(ctx, g.key, name, reads_by_sample, read_haplotype)
    if placed in alleles:
        alleles[placed].append(g.key)
        out.variants.append([gene_id, name, variant_label(g.key), 'germline unphased het, placed by reads',
                             placed, ''])
    else:
        out.warnings.append([gene_id, name, 'unplaced het',
                             f'{variant_label(g.key)}: the reads can\'t place it, the reference allele is used'])
        out.variants.append([gene_id, name, variant_label(g.key), 'germline unphased het, not placed', '', ''])


def _place_germline_variant(ctx, g, gene_id, name, alleles, blocks, reads_by_sample, read_haplotype, out):
    "one of the isoform's exonic germline variants, on the haplotypes that have it"
    if g.kind == HOMOZYGOUS:
        for hap in alleles:
            alleles[hap].append(g.key)
    elif g.kind == PHASED_HET:
        _place_phased_het(g, alleles, blocks)
    else:
        _place_unphased_het(ctx, g, gene_id, name, alleles, reads_by_sample, read_haplotype, out)


def _haplotype_alleles(ctx, gene_id, name, iso, germline, reads_by_sample, haplotypes, read_haplotype, out):
    """The isoform's germline variants on each haplotype its reads show, and the phase
    blocks of its phased hets.  A phased het is only on H1 or H2, so the sequence of
    untagged reads, and of a haplotype beyond those two, has the homozygous variants
    alone."""
    alleles = {hap: [] for hap in haplotypes}
    blocks = set()
    for g in germline:
        if exonic(iso, g.key):
            _place_germline_variant(ctx, g, gene_id, name, alleles, blocks, reads_by_sample,
                                    read_haplotype, out)
    if len(blocks) > 1:
        out.warnings.append([gene_id, name, 'several phase blocks',
                             f'phase blocks {",".join(map(str, sorted(blocks)))}: H1 and H2 are only consistent '
                             'within each'])
    return alleles, blocks


def _terminal_added(gene_id, name, terminal, identified, reads_by_sample, group, out):
    """the terminal-exon somatic sites added to each group's sequence: those the
    group's reads that reach them all have, at least one.  Every sample's reads count,
    the normal's of a pair included: a group's sequence represents that group's reads,
    and a variant only some of them have does not belong in it.  A group defined by a
    somatic site contains no normal read anyway, the normal having no somatic allele."""
    added = collections.defaultdict(list)
    for key in terminal[name]:
        for g in sorted(identified):
            seen = [info.alleles.get(key) for reads in reads_by_sample.values() for info in reads.values()
                    if info.isoform == name and group(info) == g and info.alleles.get(key) is not None]
            n_alt = seen.count('alt')
            decision = ('added' if seen and n_alt == len(seen) else
                        'dropped (no read reaches it)' if not seen else 'dropped (reads without it)')
            if decision == 'added':
                added[g].append(key)
            out.terminal_sites.append([gene_id, name, variant_label(key), g, len(seen), n_alt, decision])
    return added


def _isoform_sequences(ctx, gene_id, name, iso, germline, reads_by_sample, terminal, sets_by_id,
                       groups, group, read_haplotype, group_reads, low_depth, out):
    """One sequence for each group the isoform's reads show, except the -S? ones,
    whose reads do not cover every site defining their sets."""
    # the groups the reads show, not PHASED_HAPLOTYPES: H1 and H2 were written for an
    # isoform with no tagged read, read support 0 and no sample, and the untagged
    # group got no sequence at all
    identified = {g for g in groups if not g.endswith(UNKNOWN_SET)}
    haplotypes = {g.partition('-')[0] for g in identified}
    alleles, blocks = _haplotype_alleles(ctx, gene_id, name, iso, germline, reads_by_sample,
                                         haplotypes, read_haplotype, out)
    for key in low_depth:
        if exonic(iso, key):
            out.warnings.append([gene_id, name, 'LOW NORMAL COVERAGE AT SOMATIC SITE',
                                 f'{variant_label(key)}: fewer than {ctx.min_normal_depth} normal reads, germline '
                                 'can\'t be ruled out; kept as somatic, as --variant or --somatic_vcf gives it'])

    added = _terminal_added(gene_id, name, terminal, identified, reads_by_sample, group, out)

    # the reference CDS and protein, to compare each group's with.  An isoform the annotation
    # calls productive although its stop is premature stays exempt from the premature stop rule
    ref_seq, ref_origins, ref_sizes, _ = build_transcript(ctx.genome, iso, [])
    ref_prod, ref_protein, _, _ = call_cds(iso, ref_seq, ref_origins, ref_sizes, False)
    exempt = iso.productivity == 'PRO' and ref_prod == 'PTC'
    germline_protein = {}
    for g in sorted(identified):
        hap, _, sid = g.partition('-')
        variants = alleles.get(hap, []) + list(sets_by_id.get(sid, ())) + added[g]
        seq, origins, sizes, skipped = build_transcript(ctx.genome, iso, variants)
        for key in skipped:
            out.warnings.append([gene_id, name, 'variant not applied',
                                 f'{g}: {variant_label(key)} isn\'t wholly in one exon, overlaps another variant, '
                                 'or its ref allele doesn\'t match the genome'])
        applied = [k for k in variants if k not in skipped]
        productivity, aaseq, thick, note = call_cds(iso, seq, origins, sizes, exempt)
        change = protein_change(ref_protein, aaseq, frameshift_residue(iso, applied))
        somatic_applied = [k for k in applied if k not in alleles.get(hap, [])]
        if hap not in germline_protein:
            germline_protein[hap] = call_cds(iso, *build_transcript(ctx.genome, iso, alleles.get(hap, []))[:3],
                                             exempt).protein
        somatic_change = (protein_change(germline_protein[hap], aaseq, frameshift_residue(iso, somatic_applied))
                          if somatic_applied else 'none')
        pid = protein_id(aaseq) if aaseq else ''
        if aaseq:
            out.proteins.setdefault(pid, ProteinEntry(aaseq, [])).names.append(f'{name}|{g}')
        seq_name = f'{name}|{g}'
        main = [variant_label(k) for k in applied if k not in added[g]]
        term_added = [variant_label(k) for k in added[g] if k not in skipped]
        out.fasta.append(f'>{seq_name}\n{seq}\n')
        out.sequences.append([gene_id, name, g, ','.join(main), ','.join(term_added), productivity, note, pid,
                              change, somatic_change,
                              f'{iso.chrom}:{thick.start}-{thick.end}' if len(thick) > 0 else '',
                              ','.join(map(str, sorted(blocks)))])
        bed = copy.deepcopy(iso)
        bed.name = seq_name
        bed.source_isoform, bed.allele_group = name, g
        bed.thickStart, bed.thickEnd = thick
        bed.productivity, bed.aaseq_id = productivity, pid or None
        bed.transcript_class = 'with_vars' if applied else iso.transcript_class
        reads = group_reads[(name, g)]
        # frac_support stays the isoform's, its share of its gene's reads, so a filter
        # on the column treats all of an isoform's alleles the same.  An allele's share
        # of its isoform's reads would be a separate column and filter.
        bed.read_support = sum(reads.values())
        bed.samples = [s for s in ctx.output_samples if reads[s]]
        bed.itemRgb = bed._get_rgb()
        fh = io.StringIO()
        bed.write(fh)
        out.bed.append(fh.getvalue())
