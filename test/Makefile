root = ..
include ${root}/defs.mk

##
# the test-installed targets set
#   use_installed_flair=yes
# to not add local targets
##
ifneq (${use_installed_flair},yes)
    export PATH := ${root}/bin:${PATH}
    export PYTHONPATH := ${root}/src:${PYTHONPATH}
endif

# argparse colorizes its help wherever the environment takes color, FORCE_COLOR
# being enough; the targets comparing --help against test/expected would read the
# escape sequences as a difference
export PYTHON_COLORS := 0

ifeq (${PYTHONWARNINGS},)
   # get resource and other warnings
   #   ResourceWarning: Enable tracemalloc to get the object allocation traceback
   # use
   #    PYTHONTRACEMALLOC=20 make
   # to find out were ResourceWarning are comming from
   # WANRING tracemalloc is really slow
   #
   # FIXME: gets lots of warnings by not closing files, and these break some
   # expect results.  Disable for now.
   #export PYTHONWARNINGS=always
endif

ifneq (${PYTHONTRACEMALLOC},)
    msg = WARNING: PYTHONTRACEMALLOC is set test will be very slow
    $(warning ${msg})
    $(warning ${msg})
    $(warning ${msg})
    $(warning ${msg})
endif



##
# all targets
##

# A test target says how it ended on stderr, so that the tail of a
# `make -j ... test -O >&log' says whether the run passed, rather than burying a
# failure in the middle of the log behind the tests that finished after it.
define run_tests
	${MAKE} $(1) && echo "===== TESTS PASSED =====" >&2 || { echo "===== TESTS FAILED =====" >&2; exit 1; }
endef

default:
	@echo "====="
	@echo "===== to see all targets: make help"
	@echo "====="
	${MAKE} test


help:
	@echo To run all tests, use: >&2
	@echo "   " make test >&2
	@echo To run tests without R depedencies, use: >&2
	@echo "   " make test-base >&2
	@echo To run tests using installed FLAIR rather than source tree, use: >&2
	@echo "   " make test-installed >&2
	@echo To run tests without R depedencies using installed FLAIR, use: >&2
	@echo "   " make test-base-installed >&2
	@echo Otherwise run individual tests by specifying test target, such as: >&2
	@echo "   " make transcriptome-tests >&2
	@echo to installed FLAIR for individual tests use the use_installed_flair option, such as: >&2
	@echo "   " make transcriptome-tests use_installed_flair=yes >&2
	@echo "Run only library tests" >&2
	@echo "   " make lib-tests >&2
	@echo "Write to an output directory of this run's own, so that runs for" >&2
	@echo "different python versions can go at the same time:" >&2
	@echo "   " make test outsuffix=-py3.14 >&2
	@echo "Build the generated inputs such runs share, before starting them:" >&2
	@echo "   " make test-inputs >&2
	@echo "Regenerate the committed whatshap inputs of the isoalleles tests:" >&2
	@echo "   " make regen-isoalleles-inputs >&2
	@echo "Remove output files:" >&2
	@echo "   " make clean >&2
	@echo Remove output and downloaded genomes files: >&2
	@echo "   " make real-clean >&2
	@echo run flake8: >&2
	@echo "   " make flake8 >&2
	@echo "build test case hub" >&2
	@echo "   " make test-hub >&2
	@echo "   " make make hub-check huburl=https://public.gi.ucsc.edu/~you/flair/test/hub/hub.txt >&2

# the two halves run one after the other: both include the help tests, and a
# parallel run of the two had the same target writing an output file while the
# other half's run of it was comparing that file
test:
	$(call run_tests, test-base)
	$(call run_tests, test-with-R)

test-base:
	${MAKE} test-alignments quantify-tests bed-to-gtf-tests \
		combine-tests diff-iso-usage-tests \
		plot-usage-tests transcriptome-tests fusion-tests variants-tests \
		spliceevents-tests partition-tests lib-tests test-help \
		test-protocol-unit protocol-tests scripts-tests
	${MAKE} test-big-beds

##
# every bigBed the targets above wrote, read back with bigBedToBed and compared
# against the BED it was built from, which flair writes it from, so the two are
# identical.  One target rather than a call in each: no .bb is committed as an
# expected file, and checking only that one exists left wrong coordinates, a wrong
# field set and missing rows caught nowhere.  A target added later is covered without
# being listed here.  The rows are what is compared, so a file whose index is
# truncated still reads its rows back and passes.
##
test-big-beds:
	@count=0 ; \
	for bb in $O/*.bb ; do \
	    test -e "$$bb" || { echo "no bigBed was written into $O" ; exit 1 ; } ; \
	    bed="$${bb%.bb}.bed" ; \
	    test -e "$$bed" || bed="$${bb%.bb}.bed.gz" ; \
	    test -e "$$bed" || { echo "Error: no BED beside $$bb" ; exit 1 ; } ; \
	    diff <(zcat -f "$$bed") <(bigBedToBed "$$bb" stdout) \
	        || { echo "Error: $$bb differs from $$bed" ; exit 1 ; } ; \
	    count=$$((count + 1)) ; \
	done ; \
	echo "$$count bigBed files match the BED they were built from"

test-no-align:
	${MAKE} test-alignments quantify-tests bed-to-gtf-tests \
		combine-tests diff-iso-usage-tests \
		plot-usage-tests transcriptome-tests fusion-tests variants-tests \
		spliceevents-tests partition-tests lib-tests test-diffsplice-strands \
		scripts-tests

test-with-R:
	$(call run_tests, diffexp-tests diffsplice-tests)

test-installed:
	${MAKE} test use_installed_flair=yes

test-base-installed:
	${MAKE} test-base use_installed_flair=yes

# the help of each program, which test-base runs: test-main-help had listed a
# subcommand that no longer exists since it was only run on its own
test-help:
	${MAKE} test-main-help \
		test-quantify-help test-diffexp-help test-diffsplice-help \
		test-combine-help \
		test-diff-iso-usage-help \
		test-plot-usage-help test-transcriptome-help test-fusion-help \
		test-spliceevents-help test-isoalleles-help test-doc-cli

# the committed option pages must match what the parsers currently define
test-doc-cli: mkdirs
	rm -rf $O/cli
	${root}/dev/bin/flair-gen-cli-doc $O/cli >/dev/null
	$(if ${HELP_FORMAT_313},diff -r ${root}/docs/source/cli $O/cli,$(call skip_help_cmp))

test-fast:
	$(call run_tests, test-combine-bed-only \
		test-diff-iso-usage test-plot-usage test-transcriptome \
		test-fusion)

##
# Non-python programs FLAIR runs.  test-env-only reruns the tests with only the
# conda environment and system directories in PATH; a developer's personal PATH
# will otherwise hide a program missing from misc/flair_dev_conda_env.yaml.
# Used for release testing.
##
external_progs = minimap2 samtools bedtools intron-prospector bedToBigBed longshot Rscript
env_only_path = ${CONDA_PREFIX}/bin:/usr/local/bin:/usr/bin:/bin:/usr/sbin:/sbin

check-externals:
	@for prog in ${external_progs} ; do \
	    command -v $$prog >/dev/null || \
	        { echo "Error: required program not in PATH: $$prog; add it to misc/flair_dev_conda_env.yaml and misc/Dockerfile, then update the environment" >&2 ; exit 1 ; } ; \
	done

test-env-only:
	@[ -n "${CONDA_PREFIX}" ] || { echo "Error: activate the flair conda environment before running $@" >&2 ; exit 1 ; }
	PATH=${env_only_path} ${MAKE} check-externals test use_installed_flair=${use_installed_flair}



lint: flake8
flake8:
	cd .. && ${MAKE} flake8

##
# options for pytest
##
# keep pytest xdist from complaining about the terminal
export TERM=dumb

###
# pytest config
###
# processes pytest runs the tests in: nproc=0 runs them in this process, which is
# what echoes their stdout.  It was defined and never referenced, so setting it
# changed nothing; it is now in PYTEST_CMD below.
nproc = 0

# logging level
loglevel = INFO

# override with pytest_extra=-v or what ever
pytest_extra =

# Sometimes standard traceback (--tb=native) helts debug, less decoration,
# but lots pytest internal
# traceback = --tb=native

# --numprocesses is provided by pytest-xdist, and is left off at nproc=0 so that the
# tests run in this process and their stdout is echoed
numprocesses = $(if $(filter-out 0,${nproc}),--numprocesses=${nproc},)
PYTEST_CMD = ${PYTEST} --capture=no ${traceback} --log-cli-level=${loglevel} ${numprocesses} ${pytest_extra}

##
# Note: expected and output are sorted in cases where the order is not stable
##

##
# Output directory.  A run that must not disturb another one sets outsuffix, as
# the python version tests do with `outsuffix=-py3.14', giving each version its
# own output/ and letting the versions run at the same time.  ${TI} holds
# generated inputs that do not vary by python version, so it stays shared; `make
# test-inputs' builds them before parallel runs start.
##
outsuffix =

I = input
E = expected
O = output${outsuffix}
TI = tmp-input

# pytest tests that read a file make built get the directory from here
export FLAIR_TEST_OUTPUT_DIR = $O

# .pytest_cache is in the test directory, which a suffixed run shares with the
# runs going on beside it, so it keeps no cache
ifneq (${outsuffix},)
    pytest_extra += -p no:cacheprovider
endif

# reference data
GENOME_FA = ${TI}/genome.fa
# the test genome with all chromosomes concatenated into one, chr12_17_20
ONECHROM_GENOME_FA = ${TI}/genome.onechrom.fa
# the test genome with RefSeq's sequence names, for the RefSeq annotation test
REFSEQ_GENOME_FA = ${TI}/genome.refseq.fa

##
# basic: general tests that programs seem to work
##
BASIC_READS_FA = $I/basic.reads.fa
BASIC_ANNOTATION = $I/basic.annotation.gtf
# the basic annotation with one single-exon transcript added, over the single-exon
# reads at chr12:25205245-25209840.  The annotation has no single-exon transcript of
# its own, so nothing else reaches the stranding of a single-exon group from the
# annotation (BrooksLabUCSC/flair#726)
BASIC_SE_GENE_GTF = $I/basic.annotation.single-exon.gtf
BASIC_SE_ANNOTATION = $O/basic.annotation.single-exon.gtf
BASIC_SHORTREAD_JUNCTIONS = $I/basic.shortread_junctions.tab
# the same junctions as a BED, which --junction_bed takes
BASIC_SHORTREAD_JUNCTIONS_BED = $I/basic.shortread_junctions.bed

# FIXME: test are based on old test data, however flair quantify
# does not produce sufficient pvalues to work diffexpr
BASIC_COUNTS_MATRIX = $I/basic.counts_matrix.diffexp.tsv
BASIC_DIFFSPLICE_MATRIX = $I/basic.counts_matrix.diffsplice.tsv
# isoforms matching BASIC_DIFFSPLICE_MATRIX; test-collapse-annot.isoforms.bed
# is a different generation of the data and does not match the counts
BASIC_DIFFSPLICE_BED = $I/basic.isoforms.diffsplice.bed
# the filter and batch tests of BrooksLabUCSC/flair#729: 24 synthetic genes over
# eight samples in two batches, written by bin/make-diffsplice-filter-data, whose
# docstring states what each gene's counts are for.  The basic data above has six
# events in one batch, which no value of the four filters or --batch changes
DIFFSPLICE_FILTERS_BED = $I/diffsplice_filters.isoforms.bed
DIFFSPLICE_FILTERS_MATRIX = $I/diffsplice_filters.counts_matrix.tsv
STRANDS_DIFFSPLICE_BED = $I/strands.isoforms.diffsplice.bed
STRANDS_DIFFSPLICE_MATRIX = $I/strands.counts_matrix.diffsplice.tsv
COLLAPSE_ANNOT_ISOFORMS_BED = $I/test-collapse-annot.isoforms.bed

TOME_OUT_FA = $O/test-transcriptome.isoforms.fa
TOME_OUT_FAI = $O/test-transcriptome.isoforms.fa.fai

QUANTIFY_INPUT_READS = basic.reads.1 basic.reads.2 basic.reads.3 \
                       basic.reads.4 basic.reads.5 basic.reads.6
QUANTIFY_INPUT_BAMS = ${QUANTIFY_INPUT_READS:%=$O/%.genome_aligned.bam}

##
# Files generate by tests that are used by other tests.
# These enfoce files being create in the right order.
## 
BASIC_ALIGN_BAM = $O/basic.reads.bam
# basic reads with poly(A) tails removed, so single-exon reads have no poly(A)
# evidence for strand correction
BASIC_READS_NOPOLYA_FA = $O/basic.reads.nopolya.fa
NOPOLYA_ALIGN_BAM = $O/basic.reads.nopolya.bam
# poly(A)-trimmed basic reads with a poly(T) head added to every read, so single-exon
# reads from minus strand genes look like plus strand reads with a poly(A) tail
BASIC_READS_POLYT_FA = $O/basic.reads.polyt.fa
POLYT_ALIGN_BAM = $O/basic.reads.polyt.bam
# basic annotation plus a synthetic gene that shares one DDX5 intron
SHARED_JUNC_GENE_GTF = $I/shared_junction_gene.gtf
SHARED_JUNC_ANNOTATION = $O/basic.annotation.shared_junction.gtf
# basic.reads.bam with only one chr20 read, so the chr20 partition has reads but
# too few to support any isoform
ONECHR20_ALIGN_BAM = $O/basic.reads.onechr20.bam
# basic reads aligned to the one-chromosome genome
ONECHROM_ALIGN_BAM = $O/basic.reads.onechrom.bam

###
# seg1: single exon tests
###
SEG1_READS_FQ = $I/seg1.cdna_ont.fastq
SEG1_ANNOTATION = $I/seg1.gencode_v47.gtf

SEG1_ALIGN_BAM = $O/seg1.reads.bam

##
# mutant splice site, BED is truth
##
DDX5_READTHROUGH_FQ = $I/DDX5_readthrough.badread_40x.fastq
DDX5_READTHROUGH_BAM = $O/DDX5_readthrough.badread_40x.bam
DDX5_READTHROUGH_ANNOT = $I/DDX5_POLG2.gencode38.gtf
DDX5_READTHROUGH_SJ = $I/DDX5_readthrough.ip_junctions.bed
# DDX5 readthrough reads with all but 3 reads of the two supersets of the
# chr17:64500697-64506289 subset isoform dropped, so that subset outnumbers them
DDX5_BYSUPPORT_DROP_READS = $I/DDX5_readthrough.bysupport_drop_reads.txt
DDX5_BYSUPPORT_BAM = $O/DDX5_readthrough.bysupport.bam
# DDX5/POLG2 annotation plus the readthrough transcript as its own gene
DDX5_READTHROUGH_GENE_GTF = $I/DDX5_POLG2.readthrough_gene.gtf
DDX5_READTHROUGH_GENE_ANNOT = $O/DDX5_POLG2.gencode38.readthrough_gene.gtf

KRAS_MUT_SPLICE_FQ = $I/KRAS_sim_genomic_mut_driven_splicing.badread_sim_pb.fastq
KRAS_MUT_SPLICE_BAM = $O/KRAS_sim_genomic_mut_driven_splicing.badread_sim_pb.bam
KRAS_MUT_SPLICE_SJ_BED = $I/KRAS_sim_genomic_mut_driven_splicing.badread_sim_pb.sj.bed
KRAS_MUT_SPLICE_SJ_BB = $O/KRAS_sim_genomic_mut_driven_splicing.badread_sim_pb.sj.bb
KRAS_MUT_SPLICE_BED = $I/KRAS_sim_genomic_mut_driven_splicing.bed
KRAS_MUT_SPLICE_BB = $O/KRAS_sim_genomic_mut_driven_splicing.bb

##
# fusion tests; these are above ALIGNED_TEST_BAMS, which names them
##
ERGIC3_KRAS_SIM_FA_GZ = $O/ERGIC3_KRAS_sim_fusion.badread_20x.stranded.fastq.gz
FUSION_TEST_BAM = $O/ERGIC3_KRAS_sim_fusion.badread_20x.stranded.bam
# a 3-gene fusion, ERGIC3 (chr20 +) -- DDX5 (chr17 -) -- KRAS (chr12 -), joined at
# annotated exon boundaries and simulated with badread at 30x, reads oriented 5' to 3'
FUSION3_TEST_BAM = $O/ERGIC3_DDX5_KRAS_sim_fusion.badread_30x.stranded.bam

##
# the 2-gene and 3-gene fusion reads together, so ERGIC3 is the 5' gene of both
# ERGIC3--KRAS and ERGIC3--DDX5--KRAS and has two partners.  --max_partners counts a
# gene's partners in one role, and either BAM alone reports a single fusion, where
# every gene has one partner, so no value of the option changed the result
##
FUSION_PARTNERS_BAM = $O/ERGIC3_KRAS_and_DDX5_sim_fusion.bam

##
# reads of an in-frame ERGIC3--KRAS transcript, whose fusion isoform is productive.
# Every isoform of the simulated reads is PTC or NGO, so both expected
# fusions.aaseq.tsv were header lines and no target checked a predicted protein
##
FUSION_INFRAME_FQ = $O/ERGIC3_KRAS_inframe_fusion.fastq
FUSION_INFRAME_BAM = $O/ERGIC3_KRAS_inframe_fusion.bam
FUSION_INFRAME_SPEC = $I/ERGIC3_KRAS_inframe_fusion.spec
# the fusion test reads aligned to the test genome with RefSeq's sequence names
REFSEQ_FUSION_TEST_BAM = $O/ERGIC3_KRAS_sim_fusion.badread_20x.stranded.refseq.bam
##
# the fusion reads with a 5' truncated copy of six of them, which give an isoform
# whose junction chain is a subset of the full one's.  Every simulated read is full
# length, so --filter and --frac_support gave the same isoforms at every value and
# neither was tested; on these reads nosubset drops that isoform and comprehensive
# keeps it, and --frac_support 0.2 drops it by its fraction of the fusion's reads
##
FUSION_SUBSET_FQ = $O/ERGIC3_KRAS_sim_fusion.badread_20x.stranded.subset.fastq
FUSION_SUBSET_BAM = $O/ERGIC3_KRAS_sim_fusion.badread_20x.stranded.subset.bam
FUSION_TRUNCATE_READS = $I/ERGIC3_KRAS_sim_fusion.truncate_reads.txt

##
# the basic reads with four added whose 3' end is at genomic A, which flair reads as
# oligo-dT mispriming and removes.  None of the basic reads is internally primed, so
# --keep_internally_primed changed nothing and the targets passing it compared files
# byte-identical to the default run's
##
INTPRIM_READS_FA = $O/basic.internally_primed.reads.fa
INTPRIM_ALIGN_BAM = $O/basic.internally_primed.bam
INTPRIM_SITES = $I/basic.internal_priming_sites.txt

##
# the basic reads with five added over a GC-AG intron, which is semi-canonical and so
# only weak evidence of their strand, and the junction BED with that intron added, so
# the run has support for it.  Every junction of the basic reads is GT-AG, so no read
# was stranded weakly and --trust_junctions changed nothing
##
SEMICANON_READS_FA = $O/basic.semicanonical.reads.fa
SEMICANON_ALIGN_BAM = $O/basic.semicanonical.bam
SEMICANON_INTRONS = $I/basic.semicanonical_introns.txt

##
# the basic alignments with eight reads over KRAS's skipped exon given a mapping
# quality of 10, where minimap2 gives every read of this data 60, so that --quality
# has a threshold between the reads rather than above or below all of them
##
LOWQUAL_READS = $I/basic.low_quality_reads.txt
LOWQUAL_ALIGN_BAM = $O/basic.lowquality.bam

COMBINE_MANIFEST = $I/combine.bed_only.manifest.txt
##
# Manifests name BAMs that make built, so the committed copy names the default
# output directory and a run using another one generates its own copy naming
# that, with the compressed copies following from it.
##
MANIFEST_NAMES = basic.bam_manifest.txt spliceevents.manifest.tsv \
	spliceevents.multi.manifest.tsv spliceevents.conditions.manifest.tsv \
	spliceevents.semicanonical.manifest.tsv spliceevents.lowquality.manifest.tsv \
	spliceevents.fusion.manifest.tsv
OUT_MANIFESTS = ${MANIFEST_NAMES:%=$O/%}
OUT_MANIFEST_GZS = $O/basic.bam_manifest.txt.gz $O/spliceevents.manifest.tsv.gz

${OUT_MANIFESTS}: $O/%: $I/% | mkdirs
	sed 's|output/|$O/|g' $< > $@.$$$$.tmp && mv -f $@.$$$$.tmp $@

${OUT_MANIFEST_GZS}: %.gz: %
	gzip -c $< > $@.$$$$.tmp && mv -f $@.$$$$.tmp $@

QUANTIFY_MANIFEST = $O/basic.bam_manifest.txt
SPLICEEVENTS_MANIFEST = $O/spliceevents.manifest.tsv
# six samples of the basic reads, for outliers: four random 60% samples, one with every
# read including KRAS's skipped exon (chr12:25215436-25215560) and a third of the
# rest, one with every read retaining a chr17 intron (64500326-64500548) and a third
# of the rest
SPLICEEVENTS_MULTI_MANIFEST = $O/spliceevents.multi.manifest.tsv
# the one sample of ${SEMICANON_ALIGN_BAM}, for the junction options
SPLICEEVENTS_SEMICANON_MANIFEST = $O/spliceevents.semicanonical.manifest.tsv
# the one sample of ${LOWQUAL_ALIGN_BAM}, named as the one of ${SPLICEEVENTS_MANIFEST}
# is, so that the two runs' results differ by the reads alone
SPLICEEVENTS_LOWQUAL_MANIFEST = $O/spliceevents.lowquality.manifest.tsv
# the basic reads and the three gene fusion reads as two samples: the events are
# called from the first, and the second is where supplementary alignments are
SPLICEEVENTS_FUSION_MANIFEST = $O/spliceevents.fusion.manifest.tsv
SPLICEEVENTS_MULTI_BAMS = $O/spliceevents.s1.bam $O/spliceevents.s2.bam $O/spliceevents.s3.bam $O/spliceevents.s4.bam \
	$O/spliceevents.exon_inclusion.bam $O/spliceevents.intron_retention.bam

TOME_ISOFORM_BED = $E/test-transcriptome.isoforms.bed
TOME_READ_MAP = $E/test-transcriptome.isoforms.read.map.tsv

# The help test results vary on screen width.  This forces them to be consistent.
# It might seem weird to see if help works, but some it did break in the past.
export COLUMNS = 80

##
# Compressed copies of inputs, built on demand, so the compression tests read the
# same data as the plain tests.  Every text input flair reads may be gzipped; BAM
# is already compressed and never is.
##
${TI}/%.gz: $I/%
	@mkdir -p ${TI}
	gzip -c $< > $@.$$$$.tmp && mv -f $@.$$$$.tmp $@

##
# A bgzip genome, indexed.  The genome is the one input that cannot be plain gzip:
# the sequence reader needs random access, which only bgzip gives it.
##
BGZIP_GENOME_FA = ${TI}/genome.bgz.fa.gz

${BGZIP_GENOME_FA}: ${GENOME_FA}
	bgzip -c $< > $@.$$$$.tmp && mv -f $@.$$$$.tmp $@
	samtools faidx $@

${TI}/%.gz: $E/%
	@mkdir -p ${TI}
	gzip -c $< > $@.$$$$.tmp && mv -f $@.$$$$.tmp $@

##
# compare output, expected with result
##
define cmp_expect
	diff $E/$(1) $O/$(1)
endef

##
# compare a captured log, whose records are stamped with the time they were logged,
# which is not reproducible: the stamps are dropped first
##
define cmp_expect_log
	sed -i -r -e 's/^[0-9]{4}-[0-9]{2}-[0-9]{2} [0-9]{2}:[0-9]{2}:[0-9]{2} //' $O/$(1)
	diff $E/$(1) $O/$(1)
endef

##
# compare --help output.  argparse writes "-o, --output OUTPUT" from python 3.13
# on, where 3.12 wrote "-o OUTPUT, --output OUTPUT", and wraps usage lines at
# different points.  The expected files are in the 3.13 form, so an older python
# skips the comparison rather than reporting a difference that is not a defect.
##
HELP_FORMAT_313 := $(shell python3 -c 'import sys; sys.stdout.write("yes" if sys.version_info >= (3, 13) else "")')
PYTHON_VERSION := $(shell python3 -c 'import platform; print(platform.python_version())')

##
# whatshap is not in misc/flair_dev_conda_env.yaml, which says why, and the protocol's
# --haplotype run is the one test that runs it: where it is not installed that target
# reports why it was not run rather than failing, as the isoalleles tests read a
# committed haplotag list for the same reason.
##
HAVE_WHATSHAP := $(shell command -v whatshap > /dev/null 2>&1 && echo yes)

define skip_help_cmp
	@echo "Warning: $@ not compared: python ${PYTHON_VERSION} writes argparse help in the pre-3.13 format, the expected output is in the 3.13 format" >&2
endef

define cmp_expect_help
	$(if ${HELP_FORMAT_313},diff $E/$(1) $O/$(1),$(call skip_help_cmp))
endef

##
# compare a compression test's output against the expected file of the plain test,
# which is what it must reproduce from gzipped input
##
define cmp_expect_named
	@test -e $O/${1} || (echo Error: output file missing: $O/${1}; exit 1)
	diff $E/${2} $O/${1}
endef

##
# compare a compressed output against the expected file of the plain test, reading
# it through zcat and leaving it compressed
##
define cmp_expect_gz
	@test -e $O/${1}.gz || (echo Error: output file missing: $O/${1}.gz; exit 1)
	diff $E/${2} <(zcat $O/${1}.gz)
endef

##
# a compressed output that has no expected file of its own: it must be there and
# must decompress
##
define check_gz
	@test -e $O/${1}.gz || (echo Error: output file missing: $O/${1}.gz; exit 1)
	zcat $O/${1}.gz > /dev/null
endef

##
# a bigBed read back with bigBedToBed and compared against the BED it was built
# from, which is what flair writes it from, so the two are identical.  A .bb is not
# committed as an expected file; checking only that one exists left wrong
# coordinates, a wrong field set and a truncated file caught nowhere.  Takes the
# output name without its .bb, and the BED's name.
##
define cmp_big_bed
	@test -e $O/${1}.bb || (echo Error: output file missing: $O/${1}.bb; exit 1)
	diff $O/${2} <(bigBedToBed $O/${1}.bb stdout)
endef

# as above for a run under -z, whose BED is gzipped
define cmp_big_bed_gz
	@test -e $O/${1}.bb || (echo Error: output file missing: $O/${1}.bb; exit 1)
	diff <(zcat $O/${2}.gz) <(bigBedToBed $O/${1}.bb stdout)
endef

##
# a compressed FASTA is bgzip rather than plain gzip so that it can be indexed,
# which is what this checks; samtools faidx refuses a plain gzip file
##
define check_fasta_indexable
	samtools faidx $O/${1}.gz
endef

##
# compare an output file against another output file, for tests that must produce
# the same result as an earlier test from differently arranged input
##
# a read map, merged by isoform and sorted (bin/read-map-sort): quantify writes a row
# when its batch finishes, so the row order follows the batching that --threads sets
define cmp_expect_read_map
	@test -e $O/${1} || (echo Error: output file missing: $O/${1}; exit 1)
	diff <(bin/read-map-sort < $E/${1}) <(bin/read-map-sort < $O/${1})
endef

# a read map that must reproduce another test's, sorted the same way
define cmp_expect_read_map_named
	@test -e $O/${1} || (echo Error: output file missing: $O/${1}; exit 1)
	diff <(bin/read-map-sort < $E/${2}) <(bin/read-map-sort < $O/${1})
endef

# sorted, and compared exactly: rounding is for the one comparison below where R's
# arithmetic changes with the input's column order
define cmp_expect_sort_as
	@test -e $O/${1} || (echo Error: output file missing: $O/${1}; exit 1)
	diff <(sort $O/${2}) <(sort $O/${1})
endef

##
# a compressed output compared against the plain test's output of the same name,
# through zcat.  No rounding: both come from the same flair code on the same input,
# so they are identical, where the rounding above is for R's floats
##
define cmp_expect_gz_as
	@test -e $O/${1}.gz || (echo Error: output file missing: $O/${1}.gz; exit 1)
	diff $O/${2} <(zcat $O/${1}.gz)
endef

##
# as cmp_expect_sort_as, with the fractional fields rounded (bin/tsv-round-numeric).
# R's results are not bit-identical when the same samples arrive in a different
# column order, differing in the last of the three significant digits it prints.
##
define cmp_expect_sort_rounded_as
	@test -e $O/${1} || (echo Error: output file missing: $O/${1}; exit 1)
	diff <(sort $O/${2} | bin/tsv-round-numeric) <(sort $O/${1} | bin/tsv-round-numeric)
endef

##
# as cmp_expect_sort_as, with the columns put in the alphabetical order of their
# names (bin/tsv-sort-columns), for a result whose per-sample columns a test permutes
# by construction.  Each sample's values are then compared against its own, where
# comparing the ids and the trailing statistics alone left what such a test is for
# unchecked.
##
define cmp_expect_sort_cols_as
	@test -e $O/${1} || (echo Error: output file missing: $O/${1}; exit 1)
	diff <(bin/tsv-sort-columns < $O/${2} | sort) <(bin/tsv-sort-columns < $O/${1} | sort)
endef

###
# MAIN COMMAND
###

test-main-help: mkdirs
	flair --help | fgrep -v Version> $O/$@.out
	$(call cmp_expect_help,$@.out)

###
# reads aligned to the genome, the input of the tests
###

# align reads $(1) to genome $(2) with minimap2, as users are asked to (spliced, MD
# tags, no secondary alignments), with further minimap2 options $(3), to a sorted,
# indexed $@
define minimap2_genome_align
	@mkdir -p $(dir $@)
	minimap2 -ax splice --MD --secondary=no -t 4 $(3) $(2) $(1) | samtools sort -o $@.tmp.bam -
	mv -f $@.tmp.bam $@
	samtools index $@
endef

# The test BAMs' alignments, checked against expected/<bam>.alignments.tsv first, so
# a minimap2 that aligns the test reads differently fails here rather than as changed
# output of the tests using them.  A mismatching minimap2 version alone is only
# reported.  update-alignment-tests takes the current alignments as expected, after
# checking that the changes are wanted.
ALIGNED_TEST_BAMS = ${BASIC_ALIGN_BAM} ${SEG1_ALIGN_BAM} ${NOPOLYA_ALIGN_BAM} ${POLYT_ALIGN_BAM} \
	${ONECHROM_ALIGN_BAM} ${FUSION_TEST_BAM} ${FUSION3_TEST_BAM} ${REFSEQ_FUSION_TEST_BAM} \
	${KRAS_MUT_SPLICE_BAM} ${DDX5_READTHROUGH_BAM}

test-alignments: mkdirs ${ALIGNED_TEST_BAMS}
	@echo "minimap2 $$(minimap2 --version), expected alignments are from $$(cat $E/minimap2.version)" >&2
	@status=0; \
	for bam in ${ALIGNED_TEST_BAMS}; do \
	    name=$$(basename $$bam .bam); \
	    bin/bam-alignment-summary $$bam > $O/$$name.alignments.tsv; \
	    if ! cmp -s $E/$$name.alignments.tsv $O/$$name.alignments.tsv; then \
	        echo "Error: alignments of $$name differ: diff $E/$$name.alignments.tsv $O/$$name.alignments.tsv" >&2; \
	        status=1; \
	    fi; \
	done; \
	exit $$status

update-alignment-tests: ${ALIGNED_TEST_BAMS}
	for bam in ${ALIGNED_TEST_BAMS}; do \
	    bin/bam-alignment-summary $$bam > $E/$$(basename $$bam .bam).alignments.tsv; \
	done
	minimap2 --version > $E/minimap2.version

${BASIC_ALIGN_BAM}: ${BASIC_READS_FA} ${GENOME_FA}
	$(call minimap2_genome_align,${BASIC_READS_FA},${GENOME_FA},-s 80 -G 200k)

${SEG1_ALIGN_BAM}: ${SEG1_READS_FQ} ${GENOME_FA}
	$(call minimap2_genome_align,${SEG1_READS_FQ},${GENOME_FA},-s 80 -G 200k)

${BASIC_READS_NOPOLYA_FA}: ${BASIC_READS_FA} bin/trim_polya_reads
	@mkdir -p $O
	bin/trim_polya_reads ${BASIC_READS_FA} $@.tmp
	mv -f $@.tmp $@

# basic reads with poly(A) tails trimmed
${NOPOLYA_ALIGN_BAM}: ${BASIC_READS_NOPOLYA_FA} ${GENOME_FA}
	$(call minimap2_genome_align,${BASIC_READS_NOPOLYA_FA},${GENOME_FA},-s 80 -G 200k)

${BASIC_READS_POLYT_FA}: ${BASIC_READS_NOPOLYA_FA}
	awk '/^>/ {print; next} {print "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTT" $$0}' ${BASIC_READS_NOPOLYA_FA} > $@.tmp
	mv -f $@.tmp $@

${POLYT_ALIGN_BAM}: ${BASIC_READS_POLYT_FA} ${GENOME_FA}
	$(call minimap2_genome_align,${BASIC_READS_POLYT_FA},${GENOME_FA},-s 80 -G 200k)

${ONECHR20_ALIGN_BAM}: ${BASIC_ALIGN_BAM}
	(samtools view -h ${BASIC_ALIGN_BAM} chr12 chr17 && samtools view -F 0x900 ${BASIC_ALIGN_BAM} chr20 | awk 'NR == 1') | samtools view -b -o $@.tmp.bam -
	mv -f $@.tmp.bam $@
	samtools index $@

${SHARED_JUNC_ANNOTATION}: ${BASIC_ANNOTATION} ${SHARED_JUNC_GENE_GTF}
	@mkdir -p $O
	cat ${BASIC_ANNOTATION} ${SHARED_JUNC_GENE_GTF} > $@.tmp
	mv -f $@.tmp $@

# regenerate the expected files a family already has from the output of a run: a
# name no expected file has is not created, since what a test compares is in its recipe
define update_expected
	for exp in $E/$(1)*; do \
	    out=$O/$$(basename $$exp); \
	    if test -f $$exp -a -f $$out; then cp -f $$out $$exp; fi; \
	done
endef

# macros to do comparions with expected results
define diff_bed_gtf
	$(call cmp_expect,$@.isoforms.bed)
	$(call cmp_expect,$@.isoforms.gtf)
endef

###
# FLAIR COMBINE
###

define combine_diff
	$(call cmp_expect,$@.combined.isoforms.bed)
	$(call cmp_expect,$@.combined.isoforms.counts.tsv)
	$(call cmp_expect,$@.combined.isoforms.map.tsv)
	$(call cmp_expect,$@.combined.genes.map.tsv)
endef


combine-tests: test-combine test-combine-files test-combine-prefixes test-combine-nose test-combine-10pct test-combine-multends test-combine-multends-10pct \
	test-combine-minreads test-combine-endwindow \
	test-combine-conflict test-combine-conflict-gtf test-combine-isoalleles test-combine-compress \
	test-combine-combined test-combine-help

update-combine-tests:
	$(call update_expected,test-combine)

test-combine-help: mkdirs
	flair combine --help > $O/$@.out
	$(call cmp_expect_help,$@.out)

test-combine: mkdirs ${GENOME_FA}
	flair combine --manifest $(COMBINE_MANIFEST) --genome ${GENOME_FA} -o $O/$@
	$(combine_diff)
	$(call cmp_expect,$@.combined.isoforms.fa)
	$(call cmp_expect,$@.combined.isoforms.gtf)
	$(call cmp_expect,$@.read_usage.tsv)

# the same eight BEDs test-combine-files uses, gzipped
COMBINE_BEDS_GZ = ${TI}/test-transcriptome.isoforms.bed.gz ${TI}/test-transcriptome-mult-ends.isoforms.bed.gz \
	${TI}/test-transcriptome-mutant-splice.isoforms.bed.gz ${TI}/test-transcriptome-readthrough.isoforms.bed.gz \
	${TI}/test-fusion.fusions.isoforms.bed.gz ${TI}/test-transcriptome-seg1-badannot.isoforms.bed.gz \
	${TI}/test-transcriptome-seg1-badannot-multends.isoforms.bed.gz \
	${TI}/test-transcriptome-seg1-badannot-multends-chromshifted.isoforms.bed.gz

test-combine-compress: mkdirs ${GENOME_FA} ${COMBINE_BEDS_GZ}
	flair -z combine --genome ${GENOME_FA} -o $O/$@ --isoform_beds $(shell echo $(COMBINE_BEDS_GZ) | tr ' ' ',')
	$(call cmp_expect_gz,$@.combined.isoforms.counts.tsv,test-combine-files.combined.isoforms.counts.tsv)
	$(call cmp_expect_gz,$@.combined.isoforms.bed,test-combine-files.combined.isoforms.bed)
	$(call check_gz,$@.combined.isoforms.gtf)
	$(call check_gz,$@.combined.isoforms.fa)
	$(call check_fasta_indexable,$@.combined.isoforms.fa)

test-combine-files: mkdirs ${GENOME_FA}
	flair combine --genome ${GENOME_FA} -o $O/$@ --isoform_beds expected/test-transcriptome.isoforms.bed,expected/test-transcriptome-mult-ends.isoforms.bed,expected/test-transcriptome-mutant-splice.isoforms.bed,expected/test-transcriptome-readthrough.isoforms.bed,expected/test-fusion.fusions.isoforms.bed,expected/test-transcriptome-seg1-badannot.isoforms.bed,expected/test-transcriptome-seg1-badannot-multends.isoforms.bed,input/test-transcriptome-seg1-badannot-multends-chromshifted.isoforms.bed
	$(combine_diff)
	$(call cmp_expect_named,$@.combined.isoforms.fa,test-combine.combined.isoforms.fa)
	$(call cmp_expect_named,$@.combined.isoforms.gtf,test-combine.combined.isoforms.gtf)

# the same eight transcriptomes as test-combine-files, named by prefix with their
# directories, comma separated and by repeating the option
test-combine-prefixes: mkdirs ${GENOME_FA}
	flair combine --genome ${GENOME_FA} -o $O/$@ \
		--prefixes expected/test-transcriptome,expected/test-transcriptome-mult-ends \
		--prefixes expected/test-transcriptome-mutant-splice,expected/test-transcriptome-readthrough, \
		--prefixes expected/test-fusion.fusions \
		--prefixes expected/test-transcriptome-seg1-badannot,expected/test-transcriptome-seg1-badannot-multends \
		--prefixes input/test-transcriptome-seg1-badannot-multends-chromshifted
	diff $E/test-combine-files.combined.isoforms.bed $O/$@.combined.isoforms.bed
	diff $E/test-combine-files.combined.isoforms.counts.tsv $O/$@.combined.isoforms.counts.tsv
	$(call cmp_expect_named,$@.combined.genes.map.tsv,test-combine-files.combined.genes.map.tsv)
	$(call cmp_expect_named,$@.combined.isoforms.fa,test-combine.combined.isoforms.fa)
	$(call cmp_expect_named,$@.combined.isoforms.gtf,test-combine.combined.isoforms.gtf)
	$(call cmp_expect_named,$@.combined.isoforms.map.tsv,test-combine-files.combined.isoforms.map.tsv)

test-combine-nose: mkdirs ${GENOME_FA}
	flair combine --manifest $(COMBINE_MANIFEST) --genome ${GENOME_FA} -o $O/$@ --remove_single_exon
	$(combine_diff)
	$(call cmp_expect,$@.combined.isoforms.fa)
	$(call cmp_expect,$@.combined.isoforms.gtf)
	$(call cmp_expect,$@.read_usage.tsv)

test-combine-10pct: mkdirs ${GENOME_FA}
	flair combine --manifest $(COMBINE_MANIFEST) --genome ${GENOME_FA} -o $O/$@ --frac_support 0.1
	$(combine_diff)
	$(call cmp_expect,$@.combined.isoforms.fa)
	$(call cmp_expect,$@.combined.isoforms.gtf)

# --min_reads above the reads of the least supported junction chains, which are
# dropped; the diff against test-combine, which runs the default of 3, fails if the
# option stops changing which isoforms are combined
test-combine-minreads: mkdirs ${GENOME_FA}
	flair combine --manifest $(COMBINE_MANIFEST) --genome ${GENOME_FA} -o $O/$@ --min_reads 12
	! diff -q $E/test-combine.combined.isoforms.bed $O/$@.combined.isoforms.bed > /dev/null
	$(combine_diff)
	$(call cmp_expect,$@.read_usage.tsv)

# ends grouped only where they are within one base, with --max_ends above 1 so that
# each group is an isoform of its own: two chains of these samples are then split in
# two, where the default window of 100 gives one isoform each.  A window of 10 gives
# the same isoforms as the default here, so 1 is the value these samples distinguish.
# The diff against test-combine-multends, which runs the same but for the window,
# fails if the option stops changing the grouping
test-combine-endwindow: mkdirs ${GENOME_FA}
	flair combine --manifest $(COMBINE_MANIFEST) --genome ${GENOME_FA} -o $O/$@ --max_ends 10 --end_window 1
	! diff -q $E/test-combine-multends.combined.isoforms.bed $O/$@.combined.isoforms.bed > /dev/null
	$(combine_diff)

test-combine-multends: mkdirs ${GENOME_FA}
	flair combine --manifest $(COMBINE_MANIFEST) --genome ${GENOME_FA} -o $O/$@ --max_ends 10
	$(combine_diff)
	$(call cmp_expect,$@.combined.isoforms.fa)
	$(call cmp_expect,$@.combined.isoforms.gtf)

test-combine-multends-10pct: mkdirs ${GENOME_FA}
	flair combine --manifest $(COMBINE_MANIFEST) --genome ${GENOME_FA} -o $O/$@ --max_ends 10 --frac_support 0.1
	$(combine_diff)
	$(call cmp_expect,$@.combined.isoforms.fa)
	$(call cmp_expect,$@.combined.isoforms.gtf)

# a sample whose isoform of ENST00000348547 was given KRAS: without the annotation,
# an error naming the samples' genes, and with it, the isoform gets its own gene
test-combine-conflict: mkdirs ${GENOME_FA}
	! flair combine --manifest $I/combine.conflict.manifest.txt --genome ${GENOME_FA} -o $O/$@ 2> $O/$@.err
	grep -q 'test-combine-conflict: ENSG00000133703.12; test-transcriptome: ENSG00000125991.19' $O/$@.err

test-combine-conflict-gtf: mkdirs ${GENOME_FA}
	flair combine --manifest $I/combine.conflict.manifest.txt --genome ${GENOME_FA} -f $(BASIC_ANNOTATION) -o $O/$@
	$(combine_diff)
	$(call cmp_expect,$@.combined.aaseq.tsv)
	$(call cmp_expect,$@.combined.isoforms.fa)
	$(call cmp_expect,$@.combined.isoforms.gtf)

# isoforms of alleles, from flair isoalleles: combined into their isoforms,
# without allele information, with a warning.  read_support is per allele,
# frac_support the isoform's, so --frac_support treats an isoform's alleles alike
test-combine-isoalleles: mkdirs ${GENOME_FA}
	flair combine --isoform_beds $I/combine.isoalleles.bed --genome ${GENOME_FA} --frac_support 0.01 -o $O/$@ 2> $O/$@.err
	grep -q 'flair combine drops the allele information' $O/$@.err
	$(combine_diff)
	$(call cmp_expect,$@.combined.isoforms.fa)
	$(call cmp_expect,$@.combined.isoforms.gtf)

# combine's own output names every sample an isoform came from and contains their
# summed reads: combining it again would give each of those samples all the reads
test-combine-combined: mkdirs ${GENOME_FA}
	! flair combine --isoform_beds $E/test-combine.combined.isoforms.bed --genome ${GENOME_FA} -o $O/$@ 2> $O/$@.err
	grep -q 'isoform FLT00000001 names 3 samples' $O/$@.err

###
# FLAIR QUANTIFY
###
quantify-tests: test-quantify test-quantify-normends test-quantify-onethread-keep test-quantify-compress \
	test-quantify-bgzip-genome test-quantify-fusion test-quantify-fusion-3gene test-quantify-help

test-quantify: mkdirs ${TOME_OUT_FAI} ${QUANTIFY_INPUT_BAMS} ${GENOME_FA} ${QUANTIFY_MANIFEST}
	flair quantify --manifest $(QUANTIFY_MANIFEST) --genome ${GENOME_FA} --isoform_bed $(TOME_ISOFORM_BED) --generate_map --read_discards -o $O/$@
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.isoforms.sample_info.tsv)
	$(call cmp_expect,$@.isoforms.cpm.tsv)
	$(call cmp_expect_read_map,$@.isoforms.A1.read.map.tsv)
	$(call cmp_expect_read_map,$@.isoforms.B3.read.map.tsv)
	$(call cmp_expect_read_map,$@.isoforms.A2.read.map.tsv)
	$(call cmp_expect_read_map,$@.isoforms.A3.read.map.tsv)
	$(call cmp_expect_read_map,$@.isoforms.B1.read.map.tsv)
	$(call cmp_expect_read_map,$@.isoforms.B2.read.map.tsv)
	$(call cmp_expect,$@.read_usage.tsv)
	$(call cmp_expect,$@.read_discards.tsv)

test-quantify-normends: mkdirs ${TOME_OUT_FAI} ${QUANTIFY_INPUT_BAMS} ${GENOME_FA} ${QUANTIFY_MANIFEST}
	flair quantify --manifest $(QUANTIFY_MANIFEST) --genome ${GENOME_FA} --isoform_bed $(TOME_ISOFORM_BED) --generate_map -o $O/$@ --normalize_ends
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.isoforms.sample_info.tsv)
	$(call cmp_expect,$@.isoforms.cpm.tsv)
	$(call cmp_expect_read_map,$@.isoforms.A1.read.map.tsv)
	$(call cmp_expect_read_map_named,$@.isoforms.A2.read.map.tsv,test-quantify.isoforms.A2.read.map.tsv)
	$(call cmp_expect_read_map_named,$@.isoforms.A3.read.map.tsv,test-quantify.isoforms.A3.read.map.tsv)
	$(call cmp_expect_read_map_named,$@.isoforms.B1.read.map.tsv,test-quantify.isoforms.B1.read.map.tsv)
	$(call cmp_expect_read_map_named,$@.isoforms.B2.read.map.tsv,test-quantify.isoforms.B2.read.map.tsv)
	$(call cmp_expect_read_map,$@.isoforms.B3.read.map.tsv)

# one thread, without the pool, and the intermediate files kept: the same counts as test-quantify
test-quantify-onethread-keep: mkdirs ${TOME_OUT_FAI} ${QUANTIFY_INPUT_BAMS} ${GENOME_FA} ${QUANTIFY_MANIFEST}
	rm -rf $O/$@.tmp
	flair quantify --manifest $(QUANTIFY_MANIFEST) --genome ${GENOME_FA} --isoform_bed $(TOME_ISOFORM_BED) --generate_map -o $O/$@ \
	   -t 1 --temp_dir $O/$@.tmp --keep_intermediate
	diff $E/test-quantify.isoforms.counts.tsv $O/$@.isoforms.counts.tsv
	diff <(bin/read-map-sort < $E/test-quantify.isoforms.A1.read.map.tsv) <(bin/read-map-sort < $O/$@.isoforms.A1.read.map.tsv)
	# the kept per-region isoform FASTAs together name every isoform of the input BED,
	# where the assertion was that a path matching the glob exists
	diff <(cat $O/$@.tmp/*.intermediate/*/isoforms.fa | sed -n 's/^>//p' | sort) <(cut -f4 $(TOME_ISOFORM_BED) | sort)
	$(call cmp_expect_read_map_named,$@.isoforms.A2.read.map.tsv,test-quantify.isoforms.A2.read.map.tsv)
	$(call cmp_expect_read_map_named,$@.isoforms.A3.read.map.tsv,test-quantify.isoforms.A3.read.map.tsv)
	$(call cmp_expect_read_map_named,$@.isoforms.B1.read.map.tsv,test-quantify.isoforms.B1.read.map.tsv)
	$(call cmp_expect_read_map_named,$@.isoforms.B2.read.map.tsv,test-quantify.isoforms.B2.read.map.tsv)
	$(call cmp_expect_read_map,$@.isoforms.B3.read.map.tsv)
	$(call cmp_expect_named,$@.isoforms.cpm.tsv,test-quantify.isoforms.cpm.tsv)
	$(call cmp_expect_named,$@.isoforms.sample_info.tsv,test-quantify.isoforms.sample_info.tsv)

# combine's isoforms with a two-piece fusion, on opposite strands, with the fusion's simulated reads as a
# sample: the fusion gets flair fusion's counts (test-fusion), and its reads no other isoform's
test-quantify-fusion: mkdirs ${TOME_OUT_FAI} ${QUANTIFY_INPUT_BAMS} ${GENOME_FA} ${FUSION_TEST_BAM} ${QUANTIFY_MANIFEST}
	( cat $(QUANTIFY_MANIFEST) && printf 'fusion\tF\tb0\t%s\n' ${FUSION_TEST_BAM} ) > $O/$@.manifest.tsv
	flair quantify --manifest $O/$@.manifest.tsv --genome ${GENOME_FA} --isoform_bed $E/test-combine-files.combined.isoforms.bed \
	   --generate_map -o $O/$@
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.isoforms.cpm.tsv)
	$(call cmp_expect_read_map,$@.isoforms.fusion.read.map.tsv)
	$(call cmp_expect_read_map,$@.isoforms.A1.read.map.tsv)
	$(call cmp_expect_read_map,$@.isoforms.A2.read.map.tsv)
	$(call cmp_expect_read_map,$@.isoforms.A3.read.map.tsv)
	$(call cmp_expect_read_map,$@.isoforms.B1.read.map.tsv)
	$(call cmp_expect_read_map,$@.isoforms.B2.read.map.tsv)
	$(call cmp_expect_read_map,$@.isoforms.B3.read.map.tsv)
	$(call cmp_expect,$@.isoforms.sample_info.tsv)
	$(call cmp_expect,$@.read_usage.tsv)

# a three-piece fusion: flair fusion's counts (test-fusion-3gene)
test-quantify-fusion-3gene: mkdirs ${GENOME_FA} ${FUSION3_TEST_BAM}
	printf 'sample_id\tcondition\tbatch\tbam\nfusion3\tF\tb0\t%s\n' ${FUSION3_TEST_BAM} > $O/$@.manifest.tsv
	flair quantify --manifest $O/$@.manifest.tsv --genome ${GENOME_FA} --isoform_bed $E/test-fusion-3gene.fusions.isoforms.bed \
	   -o $O/$@
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.isoforms.cpm.tsv)
	$(call cmp_expect,$@.isoforms.sample_info.tsv)

# every text input gzipped: the isoform BED and the manifest
test-quantify-compress: mkdirs ${TOME_OUT_FAI} ${QUANTIFY_INPUT_BAMS} ${GENOME_FA} \
		${TI}/test-transcriptome.isoforms.bed.gz $O/basic.bam_manifest.txt.gz
	flair --compress quantify --manifest $O/basic.bam_manifest.txt.gz --genome ${GENOME_FA} \
	   --isoform_bed ${TI}/test-transcriptome.isoforms.bed.gz --generate_map -o $O/$@
	$(call cmp_expect_gz,$@.isoforms.counts.tsv,test-quantify.isoforms.counts.tsv)
	$(call cmp_expect_gz,$@.isoforms.sample_info.tsv,test-quantify.isoforms.sample_info.tsv)
	$(call cmp_expect_gz,$@.isoforms.cpm.tsv,test-quantify.isoforms.cpm.tsv)
	@# read maps are bgzip, which flair isoalleles reads by offset, holding the same reads
	htsfile $O/$@.isoforms.A1.read.map.tsv.gz | grep BGZF > /dev/null
	diff <(bin/read-map-sort < $E/test-quantify.isoforms.A1.read.map.tsv) <(gunzip -c $O/$@.isoforms.A1.read.map.tsv.gz | bin/read-map-sort)

# the genome bgzipped and indexed, every other input plain
test-quantify-bgzip-genome: mkdirs ${TOME_OUT_FAI} ${QUANTIFY_INPUT_BAMS} ${BGZIP_GENOME_FA} ${QUANTIFY_MANIFEST}
	flair quantify --manifest $(QUANTIFY_MANIFEST) --genome ${BGZIP_GENOME_FA} \
	   --isoform_bed $(TOME_ISOFORM_BED) --generate_map -o $O/$@
	$(call cmp_expect_named,$@.isoforms.counts.tsv,test-quantify.isoforms.counts.tsv)
	$(call cmp_expect_named,$@.isoforms.cpm.tsv,test-quantify.isoforms.cpm.tsv)
	$(call cmp_expect_read_map,$@.isoforms.A1.read.map.tsv)
	$(call cmp_expect_read_map_named,$@.isoforms.A2.read.map.tsv,test-quantify.isoforms.A2.read.map.tsv)
	$(call cmp_expect_read_map_named,$@.isoforms.A3.read.map.tsv,test-quantify.isoforms.A3.read.map.tsv)
	$(call cmp_expect_read_map_named,$@.isoforms.B1.read.map.tsv,test-quantify.isoforms.B1.read.map.tsv)
	$(call cmp_expect_read_map_named,$@.isoforms.B2.read.map.tsv,test-quantify.isoforms.B2.read.map.tsv)
	$(call cmp_expect_read_map,$@.isoforms.B3.read.map.tsv)
	$(call cmp_expect_named,$@.isoforms.sample_info.tsv,test-quantify.isoforms.sample_info.tsv)

test-quantify-help: mkdirs
	flair quantify --help > $O/$@.out
	$(call cmp_expect_help,$@.out)

###
# FLAIR DIFFEXP
###
diffexp-tests: test-diffexp test-diffexp-compress test-diffexp-colorder test-diffexp-spliceevents test-diffexp-names test-diffexp-help \
	test-diffexp-keep-intermediate

# the conditions are named, so which one is the reference does not depend on where
# their columns fall in the counts matrix
test-diffexp : mkdirs
	flair diffexp --counts_matrix $(BASIC_COUNTS_MATRIX) -o $O/$@ --min_expression 1 \
	   --condition_a MCF7 --condition_b A549
	$(call cmp_expect,$@.genes_deseq2_MCF7_v_A549.tsv)
	$(call cmp_expect,$@.isoforms_deseq2_MCF7_v_A549.tsv)
	$(call cmp_expect,$@.isoforms_drimseq_MCF7_v_A549.tsv)
	$(call cmp_expect,$@.isoforms_sig_exp_change_norm_by_gene.tsv)
	$(call cmp_expect,$@.read_usage.tsv)

# same counts, columns interleaved rather than grouped by condition, compared against
# the same expected results.  Taking the conditions from the first and last column
# got this wrong, and with an order like A,B,B,A filtered one condition twice.
test-diffexp-compress: mkdirs ${TI}/basic.counts_matrix.diffexp.tsv.gz
	flair -z diffexp --counts_matrix ${TI}/basic.counts_matrix.diffexp.tsv.gz -o $O/$@ --min_expression 1 \
	   --condition_a MCF7 --condition_b A549
	$(call cmp_expect_gz,$@.genes_deseq2_MCF7_v_A549.tsv,test-diffexp.genes_deseq2_MCF7_v_A549.tsv)
	$(call cmp_expect_gz,$@.isoforms_deseq2_MCF7_v_A549.tsv,test-diffexp.isoforms_deseq2_MCF7_v_A549.tsv)

test-diffexp-colorder : mkdirs test-diffexp
	${PYTHON} bin/tsv-condition-interleave $(BASIC_COUNTS_MATRIX) $O/$@.counts_matrix.tsv
	flair diffexp --counts_matrix $O/$@.counts_matrix.tsv -o $O/$@ --min_expression 1 \
	   --condition_a MCF7 --condition_b A549
	$(call cmp_expect_sort_rounded_as,$@.genes_deseq2_MCF7_v_A549.tsv,test-diffexp.genes_deseq2_MCF7_v_A549.tsv)
	$(call cmp_expect_sort_as,$@.isoforms_deseq2_MCF7_v_A549.tsv,test-diffexp.isoforms_deseq2_MCF7_v_A549.tsv)
	$(call cmp_expect_sort_cols_as,$@.isoforms_drimseq_MCF7_v_A549.tsv,test-diffexp.isoforms_drimseq_MCF7_v_A549.tsv)
	$(call cmp_expect_named,$@.isoforms_sig_exp_change_norm_by_gene.tsv,test-diffexp.isoforms_sig_exp_change_norm_by_gene.tsv)

# the basic counts as a flair spliceevents table, each gene an event, the last isoform of
# a gene of three or more its other row: usage alone is tested, no DESeq2, and other rows
# count toward their event but are not reported.  The other features' DRIMSeq results
# are those of test-diffexp
test-diffexp-spliceevents: mkdirs
	flair diffexp --counts_matrix $I/basic.diffexp.spliceevents.counts.tsv -o $O/$@ --min_expression 1 \
	   --condition_a MCF7 --condition_b A549
	test ! -e $O/$@.genes_deseq2_MCF7_v_A549.tsv
	! grep -q '|other' $O/$@.isoforms_drimseq_MCF7_v_A549.tsv $O/$@.isoforms_sig_exp_change_norm_by_gene.tsv
	$(call cmp_expect,$@.isoforms_drimseq_MCF7_v_A549.tsv)
	$(call cmp_expect,$@.isoforms_sig_exp_change_norm_by_gene.tsv)

# the basic counts with the conditions and samples named as cell lines are, with a
# hyphen.  The recipe writes the sample info beside the matrix as well, since the
# column names no longer carry the condition and the batch
${TI}/hyphen.counts.tsv: $(BASIC_COUNTS_MATRIX)
	@mkdir -p ${TI}
	awk -F'\t' -v OFS='\t' 'NR==1{$$3="MCF-7-r1"; $$4="MCF-7-r2"; $$5="MCF-7-r3"; $$6="A-549-r1"; $$7="A-549-r2"; $$8="A-549-r3"} {print}' $< > $@.$$$$.tmp && mv -f $@.$$$$.tmp $@
	printf 'sample_id\tcondition\tbatch\nMCF-7-r1\tMCF-7\tbatch1\nMCF-7-r2\tMCF-7\tbatch1\nMCF-7-r3\tMCF-7\tbatch1\nA-549-r1\tA-549\tbatch1\nA-549-r2\tA-549\tbatch1\nA-549-r3\tA-549\tbatch1\n' > ${TI}/hyphen.sample_info.tsv

# condition and sample names containing a hyphen, which R's make.names rewrites:
# DESeq2 names its coefficient with it and the DRIMSeq proportion columns must not be
# rewritten with it.  The results are those of test-diffexp, which differs only in the
# names
test-diffexp-names: mkdirs ${TI}/hyphen.counts.tsv
	flair diffexp --counts_matrix ${TI}/hyphen.counts.tsv -o $O/$@ --min_expression 1 \
	   --condition_a MCF-7 --condition_b A-549
	$(call cmp_expect_named,$@.genes_deseq2_MCF-7_v_A-549.tsv,test-diffexp.genes_deseq2_MCF7_v_A549.tsv)
	$(call cmp_expect_named,$@.isoforms_deseq2_MCF-7_v_A-549.tsv,test-diffexp.isoforms_deseq2_MCF7_v_A549.tsv)
	$(call cmp_expect_named,$@.isoforms_sig_exp_change_norm_by_gene.tsv,test-diffexp.isoforms_sig_exp_change_norm_by_gene.tsv)
	head -1 $O/$@.isoforms_drimseq_MCF-7_v_A-549.tsv | grep 'MCF-7-r1	MCF-7-r2	MCF-7-r3	A-549-r1	A-549-r2	A-549-r3' > /dev/null
	diff <(sed 1d $E/test-diffexp.isoforms_drimseq_MCF7_v_A549.tsv) <(sed 1d $O/$@.isoforms_drimseq_MCF-7_v_A-549.tsv)

# --temp_dir and --keep_intermediate: the counts R is given and the results it wrote
# are kept in the named directory, and what is reported is what test-diffexp reports
test-diffexp-keep-intermediate: mkdirs
	rm -rf $O/$@.tmp
	mkdir -p $O/$@.tmp
	flair diffexp --counts_matrix $(BASIC_COUNTS_MATRIX) -o $O/$@ --min_expression 1 \
	   --condition_a MCF7 --condition_b A549 --temp_dir $O/$@.tmp --keep_intermediate
	test -f $O/$@.tmp/*.intermediate/formula_matrix.tsv
	test -f $O/$@.tmp/*.intermediate/filtered_gene_counts_ds2.tsv
	test -f $O/$@.tmp/*.intermediate/genes_deseq2_MCF7_v_A549_results.tsv
	$(call cmp_expect_named,$@.genes_deseq2_MCF7_v_A549.tsv,test-diffexp.genes_deseq2_MCF7_v_A549.tsv)
	$(call cmp_expect_named,$@.isoforms_deseq2_MCF7_v_A549.tsv,test-diffexp.isoforms_deseq2_MCF7_v_A549.tsv)
	$(call cmp_expect_named,$@.isoforms_drimseq_MCF7_v_A549.tsv,test-diffexp.isoforms_drimseq_MCF7_v_A549.tsv)
	$(call cmp_expect_named,$@.isoforms_sig_exp_change_norm_by_gene.tsv,test-diffexp.isoforms_sig_exp_change_norm_by_gene.tsv)
	$(call cmp_expect_named,$@.read_usage.tsv,test-diffexp.read_usage.tsv)

test-diffexp-help: mkdirs
	flair diffexp --help > $O/$@.out
	$(call cmp_expect_help,$@.out)

###
# FLAIR DIFFSPLICE
###
diffsplice-tests: test-diffsplice test-diffsplice-cond test-diffsplice-strands test-diffsplice-help test-diffsplice-compress \
	test-diffsplice-keep-intermediate test-diffsplice-filters \
	test-diffsplice-min-samps-gene-expr test-diffsplice-min-gene-expr \
	test-diffsplice-min-feature-expr test-diffsplice-min-samps-feature-expr \
	test-diffsplice-batch

##
# the four dmFilter options and --batch, over the synthetic genes of
# DIFFSPLICE_FILTERS_MATRIX.  What a filter changes is which events DRIMSeq tests,
# and no final table reports that: a final table holds the events under the
# significance cut alone.  So each run keeps its intermediates and the events are
# read from the results R wrote, which has a row per feature of every tested event.
##
define diffsplice_filters_run
	rm -rf $O/$(1).tmp
	mkdir -p $O/$(1).tmp
	flair diffsplice --isoform_bed ${DIFFSPLICE_FILTERS_BED} --counts_matrix ${DIFFSPLICE_FILTERS_MATRIX} \
	   --test --temp_dir $O/$(1).tmp --keep_intermediate $(2) -o $O/$(1)
endef

define diffsplice_tested_events
	for type in alt3 alt5 es ir ; do \
	    awk -v type=$$type -F'\t' 'NR > 1 {print type "\t" $$2}' \
	       $O/$(1).tmp/*.intermediate/$${type}_A_v_B_drimseq_results.tsv ; \
	done | sort -u > $O/$(1).tested_events.tsv
endef

# the events the default thresholds test: the strong and batch genes of each event
# type, and the two whose counts are above the default filters
test-diffsplice-filters: mkdirs ${DIFFSPLICE_FILTERS_BED} ${DIFFSPLICE_FILTERS_MATRIX}
	$(call diffsplice_filters_run,$@,)
	$(call diffsplice_tested_events,$@)
	$(call cmp_expect,$@.tested_events.tsv)

# --min_samps_gene_expr 4: the sparse_gene genes, which have counts in four samples
# of eight, are tested where the default 6 leaves them out
test-diffsplice-min-samps-gene-expr: mkdirs ${DIFFSPLICE_FILTERS_BED} ${DIFFSPLICE_FILTERS_MATRIX}
	$(call diffsplice_filters_run,$@,--min_samps_gene_expr 4)
	$(call diffsplice_tested_events,$@)
	! diff -q $E/test-diffsplice-filters.tested_events.tsv $O/$@.tested_events.tsv > /dev/null
	$(call cmp_expect,$@.tested_events.tsv)

# --min_gene_expr 8: the low_gene genes, twelve reads an event, are tested where the
# default 15 leaves them out
test-diffsplice-min-gene-expr: mkdirs ${DIFFSPLICE_FILTERS_BED} ${DIFFSPLICE_FILTERS_MATRIX}
	$(call diffsplice_filters_run,$@,--min_gene_expr 8)
	$(call diffsplice_tested_events,$@)
	! diff -q $E/test-diffsplice-filters.tested_events.tsv $O/$@.tested_events.tsv > /dev/null
	$(call cmp_expect,$@.tested_events.tsv)

# --min_feature_expr 6: the low_feature genes, whose exclusion has four reads, are
# left out where the default 5 tests them
test-diffsplice-min-feature-expr: mkdirs ${DIFFSPLICE_FILTERS_BED} ${DIFFSPLICE_FILTERS_MATRIX}
	$(call diffsplice_filters_run,$@,--min_feature_expr 6)
	$(call diffsplice_tested_events,$@)
	! diff -q $E/test-diffsplice-filters.tested_events.tsv $O/$@.tested_events.tsv > /dev/null
	$(call cmp_expect,$@.tested_events.tsv)

# --min_samps_feature_expr 5: the few_feature_samples genes, whose exclusion is
# expressed in four samples, are left out where the default 3 tests them
test-diffsplice-min-samps-feature-expr: mkdirs ${DIFFSPLICE_FILTERS_BED} ${DIFFSPLICE_FILTERS_MATRIX}
	$(call diffsplice_filters_run,$@,--min_samps_feature_expr 5)
	$(call diffsplice_tested_events,$@)
	! diff -q $E/test-diffsplice-filters.tested_events.tsv $O/$@.tested_events.tsv > /dev/null
	$(call cmp_expect,$@.tested_events.tsv)

# --batch: the batch term changes no event's place in the filter, so the same events
# are tested, and every p-value DRIMSeq reports differs from the run without it
test-diffsplice-batch: mkdirs ${DIFFSPLICE_FILTERS_BED} ${DIFFSPLICE_FILTERS_MATRIX}
	$(call diffsplice_filters_run,$@,--batch)
	$(call diffsplice_tested_events,$@)
	$(call cmp_expect_named,$@.tested_events.tsv,test-diffsplice-filters.tested_events.tsv)
	$(call diffsplice_filters_run,$@-nobatch,)
	! diff -q $O/$@.tmp/*.intermediate/es_A_v_B_drimseq_results.tsv \
	   $O/$@-nobatch.tmp/*.intermediate/es_A_v_B_drimseq_results.tsv > /dev/null

test-diffsplice: mkdirs
	flair diffsplice --isoform_bed $(BASIC_DIFFSPLICE_BED) --counts_matrix $(BASIC_DIFFSPLICE_MATRIX) --test -o $O/$@
	$(call cmp_expect,$@.alt3.events.quant.tsv)
	$(call cmp_expect,$@.alt5.events.quant.tsv)
	$(call cmp_expect,$@.es.events.quant.tsv)
	$(call cmp_expect,$@.ir.events.quant.tsv)
	$(call cmp_expect,$@.drimseq_alt3_A_v_B.tsv)
	$(call cmp_expect,$@.drimseq_alt5_A_v_B.tsv)
	$(call cmp_expect,$@.drimseq_es_A_v_B.tsv)
	$(call cmp_expect,$@.drimseq_ir_A_v_B.tsv)
	$(call cmp_expect,$@.read_usage.tsv)

# --temp_dir and --keep_intermediate: the events R is given, the sample formula and
# the raw DRIMSeq results are kept in the named directory, and what is reported is
# what test-diffsplice reports
test-diffsplice-keep-intermediate: mkdirs
	rm -rf $O/$@.tmp
	mkdir -p $O/$@.tmp
	flair diffsplice --isoform_bed $(BASIC_DIFFSPLICE_BED) --counts_matrix $(BASIC_DIFFSPLICE_MATRIX) --test -o $O/$@ \
	   --temp_dir $O/$@.tmp --keep_intermediate
	test -f $O/$@.tmp/*.intermediate/formula_matrix.tsv
	test -f $O/$@.tmp/*.intermediate/es.events.tsv
	test -f $O/$@.tmp/*.intermediate/alt3_A_v_B_drimseq_results.tsv
	$(call cmp_expect_named,$@.alt3.events.quant.tsv,test-diffsplice.alt3.events.quant.tsv)
	$(call cmp_expect_named,$@.es.events.quant.tsv,test-diffsplice.es.events.quant.tsv)
	$(call cmp_expect_named,$@.drimseq_alt3_A_v_B.tsv,test-diffsplice.drimseq_alt3_A_v_B.tsv)
	$(call cmp_expect_named,$@.drimseq_es_A_v_B.tsv,test-diffsplice.drimseq_es_A_v_B.tsv)
	$(call cmp_expect_named,$@.read_usage.tsv,test-diffsplice.read_usage.tsv)

test-diffsplice-compress: mkdirs ${TI}/basic.isoforms.diffsplice.bed.gz ${TI}/basic.counts_matrix.diffsplice.tsv.gz
	flair -z diffsplice --isoform_bed ${TI}/basic.isoforms.diffsplice.bed.gz \
	   --counts_matrix ${TI}/basic.counts_matrix.diffsplice.tsv.gz --test -o $O/$@
	$(call cmp_expect_gz,$@.alt3.events.quant.tsv,test-diffsplice.alt3.events.quant.tsv)
	$(call cmp_expect_gz,$@.es.events.quant.tsv,test-diffsplice.es.events.quant.tsv)
	$(call cmp_expect_gz,$@.drimseq_es_A_v_B.tsv,test-diffsplice.drimseq_es_A_v_B.tsv)
	$(call cmp_expect_gz,$@.drimseq_ir_A_v_B.tsv,test-diffsplice.drimseq_ir_A_v_B.tsv)

# naming the two conditions gives what taking them in sorted order gives.  The
# comparisons used to name test-diffsplice on both sides, so they re-checked that
# test's output and never looked at this one's
test-diffsplice-cond: mkdirs test-diffsplice
	flair diffsplice --isoform_bed $(BASIC_DIFFSPLICE_BED) --counts_matrix $(BASIC_DIFFSPLICE_MATRIX) --test -o $O/$@ --condition_a A --condition_b B
	$(call cmp_expect_sort_as,$@.alt3.events.quant.tsv,test-diffsplice.alt3.events.quant.tsv)
	$(call cmp_expect_sort_as,$@.alt5.events.quant.tsv,test-diffsplice.alt5.events.quant.tsv)
	$(call cmp_expect_sort_as,$@.es.events.quant.tsv,test-diffsplice.es.events.quant.tsv)
	$(call cmp_expect_sort_as,$@.ir.events.quant.tsv,test-diffsplice.ir.events.quant.tsv)
	$(call cmp_expect_sort_as,$@.drimseq_alt3_A_v_B.tsv,test-diffsplice.drimseq_alt3_A_v_B.tsv)
	$(call cmp_expect_sort_as,$@.drimseq_es_A_v_B.tsv,test-diffsplice.drimseq_es_A_v_B.tsv)

##
# events at the same coordinates on both strands.  The strand is part of the event
# id; without it the two strands produced one feature_id twice and DRIMSeq refused
# the file.  No --test, so this runs without DRIMSeq installed
##
test-diffsplice-strands: mkdirs
	flair diffsplice --isoform_bed $(STRANDS_DIFFSPLICE_BED) --counts_matrix $(STRANDS_DIFFSPLICE_MATRIX) -o $O/$@
	$(call cmp_expect,$@.alt3.events.quant.tsv)
	$(call cmp_expect,$@.alt5.events.quant.tsv)
	$(call cmp_expect,$@.es.events.quant.tsv)
	$(call cmp_expect,$@.ir.events.quant.tsv)

test-diffsplice-help: mkdirs
	flair diffsplice --help > $O/$@.out
	$(call cmp_expect_help,$@.out)


bed-to-gtf-tests: test-bed-to-gtf test-bed-to-gtf-compress test-bed-to-gtf-extracols test-bed-to-gtf-no-genes \
	test-bed-to-gtf-no-cds

# a bed not from flair, of names transcript_gene, which are not split: each name is
# its gene id too.  Its thick range covers each transcript, which is a coding region
# over every exon; a bed from a FLAIR before 3.1, which wrote that for a transcript
# with no coding region, is converted with --no_cds
test-bed-to-gtf : mkdirs
	bed_to_gtf --force $(COLLAPSE_ANNOT_ISOFORMS_BED) > $O/$@.gtf
	$(call cmp_expect,$@.gtf)

test-bed-to-gtf-compress : mkdirs ${TI}/test-collapse-annot.isoforms.bed.gz
	bed_to_gtf --force ${TI}/test-collapse-annot.isoforms.bed.gz > $O/$@.gtf
	$(call cmp_expect_named,$@.gtf,test-bed-to-gtf.gtf)

# the same BED converted with --no_cds, as a bed from a FLAIR before 3.1 is: its
# thick range covers every exon, so without the option each transcript is given a
# coding region over all of them, the 88 CDS features and 9 start codons that this
# run leaves out
test-bed-to-gtf-no-cds : mkdirs
	bed_to_gtf --force --no_cds $(COLLAPSE_ANNOT_ISOFORMS_BED) > $O/$@.gtf
	! diff -q $E/test-bed-to-gtf.gtf $O/$@.gtf > /dev/null
	$(call cmp_expect,$@.gtf)

test-bed-to-gtf-extracols : mkdirs
	bed_to_gtf --is_flair_bed $(TOME_ISOFORM_BED) > $O/$@.gtf
	$(call cmp_expect,$@.gtf)

# without --force, a bed not from flair, of no gene ids, is refused
test-bed-to-gtf-no-genes : mkdirs
	! bed_to_gtf $(COLLAPSE_ANNOT_ISOFORMS_BED) > $O/$@.gtf 2> $O/$@.err
	grep -q 'has no gene ids' $O/$@.err


##
# the other installed programs, each run on the test data
##
scripts-tests: test-gtf-to-bed test-mark-intron-retention test-fasta-seq-lengths \
	test-diffsplice-fishers-exact

test-gtf-to-bed: mkdirs
	gtf_to_bed --include_gene $(BASIC_ANNOTATION) $O/$@.bed
	$(call cmp_expect,$@.bed)

# the isoforms of the basic transcriptome, with retained introns marked
test-mark-intron-retention: mkdirs
	mark_intron_retention $(TOME_ISOFORM_BED) $O/$@.marked.bed $O/$@.introns.tsv
	$(call cmp_expect,$@.marked.bed)
	$(call cmp_expect,$@.introns.tsv)

test-fasta-seq-lengths: mkdirs
	fasta_seq_lengths $E/test-transcriptome.isoforms.fa $O/$@.lengths.tsv $O/$@.histogram.tsv
	$(call cmp_expect,$@.lengths.tsv)
	$(call cmp_expect,$@.histogram.tsv)

# two samples of the committed diffsplice counts, so no R is needed
test-diffsplice-fishers-exact: mkdirs
	diffsplice_fishers_exact $E/test-diffsplice.es.events.quant.tsv A1_A_b0 B1_B_b0 $O/$@.tsv
	$(call cmp_expect,$@.tsv)


##
# DIFF ISO USAGE
##
diff-iso-usage-tests: test-diff-iso-usage test-diff-iso-usage-compress test-diff-iso-usage-help

test-diff-iso-usage: mkdirs
	diff_iso_usage $(BASIC_COUNTS_MATRIX) MCF7cdnar1r3_MCF7_batch1 MCF7cdnastrandr3r2_MCF7_batch1 $O/$@.tsv
	$(call cmp_expect,$@.tsv)

test-diff-iso-usage-compress: mkdirs ${TI}/basic.counts_matrix.diffexp.tsv.gz
	diff_iso_usage ${TI}/basic.counts_matrix.diffexp.tsv.gz MCF7cdnar1r3_MCF7_batch1 MCF7cdnastrandr3r2_MCF7_batch1 $O/$@.tsv
	$(call cmp_expect_named,$@.tsv,test-diff-iso-usage.tsv)

test-diff-iso-usage-help: mkdirs
	diff_iso_usage --help > $O/$@.out
	$(call cmp_expect_help,$@.out)

# ##
# # plot isoform usage
# ##
PLOT_USAGE_PALETTE = $I/plot_usage.palette.txt

plot-usage-tests: test-plot-usage test-plot-usage-compress test-plot-usage-palette \
	test-plot-usage-help

test-plot-usage: mkdirs
	plot_isoform_usage $(TOME_ISOFORM_BED) $E/test-quantify.isoforms.counts.tsv FLG00000002 --min_reads 1 -o $O/$@
	file $O/test-plot-usage_FLG00000002_usage.pdf | grep 'PDF document' >/dev/null
	file $O/test-plot-usage_FLG00000002_isoforms.pdf | grep 'PDF document' >/dev/null

test-plot-usage-compress: mkdirs ${TI}/test-transcriptome.isoforms.bed.gz ${TI}/test-quantify.isoforms.counts.tsv.gz
	plot_isoform_usage ${TI}/test-transcriptome.isoforms.bed.gz ${TI}/test-quantify.isoforms.counts.tsv.gz \
	   FLG00000002 --min_reads 1 -o $O/$@
	file $O/$@_FLG00000002_usage.pdf | grep 'PDF document' >/dev/null
	file $O/$@_FLG00000002_isoforms.pdf | grep 'PDF document' >/dev/null

# --palette: six colors read from a file, which the plot is then drawn with.
# bin/pdf-fill-colors reads the fill colors back out of the PDF, where matplotlib
# leaves them in a compressed stream.  The same run without the option draws the
# built-in colors, so the two color lists must differ.
test-plot-usage-palette: mkdirs bin/pdf-fill-colors ${PLOT_USAGE_PALETTE}
	plot_isoform_usage $(TOME_ISOFORM_BED) $E/test-quantify.isoforms.counts.tsv FLG00000002 --min_reads 1 \
	   --palette ${PLOT_USAGE_PALETTE} -o $O/$@
	plot_isoform_usage $(TOME_ISOFORM_BED) $E/test-quantify.isoforms.counts.tsv FLG00000002 --min_reads 1 \
	   -o $O/$@-default
	bin/pdf-fill-colors $O/$@_FLG00000002_usage.pdf > $O/$@.usage_colors.txt
	bin/pdf-fill-colors $O/$@_FLG00000002_isoforms.pdf > $O/$@.isoform_colors.txt
	bin/pdf-fill-colors $O/$@-default_FLG00000002_usage.pdf > $O/$@-default.usage_colors.txt
	! diff -q $O/$@-default.usage_colors.txt $O/$@.usage_colors.txt > /dev/null
	$(call cmp_expect,$@.usage_colors.txt)
	$(call cmp_expect,$@.isoform_colors.txt)

test-plot-usage-help: mkdirs
	plot_isoform_usage --help > $O/$@.out
	$(call cmp_expect_help,$@.out)

###
# flair transcriptome
###

transcriptome-tests: test-transcriptome test-transcriptome-directrna test-transcriptome-region test-transcriptome-readthrough-region test-transcriptome-lowannot test-transcriptome-noannot test-transcriptome-noannot-trust-junctions test-transcriptome-normends test-transcriptome-comprehensive test-transcriptome-comprehensive-basic test-transcriptome-ginormous-basic test-transcriptome-comprehensive-subsets \
                    test-transcriptome-seg1 test-transcriptome-mutant-splice test-transcriptome-readthrough test-transcriptome-readthrough-gene test-transcriptome-nosubset test-transcriptome-filter-1.2X test-transcriptome-nopolya test-transcriptome-nopolya-stranded test-transcriptome-nopolya-annot-se test-transcriptome-read-discards test-transcriptome-semicanonical test-transcriptome-intprimed-removed test-transcriptome-keep-intprimed test-transcriptome-keep-intprimed-unstranded test-transcriptome-polyt test-transcriptome-shared-junc test-transcriptome-no-firstpass test-transcriptome-onechrom test-transcriptome-mult-ends \
					test-transcriptome-seg1-badannot test-transcriptome-seg1-badannot-multends test-transcriptome-help \
					test-transcriptome-keep-intermediate-no-temp-dir test-transcriptome-trust-ends-removed \
					test-transcriptome-no-stringent-removed test-transcriptome-no-check-splice-removed \
					test-transcriptome-frac-support-0 test-transcriptome-frac-support-0-basic test-transcriptome-compress \
					test-transcriptome-fusionreads test-transcriptome-keep-supplementary

update-transcriptome-tests:
	$(call update_expected,test-transcriptome)


test-transcriptome: mkdirs ${BASIC_ALIGN_BAM}
	rm -rf $O/$@.tmp
	flair transcriptome -b ${BASIC_ALIGN_BAM} -g ${GENOME_FA} --junction_star ${BASIC_SHORTREAD_JUNCTIONS} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name $@ --keep_intermediate --temp_dir $O/$@.tmp --generate_map --read_discards
	$(diff_bed_gtf)
	$(call cmp_expect,$@.isoforms.fa)
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.aaseq.tsv)
	$(call cmp_expect,$@.isoforms.read.map.tsv)
	$(call cmp_expect,$@.regions.bed)
	$(call cmp_expect,$@.firstpass.bed)
	$(call cmp_expect,$@.firstpass.reallyunfiltered.bed)
	$(call cmp_expect,$@.firstpass.unfiltered.bed)
	$(call cmp_expect,$@.read_usage.tsv)
	$(call cmp_expect,$@.read_discards.tsv)

# --directRNA: trusts read strand and does not tolerate large indels in terminal exons
test-transcriptome-directrna: mkdirs ${BASIC_ALIGN_BAM}
	flair transcriptome -b ${BASIC_ALIGN_BAM} -g ${GENOME_FA} --junction_star ${BASIC_SHORTREAD_JUNCTIONS} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name $@ --directRNA
	$(diff_bed_gtf)
	$(call cmp_expect_named,$@.aaseq.tsv,test-transcriptome.aaseq.tsv)
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect_named,$@.isoforms.fa,test-transcriptome.isoforms.fa)
	$(call cmp_expect_named,$@.regions.bed,test-transcriptome.regions.bed)

# --normalize_ends: spliced isoforms report the ends shared by the isoforms of
# their gene with similar terminal splice sites, rather than their reads' ends
test-transcriptome-normends: mkdirs ${BASIC_ALIGN_BAM}
	flair transcriptome -b ${BASIC_ALIGN_BAM} -g ${GENOME_FA} --junction_star ${BASIC_SHORTREAD_JUNCTIONS} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name $@ --generate_map --normalize_ends
	$(diff_bed_gtf)
	$(call cmp_expect,$@.isoforms.read.map.tsv)
	$(call cmp_expect_named,$@.aaseq.tsv,test-transcriptome.aaseq.tsv)
	$(call cmp_expect_named,$@.isoforms.counts.tsv,test-transcriptome.isoforms.counts.tsv)
	$(call cmp_expect,$@.isoforms.fa)
	$(call cmp_expect_named,$@.regions.bed,test-transcriptome.regions.bed)

# test of --filter comprehensive, which keeps the subset isoforms that the
# default nosubset filter drops from test-transcriptome-mutant-splice
test-transcriptome-comprehensive: mkdirs ${KRAS_MUT_SPLICE_BAM}
	flair transcriptome -b ${KRAS_MUT_SPLICE_BAM} -g ${GENOME_FA} \
	   --junction_bed=${KRAS_MUT_SPLICE_SJ_BED} \
	   -t 4 -f ${BASIC_ANNOTATION} -o $O/$@ --sample_name $@ --sjc_support 2 --filter comprehensive
	$(diff_bed_gtf)
	$(call cmp_expect,$@.aaseq.tsv)
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.isoforms.fa)
	$(call cmp_expect,$@.regions.bed)

# --filter comprehensive on the basic data, which has single-exon isoforms
# contained in spliced exons
##
# comprehensive against ginormous: the two differ only on single-exon isoforms, which
# ginormous keeps all of and comprehensive compares against each other and against the
# 3' fragments of the spliced isoforms.  --single_exon_support 2 is what reaches the
# difference: the basic reads give two single-exon isoforms that ginormous keeps and
# comprehensive drops, 9 isoforms against 7.  This target's own 7 are still those of
# test-transcriptome, as nosubset and comprehensive agree on single-exon isoforms
# here; the pair is what fails if a build treats comprehensive as ginormous, and
# test-transcriptome-comprehensive-subsets is what separates it from nosubset.  Before
# --single_exon_support the target differed from test-transcriptome only in the fourth
# decimal of frac_support, and the seg1 reads give the same four isoforms either way,
# which is why the seg1 comprehensive target is gone as a duplicate of its ginormous
# one.
##
test-transcriptome-comprehensive-basic: mkdirs ${BASIC_ALIGN_BAM}
	flair transcriptome -b ${BASIC_ALIGN_BAM} -g ${GENOME_FA} --junction_star ${BASIC_SHORTREAD_JUNCTIONS} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name $@ --stranded --single_exon_support 2 --filter comprehensive
	$(diff_bed_gtf)
	$(call cmp_expect,$@.isoforms.counts.tsv)

test-transcriptome-ginormous-basic: mkdirs ${BASIC_ALIGN_BAM}
	flair transcriptome -b ${BASIC_ALIGN_BAM} -g ${GENOME_FA} --junction_star ${BASIC_SHORTREAD_JUNCTIONS} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name $@ --stranded --single_exon_support 2 --filter ginormous
	$(diff_bed_gtf)
	$(call cmp_expect,$@.isoforms.counts.tsv)

##
# comprehensive against nosubset, which differ on spliced subset isoforms: the same
# run as test-transcriptome-nosubset, whose 2 isoforms become 16.  --filter 1.2X on
# the same data keeps 5, so the three values are compared on one dataset.
##
test-transcriptome-comprehensive-subsets: mkdirs ${DDX5_BYSUPPORT_BAM}
	flair transcriptome -b ${DDX5_BYSUPPORT_BAM} -g ${GENOME_FA} -f ${DDX5_READTHROUGH_ANNOT} -o $O/$@ --sample_name $@ --junction_bed=${DDX5_READTHROUGH_SJ} --sjc_support 2 \
	   --filter comprehensive
	$(diff_bed_gtf)
	$(call cmp_expect,$@.isoforms.counts.tsv)

test-transcriptome-mult-ends: mkdirs ${BASIC_ALIGN_BAM}
	rm -rf $O/$@.tmp
	flair transcriptome  -b ${BASIC_ALIGN_BAM} -g ${GENOME_FA} --junction_star ${BASIC_SHORTREAD_JUNCTIONS} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name $@ --max_ends 5 --keep_intermediate --temp_dir $O/$@.tmp
	$(diff_bed_gtf)
	$(call cmp_expect_named,$@.aaseq.tsv,test-transcriptome.aaseq.tsv)
	$(call cmp_expect_named,$@.firstpass.bed,test-transcriptome.firstpass.bed)
	$(call cmp_expect_named,$@.firstpass.reallyunfiltered.bed,test-transcriptome.firstpass.reallyunfiltered.bed)
	$(call cmp_expect_named,$@.firstpass.unfiltered.bed,test-transcriptome.firstpass.unfiltered.bed)
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.isoforms.fa)
	$(call cmp_expect_named,$@.regions.bed,test-transcriptome.regions.bed)

# --region_bed builds transcripts in one region, grown to the partition holding every
# read and annotation that reaches it, so they are the whole-genome run's transcripts
# for that gene; the sample name is that run's, as the output is compared to its
# expected files, and the second region of the BED has no reads, which is a warning.
# --region repeats the first region of the BED, in one-based coordinates, so the
# regions of the two options merge back to the regions of the BED
test-transcriptome-region: mkdirs ${BASIC_ALIGN_BAM}
	flair transcriptome -b ${BASIC_ALIGN_BAM} -g ${GENOME_FA} --junction_star ${BASIC_SHORTREAD_JUNCTIONS} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name test-transcriptome --region_bed $I/transcriptome.region.bed --region=chr12:25205001-25210000 2> $O/$@.err
	cat $O/$@.err
	# the second region of the BED has no reads, which the comment above says is a
	# warning; nothing looked at it, so it could be dropped silently
	grep -F 'WARNING: no input items in region chr12:60000000-60010000' $O/$@.err > /dev/null
	diff <(awk '$$1 == "chr12"' $E/test-transcriptome.isoforms.bed) $O/$@.isoforms.bed
	diff <(awk '$$1 == "chr12"' $E/test-transcriptome.isoforms.gtf) $O/$@.isoforms.gtf
	$(call cmp_expect,$@.regions.bed)
	$(call cmp_expect,$@.aaseq.tsv)
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.isoforms.fa)

# a 1kb region inside DDX5 is expanded over the readthrough reads into POLG2, the gene
# next to it, so the region reproduces a whole-genome run, POLG2's transcripts included
test-transcriptome-readthrough-region: mkdirs ${DDX5_READTHROUGH_BAM}
	flair transcriptome -b ${DDX5_READTHROUGH_BAM} -g ${GENOME_FA} -f ${DDX5_READTHROUGH_ANNOT} -o $O/$@ --sample_name test-transcriptome-readthrough --junction_bed=${DDX5_READTHROUGH_SJ} --sjc_support 2 --region chr17:64500001-64501000
	diff $E/test-transcriptome-readthrough.isoforms.bed $O/$@.isoforms.bed
	diff $E/test-transcriptome-readthrough.isoforms.gtf $O/$@.isoforms.gtf
	$(call cmp_expect,$@.regions.bed)
	$(call cmp_expect_named,$@.aaseq.tsv,test-transcriptome-readthrough.aaseq.tsv)
	$(call cmp_expect_named,$@.isoforms.counts.tsv,test-transcriptome-readthrough.isoforms.counts.tsv)
	$(call cmp_expect_named,$@.isoforms.fa,test-transcriptome-readthrough.isoforms.fa)

test-transcriptome-lowannot: mkdirs ${BASIC_ALIGN_BAM}
	intron-prospector --genome-fasta=${GENOME_FA} --intron-bed6=$O/$@.ip_junctions.bed -C 0.0 ${BASIC_ALIGN_BAM}
	flair transcriptome  -b ${BASIC_ALIGN_BAM} -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) --junction_bed $O/$@.ip_junctions.bed --junction_support 2 -o $O/$@ --sample_name $@ --no_align_to_annot --sjc_support 3
	$(diff_bed_gtf)
	$(call cmp_expect_named,$@.aaseq.tsv,test-transcriptome.aaseq.tsv)
	$(call cmp_expect_named,$@.isoforms.counts.tsv,test-transcriptome.isoforms.counts.tsv)
	$(call cmp_expect_named,$@.isoforms.fa,test-transcriptome.isoforms.fa)
	$(call cmp_expect_named,$@.regions.bed,test-transcriptome.regions.bed)

test-transcriptome-noannot: mkdirs ${BASIC_ALIGN_BAM}
	intron-prospector --genome-fasta=${GENOME_FA} --intron-bed6=$O/$@.ip_junctions.bed -C 0.0 ${BASIC_ALIGN_BAM}
	flair transcriptome  -b ${BASIC_ALIGN_BAM} -g ${GENOME_FA} -t 4 -o $O/$@ --sample_name $@ --junction_bed $O/$@.ip_junctions.bed --junction_support 2 --sjc_support 3
	$(diff_bed_gtf)
	$(call cmp_expect,$@.aaseq.tsv)
	$(call cmp_expect_named,$@.isoforms.counts.tsv,test-transcriptome.isoforms.counts.tsv)
	$(call cmp_expect_named,$@.isoforms.fa,test-transcriptome.isoforms.fa)
	$(call cmp_expect,$@.regions.bed)

# no annotation, so junction strands come only from intron-prospector; --trust_junctions
# takes every junction's strand as given, without checking for a GT-AG motif
##
# --trust_junctions, on the basic reads with five added over the GC-AG intron
# chr12:25205332-25209332 (${SEMICANON_READS_FA}).  intron-prospector calls that
# intron from them and names it GC/AG; it is semi-canonical, so without
# --trust_junctions the reads are dropped as weakly stranded and with it their
# isoform is kept on the + strand, which is the one isoform by which the two targets
# differ.  On ${BASIC_ALIGN_BAM}, every junction of which is GT-AG, no read was
# stranded this way and the option changed nothing.
##
##
# --keep_supplementary, over the three gene fusion reads, the only alignments of this
# data that one read has more than one of.  The isoforms are the same either way,
# which the second target checks against the first's expected files; what the option
# changes is the accounting, and read_usage.tsv is where that shows.  Without it the
# supplementary alignments are dropped at intake; with it every stage after intake
# counts alignments where it counted reads.  Both runs take the same --sample_name,
# so the counts column is named the same in each.
##
test-transcriptome-fusionreads: mkdirs ${FUSION3_TEST_BAM}
	flair transcriptome -b ${FUSION3_TEST_BAM} -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name fusionreads
	$(diff_bed_gtf)
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.read_usage.tsv)

test-transcriptome-keep-supplementary: mkdirs ${FUSION3_TEST_BAM}
	flair transcriptome -b ${FUSION3_TEST_BAM} -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name fusionreads --keep_supplementary
	! diff -q $E/test-transcriptome-fusionreads.read_usage.tsv $O/$@.read_usage.tsv > /dev/null
	$(call cmp_expect,$@.read_usage.tsv)
	$(call cmp_expect_named,$@.isoforms.bed,test-transcriptome-fusionreads.isoforms.bed)
	$(call cmp_expect_named,$@.isoforms.gtf,test-transcriptome-fusionreads.isoforms.gtf)
	$(call cmp_expect_named,$@.isoforms.counts.tsv,test-transcriptome-fusionreads.isoforms.counts.tsv)

test-transcriptome-semicanonical: mkdirs ${SEMICANON_ALIGN_BAM}
	intron-prospector --genome-fasta=${GENOME_FA} --intron-bed6=$O/$@.ip_junctions.bed -C 0.0 ${SEMICANON_ALIGN_BAM}
	flair transcriptome  -b ${SEMICANON_ALIGN_BAM} -g ${GENOME_FA} -t 4 -o $O/$@ --sample_name $@ --junction_bed $O/$@.ip_junctions.bed --junction_support 2 --sjc_support 3
	$(diff_bed_gtf)
	$(call cmp_expect,$@.isoforms.counts.tsv)

test-transcriptome-noannot-trust-junctions: mkdirs ${SEMICANON_ALIGN_BAM}
	intron-prospector --genome-fasta=${GENOME_FA} --intron-bed6=$O/$@.ip_junctions.bed -C 0.0 ${SEMICANON_ALIGN_BAM}
	flair transcriptome  -b ${SEMICANON_ALIGN_BAM} -g ${GENOME_FA} -t 4 -o $O/$@ --sample_name $@ --junction_bed $O/$@.ip_junctions.bed --junction_support 2 --sjc_support 3 \
	   --trust_junctions
	$(diff_bed_gtf)
	$(call cmp_expect,$@.isoforms.counts.tsv)

test-transcriptome-seg1: mkdirs  ${SEG1_ALIGN_BAM}
	flair transcriptome -b ${SEG1_ALIGN_BAM} -g ${GENOME_FA} -t 4 -f $(SEG1_ANNOTATION) -o $O/$@ --sample_name $@
	$(diff_bed_gtf)
	$(call cmp_expect,$@.aaseq.tsv)
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.isoforms.fa)
	$(call cmp_expect,$@.regions.bed)

test-transcriptome-seg1-badannot: mkdirs  ${SEG1_ALIGN_BAM}
	flair transcriptome -b ${SEG1_ALIGN_BAM} -g ${GENOME_FA} -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name $@
	$(diff_bed_gtf)
	$(call cmp_expect,$@.aaseq.tsv)
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.isoforms.fa)
	$(call cmp_expect,$@.regions.bed)

test-transcriptome-seg1-badannot-multends: mkdirs  ${SEG1_ALIGN_BAM}
	flair transcriptome -b ${SEG1_ALIGN_BAM} -g ${GENOME_FA} -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name $@ --max_ends 4 --single_exon_support 2 --filter ginormous
	$(diff_bed_gtf)
	$(call cmp_expect,$@.aaseq.tsv)
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.isoforms.fa)
	$(call cmp_expect,$@.regions.bed)

# as seg1-badannot-multends, but comprehensive compares the overlapping single-exon
# isoforms by expression instead of keeping them all
# test of an artifical mutated splice site.
test-transcriptome-mutant-splice: mkdirs ${KRAS_MUT_SPLICE_BAM}
	flair transcriptome -b ${KRAS_MUT_SPLICE_BAM} -g ${GENOME_FA} \
	   --junction_bed=${KRAS_MUT_SPLICE_SJ_BED} \
	   -t 4 -f ${BASIC_ANNOTATION} -o $O/$@ --sample_name $@ --sjc_support 2
	$(diff_bed_gtf)
	$(call cmp_expect,$@.aaseq.tsv)
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.isoforms.fa)
	$(call cmp_expect,$@.regions.bed)

#test of an artificial read through transcript
test-transcriptome-readthrough: mkdirs ${DDX5_READTHROUGH_BAM}
	flair transcriptome -b ${DDX5_READTHROUGH_BAM} -g ${GENOME_FA} -f ${DDX5_READTHROUGH_ANNOT} -o $O/$@ --sample_name $@ --junction_bed=${DDX5_READTHROUGH_SJ} --sjc_support 2
	$(diff_bed_gtf)
	$(call cmp_expect,$@.aaseq.tsv)
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.isoforms.fa)
	$(call cmp_expect,$@.regions.bed)


# the readthrough transcript annotated as its own gene: the readthrough isoform
# matches it, instead of being a novel isoform assigned to both DDX5 and POLG2
test-transcriptome-readthrough-gene: mkdirs ${DDX5_READTHROUGH_BAM} ${DDX5_READTHROUGH_GENE_ANNOT}
	flair transcriptome -b ${DDX5_READTHROUGH_BAM} -g ${GENOME_FA} -f ${DDX5_READTHROUGH_GENE_ANNOT} -o $O/$@ --sample_name $@ --junction_bed=${DDX5_READTHROUGH_SJ} --sjc_support 2
	$(diff_bed_gtf)
	$(call cmp_expect,$@.aaseq.tsv)
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.isoforms.fa)
	$(call cmp_expect,$@.regions.bed)

${DDX5_READTHROUGH_GENE_ANNOT}: ${DDX5_READTHROUGH_ANNOT} ${DDX5_READTHROUGH_GENE_GTF}
	@mkdir -p $O
	cat ${DDX5_READTHROUGH_ANNOT} ${DDX5_READTHROUGH_GENE_GTF} > $@.tmp
	mv -f $@.tmp $@

# test of --filter nosubset (the default), which removes all subset isoforms, on
# reads chosen so subset isoforms have more reads than their supersets.  nosubset is
# the documented default, so this target runs the default configuration under its own
# name: it is the control for test-transcriptome-filter-1.2X below, which keeps 5
# isoforms of these reads where this keeps 2.  A build that ignored --filter would
# pass here and fail there.
test-transcriptome-nosubset: mkdirs ${DDX5_BYSUPPORT_BAM}
	flair transcriptome -b ${DDX5_BYSUPPORT_BAM} -g ${GENOME_FA} -f ${DDX5_READTHROUGH_ANNOT} -o $O/$@ --sample_name $@ --junction_bed=${DDX5_READTHROUGH_SJ} --sjc_support 2 \
	   --filter nosubset
	$(diff_bed_gtf)
	$(call cmp_expect,$@.aaseq.tsv)
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.isoforms.fa)
	$(call cmp_expect,$@.regions.bed)

# test of --filter 1.2X on the same reads, which keeps a subset isoform with more
# than 1.2x the reads of the isoforms it is a subset of
test-transcriptome-filter-1.2X: mkdirs ${DDX5_BYSUPPORT_BAM}
	flair transcriptome -b ${DDX5_BYSUPPORT_BAM} -g ${GENOME_FA} -f ${DDX5_READTHROUGH_ANNOT} -o $O/$@ --sample_name $@ --junction_bed=${DDX5_READTHROUGH_SJ} --sjc_support 2 \
	   --filter 1.2X
	$(diff_bed_gtf)
	$(call cmp_expect,$@.aaseq.tsv)
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.isoforms.fa)
	$(call cmp_expect,$@.regions.bed)

${DDX5_BYSUPPORT_BAM}: ${DDX5_READTHROUGH_BAM} ${DDX5_BYSUPPORT_DROP_READS}
	samtools view -h ${DDX5_READTHROUGH_BAM} | grep -v -F -w -f ${DDX5_BYSUPPORT_DROP_READS} | samtools view -b -o $@.tmp.bam -
	mv -f $@.tmp.bam $@
	samtools index $@

# basic reads with poly(A) trimmed, keeping single-exon isoforms.  Without poly(A),
${BASIC_SE_ANNOTATION}: ${BASIC_ANNOTATION} ${BASIC_SE_GENE_GTF}
	@mkdir -p $O
	cat ${BASIC_ANNOTATION} ${BASIC_SE_GENE_GTF} > $@.$$(hostname).$$$$.tmp && mv -f $@.$$(hostname).$$$$.tmp $@

# single-exon reads can only be stranded with --stranded, so compare these two
test-transcriptome-nopolya: mkdirs ${NOPOLYA_ALIGN_BAM}
	flair transcriptome -b ${NOPOLYA_ALIGN_BAM} -g ${GENOME_FA} --junction_star ${BASIC_SHORTREAD_JUNCTIONS} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name $@ \
	   --filter ginormous --single_exon_support 2
	$(diff_bed_gtf)
	$(call cmp_expect_named,$@.aaseq.tsv,test-transcriptome.aaseq.tsv)
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.isoforms.fa)
	$(call cmp_expect,$@.regions.bed)

# a single-exon read group whose reads have no poly(A) tail takes the strand of an
# annotated single-exon transcript it overlaps, BrooksLabUCSC/flair#726.  The second
# run, on the annotation without that transcript, drops the group's 23 reads and
# reports two isoforms fewer.
test-transcriptome-nopolya-annot-se: mkdirs ${NOPOLYA_ALIGN_BAM} ${BASIC_SE_ANNOTATION}
	flair transcriptome -b ${NOPOLYA_ALIGN_BAM} -g ${GENOME_FA} --junction_star ${BASIC_SHORTREAD_JUNCTIONS} -t 4 -f ${BASIC_SE_ANNOTATION} -o $O/$@ --sample_name $@ \
	   --filter ginormous --single_exon_support 2
	$(diff_bed_gtf)
	$(call cmp_expect,$@.isoforms.counts.tsv)
	flair transcriptome -b ${NOPOLYA_ALIGN_BAM} -g ${GENOME_FA} --junction_star ${BASIC_SHORTREAD_JUNCTIONS} -t 4 -f ${BASIC_ANNOTATION} -o $O/$@-no-annot-se --sample_name $@ \
	   --filter ginormous --single_exon_support 2
	! diff -q $O/$@-no-annot-se.isoforms.bed $O/$@.isoforms.bed > /dev/null

test-transcriptome-nopolya-stranded: mkdirs ${NOPOLYA_ALIGN_BAM}
	flair transcriptome -b ${NOPOLYA_ALIGN_BAM} -g ${GENOME_FA} --junction_star ${BASIC_SHORTREAD_JUNCTIONS} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name $@ \
	   --filter ginormous --single_exon_support 2 --stranded
	$(diff_bed_gtf)
	$(call cmp_expect_named,$@.aaseq.tsv,test-transcriptome.aaseq.tsv)
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.isoforms.fa)
	$(call cmp_expect,$@.regions.bed)

# poly(T) heads on all reads, no annotation: the single-exon KRAS isoform gets re-assigned to the + strand
# all spliced reads strand as normal due to splice junction strand correction, only single exon reads get re-stranded
test-transcriptome-polyt: mkdirs ${POLYT_ALIGN_BAM}
	intron-prospector --genome-fasta=${GENOME_FA} --intron-bed6=$O/$@.ip_junctions.bed -C 0.0 ${POLYT_ALIGN_BAM}
	flair transcriptome -b ${POLYT_ALIGN_BAM} -g ${GENOME_FA} -t 4 -o $O/$@ --sample_name $@ --junction_bed $O/$@.ip_junctions.bed --junction_support 2 --sjc_support 3 \
	   --filter ginormous --single_exon_support 2
	$(diff_bed_gtf)
	$(call cmp_expect,$@.aaseq.tsv)
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.isoforms.fa)
	$(call cmp_expect,$@.regions.bed)

# novel DDX5 isoforms use the intron shared with the synthetic SHAREDJ1 gene; SHAREDJ1
# has fewer of their junctions, so gene assignment drops it and the results match
# test-transcriptome
# deliberately uses the deprecated --junction_tab, so that the old name stays covered
test-transcriptome-shared-junc: mkdirs ${BASIC_ALIGN_BAM} ${SHARED_JUNC_ANNOTATION}
	flair transcriptome -b ${BASIC_ALIGN_BAM} -g ${GENOME_FA} --junction_tab ${BASIC_SHORTREAD_JUNCTIONS} -t 4 -f ${SHARED_JUNC_ANNOTATION} -o $O/$@ --sample_name $@
	$(diff_bed_gtf)
	$(call cmp_expect_named,$@.aaseq.tsv,test-transcriptome.aaseq.tsv)
	$(call cmp_expect_named,$@.isoforms.counts.tsv,test-transcriptome.isoforms.counts.tsv)
	$(call cmp_expect_named,$@.isoforms.fa,test-transcriptome.isoforms.fa)
	$(call cmp_expect_named,$@.regions.bed,test-transcriptome.regions.bed)

# the chr20 partition has one read, below --sjc_support 2, so it has no firstpass
# isoforms; results should be the chr12 and chr17 isoforms of test-transcriptome
test-transcriptome-no-firstpass: mkdirs ${ONECHR20_ALIGN_BAM}
	flair transcriptome -b ${ONECHR20_ALIGN_BAM} -g ${GENOME_FA} --junction_star ${BASIC_SHORTREAD_JUNCTIONS} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name $@ --generate_map --sjc_support 2
	$(diff_bed_gtf)
	$(call cmp_expect,$@.isoforms.read.map.tsv)
	$(call cmp_expect,$@.aaseq.tsv)
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.isoforms.fa)
	$(call cmp_expect,$@.regions.bed)

# test-transcriptome-noannot with all loci on one chromosome, so KRAS and DDX5 (both
# minus strand) are separate novel genes on the same strand of one partition
test-transcriptome-onechrom: mkdirs ${ONECHROM_ALIGN_BAM}
	intron-prospector --genome-fasta=${ONECHROM_GENOME_FA} --intron-bed6=$O/$@.ip_junctions.bed -C 0.0 ${ONECHROM_ALIGN_BAM}
	flair transcriptome -b ${ONECHROM_ALIGN_BAM} -g ${ONECHROM_GENOME_FA} -t 4 -o $O/$@ --sample_name $@ --junction_bed $O/$@.ip_junctions.bed --junction_support 2 --sjc_support 3
	$(diff_bed_gtf)
	$(call cmp_expect,$@.aaseq.tsv)
	$(call cmp_expect_named,$@.isoforms.counts.tsv,test-transcriptome.isoforms.counts.tsv)
	$(call cmp_expect_named,$@.isoforms.fa,test-transcriptome.isoforms.fa)
	$(call cmp_expect,$@.regions.bed)

${ONECHROM_ALIGN_BAM}: ${BASIC_READS_FA} ${ONECHROM_GENOME_FA}
	$(call minimap2_genome_align,${BASIC_READS_FA},${ONECHROM_GENOME_FA},-s 80 -G 200k)

${KRAS_MUT_SPLICE_BAM}: ${KRAS_MUT_SPLICE_FQ}  ${GENOME_FA}
	$(call minimap2_genome_align,${KRAS_MUT_SPLICE_FQ},${GENOME_FA},-s 40 -G 350k)

#DDX5_readthrough.badread_40x.fastq
${DDX5_READTHROUGH_BAM}: ${DDX5_READTHROUGH_FQ}  ${GENOME_FA}
	$(call minimap2_genome_align,${DDX5_READTHROUGH_FQ},${GENOME_FA},-s 40 -G 350k)

# --keep_intermediate without --temp_dir keeps the run's own directory, in $TMPDIR,
# and reports where it is
test-transcriptome-keep-intermediate-no-temp-dir: mkdirs ${BASIC_ALIGN_BAM}
	TMPDIR=$O/$@.tmpdir; export TMPDIR; mkdir -p $$TMPDIR; \
	  flair transcriptome -b ${BASIC_ALIGN_BAM} -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name $@ --keep_intermediate > $O/$@.out 2>&1
	grep -q -- 'intermediate files kept in' $O/$@.out
	# an intermediate directory under TMPDIR holds a region directory of this run's own
	# regions, where the assertion was that TMPDIR is not empty
	diff <(ls -d $O/$@.tmpdir/*.intermediate/*/ | sed 's|.*/\([^/]*\)/$$|\1|' | tr - '\t' | sort -u) \
	     <(cut -f1-3 $O/$@.regions.bed | sort -u)
	$(call cmp_expect_named,$@.aaseq.tsv,test-transcriptome.aaseq.tsv)
	$(call cmp_expect_named,$@.firstpass.bed,test-transcriptome.firstpass.bed)
	$(call cmp_expect_named,$@.firstpass.reallyunfiltered.bed,test-transcriptome.firstpass.reallyunfiltered.bed)
	$(call cmp_expect_named,$@.firstpass.unfiltered.bed,test-transcriptome.firstpass.unfiltered.bed)
	$(call cmp_expect,$@.isoforms.bed)
	$(call cmp_expect_named,$@.isoforms.counts.tsv,test-transcriptome.isoforms.counts.tsv)
	$(call cmp_expect_named,$@.isoforms.fa,test-transcriptome.isoforms.fa)
	$(call cmp_expect,$@.isoforms.gtf)
	$(call cmp_expect_named,$@.regions.bed,test-transcriptome.regions.bed)

# --keep_internally_primed: single-exon reads ending in or before genomic A runs are
# kept rather than removed as oligo-dT mispriming, for reads not primed on poly(A)
##
# flair transcriptome --read_discards, which named no target: the option crashed with
# a KeyError on every run that reached the final support filter, as a spliced isoform
# that filter drops has no row in the realignment's read map.  Only flair quantify
# --read_discards was tested.
##
test-transcriptome-read-discards: mkdirs ${BASIC_ALIGN_BAM}
	flair transcriptome -b ${BASIC_ALIGN_BAM} -g ${GENOME_FA} --junction_star ${BASIC_SHORTREAD_JUNCTIONS} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name $@ --stranded --read_discards
	$(call cmp_expect,$@.read_discards.tsv)
	$(call cmp_expect,$@.read_usage.tsv)

##
# --keep_internally_primed, on the basic reads with four added whose 3' end is at
# genomic A (${INTPRIM_READS_FA}).  Those reads form a single-exon isoform at
# chr12:25210508-25210958 that the default removes and --keep_internally_primed
# keeps, so the two targets below differ by that isoform.  --filter ginormous and
# --single_exon_support keep a single-exon isoform at all, as nosubset drops them.
# On ${BASIC_ALIGN_BAM}, where no read is internally primed, the option changed
# nothing and these targets compared files byte-identical to test-transcriptome's.
##
test-transcriptome-intprimed-removed: mkdirs ${INTPRIM_ALIGN_BAM}
	flair transcriptome -b ${INTPRIM_ALIGN_BAM} -g ${GENOME_FA} --junction_star ${BASIC_SHORTREAD_JUNCTIONS} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name $@ --stranded \
	   --filter ginormous --single_exon_support 2
	$(diff_bed_gtf)
	$(call cmp_expect,$@.isoforms.counts.tsv)

test-transcriptome-keep-intprimed: mkdirs ${INTPRIM_ALIGN_BAM}
	flair transcriptome -b ${INTPRIM_ALIGN_BAM} -g ${GENOME_FA} --junction_star ${BASIC_SHORTREAD_JUNCTIONS} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name $@ --stranded --keep_internally_primed \
	   --filter ginormous --single_exon_support 2
	$(diff_bed_gtf)
	$(call cmp_expect,$@.isoforms.counts.tsv)

##
# --keep_internally_primed without --stranded: single-exon groups are stranded by
# their poly(A) tails, and the added reads have none, so the isoform the target above
# keeps is dropped here for being unstranded and this run gives the 9 isoforms of
# test-transcriptome-intprimed-removed.  The added reads carry no tail because flair
# reads an end as internally primed when the genome after it is A-rich and nothing
# was clipped there; a read given a tail has minimap2 align it into that same genomic
# A run, which moves the end.
##
test-transcriptome-keep-intprimed-unstranded: mkdirs ${INTPRIM_ALIGN_BAM}
	flair transcriptome -b ${INTPRIM_ALIGN_BAM} -g ${GENOME_FA} --junction_star ${BASIC_SHORTREAD_JUNCTIONS} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name $@ --keep_internally_primed \
	   --filter ginormous --single_exon_support 2
	$(diff_bed_gtf)
	$(call cmp_expect,$@.isoforms.counts.tsv)

# test of --frac_support 0: isoforms need only sjc_support and single_exon_support
# reads, though single-exon end variants still need SINGLE_EXON_END_MIN_FRAC of
# their cluster's reads
test-transcriptome-frac-support-0: mkdirs ${NOPOLYA_ALIGN_BAM}
	flair transcriptome -b ${NOPOLYA_ALIGN_BAM} -g ${GENOME_FA} --junction_star ${BASIC_SHORTREAD_JUNCTIONS} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name $@ \
	   --filter ginormous --single_exon_support 2 --stranded --frac_support 0
	$(diff_bed_gtf)
	$(call cmp_expect,$@.aaseq.tsv)
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.isoforms.fa)
	$(call cmp_expect,$@.regions.bed)

# the basic test with --frac_support 0: spliced isoforms need only sjc_support reads,
# 3 here, as the default 1 would keep every corrected junction chain
test-transcriptome-frac-support-0-basic: mkdirs ${BASIC_ALIGN_BAM}
	flair transcriptome -b ${BASIC_ALIGN_BAM} -g ${GENOME_FA} --junction_star ${BASIC_SHORTREAD_JUNCTIONS} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name $@ \
	   --frac_support 0 --sjc_support 3
	$(diff_bed_gtf)
	$(call cmp_expect,$@.aaseq.tsv)
	$(call cmp_expect,$@.isoforms.counts.tsv)
	$(call cmp_expect,$@.isoforms.fa)
	$(call cmp_expect_named,$@.regions.bed,test-transcriptome.regions.bed)


test-transcriptome-trust-ends-removed: mkdirs ${BASIC_ALIGN_BAM}
	! flair transcriptome -b ${BASIC_ALIGN_BAM} -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name $@ --trust_ends > $O/$@.out 2>&1
	grep -q -- '--trust_ends has been removed' $O/$@.out

test-transcriptome-no-stringent-removed: mkdirs ${BASIC_ALIGN_BAM}
	! flair transcriptome -b ${BASIC_ALIGN_BAM} -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name $@ --no_stringent > $O/$@.out 2>&1
	grep -q -- '--no_stringent has been removed' $O/$@.out

test-transcriptome-no-check-splice-removed: mkdirs ${BASIC_ALIGN_BAM}
	! flair transcriptome -b ${BASIC_ALIGN_BAM} -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --sample_name $@ --no_check_splice > $O/$@.out 2>&1
	grep -q -- '--no_check_splice has been removed' $O/$@.out

test-transcriptome-help: mkdirs
	flair transcriptome --help > $O/$@.out
	$(call cmp_expect_help,$@.out)


###
# flair variants
# FIXME need to add better checks for AAseq results, however the inconsistent sorting of the variants leads to inconsistent AAseq IDs which are hard to check
###

BASIC_LONGSHOT = $O/basic.reads.longshot.vcf

${BASIC_LONGSHOT}: ${GENOME_FA} ${BASIC_ALIGN_BAM}
	@mkdir -p $O
	longshot --force_overwrite --bam ${BASIC_ALIGN_BAM} --ref ${GENOME_FA} --out ${BASIC_LONGSHOT} --min_cov 3 --min_alt_count 3 --strand_bias_pvalue_cutoff 0.000001

isoalleles_tests = test-isoalleles test-isoalleles-pair test-isoalleles-tumor-vcf-excluded test-isoalleles-tumor-vcf-somatic test-isoalleles-compress test-isoalleles-help \
	test-isoalleles-temp-dir
variants-tests: ${isoalleles_tests}

##
# flair isoalleles: the test reads' longshot variants phased by whatshap, which
# haplotags the reads, and flair quantify's read map of them, as a user prepares
# them.
#
# The whatshap output is committed, as bioconda builds whatshap through python 3.13
# and these tests must run on every version `requires-python' spans.  Two
# files are committed: the phased VCF, and whatshap's read-to-haplotype table,
# which bin/bam-add-haplotags applies to the alignments in place of running
# whatshap haplotag.  Regenerate both with `make regen-isoalleles-inputs' when
# the reads, the aligner or longshot change; that needs whatshap, installed as
# docs/source/installing.rst describes.
##
BASIC_PHASED_VCF_IN = $I/basic.reads.phased.vcf
BASIC_HAPLOTAG_LIST = $I/basic.reads.haplotag_list.tsv

BASIC_PHASED_VCF = $O/basic.reads.phased.vcf.gz
BASIC_HAPLOTAGGED_BAM = $O/basic.reads.haplotagged.bam
ISOALLELES_QUANTIFY = $O/basic.reads.isoalleles_quantify
ISOALLELES_READ_MAP = ${ISOALLELES_QUANTIFY}.isoforms.basic.read.map.tsv

##
# a tumor's own calls, for --tumor_vcf: neither call is in the normal's --phased_vcf,
# so each is somatic where the normal has --min_normal_depth reads informing the site
# and is left out, in excluded.tsv, where it has fewer.  No target used --tumor_vcf,
# --somatic_vcf or --min_normal_depth, and both expected excluded.tsv were header lines
##
BASIC_TUMOR_VCF_IN = $I/basic.tumor_calls.vcf
BASIC_TUMOR_VCF = $O/basic.tumor_calls.vcf.gz

${BASIC_TUMOR_VCF}: ${BASIC_TUMOR_VCF_IN} | mkdirs
	bgzip -c $< > $@.$$$$.tmp && mv -f $@.$$$$.tmp $@
	python3 -c 'import pysam, sys; pysam.tabix_index(sys.argv[1], preset="vcf", force=True)' $@

# flair isoalleles wants it bgzipped, indexed with pysam, as no tabix is in the
# docker image
${BASIC_PHASED_VCF}: ${BASIC_PHASED_VCF_IN} | mkdirs
	bgzip -c $< > $@.$$$$.tmp && mv -f $@.$$$$.tmp $@
	python3 -c 'import pysam, sys; pysam.tabix_index(sys.argv[1], preset="vcf", force=True)' $@

${BASIC_HAPLOTAGGED_BAM}: ${BASIC_ALIGN_BAM} ${BASIC_HAPLOTAG_LIST} bin/bam-add-haplotags
	bin/bam-add-haplotags ${BASIC_ALIGN_BAM} ${BASIC_HAPLOTAG_LIST} $@.$$$$.tmp && mv -f $@.$$$$.tmp $@
	samtools index $@

# whatshap haplotag reads the VCF through tabix, so it is bgzipped and indexed
# first, in a copy that is thrown away: only the two $I files are kept
regen-isoalleles-inputs: ${GENOME_FA} ${BASIC_ALIGN_BAM} ${BASIC_LONGSHOT}
	whatshap phase --ignore-read-groups --reference ${GENOME_FA} -o ${BASIC_PHASED_VCF_IN} \
	    ${BASIC_LONGSHOT} ${BASIC_ALIGN_BAM}
	bgzip -c ${BASIC_PHASED_VCF_IN} > $O/regen.phased.vcf.gz
	python3 -c 'import pysam, sys; pysam.tabix_index(sys.argv[1], preset="vcf", force=True)' $O/regen.phased.vcf.gz
	whatshap haplotag --ignore-read-groups --reference ${GENOME_FA} \
	    --output-haplotag-list ${BASIC_HAPLOTAG_LIST} -o $O/regen.haplotagged.bam \
	    $O/regen.phased.vcf.gz ${BASIC_ALIGN_BAM}
	rm -f $O/regen.phased.vcf.gz $O/regen.phased.vcf.gz.tbi $O/regen.haplotagged.bam

${ISOALLELES_READ_MAP}: ${BASIC_HAPLOTAGGED_BAM}
	printf 'sample_id\tcondition\tbatch\tbam\nbasic\tA\tb1\t%s\n' ${BASIC_HAPLOTAGGED_BAM} > ${ISOALLELES_QUANTIFY}.manifest.tsv
	flair quantify --manifest ${ISOALLELES_QUANTIFY}.manifest.tsv -g ${GENOME_FA} --isoform_bed $(TOME_ISOFORM_BED) \
	   --generate_map -o ${ISOALLELES_QUANTIFY}

ISOALLELES_INPUTS = --isoform_bed $(TOME_ISOFORM_BED) -g ${GENOME_FA} --phased_vcf ${BASIC_PHASED_VCF}

##
# --temp_dir names where the run puts its own directory, which it removes at the end,
# there being no --keep_intermediate here.  The first run gives test-isoalleles'
# results and leaves the named directory empty; the second is given a path under a
# file, which cannot be made, and the error names that path.  Without the option
# reaching the run both would use $TMPDIR and the second would not fail.
##
test-isoalleles-temp-dir: mkdirs ${ISOALLELES_READ_MAP} ${BASIC_PHASED_VCF}
	rm -rf $O/$@.tmp
	mkdir -p $O/$@.tmp
	flair isoalleles ${ISOALLELES_INPUTS} --bam ${BASIC_HAPLOTAGGED_BAM} --read_map ${ISOALLELES_READ_MAP} \
	   --sample_name basic -o $O/$@ --temp_dir $O/$@.tmp
	test -z "$$(ls $O/$@.tmp)"
	touch $O/$@.notadir
	! flair isoalleles ${ISOALLELES_INPUTS} --bam ${BASIC_HAPLOTAGGED_BAM} --read_map ${ISOALLELES_READ_MAP} \
	   --sample_name basic -o $O/$@.under --temp_dir $O/$@.notadir/under 2> $O/$@.err
	grep -q "creation of a temporary directory in '$O/$@.notadir/under' failed" $O/$@.err
	$(call cmp_expect_named,$@.isoalleles.counts.tsv,test-isoalleles.isoalleles.counts.tsv)
	$(call cmp_expect_named,$@.isoalleles.bed,test-isoalleles.isoalleles.bed)
	$(call cmp_expect_named,$@.isoalleles.variants.tsv,test-isoalleles.isoalleles.variants.tsv)
	$(call cmp_expect_named,$@.read_usage.tsv,test-isoalleles.read_usage.tsv)

# one sample: each isoform's reads by haplotype, with each haplotype's sequence and protein
test-isoalleles: mkdirs ${ISOALLELES_READ_MAP} ${BASIC_PHASED_VCF}
	flair isoalleles ${ISOALLELES_INPUTS} --bam ${BASIC_HAPLOTAGGED_BAM} --read_map ${ISOALLELES_READ_MAP} \
	   --sample_name basic -o $O/$@
	$(call cmp_expect,$@.isoalleles.counts.tsv)
	$(call cmp_expect,$@.isoalleles.sequences.tsv)
	$(call cmp_expect,$@.isoalleles.variants.tsv)
	$(call cmp_expect,$@.isoalleles.bed)
	$(call cmp_expect,$@.isoalleles.genes.tsv)
	$(call cmp_expect,$@.isoalleles.excluded.tsv)
	$(call cmp_expect,$@.isoalleles.terminal_sites.tsv)
	$(call cmp_expect,$@.isoalleles.warnings.tsv)
	$(call cmp_expect,$@.isoalleles.aaseq.tsv)
	$(call cmp_expect,$@.isoalleles.fa)
	$(call cmp_expect,$@.read_usage.tsv)
	$(call cmp_expect,$@.isoalleles.somatic_sets.tsv)

# a pair, of the reads as tumor and normal both, the chr17 het given as a somatic
# variant: its reads, on H1, are a somatic set in both
test-isoalleles-pair: mkdirs ${ISOALLELES_READ_MAP} ${BASIC_PHASED_VCF}
	flair isoalleles ${ISOALLELES_INPUTS} --bam ${BASIC_HAPLOTAGGED_BAM} --read_map ${ISOALLELES_READ_MAP} \
	   --sample_name tumor --normal_bam ${BASIC_HAPLOTAGGED_BAM} --normal_read_map ${ISOALLELES_READ_MAP} \
	   --normal_name normal --variant 'chr17:64500016:C>T' -o $O/$@
	$(call cmp_expect,$@.isoalleles.counts.tsv)
	$(call cmp_expect,$@.isoalleles.sequences.tsv)
	$(call cmp_expect,$@.isoalleles.somatic_sets.tsv)
	$(call cmp_expect,$@.isoalleles.variants.tsv)
	$(call cmp_expect,$@.isoalleles.genes.tsv)
	$(call cmp_expect,$@.isoalleles.excluded.tsv)
	$(call cmp_expect,$@.isoalleles.terminal_sites.tsv)
	$(call cmp_expect,$@.isoalleles.warnings.tsv)
	$(call cmp_expect,$@.isoalleles.aaseq.tsv)
	$(call cmp_expect,$@.isoalleles.bed)
	$(call cmp_expect,$@.isoalleles.fa)

# compressed, in two threads, with read maps and labelled bams: the same tables
##
# --tumor_vcf with --min_normal_depth above the normal's coverage, so every tumor-only
# call is left out and excluded.tsv has the reason for each.  The pair target names
# its variant with --variant, which is not checked against the normal's depth at all
##
test-isoalleles-tumor-vcf-excluded: mkdirs ${ISOALLELES_READ_MAP} ${BASIC_PHASED_VCF} ${BASIC_TUMOR_VCF}
	flair isoalleles ${ISOALLELES_INPUTS} --bam ${BASIC_HAPLOTAGGED_BAM} --read_map ${ISOALLELES_READ_MAP} \
	   --sample_name tumor --normal_bam ${BASIC_HAPLOTAGGED_BAM} --normal_read_map ${ISOALLELES_READ_MAP} \
	   --normal_name normal --tumor_vcf ${BASIC_TUMOR_VCF} --min_normal_depth 100000 -o $O/$@
	$(call cmp_expect,$@.isoalleles.excluded.tsv)
	$(call cmp_expect,$@.isoalleles.variants.tsv)

# the same calls with a depth every site reaches, so none is excluded and both are somatic
test-isoalleles-tumor-vcf-somatic: mkdirs ${ISOALLELES_READ_MAP} ${BASIC_PHASED_VCF} ${BASIC_TUMOR_VCF}
	flair isoalleles ${ISOALLELES_INPUTS} --bam ${BASIC_HAPLOTAGGED_BAM} --read_map ${ISOALLELES_READ_MAP} \
	   --sample_name tumor --normal_bam ${BASIC_HAPLOTAGGED_BAM} --normal_read_map ${ISOALLELES_READ_MAP} \
	   --normal_name normal --tumor_vcf ${BASIC_TUMOR_VCF} --min_normal_depth 1 -o $O/$@
	$(call cmp_expect,$@.isoalleles.excluded.tsv)
	$(call cmp_expect,$@.isoalleles.somatic_sets.tsv)
	$(call cmp_expect,$@.isoalleles.variants.tsv)

test-isoalleles-compress: mkdirs ${ISOALLELES_READ_MAP} ${BASIC_PHASED_VCF}
	flair -z isoalleles ${ISOALLELES_INPUTS} --bam ${BASIC_HAPLOTAGGED_BAM} --read_map ${ISOALLELES_READ_MAP} \
	   --sample_name basic -t 2 --generate_map --label_bams -o $O/$@
	$(call cmp_expect_gz,$@.isoalleles.counts.tsv,test-isoalleles.isoalleles.counts.tsv)
	$(call cmp_expect_gz,$@.isoalleles.sequences.tsv,test-isoalleles.isoalleles.sequences.tsv)
	$(call check_fasta_indexable,$@.isoalleles.fa)
	samtools view $O/$@.isoalleles.basic.bam | grep 'IA:Z:FLT00000003|H2' > /dev/null

##
# misc/flair_protocol.py, the protocol from one manifest: a prototype, so the runs
# of it are asked for (make test-protocol) rather than in a default suite.  Its
# unit tests, which read the planned steps and run no pipeline, are in test-base.
# The first run of each is --force, so earlier outputs can't hide a failure, and a
# rerun must find every step done
##
PROTOCOL = ../misc/flair_protocol.py

test-protocol: test-protocol-unit test-protocol-patients test-protocol-haplotype

test-protocol-unit:
	FLAIR_PROTOCOL_TESTS=1 ${PYTEST_CMD} test_flair_protocol.py

# a patient of a normal and a tumor, and a tumor-only patient, with splice events:
# junctions from intron-prospector, and only the pair tested
test-protocol-patients: mkdirs ${GENOME_FA} ${QUANTIFY_INPUT_BAMS}
	printf 'sample\tbam\tpatient\ttissue\nP1N\t%s\tP1\tnormal\nP1T\t%s\tP1\ttumor\nP2T\t%s\tP2\ttumor\n' \
	   $O/basic.reads.1.genome_aligned.bam $O/basic.reads.2.genome_aligned.bam $O/basic.reads.4.genome_aligned.bam \
	   > $O/$@.manifest.tsv
	python3 ${PROTOCOL} -m $O/$@.manifest.tsv -g ${GENOME_FA} -f $(BASIC_ANNOTATION) -o $O/$@ -t 2 \
	   --spliceevents --stat_test patients --force > $O/$@.out
	# the protocol writes under $O/$@/, not $O/$@., so these paths never existed and
	# every test -s on them failed; the target is not a prerequisite of make test, so
	# that went unnoticed, as did flair_protocol.py passing -m to flair spliceevents,
	# which takes --manifest
	$(call cmp_expect_named,$@/quantify/flair.isoforms.counts.tsv,$@.quantify.isoforms.counts.tsv)
	$(call cmp_expect_named,$@/spliceevents/flair.spliceevents.counts.tsv,$@.spliceevents.counts.tsv)
	$(call cmp_expect_named,$@/stats/P1.P1T.isoforms.usage.tsv,$@.P1.P1T.isoforms.usage.tsv)
	$(call cmp_expect_named,$@/stats/P1.P1T.spliceevents.usage.tsv,$@.P1.P1T.spliceevents.usage.tsv)
	test ! -e $O/$@/stats/P2.P2T.isoforms.usage.tsv
	grep -F 'tumor-only patients, reported but not tested: P2' $O/$@.out > /dev/null
	python3 ${PROTOCOL} -m $O/$@.manifest.tsv -g ${GENOME_FA} -f $(BASIC_ANNOTATION) -o $O/$@ -t 2 \
	   --spliceevents --stat_test patients > $O/$@.rerun.out
	! grep -F '[run]' $O/$@.rerun.out > /dev/null

# --haplotype: the test reads, called by longshot, as a pair and as a tumor-only
# patient: phasing, haplotagging, and isoalleles of each.  Only with whatshap
# installed (HAVE_WHATSHAP), which the FLAIR environment leaves out
ifeq (${HAVE_WHATSHAP},)
test-protocol-haplotype:
	@echo "Warning: $@ not run: whatshap is not in PATH; install it as docs/source/installing.rst describes" >&2
else
test-protocol-haplotype: mkdirs ${GENOME_FA} ${BASIC_ALIGN_BAM} ${BASIC_LONGSHOT}
	printf 'sample\tbam\tpatient\ttissue\tvcf\nP1N\t%s\tP1\tnormal\t%s\nP1T\t%s\tP1\ttumor\t%s\nP2T\t%s\tP2\ttumor\t%s\n' \
	   ${BASIC_ALIGN_BAM} ${BASIC_LONGSHOT} ${BASIC_ALIGN_BAM} ${BASIC_LONGSHOT} ${BASIC_ALIGN_BAM} ${BASIC_LONGSHOT} \
	   > $O/$@.manifest.tsv
	python3 ${PROTOCOL} -m $O/$@.manifest.tsv -g ${GENOME_FA} -f $(BASIC_ANNOTATION) -o $O/$@ -t 2 \
	   --stat_test patients --haplotype --force > $O/$@.out
	# under $O/$@/, not $O/$@.: the paths these were written against never existed
	$(call cmp_expect_named,$@/isoalleles/P1T.isoalleles.counts.tsv,$@.P1T.isoalleles.counts.tsv)
	$(call cmp_expect_named,$@/isoalleles/P2T.isoalleles.counts.tsv,$@.P2T.isoalleles.counts.tsv)
	$(call cmp_expect_named,$@/stats/P1.P1T.isoalleles.usage.tsv,$@.P1.P1T.isoalleles.usage.tsv)
	head -1 $O/$@/isoalleles/P1T.isoalleles.counts.tsv | grep -F 'P1T	P1N' > /dev/null
endif

##
# the protocol's own runs.  They were opt-in, so two defects went unnoticed: every
# assertion named $O/<target>.<step>/, a path the protocol never writes, and
# flair_protocol.py passed -m to flair spliceevents, which takes --manifest
##
protocol-tests: test-protocol-patients test-protocol-haplotype

###
# flair fusion
###

fusion-tests: test-fusion test-fusion-pary test-fusion-nongenic test-fusion-no-tome test-fusion-3gene test-fusion-sorted-gtf \
	test-fusion-refseq test-fusion-recall test-fusion-help test-fusion-compress test-fusion-max-partners test-fusion-max-partners-promiscuous test-fusion-inframe-protein \
	test-fusion-reuse test-fusion-reuse-other-reads test-fusion-keep-intermediate \
	test-fusion-subset-nosubset test-fusion-subset-frac

update-fusion-tests:
	$(call update_expected,test-fusion)

test-fusion: mkdirs ${GENOME_FA} ${ERGIC3_KRAS_SIM_FA_GZ} ${FUSION_TEST_BAM}
	flair fusion -g ${GENOME_FA} -f $(BASIC_ANNOTATION) -b ${FUSION_TEST_BAM} --max_loci 4 -o $O/$@ --sample_name $@ --min_support 2 --read_discards
	$(call cmp_expect,$@.fusions.isoforms.bed)
	$(call cmp_expect,$@.fusions.isoforms.fa)
	$(call cmp_expect,$@.fusions.tsv)
	$(call cmp_expect,$@.fusions.isoforms.counts.tsv)
	$(call cmp_expect,$@.fusions.aaseq.tsv)
	test -s $O/$@.fusions.isoforms.read.map.tsv -a -s $O/$@.fusions.isoforms.gtf -a -s $O/$@.fusions.isoforms.bb
	$(call cmp_expect,$@.fusions.isoforms.gtf)
	$(call cmp_expect_read_map,$@.fusions.isoforms.read.map.tsv)
	$(call cmp_expect,$@.fusions.prelim.bed)
	$(call cmp_expect,$@.read_usage.tsv)
	$(call cmp_expect,$@.read_discards.tsv)
# 	diff <(sort <(cut -f 1,2,3,5,6,7,8,9,10,11,12 $E/$@.fusions.isoforms.bed)) <(sort <(cut -f 1,2,3,5,6,7,8,9,10,11,12 $O/$@.fusions.isoforms.bed))
# 	diff <(sort <(grep -v ">" $E/$@.fusions.isoforms.fa)) <(sort <(grep -v ">" $O/$@.fusions.isoforms.fa))

##
# --filter and --frac_support, on reads that include a 5' truncated copy of six
# reads of the full-length isoform (${FUSION_SUBSET_FQ}).  Those copies give a third
# isoform whose junction chain is a subset of the full one's, with 6 of the fusion's
# 34 reads, so each option keeps or drops it:
#
#   test-fusion-subset-nosubset  nosubset,      frac 0     2 isoforms, the filter drops it
#   test-fusion-recall           comprehensive, frac 0     3 isoforms, both keep it
#   test-fusion-subset-frac      comprehensive, frac 0.2   2 isoforms, the fraction drops it
#
# On ${FUSION_TEST_BAM}, whose reads are all full length, every value of either
# option gave the same isoforms, so a build that ignored them passed.
##
test-fusion-subset-nosubset: mkdirs ${GENOME_FA} ${FUSION_SUBSET_BAM}
	flair fusion -g ${GENOME_FA} -f $(BASIC_ANNOTATION) -b ${FUSION_SUBSET_BAM} --max_loci 4 -o $O/$@ --sample_name $@ --min_support 2 \
	    --filter nosubset --frac_support 0
	$(call cmp_expect,$@.fusions.isoforms.bed)
	$(call cmp_expect,$@.fusions.isoforms.counts.tsv)

test-fusion-subset-frac: mkdirs ${GENOME_FA} ${FUSION_SUBSET_BAM}
	flair fusion -g ${GENOME_FA} -f $(BASIC_ANNOTATION) -b ${FUSION_SUBSET_BAM} --max_loci 4 -o $O/$@ --sample_name $@ --min_support 2 \
	    --filter comprehensive --frac_support 0.2
	$(call cmp_expect,$@.fusions.isoforms.bed)
	$(call cmp_expect,$@.fusions.isoforms.counts.tsv)

# the most recall: every spliced subset fusion isoform kept, and every isoform
# whatever its part of the fusion's reads
test-fusion-recall: mkdirs ${GENOME_FA} ${FUSION_SUBSET_BAM}
	flair fusion -g ${GENOME_FA} -f $(BASIC_ANNOTATION) -b ${FUSION_SUBSET_BAM} --max_loci 4 -o $O/$@ --sample_name $@ --min_support 2 \
	    --filter comprehensive --frac_support 0
	$(call cmp_expect,$@.fusions.isoforms.bed)
	$(call cmp_expect,$@.fusions.isoforms.fa)
	$(call cmp_expect,$@.fusions.tsv)
	$(call cmp_expect,$@.fusions.isoforms.counts.tsv)
	$(call cmp_expect,$@.fusions.aaseq.tsv)
	$(call cmp_expect,$@.fusions.isoforms.gtf)
	$(call cmp_expect_read_map,$@.fusions.isoforms.read.map.tsv)
	$(call cmp_expect,$@.fusions.prelim.bed)

# the sample name is the one test-fusion used, since it is written into the BED
test-fusion-compress: mkdirs ${GENOME_FA} ${ERGIC3_KRAS_SIM_FA_GZ} ${FUSION_TEST_BAM} ${TI}/basic.annotation.gtf.gz
	flair -z fusion -g ${GENOME_FA} -f ${TI}/basic.annotation.gtf.gz -b ${FUSION_TEST_BAM} --max_loci 4 -o $O/$@ --sample_name test-fusion --min_support 2
	$(call cmp_expect_gz,$@.fusions.isoforms.bed,test-fusion.fusions.isoforms.bed)
	$(call cmp_expect_gz,$@.fusions.isoforms.fa,test-fusion.fusions.isoforms.fa)
	$(call check_gz,$@.fusions.isoforms.gtf)
	$(call check_fasta_indexable,$@.fusions.isoforms.fa)
	$(call cmp_expect_named,$@.fusions.prelim.bed,test-fusion.fusions.prelim.bed)

# the intermediate files are in the run's own directory under --temp_dir, kept and
# reported with --keep_intermediate, and none of them is beside the output.  The
# chimeric reads bams and the preliminary fusions are beside the output as always.
# The sample name is the one test-fusion used, since it is written into the BED
test-fusion-keep-intermediate: mkdirs ${GENOME_FA} ${ERGIC3_KRAS_SIM_FA_GZ} ${FUSION_TEST_BAM}
	rm -rf $O/$@.tmp
	flair fusion -g ${GENOME_FA} -f $(BASIC_ANNOTATION) -b ${FUSION_TEST_BAM} --max_loci 4 -o $O/$@ --sample_name test-fusion --min_support 2 \
	  --temp_dir $O/$@.tmp --keep_intermediate > $O/$@.out 2>&1
	grep -q -- 'intermediate files kept in' $O/$@.out
	# the kept synthetic genome is the fusion's two genes, and every isoform aligned to
	# it is on that sequence, where the assertion was that both paths exist
	diff <(sed -n 's/^>//p' $O/$@.tmp/*.intermediate/$@.synthetic_fusion_genome.fa) \
	     <(cut -f2 $O/$@.fusions.tsv | sed 1d | tr -d '\r')
	test $$(cut -f1 $O/$@.tmp/*.intermediate/$@.synthetic_aligned.flair.isoforms.bed | sort -u | wc -l) -eq 1
	diff <(cut -f1 $O/$@.tmp/*.intermediate/$@.synthetic_aligned.flair.isoforms.bed | sort -u) \
	     <(cut -f2 $O/$@.fusions.tsv | sed 1d | tr -d '\r')
	test ! -e $O/$@.synthetic_fusion_genome.fa -a ! -e $O/$@.annotated_transcripts.bed
	test -s $O/$@.genome_aligned.chim.bam
	$(call cmp_expect_named,$@.fusions.isoforms.bed,test-fusion.fusions.isoforms.bed)
	$(call cmp_expect_named,$@.fusions.tsv,test-fusion.fusions.tsv)
	$(call cmp_expect_named,$@.fusions.isoforms.counts.tsv,test-fusion.fusions.isoforms.counts.tsv)
	$(call cmp_expect_named,$@.fusions.prelim.bed,test-fusion.fusions.prelim.bed)

# --max_partners 0 makes every gene promiscuous, so the fusion test-fusion reports
# is dropped: the option reaches the partner count
##
# --max_partners, on the 2-gene and 3-gene fusion reads together
# (${FUSION_PARTNERS_BAM}), where ERGIC3 is the 5' gene of two fusions and KRAS the
# 3' gene of two.  At 2 both fusions are reported and at 1 both are rejected as
# promiscuous, so the pair of targets fails if the option is ignored at either value.
# The target formerly ran --max_partners 0 on a BAM of one fusion and asserted that
# nothing was produced, which any defect reporting no fusion passes.
##
${FUSION_INFRAME_FQ}: ${FUSION_INFRAME_SPEC} ${GENOME_FA}
	@mkdir -p $(dir $@)
	bin/fastq-make-inframe-fusion ${GENOME_FA} ${FUSION_INFRAME_SPEC} > $@.tmp
	mv -f $@.tmp $@

${FUSION_INFRAME_BAM}: ${FUSION_INFRAME_FQ} ${GENOME_FA}
	$(call minimap2_genome_align,${FUSION_INFRAME_FQ},${GENOME_FA},-s 40 -G 350k)

${FUSION_PARTNERS_BAM}: ${FUSION_TEST_BAM} ${FUSION3_TEST_BAM}
	@mkdir -p $(dir $@)
	samtools merge -f -o $@.tmp ${FUSION_TEST_BAM} ${FUSION3_TEST_BAM}
	mv -f $@.tmp $@
	samtools index $@

test-fusion-max-partners: mkdirs ${GENOME_FA} ${FUSION_PARTNERS_BAM}
	flair fusion -g ${GENOME_FA} -f $(BASIC_ANNOTATION) -b ${FUSION_PARTNERS_BAM} --max_loci 4 -o $O/$@ --sample_name $@ --min_support 2 --max_partners 2
	$(call cmp_expect,$@.fusions.tsv)
	$(call cmp_expect,$@.fusions.isoforms.bed)
	$(call cmp_expect,$@.fusions.isoforms.counts.tsv)
	$(call cmp_expect,$@.fusions.isoforms.fa)

##
# the predicted protein of a fusion: the in-frame transcript's isoform is PRO and its
# amino acid sequence runs from ERGIC3's start codon through the join into KRAS
##
test-fusion-inframe-protein: mkdirs ${GENOME_FA} ${FUSION_INFRAME_BAM}
	flair fusion -g ${GENOME_FA} -f $(BASIC_ANNOTATION) -b ${FUSION_INFRAME_BAM} --max_loci 4 -o $O/$@ --sample_name $@ --min_support 2
	$(call cmp_expect,$@.fusions.aaseq.tsv)
	$(call cmp_expect,$@.fusions.tsv)
	$(call cmp_expect,$@.fusions.isoforms.bed)

# one fewer partner than ERGIC3 and KRAS have, so both fusions are rejected
test-fusion-max-partners-promiscuous: mkdirs ${GENOME_FA} ${FUSION_PARTNERS_BAM}
	flair fusion -g ${GENOME_FA} -f $(BASIC_ANNOTATION) -b ${FUSION_PARTNERS_BAM} --max_loci 4 -o $O/$@ --sample_name $@ --min_support 2 --max_partners 1
	$(call cmp_expect,$@.fusions.tsv)
	test ! -s $O/$@.fusions.isoforms.bed

test-fusion-pary: mkdirs ${GENOME_FA} ${ERGIC3_KRAS_SIM_FA_GZ} ${FUSION_TEST_BAM}
	flair fusion -g ${GENOME_FA} -f $I/parY.annotation.gtf -b ${FUSION_TEST_BAM} --max_loci 4 -o $O/$@ --sample_name $@ --min_support 2
	$(call cmp_expect,$@.fusions.isoforms.bed)
	$(call cmp_expect,$@.fusions.isoforms.fa)
	$(call cmp_expect,$@.fusions.tsv)
	$(call cmp_expect_named,$@.fusions.aaseq.tsv,test-fusion.fusions.aaseq.tsv)
	$(call cmp_expect_named,$@.fusions.isoforms.counts.tsv,test-fusion.fusions.isoforms.counts.tsv)
	$(call cmp_expect,$@.fusions.isoforms.gtf)
	$(call cmp_expect_read_map_named,$@.fusions.isoforms.read.map.tsv,test-fusion.fusions.isoforms.read.map.tsv)
	$(call cmp_expect,$@.fusions.prelim.bed)

test-fusion-nongenic: mkdirs ${GENOME_FA} ${ERGIC3_KRAS_SIM_FA_GZ} ${FUSION_TEST_BAM}
	flair fusion -g ${GENOME_FA} -f $I/basic.annotation.ERGIC3_only.gtf -b ${FUSION_TEST_BAM} --max_loci 4 -o $O/$@ --sample_name $@ --min_support 2
	$(call cmp_expect,$@.fusions.isoforms.bed)
	$(call cmp_expect,$@.fusions.isoforms.fa)
	$(call cmp_expect,$@.fusions.tsv)
	$(call cmp_expect_named,$@.fusions.aaseq.tsv,test-fusion.fusions.aaseq.tsv)
	$(call cmp_expect,$@.fusions.isoforms.counts.tsv)
	$(call cmp_expect,$@.fusions.isoforms.gtf)
	$(call cmp_expect_read_map,$@.fusions.isoforms.read.map.tsv)
	$(call cmp_expect,$@.fusions.prelim.bed)

# a rerun under the same output name with other reads: the chimeric BAMs the first
# run left are made again, since they are not of these reads, and the result is that
# of a run with nothing to reuse.  Reusing them on their existence alone reported the
# first run's fusion for the second run's reads.
test-fusion-reuse-other-reads: mkdirs ${GENOME_FA} ${FUSION_TEST_BAM} ${FUSION3_TEST_BAM}
	for f in genome_aligned transcriptome_aligned; do rm -f $O/$@.$$f.chim.bam $O/$@.$$f.chim.bam.bai $O/$@.$$f.chim.bam.provenance.json; done
	flair fusion -g ${GENOME_FA} -f $(BASIC_ANNOTATION) -b ${FUSION_TEST_BAM} --max_loci 3 -o $O/$@ --sample_name $@ --min_support 2
	flair fusion -g ${GENOME_FA} -f $(BASIC_ANNOTATION) -b ${FUSION3_TEST_BAM} --max_loci 3 -o $O/$@ --sample_name $@ --min_support 2
	diff $E/test-fusion-3gene.fusions.tsv $O/$@.fusions.tsv
	$(call cmp_expect_named,$@.fusions.aaseq.tsv,test-fusion-3gene.fusions.aaseq.tsv)
	$(call cmp_expect,$@.fusions.isoforms.bed)
	$(call cmp_expect_named,$@.fusions.isoforms.counts.tsv,test-fusion-3gene.fusions.isoforms.counts.tsv)
	$(call cmp_expect_named,$@.fusions.isoforms.fa,test-fusion-3gene.fusions.isoforms.fa)
	$(call cmp_expect,$@.fusions.isoforms.gtf)
	$(call cmp_expect_read_map_named,$@.fusions.isoforms.read.map.tsv,test-fusion-3gene.fusions.isoforms.read.map.tsv)
	$(call cmp_expect_named,$@.fusions.prelim.bed,test-fusion-3gene.fusions.prelim.bed)

# the same reads and options again: the chimeric BAMs are reused, and reported
test-fusion-reuse: mkdirs ${GENOME_FA} ${FUSION3_TEST_BAM}
	for f in genome_aligned transcriptome_aligned; do rm -f $O/$@.$$f.chim.bam $O/$@.$$f.chim.bam.bai $O/$@.$$f.chim.bam.provenance.json; done
	flair fusion -g ${GENOME_FA} -f $(BASIC_ANNOTATION) -b ${FUSION3_TEST_BAM} --max_loci 3 -o $O/$@ --sample_name $@ --min_support 2
	flair fusion -g ${GENOME_FA} -f $(BASIC_ANNOTATION) -b ${FUSION3_TEST_BAM} --max_loci 3 -o $O/$@ --sample_name $@ --min_support 2 2> $O/$@.log
	test $$(grep -c "reusing the genome alignment's chimeric reads" $O/$@.log) -eq 1
	test $$(grep -c 'reusing the chimeric alignments to the annotated transcripts' $O/$@.log) -eq 1
	diff $E/test-fusion-3gene.fusions.tsv $O/$@.fusions.tsv
	$(call cmp_expect_named,$@.fusions.aaseq.tsv,test-fusion-3gene.fusions.aaseq.tsv)
	$(call cmp_expect,$@.fusions.isoforms.bed)
	$(call cmp_expect_named,$@.fusions.isoforms.counts.tsv,test-fusion-3gene.fusions.isoforms.counts.tsv)
	$(call cmp_expect_named,$@.fusions.isoforms.fa,test-fusion-3gene.fusions.isoforms.fa)
	$(call cmp_expect,$@.fusions.isoforms.gtf)
	$(call cmp_expect_read_map_named,$@.fusions.isoforms.read.map.tsv,test-fusion-3gene.fusions.isoforms.read.map.tsv)
	$(call cmp_expect_named,$@.fusions.prelim.bed,test-fusion-3gene.fusions.prelim.bed)

test-fusion-3gene: mkdirs ${GENOME_FA} ${FUSION3_TEST_BAM}
	flair fusion -g ${GENOME_FA} -f $(BASIC_ANNOTATION) -b ${FUSION3_TEST_BAM} --max_loci 3 -o $O/$@ --sample_name $@ --min_support 2
	$(call cmp_expect,$@.fusions.isoforms.bed)
	$(call cmp_expect,$@.fusions.isoforms.fa)
	$(call cmp_expect,$@.fusions.tsv)
	$(call cmp_expect,$@.fusions.isoforms.counts.tsv)
	$(call cmp_expect,$@.fusions.aaseq.tsv)
	test -s $O/$@.fusions.isoforms.read.map.tsv -a -s $O/$@.fusions.isoforms.gtf -a -s $O/$@.fusions.isoforms.bb
	$(call cmp_expect,$@.fusions.isoforms.gtf)
	$(call cmp_expect_read_map,$@.fusions.isoforms.read.map.tsv)
	$(call cmp_expect,$@.fusions.prelim.bed)

${FUSION3_TEST_BAM}: $I/ERGIC3_DDX5_KRAS_sim_fusion.badread_30x.stranded.fastq ${GENOME_FA}
	$(call minimap2_genome_align,$I/ERGIC3_DDX5_KRAS_sim_fusion.badread_30x.stranded.fastq,${GENOME_FA},-s 40 -G 350k)

# the test-fusion annotation sorted by position, as minus strand exons are not in
# transcript order: the same fusion isoforms as test-fusion
test-fusion-sorted-gtf: mkdirs ${GENOME_FA} ${ERGIC3_KRAS_SIM_FA_GZ} ${FUSION_TEST_BAM}
	(grep '^#' $(BASIC_ANNOTATION); grep -v '^#' $(BASIC_ANNOTATION) | sort -k1,1 -k4,4n -k5,5nr) > $O/$@.annotation.gtf
	flair fusion -g ${GENOME_FA} -f $O/$@.annotation.gtf -b ${FUSION_TEST_BAM} --max_loci 4 -o $O/$@ --sample_name test-fusion --min_support 2
	# compared in order: the run's output does not depend on the annotation's row order.
	# Sorted, a FASTA's headers separate from their sequences, so any permutation of
	# sequences among the isoform names compared equal
	$(call cmp_expect_named,$@.fusions.isoforms.bed,test-fusion.fusions.isoforms.bed)
	$(call cmp_expect_named,$@.fusions.isoforms.fa,test-fusion.fusions.isoforms.fa)
	diff $E/test-fusion.fusions.tsv $O/$@.fusions.tsv
	$(call cmp_expect_named,$@.fusions.aaseq.tsv,test-fusion.fusions.aaseq.tsv)
	$(call cmp_expect_named,$@.fusions.isoforms.counts.tsv,test-fusion.fusions.isoforms.counts.tsv)
	$(call cmp_expect_named,$@.fusions.isoforms.gtf,test-fusion.fusions.isoforms.gtf)
	$(call cmp_expect_read_map_named,$@.fusions.isoforms.read.map.tsv,test-fusion.fusions.isoforms.read.map.tsv)
	$(call cmp_expect_named,$@.fusions.prelim.bed,test-fusion.fusions.prelim.bed)

# a RefSeq annotation: RefSeq sequence names, gene symbols as gene ids and no
# gene_name attribute, BestRefSeq and Gnomon transcripts
test-fusion-refseq: mkdirs ${REFSEQ_GENOME_FA} ${REFSEQ_FUSION_TEST_BAM}
	flair fusion -g ${REFSEQ_GENOME_FA} -f $I/refseq.test.annotation.gtf -b ${REFSEQ_FUSION_TEST_BAM} --max_loci 4 -o $O/$@ --sample_name $@ --min_support 2
	$(call cmp_expect,$@.fusions.isoforms.bed)
	$(call cmp_expect,$@.fusions.isoforms.fa)
	$(call cmp_expect,$@.fusions.tsv)
	$(call cmp_expect_named,$@.fusions.aaseq.tsv,test-fusion.fusions.aaseq.tsv)
	$(call cmp_expect_named,$@.fusions.isoforms.counts.tsv,test-fusion.fusions.isoforms.counts.tsv)
	$(call cmp_expect,$@.fusions.isoforms.gtf)
	$(call cmp_expect_read_map,$@.fusions.isoforms.read.map.tsv)
	$(call cmp_expect,$@.fusions.prelim.bed)

${REFSEQ_FUSION_TEST_BAM}: ${ERGIC3_KRAS_SIM_FA_GZ} ${REFSEQ_GENOME_FA}
	$(call minimap2_genome_align,$I/ERGIC3_KRAS_sim_fusion.badread_20x.stranded.fastq,${REFSEQ_GENOME_FA},-s 40 -G 350k)

# genome chimeras only: no transcriptome alignment
test-fusion-no-tome: mkdirs ${GENOME_FA} ${ERGIC3_KRAS_SIM_FA_GZ} ${FUSION_TEST_BAM}
	flair fusion -g ${GENOME_FA} -f $(BASIC_ANNOTATION) -b ${FUSION_TEST_BAM} --max_loci 4 -o $O/$@ --sample_name $@ --min_support 2 --no_transcriptome_alignment
	$(call cmp_expect,$@.fusions.isoforms.bed)
	$(call cmp_expect,$@.fusions.isoforms.fa)
	$(call cmp_expect,$@.fusions.tsv)
	$(call cmp_expect_named,$@.fusions.aaseq.tsv,test-fusion.fusions.aaseq.tsv)
	$(call cmp_expect,$@.fusions.isoforms.counts.tsv)
	$(call cmp_expect,$@.fusions.isoforms.gtf)
	$(call cmp_expect_read_map,$@.fusions.isoforms.read.map.tsv)
	$(call cmp_expect,$@.fusions.prelim.bed)

${FUSION_TEST_BAM}: ${ERGIC3_KRAS_SIM_FA_GZ} ${GENOME_FA}
	$(call minimap2_genome_align,$I/ERGIC3_KRAS_sim_fusion.badread_20x.stranded.fastq,${GENOME_FA},-s 40 -G 350k)

test-fusion-help: mkdirs
	flair fusion  --help > $O/$@.out
	$(call cmp_expect_help,$@.out)

${ERGIC3_KRAS_SIM_FA_GZ}: $I/ERGIC3_KRAS_sim_fusion.badread_20x.stranded.fastq
	@mkdir -p $(dir $@)
	gzip -c $< >$@

${FUSION_SUBSET_FQ}: $I/ERGIC3_KRAS_sim_fusion.badread_20x.stranded.fastq ${FUSION_TRUNCATE_READS}
	@mkdir -p $(dir $@)
	bin/fastq-add-truncated ${FUSION_TRUNCATE_READS} < $< > $@.tmp
	mv -f $@.tmp $@

${FUSION_SUBSET_BAM}: ${FUSION_SUBSET_FQ} ${GENOME_FA}
	$(call minimap2_genome_align,${FUSION_SUBSET_FQ},${GENOME_FA},-s 40 -G 350k)

${INTPRIM_READS_FA}: ${BASIC_READS_FA} ${INTPRIM_SITES} ${GENOME_FA}
	@mkdir -p $(dir $@)
	bin/fasta-add-internally-primed ${GENOME_FA} ${INTPRIM_SITES} < $< > $@.tmp
	mv -f $@.tmp $@

${INTPRIM_ALIGN_BAM}: ${INTPRIM_READS_FA} ${GENOME_FA}
	$(call minimap2_genome_align,${INTPRIM_READS_FA},${GENOME_FA},-s 80 -G 200k)

${SEMICANON_READS_FA}: ${BASIC_READS_FA} ${SEMICANON_INTRONS} ${GENOME_FA}
	@mkdir -p $(dir $@)
	bin/add-semicanonical-junction ${GENOME_FA} ${SEMICANON_INTRONS} < $< > $@.tmp
	mv -f $@.tmp $@

${LOWQUAL_ALIGN_BAM}: ${BASIC_ALIGN_BAM} ${LOWQUAL_READS} bin/bam-lower-quality | mkdirs
	bin/bam-lower-quality ${BASIC_ALIGN_BAM} ${LOWQUAL_READS} $@.$$$$.tmp && mv -f $@.$$$$.tmp $@
	samtools index $@

${SEMICANON_ALIGN_BAM}: ${SEMICANON_READS_FA} ${GENOME_FA}
	$(call minimap2_genome_align,${SEMICANON_READS_FA},${GENOME_FA},-s 80 -G 200k)


###
# flair spliceevents
###
spliceevents-tests: test-spliceevents test-spliceevents-extraannot test-spliceevents-outliers test-spliceevents-region test-spliceevents-region-extend \
		test-spliceevents-region-partition test-spliceevents-smallparts test-spliceevents-nopartition test-spliceevents-restart test-spliceevents-compress \
		test-spliceevents-temp-dir test-spliceevents-keep-intermediate-with-temp-dir test-spliceevents-reuse-other-options \
		test-spliceevents-conditions test-spliceevents-stop test-spliceevents-help \
		test-spliceevents-semicanonical test-spliceevents-trust-junctions \
		test-spliceevents-junction-star test-spliceevents-junction-support \
		test-spliceevents-noalign \
		test-spliceevents-lowquality test-spliceevents-quality \
		test-spliceevents-fusionreads test-spliceevents-keep-supplementary

# a rerun with --keep_intermediate and other correction options corrects the samples
# again rather than reading the first run's corrected reads, which are not what this
# run would correct, and gives what a run with nothing to reuse gives
test-spliceevents-reuse-other-options: mkdirs ${BASIC_ALIGN_BAM} ${SPLICEEVENTS_MANIFEST}
	flair spliceevents --manifest $(SPLICEEVENTS_MANIFEST) -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) --keep_intermediate -o $O/$@
	flair spliceevents --manifest $(SPLICEEVENTS_MANIFEST) -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) --keep_intermediate --ss_window 50 -o $O/$@ 2> $O/$@.log
	test $$(grep -c 'from other inputs or options' $O/$@.log) -eq 3
	flair spliceevents --manifest $(SPLICEEVENTS_MANIFEST) -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) --ss_window 50 -o $O/$@-clean
	diff $O/$@-clean.spliceevents.counts.tsv $O/$@.spliceevents.counts.tsv
	diff $O/$@-clean.spliceevents.psi_junc.tsv $O/$@.spliceevents.psi_junc.tsv
	$(call cmp_expect,$@.spliceevents.bed)
	$(call cmp_expect,$@.spliceevents.psi_tot.tsv)
	$(call cmp_expect_named,$@.spliceevents.regions.bed,test-spliceevents.spliceevents.regions.bed)
	$(call cmp_expect,$@.spliceevents.totals.tsv)

# a manifest of the four flair quantify fields: the conditions are written beside the
# counts as the sample info file flair diffexp reads, and the counts are those of the
# same samples named in the two field form (test-spliceevents-outliers)
test-spliceevents-conditions: mkdirs ${SPLICEEVENTS_MULTI_BAMS} $O/spliceevents.conditions.manifest.tsv
	flair spliceevents --manifest $O/spliceevents.conditions.manifest.tsv -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@
	$(call cmp_expect,$@.spliceevents.sample_info.tsv)
	diff $E/test-spliceevents-outliers.spliceevents.counts.tsv $O/$@.spliceevents.counts.tsv
	$(call cmp_expect_named,$@.spliceevents.bed,test-spliceevents-outliers.spliceevents.bed)
	$(call cmp_expect_named,$@.spliceevents.psi_junc.tsv,test-spliceevents-outliers.spliceevents.psi_junc.tsv)
	$(call cmp_expect_named,$@.spliceevents.psi_tot.tsv,test-spliceevents-outliers.spliceevents.psi_tot.tsv)
	$(call cmp_expect_named,$@.spliceevents.regions.bed,test-spliceevents-outliers.spliceevents.regions.bed)
	$(call cmp_expect_named,$@.spliceevents.totals.tsv,test-spliceevents-outliers.spliceevents.totals.tsv)

# a run stopped by a signal sent to the process group, as a terminal and a job
# scheduler send it: the stop is reported once, with no traceback, and the
# temporary files are removed.  The workers take the signal as well as the parent
# and leave the reporting to it.  More threads than partitions, so that a worker is
# waiting for a task when the signal arrives, which is the case that printed a
# traceback for each waiting worker.
test-spliceevents-stop: mkdirs ${BASIC_ALIGN_BAM} ${SPLICEEVENTS_MANIFEST}
	mkdir -p $O/$@.tmp
	setsid flair spliceevents --manifest $(SPLICEEVENTS_MANIFEST) -g ${GENOME_FA} -t 8 -f $(BASIC_ANNOTATION) \
	    --temp_dir $O/$@.tmp -o $O/$@ 2> $O/$@.err & \
	    pid=$$!; \
	    for i in $$(seq 600); do grep -q 'correction 1 of' $O/$@.err && break; sleep 0.05; done; \
	    kill -TERM -$$pid; \
	    ! wait $$pid
	test $$(grep -c 'FlairStopped: stopped by SIGTERM' $O/$@.err) -eq 1
	! grep -q Traceback $O/$@.err
	test -z "$$(ls $O/$@.tmp)"

test-spliceevents-help: mkdirs
	flair spliceevents --help > $O/$@.out
	$(call cmp_expect_help,$@.out)

test-isoalleles-help: mkdirs
	flair isoalleles --help > $O/$@.out
	$(call cmp_expect_help,$@.out)

define spliceevents_diff
	$(call cmp_expect,$(1).spliceevents.bed)
	$(call cmp_expect,$(1).spliceevents.counts.tsv)
	$(call cmp_expect,$(1).spliceevents.psi_junc.tsv)
	$(call cmp_expect,$(1).spliceevents.psi_tot.tsv)
	$(call cmp_expect,$(1).spliceevents.totals.tsv)
	$(call cmp_expect,$(1).spliceevents.regions.bed)
endef

# the same comparisons against another target's expected files
define spliceevents_diff_named
	$(call cmp_expect_named,$(1).spliceevents.bed,$(2).spliceevents.bed)
	$(call cmp_expect_named,$(1).spliceevents.counts.tsv,$(2).spliceevents.counts.tsv)
	$(call cmp_expect_named,$(1).spliceevents.psi_junc.tsv,$(2).spliceevents.psi_junc.tsv)
	$(call cmp_expect_named,$(1).spliceevents.psi_tot.tsv,$(2).spliceevents.psi_tot.tsv)
	$(call cmp_expect_named,$(1).spliceevents.totals.tsv,$(2).spliceevents.totals.tsv)
	$(call cmp_expect_named,$(1).spliceevents.regions.bed,$(2).spliceevents.regions.bed)
endef

##
# junction evidence given to flair spliceevents, which no other target gives it.  The
# reads are the basic ones with five added over the GC-AG intron
# chr12:25205332-25209332 (${SEMICANON_READS_FA}), which intron-prospector calls from
# them with a support of 5 and names GC/AG.  That intron is semi-canonical, so it is
# weak evidence of the five reads' strand unless --trust_junctions is given, and the
# three targets differ in KRAS's tts event, whose reads those five are counted in
# where their strand is not taken from the intron.  test-transcriptome-semicanonical
# and test-transcriptome-noannot-trust-junctions do the same for flair transcriptome.
#
# Each target after the first diffs against the one it differs from by a single
# option and fails if the two results are identical, since a target whose results
# match another's reports coverage that is not there.
##
test-spliceevents-semicanonical: mkdirs ${SEMICANON_ALIGN_BAM} ${SPLICEEVENTS_SEMICANON_MANIFEST}
	intron-prospector --genome-fasta=${GENOME_FA} --intron-bed6=$O/$@.ip_junctions.bed -C 0.0 ${SEMICANON_ALIGN_BAM}
	flair spliceevents --manifest ${SPLICEEVENTS_SEMICANON_MANIFEST} -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) \
	   --junction_bed $O/$@.ip_junctions.bed --junction_support 2 -o $O/$@
	$(call spliceevents_diff,$@)

# the GC-AG intron taken as given, so the five reads keep the + strand it gives them
# and are no longer counted in KRAS's tts event, 180 reads rather than 185
test-spliceevents-trust-junctions: mkdirs ${SEMICANON_ALIGN_BAM} ${SPLICEEVENTS_SEMICANON_MANIFEST}
	intron-prospector --genome-fasta=${GENOME_FA} --intron-bed6=$O/$@.ip_junctions.bed -C 0.0 ${SEMICANON_ALIGN_BAM}
	flair spliceevents --manifest ${SPLICEEVENTS_SEMICANON_MANIFEST} -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) \
	   --junction_bed $O/$@.ip_junctions.bed --junction_support 2 --trust_junctions -o $O/$@
	! diff -q $E/test-spliceevents-semicanonical.spliceevents.counts.tsv $O/$@.spliceevents.counts.tsv > /dev/null
	$(call spliceevents_diff,$@)

# the same junctions as a STAR SJ.out.tab, which is what --junction_star takes.  The
# six result files must be test-spliceevents-semicanonical's: a run that did not read
# the file would correct nothing and give the counts of a run with no junctions, which
# those are not.  --junction_tab, the deprecated name, runs the same file again
test-spliceevents-junction-star: mkdirs ${SEMICANON_ALIGN_BAM} ${SPLICEEVENTS_SEMICANON_MANIFEST} bin/intron-bed-to-star-sj
	intron-prospector --genome-fasta=${GENOME_FA} --intron-bed6=$O/$@.ip_junctions.bed -C 0.0 ${SEMICANON_ALIGN_BAM}
	bin/intron-bed-to-star-sj $O/$@.ip_junctions.bed $O/$@.SJ.out.tab.$$$$.tmp && mv -f $O/$@.SJ.out.tab.$$$$.tmp $O/$@.SJ.out.tab
	flair spliceevents --manifest ${SPLICEEVENTS_SEMICANON_MANIFEST} -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) \
	   --junction_star $O/$@.SJ.out.tab --junction_support 2 -o $O/$@
	$(call spliceevents_diff_named,$@,test-spliceevents-semicanonical)
	flair spliceevents --manifest ${SPLICEEVENTS_SEMICANON_MANIFEST} -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) \
	   --junction_tab $O/$@.SJ.out.tab --junction_support 2 -o $O/$@-deprecated
	diff $O/$@.spliceevents.counts.tsv $O/$@-deprecated.spliceevents.counts.tsv

# a support threshold above the GC-AG intron's 5 reads, which drops the intron that
# --trust_junctions would take the strand from, and the junctions supported by fewer
# reads with it
test-spliceevents-junction-support: mkdirs ${SEMICANON_ALIGN_BAM} ${SPLICEEVENTS_SEMICANON_MANIFEST}
	intron-prospector --genome-fasta=${GENOME_FA} --intron-bed6=$O/$@.ip_junctions.bed -C 0.0 ${SEMICANON_ALIGN_BAM}
	flair spliceevents --manifest ${SPLICEEVENTS_SEMICANON_MANIFEST} -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) \
	   --junction_bed $O/$@.ip_junctions.bed --junction_support 6 --trust_junctions -o $O/$@
	! diff -q $E/test-spliceevents-trust-junctions.spliceevents.counts.tsv $O/$@.spliceevents.counts.tsv > /dev/null
	$(call spliceevents_diff,$@)

test-spliceevents: mkdirs ${BASIC_ALIGN_BAM} ${SPLICEEVENTS_MANIFEST}
	flair spliceevents --manifest $(SPLICEEVENTS_MANIFEST) -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@ --read_discards
	$(call spliceevents_diff,$@)
	$(call cmp_expect,$@.read_usage.tsv)
	$(call cmp_expect,$@.read_discards.tsv)

##
# --keep_supplementary, over two samples: the basic reads, which the events are
# called from, and the fusion reads, which are the only alignments of this data that
# a read has more than one of.  Without the option the fusion sample's 21
# supplementary alignments are dropped at intake; with it they are counted, which
# adds a tss event of DDX5 at chr17:64506289-64503571 and moves the end of one of its
# tts events.  Those alignments are also counted as reads from then on, which
# read_usage.tsv records as a change of unit.
##
test-spliceevents-fusionreads: mkdirs ${BASIC_ALIGN_BAM} ${FUSION3_TEST_BAM} ${SPLICEEVENTS_FUSION_MANIFEST}
	flair spliceevents --manifest ${SPLICEEVENTS_FUSION_MANIFEST} -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@
	$(call spliceevents_diff,$@)
	$(call cmp_expect,$@.read_usage.tsv)

test-spliceevents-keep-supplementary: mkdirs ${BASIC_ALIGN_BAM} ${FUSION3_TEST_BAM} ${SPLICEEVENTS_FUSION_MANIFEST}
	flair spliceevents --manifest ${SPLICEEVENTS_FUSION_MANIFEST} -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) --keep_supplementary -o $O/$@
	! diff -q $E/test-spliceevents-fusionreads.spliceevents.counts.tsv $O/$@.spliceevents.counts.tsv > /dev/null
	$(call spliceevents_diff,$@)
	$(call cmp_expect,$@.read_usage.tsv)

##
# --quality, on the alignments with eight reads lowered to 10.  At the default of 1
# they give test-spliceevents' results byte for byte, which the first target checks,
# so the second target's results differ from those by the option alone: the eight
# reads are dropped at intake and KRAS's events lose them.
##
test-spliceevents-lowquality: mkdirs ${LOWQUAL_ALIGN_BAM} ${SPLICEEVENTS_LOWQUAL_MANIFEST}
	flair spliceevents --manifest ${SPLICEEVENTS_LOWQUAL_MANIFEST} -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@
	$(call spliceevents_diff_named,$@,test-spliceevents)

test-spliceevents-quality: mkdirs ${LOWQUAL_ALIGN_BAM} ${SPLICEEVENTS_LOWQUAL_MANIFEST}
	flair spliceevents --manifest ${SPLICEEVENTS_LOWQUAL_MANIFEST} -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) --quality 30 -o $O/$@
	! diff -q $E/test-spliceevents.spliceevents.counts.tsv $O/$@.spliceevents.counts.tsv > /dev/null
	$(call spliceevents_diff,$@)

# the reads corrected without being aligned to the annotation first, where
# test-spliceevents aligns them: three events are each supported by one read fewer,
# two intron retentions of DDX5 and a tss of ERGIC3.  The diff against
# test-spliceevents fails where the option stops changing the counts
test-spliceevents-noalign: mkdirs ${BASIC_ALIGN_BAM} ${SPLICEEVENTS_MANIFEST}
	flair spliceevents --manifest $(SPLICEEVENTS_MANIFEST) -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) --no_align_to_annot -o $O/$@
	! diff -q $E/test-spliceevents.spliceevents.counts.tsv $O/$@.spliceevents.counts.tsv > /dev/null
	$(call spliceevents_diff,$@)

test-spliceevents-extraannot: mkdirs ${BASIC_ALIGN_BAM} ${SPLICEEVENTS_MANIFEST}
	flair spliceevents --manifest $(SPLICEEVENTS_MANIFEST) -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) --annot_basic $(BASIC_ANNOTATION) -o $O/$@
	$(call spliceevents_diff,$@)

test-spliceevents-outliers: mkdirs ${SPLICEEVENTS_MULTI_BAMS} ${SPLICEEVENTS_MULTI_MANIFEST}
	flair spliceevents --manifest $(SPLICEEVENTS_MULTI_MANIFEST) -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) -o $O/$@
	$(call spliceevents_diff,$@)
	python3 ../src/flair/spliceevents_outliers.py -i $O/$@ -o $O/$@
	$(call cmp_expect,$@.spliceevents.outliers.tsv)
	$(call cmp_expect,$@.spliceevents.outliers.filtered.tsv)
	python3 ../src/flair/spliceevents_outliers.py -i $O/$@ -o $O/$@-psitot --psi tot
	$(call cmp_expect,$@-psitot.spliceevents.outliers.tsv)
	$(call cmp_expect,$@-psitot.spliceevents.outliers.filtered.tsv)

# a region cutting KRAS: of its events, only the exon skip lies inside, and its
# rows are those of the whole-genome run, though many of its reads run past the
# region's end; KRAS's end events, of all its reads, are left out.  A second region,
# without genes, adds nothing
test-spliceevents-region: mkdirs ${BASIC_ALIGN_BAM} ${SPLICEEVENTS_MANIFEST}
	flair spliceevents --manifest $(SPLICEEVENTS_MANIFEST) -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) --region_bed $I/spliceevents.kras_part.bed -o $O/$@
	diff <(grep -F 'es|chr12:25215560-25215436(-)' $E/test-spliceevents.spliceevents.counts.tsv) <(sed 1d $O/$@.spliceevents.counts.tsv)
	diff <(grep -F 'es|chr12:25215560-25215436(-)' $E/test-spliceevents.spliceevents.psi_junc.tsv) <(sed 1d $O/$@.spliceevents.psi_junc.tsv)
	$(call cmp_expect,$@.spliceevents.regions.bed)
	$(call cmp_expect,$@.spliceevents.bed)
	$(call cmp_expect,$@.spliceevents.psi_tot.tsv)
	$(call cmp_expect,$@.spliceevents.totals.tsv)

# a region at KRAS's 5' end: expanding it once over the reads that overlap it reaches
# 25251072, and over the reads that overlap those, 25251120, the whole gene
##
# --region expanded over the reads and transcripts overlapping it: the 17 kb region
# given reaches the 46 kb gene, which spliceevents.regions.bed records, and the exon
# skipping at chr12:25215560-25215436 inside it is reported.  The region was
# chr12:25205001-25205500, which contains no event, so spliceevents.bed was zero bytes
# and the four tables were header lines: any defect reporting no event passed.  An
# event is reported when the region contains its whole span, not merely part of it.
##
test-spliceevents-region-extend: mkdirs ${BASIC_ALIGN_BAM} ${SPLICEEVENTS_MANIFEST}
	flair spliceevents --manifest $(SPLICEEVENTS_MANIFEST) -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) --region=chr12:25209000-25226000 -o $O/$@
	$(call cmp_expect,$@.spliceevents.regions.bed)
	$(call cmp_expect,$@.spliceevents.bed)
	$(call cmp_expect,$@.spliceevents.counts.tsv)
	$(call cmp_expect,$@.spliceevents.psi_junc.tsv)
	$(call cmp_expect,$@.spliceevents.psi_tot.tsv)
	$(call cmp_expect,$@.spliceevents.totals.tsv)

# --region regions, the same as the --region_bed ones of test-spliceevents-region,
# give the region's events whatever --partition_items says, as a region is expanded
# over its reads and transcripts into one cluster
test-spliceevents-region-partition: mkdirs ${BASIC_ALIGN_BAM} ${SPLICEEVENTS_MANIFEST}
	flair spliceevents --manifest $(SPLICEEVENTS_MANIFEST) -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) --region=chr12:25200001-25235000 --region='chr12 60000000 60010000' --partition_items 1 -o $O/$@
	diff <(grep -F 'es|chr12:25215560-25215436(-)' $E/test-spliceevents.spliceevents.counts.tsv) <(sed 1d $O/$@.spliceevents.counts.tsv)
	diff <(grep -F 'es|chr12:25215560-25215436(-)' $E/test-spliceevents.spliceevents.psi_junc.tsv) <(sed 1d $O/$@.spliceevents.psi_junc.tsv)
	$(call cmp_expect,$@.spliceevents.bed)
	$(call cmp_expect,$@.spliceevents.psi_tot.tsv)
	$(call cmp_expect,$@.spliceevents.regions.bed)
	$(call cmp_expect,$@.spliceevents.totals.tsv)

# one partition per cluster of overlapping reads and transcripts, the most a
# chromosome can be cut into, gives the events of the default partitions: no read
# crosses a partition, so where the cuts fall changes nothing
test-spliceevents-smallparts: mkdirs ${BASIC_ALIGN_BAM} ${SPLICEEVENTS_MANIFEST}
	flair spliceevents --manifest $(SPLICEEVENTS_MANIFEST) -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) --partition_items 1 -o $O/$@
	for s in bed counts.tsv psi_junc.tsv psi_tot.tsv totals.tsv; do \
	    diff $E/test-spliceevents.spliceevents.$$s $O/$@.spliceevents.$$s || exit 1; done
	$(call cmp_expect,$@.spliceevents.regions.bed)
	$(call cmp_expect_named,$@.spliceevents.bed,test-spliceevents.spliceevents.bed)
	$(call cmp_expect_named,$@.spliceevents.counts.tsv,test-spliceevents.spliceevents.counts.tsv)
	$(call cmp_expect_named,$@.spliceevents.psi_junc.tsv,test-spliceevents.spliceevents.psi_junc.tsv)
	$(call cmp_expect_named,$@.spliceevents.psi_tot.tsv,test-spliceevents.spliceevents.psi_tot.tsv)
	$(call cmp_expect_named,$@.spliceevents.totals.tsv,test-spliceevents.spliceevents.totals.tsv)

# whole chromosomes, not cut, give the events of the cut ones
test-spliceevents-nopartition: mkdirs ${BASIC_ALIGN_BAM} ${SPLICEEVENTS_MANIFEST}
	flair spliceevents --manifest $(SPLICEEVENTS_MANIFEST) -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) --partition_items 0 -o $O/$@
	for s in bed counts.tsv psi_junc.tsv psi_tot.tsv totals.tsv; do \
	    diff $E/test-spliceevents.spliceevents.$$s $O/$@.spliceevents.$$s || exit 1; done
	$(call cmp_expect_named,$@.spliceevents.bed,test-spliceevents.spliceevents.bed)
	$(call cmp_expect_named,$@.spliceevents.counts.tsv,test-spliceevents.spliceevents.counts.tsv)
	$(call cmp_expect_named,$@.spliceevents.psi_junc.tsv,test-spliceevents.spliceevents.psi_junc.tsv)
	$(call cmp_expect_named,$@.spliceevents.psi_tot.tsv,test-spliceevents.spliceevents.psi_tot.tsv)
	$(call cmp_expect_named,$@.spliceevents.regions.bed,test-spliceevents.spliceevents.regions.bed)
	$(call cmp_expect_named,$@.spliceevents.totals.tsv,test-spliceevents.spliceevents.totals.tsv)

# a rerun with --keep_intermediate corrects only the samples without their corrected
# reads, here the one whose file is removed, and gives the same tables
test-spliceevents-restart: mkdirs ${BASIC_ALIGN_BAM} ${SPLICEEVENTS_MANIFEST}
	rm -rf $O/$@*
	flair spliceevents --manifest $(SPLICEEVENTS_MANIFEST) -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) --keep_intermediate -o $O/$@
	mkdir -p $O/$@.first && cp $O/$@.spliceevents.*.tsv $O/$@.first/
	rm $$(ls $O/$@.intermediate/*/*.read_chains.tsv | head -1)
	flair --log-level DEBUG spliceevents --manifest $(SPLICEEVENTS_MANIFEST) -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) --keep_intermediate -o $O/$@ 2> $O/$@.log
	test $$(grep -c 'reads to the annotated transcripts' $O/$@.log) -eq 1
	for f in $O/$@.first/*.tsv; do diff $$f $O/$@.$$(basename $$f | sed 's/^$@\.//') || exit 1; done
	$(call cmp_expect_named,$@.spliceevents.bed,test-spliceevents.spliceevents.bed)
	$(call cmp_expect_named,$@.spliceevents.counts.tsv,test-spliceevents.spliceevents.counts.tsv)
	$(call cmp_expect_named,$@.spliceevents.psi_junc.tsv,test-spliceevents.spliceevents.psi_junc.tsv)
	$(call cmp_expect_named,$@.spliceevents.psi_tot.tsv,test-spliceevents.spliceevents.psi_tot.tsv)
	$(call cmp_expect_named,$@.spliceevents.regions.bed,test-spliceevents.spliceevents.regions.bed)
	$(call cmp_expect_named,$@.spliceevents.totals.tsv,test-spliceevents.spliceevents.totals.tsv)

# --temp_dir contains the run's own directory, which is removed at the end, and nothing
# is written beside the output; the events are those of a run using $TMPDIR
test-spliceevents-temp-dir: mkdirs ${BASIC_ALIGN_BAM} ${SPLICEEVENTS_MANIFEST}
	mkdir -p $O/$@.tmp
	flair spliceevents --manifest $(SPLICEEVENTS_MANIFEST) -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) --temp_dir $O/$@.tmp -o $O/$@
	diff $E/test-spliceevents.spliceevents.counts.tsv $O/$@.spliceevents.counts.tsv
	test -z "$$(ls $O/$@.tmp)"
	test ! -e $O/$@.intermediate
	$(call cmp_expect_named,$@.spliceevents.bed,test-spliceevents.spliceevents.bed)
	$(call cmp_expect_named,$@.spliceevents.psi_junc.tsv,test-spliceevents.spliceevents.psi_junc.tsv)
	$(call cmp_expect_named,$@.spliceevents.psi_tot.tsv,test-spliceevents.spliceevents.psi_tot.tsv)
	$(call cmp_expect_named,$@.spliceevents.regions.bed,test-spliceevents.spliceevents.regions.bed)
	$(call cmp_expect_named,$@.spliceevents.totals.tsv,test-spliceevents.spliceevents.totals.tsv)

# the files kept are beside the output, so --temp_dir, which is accepted with it,
# names a directory they are not in and the run says so
test-spliceevents-keep-intermediate-with-temp-dir: mkdirs ${BASIC_ALIGN_BAM} ${SPLICEEVENTS_MANIFEST}
	mkdir -p $O/$@.tmp
	flair spliceevents --manifest $(SPLICEEVENTS_MANIFEST) -g ${GENOME_FA} -t 4 -f $(BASIC_ANNOTATION) --keep_intermediate --temp_dir $O/$@.tmp -o $O/$@ > $O/$@.out 2>&1
	grep -q -- 'so --temp_dir is not used' $O/$@.out
	test -d $O/$@.intermediate
	test -z "$$(ls $O/$@.tmp)" 
	$(call cmp_expect_named,$@.spliceevents.bed,test-spliceevents.spliceevents.bed)
	$(call cmp_expect_named,$@.spliceevents.counts.tsv,test-spliceevents.spliceevents.counts.tsv)
	$(call cmp_expect_named,$@.spliceevents.psi_junc.tsv,test-spliceevents.spliceevents.psi_junc.tsv)
	$(call cmp_expect_named,$@.spliceevents.psi_tot.tsv,test-spliceevents.spliceevents.psi_tot.tsv)
	$(call cmp_expect_named,$@.spliceevents.regions.bed,test-spliceevents.spliceevents.regions.bed)
	$(call cmp_expect_named,$@.spliceevents.totals.tsv,test-spliceevents.spliceevents.totals.tsv)

$O/spliceevents.s%.bam: ${BASIC_ALIGN_BAM}
	samtools view -b -s $*.6 -o $@ $<
	samtools index $@

$O/spliceevents.%.bam: $I/spliceevents.%.reads.txt ${BASIC_ALIGN_BAM}
	samtools view -b -N $< -o $@ ${BASIC_ALIGN_BAM}
	samtools index $@


##
# flair_partition command
##
partition-tests: test-partition-basic test-partition-adjacent test-partition-min-reads \
	test-partition-sam test-partition-region test-partition-region-opt

test-partition-basic: mkdirs
	flair_partition --threads=2 --log-level=info --bed=input/partition.test.bed $O/$@.ranges.bed >& $O/$@.out
	$(call cmp_expect,$@.ranges.bed)
	$(call cmp_expect_log,$@.out)

# merge adjacent partitions
test-partition-adjacent: mkdirs
	flair_partition --threads=2 --part_merge_dist=10000 --log-level=info --bed=input/partition.test.bed $O/$@.ranges.bed >& $O/$@.out
	$(call cmp_expect,$@.ranges.bed)
	$(call cmp_expect_log,$@.out)

# minimum reads per partition
test-partition-min-reads: mkdirs
	flair_partition --threads=2 --min_partition_items=3  --log-level=info --bed=input/partition.test.bed $O/$@.ranges.bed >& $O/$@.out
	$(call cmp_expect,$@.ranges.bed)
	$(call cmp_expect_log,$@.out)

# --region_bed grows each region over the items reaching it, so the partitions are
# those of the whole input that the regions fall in
test-partition-region: mkdirs
	flair_partition --threads=2 --log-level=info --bed=input/partition.test.bed --region_bed=input/partition.region.bed \
	    $O/$@.ranges.bed >& $O/$@.out
	$(call cmp_expect,$@.ranges.bed)
	$(call cmp_expect_log,$@.out)

# --region, in either coordinate form, gives the partitions of the same --region_bed
# regions, so the comparison is with that test's expected files
test-partition-region-opt: mkdirs
	flair_partition --threads=2 --log-level=info --bed=input/partition.test.bed \
	    --region=chr19:368001-368100 --region='chr6 74285000 74285100' \
	    $O/$@.ranges.bed >& $O/$@.out
	diff $E/test-partition-region.ranges.bed $O/$@.ranges.bed
	sed -i -r -e 's/^[0-9]{4}-[0-9]{2}-[0-9]{2} [0-9]{2}:[0-9]{2}:[0-9]{2} //' $O/$@.out
	diff $E/test-partition-region.out $O/$@.out

# with bed, sam, and gtf
test-partition-sam: mkdirs
	flair_partition --threads=2 --log-level=info --bed=input/partition.test.bed --bam=input/tiny.sam --gtf=input/seg1.gencode_v47.gtf \
	    $O/$@.ranges.bed >& $O/$@.out
	$(call cmp_expect,$@.ranges.bed)
	$(call cmp_expect_log,$@.out)

##
# library tests with pytest.  test_flair_partition.py reads the basic alignment
# BAM, so a parallel run after `make clean' must not start pytest before
# test-alignments has built it.
##
lib-tests: mkdirs ${BASIC_ALIGN_BAM}
	${PYTEST_CMD} .

##
# build test input files
##

##
# The generated inputs under ${TI}.  They do not vary by python version, so runs
# in separate output directories share them and must build them first with `make
# test-inputs': two runs creating the same genome at once would corrupt it.  A
# new ${TI} file belongs in this list.
##
TEST_INPUT_FILES = ${GENOME_FA} ${REFSEQ_GENOME_FA} ${ONECHROM_GENOME_FA} ${BGZIP_GENOME_FA} \
	${COMBINE_BEDS_GZ} \
	${TI}/basic.annotation.gtf.gz ${TI}/basic.counts_matrix.diffexp.tsv.gz \
	${TI}/basic.counts_matrix.diffsplice.tsv.gz ${TI}/basic.isoforms.diffsplice.bed.gz \
	${TI}/basic.shortread_junctions.tab.gz ${TI}/test-collapse-annot.isoforms.bed.gz \
	${TI}/test-quantify.isoforms.counts.tsv.gz ${TI}/hyphen.counts.tsv

test-inputs: ${TEST_INPUT_FILES}

CHROM_URL = https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes

# The chromosomes are downloaded and joined in a directory of their own, and the
# genome and its index are moved into place complete, so that two runs that both
# find the genome missing cannot write over each other's partial files.
${GENOME_FA}:
	@mkdir -p $(dir $@)
	tmpdir=$$(mktemp -d $(dir $@)/genome.XXXXXX) \
	    && (cd $$tmpdir && wget -nv ${CHROM_URL}/chr12.fa.gz ${CHROM_URL}/chr17.fa.gz ${CHROM_URL}/chr20.fa.gz) \
	    && zcat $$tmpdir/chr12.fa.gz $$tmpdir/chr17.fa.gz $$tmpdir/chr20.fa.gz > $$tmpdir/genome.fa \
	    && samtools faidx $$tmpdir/genome.fa \
	    && mv -f $$tmpdir/genome.fa.fai $@.fai \
	    && mv -f $$tmpdir/genome.fa $@ \
	    && rm -rf $$tmpdir

# one sequence, re-wrapped at 50 bases so it can be indexed
${REFSEQ_GENOME_FA}: ${GENOME_FA}
	sed -e 's/^>chr12$$/>NC_000012.12/' -e 's/^>chr17$$/>NC_000017.11/' -e 's/^>chr20$$/>NC_000020.11/' ${GENOME_FA} > $@.$$$$.tmp && mv -f $@.$$$$.tmp $@
	samtools faidx $@

${ONECHROM_GENOME_FA}: ${GENOME_FA}
	awk 'BEGIN {print ">chr12_17_20"} /^>/ {next} {buf = buf $$0; while (length(buf) >= 50) {print substr(buf, 1, 50); buf = substr(buf, 51)}} END {if (buf != "") print buf}' ${GENOME_FA} > $@.$$$$.tmp && mv -f $@.$$$$.tmp $@
	samtools faidx $@

${TOME_OUT_FA}: | mkdirs
	cp $E/test-transcriptome.isoforms.fa $@

${TOME_OUT_FAI}: ${TOME_OUT_FA}
	samtools faidx --output $@ $<

$O/%.genome_aligned.bam: $I/%.fa ${GENOME_FA} | mkdirs
	minimap2 -ax splice --secondary=no ${GENOME_FA} $< | samtools view -hb - | samtools sort - > $@.tmp.bam
	mv -f $@.tmp.bam $@
	samtools index $@

##
# test hub (work in progress)
# 
#  make hub-check huburl=https://hgwdev.gi.ucsc.edu/~markd/flair/flair-mddev/test/hub/hub.txt
##
HG38_CHROMS = https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chromAlias.bb

TEST_TRANSCRIPTOME_MUTANT_SPLICE_BB = $O/test-transcriptome-mutant-splice.isoforms.bb
TEST_TRANSCRIPTOME_SEG1_BB =  $O/test-transcriptome-seg1.isoforms.bb

test-hub:  ${KRAS_MUT_SPLICE_BB} ${KRAS_MUT_SPLICE_SJ_BB} ${TEST_TRANSCRIPTOME_MUTANT_SPLICE_BB} \
	${TEST_TRANSCRIPTOME_SEG1_BB}

$O/%.bb: $O/%.bed
	bedToBigBed -sort -sizesIsChromAliasBb $< ${HG38_CHROMS} $@

$O/%.sj.bb: $I/%.sj.bed
	@mkdir -p $O
	bedToBigBed -sort -type=bed6 -sizesIsChromAliasBb $< ${HG38_CHROMS} $@

$O/%.bb: $I/%.bed
	@mkdir -p $O
	bedToBigBed -sort -sizesIsChromAliasBb $< ${HG38_CHROMS} $@

hub-check: test-hub
	@[ -n "${huburl}" ] || { echo "Error: huburl= must be specified on the commad line"; exit 1; }
	hubCheck ${huburl}

mkdirs:
	@mkdir -p $O

clean:
	rm -rf $O __pycache__
	rm -rf [0-9a-f]*-[0-9a-f]*-[0-9a-f]*-[0-9a-f]*-[0-9a-f]*

real-clean : clean
	rm -rf ${TI}

##
# Compression: every subcommand run with -z, its outputs compared against the
# expected files of its plain test
##

test-transcriptome-compress: mkdirs ${BASIC_ALIGN_BAM} ${TI}/basic.annotation.gtf.gz ${TI}/basic.shortread_junctions.tab.gz
	flair -z transcriptome -b ${BASIC_ALIGN_BAM} -g ${GENOME_FA} --junction_star ${TI}/basic.shortread_junctions.tab.gz \
	   -t 4 -f ${TI}/basic.annotation.gtf.gz -o $O/$@ --sample_name test-transcriptome --generate_map
	$(call cmp_expect_gz,$@.isoforms.bed,test-transcriptome.isoforms.bed)
	$(call cmp_expect_gz,$@.isoforms.gtf,test-transcriptome.isoforms.gtf)
	$(call cmp_expect_gz,$@.isoforms.fa,test-transcriptome.isoforms.fa)
	$(call cmp_expect_gz,$@.isoforms.read.map.tsv,test-transcriptome.isoforms.read.map.tsv)
	$(call cmp_expect_gz,$@.regions.bed,test-transcriptome.regions.bed)
	$(call check_fasta_indexable,$@.isoforms.fa)

test-spliceevents-compress: mkdirs ${BASIC_ALIGN_BAM} test-spliceevents \
		$O/spliceevents.manifest.tsv.gz ${TI}/basic.annotation.gtf.gz
	flair -z spliceevents --manifest $O/spliceevents.manifest.tsv.gz -g ${GENOME_FA} -t 4 \
	   -f ${TI}/basic.annotation.gtf.gz -o $O/$@
	$(call cmp_expect_gz_as,$@.spliceevents.counts.tsv,test-spliceevents.spliceevents.counts.tsv)
	$(call cmp_expect_gz_as,$@.spliceevents.totals.tsv,test-spliceevents.spliceevents.totals.tsv)
	$(call cmp_expect_gz_as,$@.spliceevents.bed,test-spliceevents.spliceevents.bed)
	$(call cmp_expect_gz_as,$@.spliceevents.psi_junc.tsv,test-spliceevents.spliceevents.psi_junc.tsv)
	$(call cmp_expect_gz_as,$@.spliceevents.psi_tot.tsv,test-spliceevents.spliceevents.psi_tot.tsv)

