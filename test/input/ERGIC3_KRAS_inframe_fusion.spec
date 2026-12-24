# An in-frame ERGIC3--KRAS fusion, for bin/fastq-make-inframe-fusion: CHROM STRAND
# followed by the exons 5' to 3' along the transcript, 1-based and inclusive.
#
# ERGIC3 on chr20 +, 60 bases of 5' UTR before its start codon, then its first two CDS
# exons: 159 coding bases, a multiple of 3, so the frame continues into KRAS.
chr20 + 35542038-35542185,35542323-35542393
# KRAS on chr12 -, four CDS exons, the last extended 150 bases into the 3' UTR so the ORF
# reaches a stop codon.
chr12 - 25227234-25227412,25225614-25225773,25215444-25215560,25209648-25209911
