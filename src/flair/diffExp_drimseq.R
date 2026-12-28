library(argparse)
library(methods)
library(DRIMSeq)
library(BiocParallel)
# quit(status=1): an error handler that only prints leaves Rscript exiting 0, so
# every failure here was invisible to flair and the run looked like it finished
options(error = function() {traceback(2); quit(status = 1, save = "no")})
source(file.path(dirname(sub("^--file=", "",
                            grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))),
                 "tsv_io.R"))

# CommandLine
parse_args <- function() {
  parser <- ArgumentParser(description='run DRIMSeq for flair_diffExp')
  
  parser$add_argument("--condition_a", required=TRUE, help='Reference condition; fold changes are relative to this.')
  parser$add_argument("--condition_b", required=TRUE, help='Condition compared against condition_a.')
  parser$add_argument("--matrix", required=TRUE, help='Input count files.')
  parser$add_argument("--out_prefix", required=TRUE,
                      help='Write result tables as <out_prefix>.<name>.')
  parser$add_argument("--workdir", required=TRUE,
                      help='Directory for the unfiltered tables and other intermediates.')
  parser$add_argument("--prefix", required=TRUE, help='Specify file prefix.')
  parser$add_argument("--formula", required=TRUE, help='Formula design matrix.')
  parser$add_argument("--threads", type="integer", default=4, help='Number of threads for running DRIM-Seq. BBPARAM')
  # the same four dmFilter thresholds diffSplice_drimSeq.R exposes; they were inline
  # here, so the same analysis was tunable in one module and fixed in the other
  parser$add_argument('--min_samps_gene_expr', type="integer", default=6, help='Minimum number of samples expressing a gene (6).')
  parser$add_argument('--min_samps_feature_expr', type="integer", default=3, help='Minimum number of samples expressing a feature (3).')
  parser$add_argument('--min_gene_expr', type="integer", default=15, help='Minimum number of reads covering a gene (15).')
  parser$add_argument('--min_feature_expr', type="integer", default=5, help='Minimum number of reads covering a feature (5).')
  parser$add_argument("--compress", action="store_true", default=FALSE, help='Compress the output tables with gzip.')
  parser$add_argument("--unreported", default=NULL,
                      help='File of feature ids, one a line, counted in their gene but left out of the results, as flair spliceevents other rows.')
  
  args <- parser$parse_args()
  return(args)
}

main <- function() {
  args <- parse_args()
  
  out_prefix <- args$out_prefix
  condition_a <- args$condition_a
  condition_b <- args$condition_b
  matrix <- args$matrix
  prefix <- args$prefix
  formula <- args$formula
  threads <- args$threads
  
  rundrimseq(out_prefix, args$workdir, condition_a, condition_b, matrix, prefix, formula, threads,
             args$min_samps_gene_expr, args$min_samps_feature_expr, args$min_gene_expr,
             args$min_feature_expr, args$compress, args$unreported)
}

name_proportion_columns <- function(res, sample_ids) {
  # proportions() builds its columns with data.frame, which rewrites a sample id
  # containing anything outside [A-Za-z0-9._], so the result was headed by names that
  # are in no other file of the run.  The columns are the samples given to dmDSdata, in
  # that order, between the two id columns and the four test columns
  names(res)[seq(3, ncol(res) - 4)] <- sample_ids
  res
}

rundrimseq <- function(out_prefix, workdir, condition_a, condition_b, matrix, prefix, formula, threads,
                       min_samps_gene_expr, min_samps_feature_expr, min_gene_expr, min_feature_expr,
                       compress, unreported = NULL) {
  cat(sprintf('input file: %s\n', matrix), file=stderr())
  
  # create output working directory if it doesn't exist

  
  resOut <- tsvCompressedPath(file.path(workdir, sprintf("%s_%s_v_%s_results.tsv", prefix, condition_a, condition_b)), compress)
  cleanOut <- tsvCompressedPath(sprintf("%s.%s_%s_v_%s.tsv", out_prefix, prefix, condition_a, condition_b), compress)
  
  # Import data
  quantDF <- read.table(matrix, header=TRUE, sep='\t', row.names=1, check.names=FALSE)
  formulaDF <- read.table(formula, header=TRUE, sep="\t", check.names=FALSE)
  
  samples <- formulaDF
  data <- dmDSdata(counts = quantDF, samples = samples)
  
  # DRIMSEQ part
  if ("batch" %in% names(formulaDF)) {
    batch <- samples$batch
  }
  condition <- samples$condition
  
  
  filtered <- dmFilter(data, min_samps_gene_expr = min_samps_gene_expr, min_samps_feature_expr = min_samps_feature_expr,
                       min_gene_expr = min_gene_expr, min_feature_expr = min_feature_expr)
  
  # condition_a is the reference, so the reported fold change has the direction the output
  # file name states.  Without this, condition is a character column and model.matrix
  # orders its levels alphabetically
  filtered_samples <- samples(filtered)
  filtered_samples$condition <- relevel(factor(filtered_samples$condition), ref=condition_a)

  if ("batch" %in% names(formulaDF)) {
    design_full <- model.matrix(~ condition + batch, data = filtered_samples)
  } else {
    design_full <- model.matrix(~ condition, data = filtered_samples)
  }
  
  set.seed(123)

  d <- dmPrecision(filtered, design = design_full, BPPARAM=MulticoreParam(threads))
  d <- dmFit(d, design = design_full, verbose = 1, BPPARAM=MulticoreParam(threads))
  
  contrast <- colnames(design_full)[2]
  
  d <- dmTest(d, coef = contrast, verbose = 1, BPPARAM=MulticoreParam(threads))
  res <- merge(proportions(d), results(d, level="feature"), by=c("feature_id","gene_id"))
  res <- name_proportion_columns(res, samples$sample_id)
  # features that are part of their gene's total, but not themselves an alternative to
  # test.  DRIMSeq adjusted its p-values over every feature it fitted, these included,
  # so the adjustment is taken again over the features that are reported
  if (!is.null(unreported) && file.size(unreported) > 0) {
    res <- res[!(res$feature_id %in% readLines(unreported)),]
    res$adj_pvalue <- p.adjust(res$pvalue, method="BH")
  }
  
  # Write raw output
  tsvWriteTable(res, resOut, row.names=FALSE)

  # Order by adjusted p-value and keep only significant
  res <- res[order(res[,"adj_pvalue"]),]
  res <- subset(res, adj_pvalue <= 0.05)
  
  # Final data preparation for output
  # check.names=FALSE: data.frame would apply make.names to the sample columns
  # name_proportion_columns has just put back, rewriting them again
  fina <- ncol(res) - 4
  outdf <- data.frame(res[1:2], round(res[3:fina],3), lr = round(res[["lr"]],2), adj_pvalue = signif(res[["adj_pvalue"]],3),
                      check.names=FALSE)
  
  tsvWriteTable(outdf, cleanOut, row.names=FALSE)
}

main()
