#!/usr/bin/env Rscript

library(argparse)
library(DRIMSeq)
library(data.table)
suppressWarnings(library(BiocParallel))
# quit(status=1): an error handler that only prints leaves Rscript exiting 0, so
# every failure here was invisible to flair and the run looked like it finished
options(error = function() {traceback(2); quit(status = 1, save = "no")})
source(file.path(dirname(sub("^--file=", "",
                            grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))),
                 "tsv_io.R"))

# Function to parse command-line arguments
parse_arguments <- function() {
  parser <- ArgumentParser(description = 'run dirmSeq')
  parser$add_argument("--matrix", required=TRUE, help="Input DRIM-Seq formatted count files.")
  parser$add_argument("--workdir", required=TRUE,
                      help="Directory for the unfiltered tables and other intermediates.")
  parser$add_argument("--prefix", required=TRUE, help="Specify file prefix.")
  parser$add_argument('--min_samps_gene_expr', type="integer", default=6, help="Minimum number of samples expressing event inclusion/exclusion (6).")
  parser$add_argument('--min_samps_feature_expr', type="integer", default=3, help="Minimum number of samples expressing the inclusion of an event (3).")
  parser$add_argument('--min_gene_expr', type="integer", default=15, help="Minimum number of reads covering an event inclusion/exclusion (15).")
  parser$add_argument('--min_feature_expr', type="integer", default=5, help="Minimum number of reads covering an event inclusion (5).")
  parser$add_argument("--threads", type="integer", default=4, help="Number of threads for running DRIM-Seq.")
  parser$add_argument('--batch', action='store_true', default=FALSE, help="If specified, batch correction will be performed.")
  parser$add_argument('--condition_a', required=TRUE, help="Reference condition; the comparison is condition_b against this.")
  parser$add_argument("--compress", action="store_true", default=FALSE, help="Compress the output tables with gzip.")
  parser$add_argument('--condition_b', required=TRUE, help="Condition compared against condition_a.")
  parser$add_argument("--formula", required=TRUE, help="TSV of sample_id, condition and batch, one row per matrix sample column.")
  return(parser$parse_args())
}

# Function to run DRIMSeq
run_DRIMSeq <- function(args) {
  cat('Input file:', args$matrix, "\n", file=stderr())

  # Create output working directory if it doesn't exist
  workdir <- args$workdir

  # The condition and batch of each sample come from the formula file rather than
  # from the matrix column names, which contain only the sample id.
  formulaDF <- tsvFread(args$formula, colClasses="character")
  formulaDF <- formulaDF[condition %in% c(args$condition_a, args$condition_b)]

  if (nrow(formulaDF) == 0) {
    stop(sprintf(paste('neither condition %s nor %s is in the condition column of %s, which flair diffsplice',
                       'writes from the sample info it checked them against;',
                       'this is a bug, please report it'),
                 args$condition_a, args$condition_b, args$formula))
  }

  # Read counts and prepare the quantification data frame
  quantDF <- tsvFread(args$matrix)
  # formulaDF$sample_id, not samples: the matrix used to keep every sample column
  # while the pseudocount loop below covered only the selected ones, so the counts
  # passed to dmDSdata were inflated in some columns and not others
  quantDF <- quantDF[, c("feature_id", "coordinate", formulaDF$sample_id, "isoform_ids"), with=FALSE]
  setnames(quantDF, "coordinate", "gene_id")

  # Add pseudocount
  for (sample in formulaDF$sample_id) {
    quantDF[, eval(sample) := .SD[[sample]] + 1, .SDcols = sample]
  }

  # Convert data.table to data.frame for DRIMSeq compatibility
  sample_df <- as.data.frame(formulaDF)
  count_df <- as.data.frame(quantDF)

  # Initialize and filter data
  data <- dmDSdata(counts = count_df, samples = sample_df)
  filtered <- dmFilter(data, min_samps_gene_expr = args$min_samps_gene_expr, min_samps_feature_expr = args$min_samps_feature_expr, min_gene_expr = args$min_gene_expr, min_feature_expr = args$min_feature_expr)

  # condition_a is the reference, so the reported fold change has the direction the
  # output file name states.  Without this, condition is a character column and
  # model.matrix orders its levels alphabetically
  filtered_samples <- samples(filtered)
  filtered_samples$condition <- relevel(factor(filtered_samples$condition), ref=args$condition_a)

  # Design matrix and fitting
  design_full <- if (args$batch) {
    model.matrix(~ condition + batch, data = filtered_samples)
  } else {
    model.matrix(~ condition, data = filtered_samples)
  }

  set.seed(123)
  BPPARAM <- MulticoreParam(workers = args$threads)
  d <- dmPrecision(filtered, design = design_full, BPPARAM = BPPARAM)
  d <- dmFit(d, design = design_full, verbose = 1, BPPARAM = BPPARAM)

  # Perform the differential test
  contrast <- grep("condition", colnames(design_full), value=TRUE)
  d <- dmTest(d, coef = contrast, verbose = 1, BPPARAM = BPPARAM)

  # Capture results.  Every fitted feature is written, with its unadjusted p-value:
  # DRIMSeq is run once per event type, so the adj_pvalue it reports here is corrected
  # within one type, and flair diffsplice corrects over the four types together
  res <- merge(proportions(d), results(d, level = "feature"), by=c("feature_id", "gene_id"))
  # proportions() builds its columns with data.frame, which rewrites a sample id
  # containing anything outside [A-Za-z0-9._].  The columns are the samples given to
  # dmDSdata, in that order, between the two id columns and the four test columns
  names(res)[seq(3, ncol(res) - 4)] <- formulaDF$sample_id
  res_out_path <- tsvCompressedPath(file.path(workdir, sprintf("%s_%s_v_%s_drimseq_results.tsv", args$prefix, args$condition_a, args$condition_b)), args$compress)
  tsvWriteTable(res, res_out_path, row.names=FALSE)

  return(res_out_path)
}

# Main function, runs the tests in order
main <- function() {
  args <- parse_arguments()
  # invisible: Rscript prints the value of the last expression, so the result path
  # was written to stdout, where the run's own output goes
  invisible(run_DRIMSeq(args))
}

main()
