library(DESeq2)
library(ggplot2)
library(qqman)
library(argparse)
# quit(status=1): an error handler that only prints leaves Rscript exiting 0, so
# every failure here was invisible to flair and the run looked like it finished
options(error = function() {traceback(2); quit(status = 1, save = "no")})
source(file.path(dirname(sub("^--file=", "",
                            grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))),
                 "tsv_io.R"))

# Function for parsing command line arguments
parse_arguments <- function() {
  parser <- ArgumentParser(description = 'run DESeq2 for flair_diffExp')

  parser$add_argument("--condition_a", required = TRUE, help = "Reference condition; fold changes are relative to this.")
  parser$add_argument("--condition_b", required = TRUE, help = "Condition compared against condition_a.")
  parser$add_argument("--matrix", required = TRUE, help = "Input count files.")
  parser$add_argument("--out_prefix", required = TRUE,
                      help = "Write result tables as <out_prefix>.<name>.")
  parser$add_argument("--workdir", required = TRUE,
                      help = "Directory for the unfiltered tables and other intermediates.")
  parser$add_argument("--prefix", required = TRUE, help = "Specify file prefix.")
  parser$add_argument("--id_column", required = TRUE,
                      help = "Name of the first column of the result table, gene_id or isoform_id.")
  parser$add_argument("--formula", required = TRUE, help = "Formula design matrix.")
  parser$add_argument("--compress", action = "store_true", default = FALSE,
                      help = "Compress the output tables with gzip.")

  args <- parser$parse_args()
  return(args)
}

# Function to read a counts matrix without renaming its sample columns
read_counts <- function(matrixFile) {
  read.table(matrixFile, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
}

# Function giving the name DESeq2 fitted the comparison under.  model.matrix builds
# the design matrix column names with make.names, so a condition name containing
# anything outside [A-Za-z0-9._] (MCF-7, A-549) is spelled differently in
# resultsNames than in the sample info, and results() stopped with "subscript
# contains invalid names" after DESeq had fitted
coefficient_name <- function(dds, condition_a, condition_b) {
  name <- paste0("condition_", make.names(condition_b), "_vs_", make.names(condition_a))
  if (!(name %in% resultsNames(dds))) {
    stop(sprintf(paste("DESeq2 fitted no coefficient %s for conditions %s and %s; it fitted: %s.",
                       "flair diffexp selects the two conditions, so this is a bug; please report it"),
                 name, condition_a, condition_b, paste(resultsNames(dds), collapse = ", ")))
  }
  name
}

# Function to check that the counts columns and the formula rows name the same samples
check_sample_names <- function(countData, colData, matrixFile, formulaFile) {
  if (!identical(colnames(countData), rownames(colData))) {
    stop(sprintf(paste("sample columns of %s do not match the rows of %s.",
                       "Counts columns: %s. Formula rows: %s.",
                       "Both are written by flair diffexp, so this is a bug; please report it."),
                 matrixFile, formulaFile,
                 paste(colnames(countData), collapse = ", "),
                 paste(rownames(colData), collapse = ", ")))
  }
}

# Function to run DESeq2 and save results
run_deseq_analysis <- function(args) {
  out_prefix <- args$out_prefix
  condition_a <- args$condition_a
  condition_b <- args$condition_b
  prefix <- args$prefix
  matrixFile <- args$matrix
  formulaFile <- args$formula
  
  workdir <- args$workdir
  
  lfcOut <- tsvCompressedPath(file.path(workdir, sprintf("%s_%s_v_%s_results_shrinkage.tsv", prefix, condition_a, condition_b)), args$compress)
  resOut <- tsvCompressedPath(file.path(workdir, sprintf("%s_%s_v_%s_results.tsv", prefix, condition_a, condition_b)), args$compress)
  cleanOut <- tsvCompressedPath(sprintf("%s.%s_%s_v_%s.tsv", out_prefix, prefix, condition_a, condition_b), args$compress)
  
  # check.names=FALSE: make.names() rewrites a sample column whose name contains
  # anything but letters, digits, dot and underscore, or that starts with a digit.
  # The formula matrix row names are never rewritten, so the two stopped matching
  # and SummarizedExperiment rejected the assay
  countData <- read_counts(matrixFile)
  colData <- read.table(formulaFile, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
  check_sample_names(countData, colData, matrixFile, formulaFile)
  
  design <- if ("batch" %in% colnames(colData)) {
    ~ condition + batch
  } else {
    ~ condition
  }
  
  dds <- DESeqDataSetFromMatrix(countData = countData, colData = colData, design = design)
  dds$condition <- relevel(dds$condition, ref=condition_a)
  dds <- DESeq(dds)
  name <- coefficient_name(dds, condition_a, condition_b)

  res <- results(dds, name = name)
  resLFC <- lfcShrink(dds, coef = name)
  tsvWriteTable(as.data.frame(res), resOut)
  tsvWriteTable(as.data.frame(resLFC), lfcOut)
  
  resLFC <- na.omit(resLFC[order(resLFC$padj), ])
  resLFC <- as.data.frame(resLFC[resLFC$padj < 0.05, ])
  outdf <- data.frame(rownames(resLFC), round(resLFC[, 1:3], 2), signif(resLFC[, 4:5], 3))
  names(outdf)[1] <- args$id_column
  tsvWriteTable(outdf, cleanOut, row.names = FALSE)
  
  return(dds)
}

# Function for plotting results
plot_results <- function(dds, args) {
  condition_a <- args$condition_a
  condition_b <- args$condition_b
  prefix <- args$prefix
  out_prefix <- args$out_prefix
  matrixFile <- args$matrix

  qcOut <- sprintf("%s.%s_QCplots_%s_v_%s.pdf", out_prefix, prefix, condition_a, condition_b)
  # written to a temporary file beside it and renamed when it is complete, so a
  # failed run leaves no partial PDF
  qcTmp <- paste0(qcOut, ".tmp.", Sys.getpid())

  pdf(qcTmp)

  # the named coefficient, as the results table uses: bare results(dds) takes the last
  # coefficient in resultsNames, which is the batch term once batch is in the design
  name <- coefficient_name(dds, condition_a, condition_b)
  plotMA(results(dds, name = name), ylim = c(-3, 3),
         main = sprintf("MA-plot: %s vs %s", condition_b, condition_a))
  plotDispEsts(dds, main = "Dispersion Estimates")

  nsub <- min(nrow(read_counts(matrixFile)), 1000)
  # a warning, not a stop: run_deseq_analysis has already written this prefix's result
  # tables and flair runs this script once per prefix, so stopping here left the run
  # with the gene tables and no isoform ones
  vsd <- tryCatch({
    vst(dds, nsub = nsub, blind = FALSE)
  }, error = function(e) {
    warning(sprintf(paste('no PCA plot in %s: the variance stabilizing transformation failed',
                          'where DESeq2 and the other QC plots succeeded: %s.',
                          'This is usually too few genes in the counts matrix'),
                    qcOut, conditionMessage(e)), call. = FALSE, immediate. = TRUE)
    NULL
  })
  if (is.null(vsd)) {
    dev.off()
    file.rename(qcTmp, qcOut)
    return(invisible(NULL))
  }

  colData <- read.table(args$formula, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
  pcaData <- plotPCA(vsd, intgroup = if ("batch" %in% colnames(colData)) c("condition", "batch") else "condition", returnData = TRUE)
  percentVar <- attr(pcaData, "percentVar")
  
  x_label <- sprintf("PC1: %.1f%% variance", percentVar[1] * 100)
  y_label <- sprintf("PC2: %.1f%% variance", percentVar[2] * 100)
  
  plot <- ggplot(pcaData, aes(x = PC1, y = PC2, color = condition)) +
    geom_point(size = 3) +
    xlab(x_label) +
    ylab(y_label) +
    theme_classic()

  if ("batch" %in% colnames(colData)) {
    plot <- plot + aes(shape = batch)
  }
  
  print(plot)
  
  dev.off()
  file.rename(qcTmp, qcOut)
}

# Main function to handle the workflow
main <- function() {
  args <- parse_arguments()
  dds <- run_deseq_analysis(args)
  # invisible: Rscript prints the value of the last expression, so file.rename's TRUE
  # was written to stdout, where the run's own output goes
  invisible(plot_results(dds, args))
}

main()
