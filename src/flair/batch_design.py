"""Whether the batch of each sample can be modelled alongside its condition.

Both differential subcommands fit ~ condition + batch, which DESeq2 and DRIMSeq
estimate only when that design matrix is of full rank.  Counting conditions and
batches does not determine it: batches nested inside one condition, and a batch of
its own for every sample, both give as many condition and batch combinations as
there are samples, and neither design can be fitted.  The rank of the design matrix
is the condition itself, so that is what is computed here, coded as R's model.matrix
codes it: an intercept, then one column per level but the first of each factor.
"""
# imported after flair, which sets OPENBLAS_NUM_THREADS
import numpy as np


def _factor_columns(values):
    "one column per level but the first, levels in sorted order as model.matrix takes them"
    levels = sorted(set(values))[1:]
    return [[1.0 if value == level else 0.0 for value in values] for level in levels]


def design_matrix(conditions, batches):
    "the ~ condition + batch design matrix of these samples, one row per sample"
    columns = ([[1.0] * len(conditions)] + _factor_columns(conditions)
               + _factor_columns(batches))
    return np.asarray(columns, dtype=float).T


def batch_is_estimable(conditions, batches):
    """whether ~ condition + batch can be fitted for these samples: they are in more
    than one batch and the design matrix columns are linearly independent"""
    if len(set(batches)) < 2:
        return False
    design = design_matrix(conditions, batches)
    return np.linalg.matrix_rank(design) == design.shape[1]
