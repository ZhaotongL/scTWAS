#' Extract per-gene SCTransform-derived quantities
#'
#' Given a Seurat object with an SCT assay, compute gene-specific SCTransform
#' mean/variance and weights, plus Pearson residuals.
#'
#' @param sct_obj A Seurat object (already SCTransformed).
#' @param gene A gene name present in the object.
#'
#' @return A list with raw_counts, weights, mu_mle, seq_depths, pearson_res,
#'   mu_mat, theta, min_var.
#' @keywords internal
extract_sct_data <- function(sct_obj, gene) {
  if (!requireNamespace("Seurat", quietly = TRUE)) {
    stop("Package 'Seurat' is required to use `extract_sct_data()`.", call. = FALSE)
  }

  SCTres <- Seurat::SCTResults(sct_obj, slot = "feature.attributes")
  if (!(gene %in% rownames(SCTres))) {
    stop(sprintf("Gene '%s' not found in SCT feature.attributes.", gene), call. = FALSE)
  }
  SCTres <- SCTres[match(gene, rownames(SCTres)), , drop = FALSE]

  cell_attr <- Seurat::SCTResults(sct_obj, slot = "cell.attributes")
  mu_mle <- exp(SCTres$`(Intercept)`)
  seq_depths <- as.numeric(cell_attr$umi)

  mu_mat <- outer(mu_mle, seq_depths)
  sigma_sq_mat <- mu_mat + mu_mat^2 / SCTres$theta

  counts_sub <- sct_obj[["RNA"]]$counts[match(gene, rownames(sct_obj[["RNA"]]$counts)), , drop = TRUE]
  counts_sub <- as.numeric(counts_sub)

  min_var <- Seurat::SCTResults(sct_obj, slot = "arguments")$set_min_var
  sigma_sq_mat_th <- sigma_sq_mat
  sigma_sq_mat_th[sigma_sq_mat_th < min_var] <- min_var

  sct_res_th <- (counts_sub - mu_mat) / sqrt(sigma_sq_mat_th)

  # preserve cell names
  nms <- colnames(sct_obj[["RNA"]]$counts)
  names(counts_sub) <- names(mu_mat) <- names(seq_depths) <- names(sct_res_th) <- nms
  names(sigma_sq_mat_th) <- nms

  list(
    raw_counts  = counts_sub,
    weights     = 1 / sqrt(sigma_sq_mat_th),
    mu_mle      = as.numeric(mu_mle),
    seq_depths  = seq_depths,
    pearson_res = sct_res_th,
    mu_mat      = mu_mat,
    theta       = as.numeric(SCTres$theta),
    min_var     = as.numeric(min_var)
  )
}

#' Build the phenotype table used by PRWGT training
#' @param sct_res Output of `extract_sct_data()`.
#' @return data.frame with standard columns used downstream.
#' @keywords internal
.build_pheno_from_sct <- function(sct_res) {
  data.frame(
    FID = 0,
    IID = names(sct_res$pearson_res),
    pr  = as.numeric(sct_res$pearson_res),
    rc  = as.numeric(sct_res$raw_counts),
    rc_w = as.numeric(sct_res$raw_counts) * as.numeric(sct_res$weights),
    w   = as.numeric(sct_res$weights),
    s   = as.numeric(sct_res$seq_depths),
    theta = as.numeric(sct_res$theta),
    min_var = as.numeric(sct_res$min_var),
    stringsAsFactors = FALSE
  )
}
