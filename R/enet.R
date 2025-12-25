#' Fit elastic net / lasso weights with optional unpenalized covariates
#'
#' monomorphic SNPs are removed; covariates can be
#' included with penalty.factor = 0; genotype weights are returned with length equal
#' to ncol(genos) (including monomorphic SNPs as 0).
#'
#' @param genos Numeric matrix (N x P), typically already standardized.
#' @param pheno Numeric vector/matrix (length N).
#' @param covar Optional numeric matrix (N x C).
#' @param intercept Logical; passed to glmnet.
#' @param alpha Elastic net mixing parameter. alpha=1 is lasso.
#' @param nfolds Number of folds for cv.glmnet.
#'
#' @return list(eff_wgt, intercept, fit)
#' @keywords internal
fit_enet_weights <- function(genos, pheno, covar = NULL, intercept = FALSE, alpha = 0.5, nfolds = 5) {
  genos <- as.matrix(genos)
  pheno <- as.matrix(pheno)

  eff_wgt <- matrix(0, ncol = 1, nrow = ncol(genos))

  sds <- apply(genos, 2, stats::sd)
  keep <- sds != 0 & !is.na(sds)

  if (is.null(covar)) {
    X <- genos[, keep, drop = FALSE]
    penalty <- rep(1, ncol(X))
  } else {
    covar <- as.matrix(covar)
    X <- cbind(covar, genos[, keep, drop = FALSE])
    penalty <- c(rep(0, ncol(covar)), rep(1, sum(keep)))
  }

  fit <- glmnet::cv.glmnet(
    x = X, y = pheno,
    alpha = alpha,
    nfolds = nfolds,
    intercept = intercept,
    standardize = FALSE,
    penalty.factor = penalty
  )

  b <- as.matrix(stats::coef(fit, s = "lambda.min"))

  if (is.null(covar)) {
    # coef includes intercept row even if intercept=FALSE (as 0)
    eff_wgt[keep] <- b[-1, , drop = FALSE]
    intercept_coef <- NULL
  } else {
    # [Intercept] + C covariates + P_kept SNPs
    eff_wgt[keep] <- b[-(1:(ncol(covar) + 1)), , drop = FALSE]
    # "intercept" here refers to the coefficient of the first covariate column,
    # mirroring the legacy script (where that column is 1*s*w).
    intercept_coef <- as.numeric(b[2, 1])
  }

  list(eff_wgt = eff_wgt, intercept = intercept_coef, fit = fit)
}
