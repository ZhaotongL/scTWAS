#' Train scTWAS elastic net weights using Seurat SCT output
#'
#' This function subsets genotypes to the SCT sample set (via PLINK),
#' reads and standardizes genotypes (via plink2R),
#' then iteratively fits elastic-net weights with cross-validation
#' and re-weighting based on SCT model variance.
#'
#' @param bfile Path prefix to PLINK bed/bim/fam (without extension).
#' @param sctobj A Seurat object or a path to an .rds containing a Seurat object created by SCTransform().
#' @param gene Gene symbol to extract from SCT results.
#' @param qcovar Optional path to quantitative covariates file in PLINK format
#'   (FID IID cov1 cov2 ...).
#' @param out_prefix Optional output prefix; if provided, results can be saved via
#'   `save_sctwas_fit()`.
#' @param tmp_prefix Prefix for temporary PLINK recode output.
#' @param plink_bin Path to PLINK executable (default "plink" on PATH).
#' @param crossval Number of CV folds (default is 5). Set to 0 to skip CV (still fits weights).
#' @param niter Number of scTWAS re-weighting iterations (default is 10).
#' @param alpha Elastic-net mixing parameter (0<alpha<=1). alpha=1 is lasso. Default is 0.5.
#' @param nfold_glmnet Folds for cv.glmnet (internal to each fold fit).
#' @param seed Random seed.
#' @param verbose 0/1/2 verbosity.
#' @param keep_tmp Whether to keep temporary PLINK files.
#'
#' @return A list containing `wgt_matrix`, `snps`, `cv_performance`, `intercept`,
#'   and metadata.
#' @export
train_sctwas <- function(
    bfile,
    sctobj,
    gene,
    qcovar = NULL,
    out_prefix = NULL,
    tmp_prefix = tempfile("sctwas_"),
    plink_bin = "plink",
    crossval = 5,
    niter = 10,
    alpha = 0.5,
    nfold_glmnet = 5,
    seed = 1,
    verbose = 1,
    keep_tmp = FALSE
) {
  # checks
  stopifnot(is.character(bfile), length(bfile) == 1)
  .check_file_exists(paste0(bfile, ".bed"), "PLINK .bed file")
  .check_file_exists(paste0(bfile, ".bim"), "PLINK .bim file")
  .check_file_exists(paste0(bfile, ".fam"), "PLINK .fam file")
  if (!is.null(qcovar)) .check_file_exists(qcovar, "qcovar")
  .check_plink(plink_bin)

  # load SCT object
  if (is.character(sctobj)) {
    .check_file_exists(sctobj, "sctobj")
    sctobj <- readRDS(sctobj)
  }
  sct_res <- extract_sct_data(sctobj, gene)
  pheno_sct <- .build_pheno_from_sct(sct_res)

  # intersect with genotype fam
  fam <- .read_fam(bfile)
  m <- .match_by_iid(fam, pheno_sct, 2, 2)
  fam <- fam[m$keep, , drop = FALSE]
  pheno_sct <- pheno_sct[m$map, , drop = FALSE]

  if (nrow(fam) == 0) stop("No overlapping samples between PLINK .fam and SCT object.", call. = FALSE)
  if (verbose >= 1) message(sprintf("Matched %d samples between genotypes and SCT.", nrow(fam)))

  # load covariates (optional) and align to fam order
  pheno_covar <- fam[, c(1, 2, 6), drop = FALSE]
  covar_mat <- NULL
  if (!is.null(qcovar)) {
    qc <- utils::read.table(qcovar, as.is = TRUE, header = TRUE)
    m2 <- .match_by_fidiid(fam, qc, 1, 2, 1, 2)
    fam <- fam[m2$keep, , drop = FALSE]
    pheno_sct <- pheno_sct[m2$keep, , drop = FALSE]
    qc <- qc[m2$map, , drop = FALSE]
    if (ncol(qc) > 2) {
      covar_mat <- .scale_with_na(qc[, -(1:2), drop = FALSE])
    }
    if (verbose >= 1) message(sprintf("Loaded %d quantitative covariates.", max(0, ncol(qc) - 2)))
  }

  # keep file for plink subsetting
  keep_file <- paste0(tmp_prefix, ".keep")
  utils::write.table(
    data.frame(FID = fam[, 1], IID = fam[, 2]),
    file = keep_file, quote = FALSE, row.names = FALSE, col.names = FALSE
  )

  # recode to tmp plink prefix (subset to matched samples)
  if (verbose >= 1) message("Subsetting genotypes with PLINK...")
  .plink_recode_keep(bfile, keep_file, tmp_prefix, plink_bin = plink_bin, quiet = (verbose < 2))

  # read in genotypes
  if (verbose >= 1) message("Reading & standardizing genotypes...")
  genos <- .read_and_scale_plink(tmp_prefix, impute = "avg")
  N <- nrow(genos$bed)
  P <- ncol(genos$bed)
  if (verbose >= 1) message(sprintf("Loaded %d samples and %d SNPs.", N, P))

  # align SCT to genos$fam order
  fam2 <- genos$fam[, c(1, 2, 6), drop = FALSE]
  m4 <- .match_by_iid(fam2, pheno_sct, 2, 2)
  if (!all(m4$keep)) {
    fam2 <- fam2[m4$keep, , drop = FALSE]
    genos$bed <- genos$bed[m4$keep, , drop = FALSE]
  }
  pheno_sct <- pheno_sct[m4$map, , drop = FALSE]
  if (!is.null(covar_mat)) covar_mat <- covar_mat[m4$keep, , drop = FALSE]

  # cross-validation folds
  if (crossval < 0) stop("crossval must be >= 0.", call. = FALSE)
  if (crossval == 1) stop("crossval=1 is invalid. Use 0 to skip CV or >=2.", call. = FALSE)
  if (crossval > N) stop("crossval cannot exceed sample size.", call. = FALSE)

  set.seed(seed)
  sample_idx <- sample.int(N)
  folds <- if (crossval == 0) rep(1, N) else cut(seq_len(N), breaks = crossval, labels = FALSE)

  # outputs
  cv_performance <- matrix(NA_real_, nrow = 2, ncol = niter,
                           dimnames = list(c("rsq", "pval"), as.character(seq_len(niter))))
  wgt_matrix <- matrix(0, nrow = nrow(genos$bim), ncol = niter,
                       dimnames = list(genos$bim[, 2], as.character(seq_len(niter))))
  intercept <- rep(NA_real_, niter)

  # iterative procedure
  for (j in seq_len(niter)) {
    if (verbose >= 1) message(sprintf("Iteration %d / %d", j, niter))

    cv_calls <- rep(NA_real_, N)
    new_mean <- rep(NA_real_, N)

    if (crossval > 0) {
      set.seed(seed + 100 + j)
      # set.seed(123) you can use this for reproducibility in the paper
      for (i in seq_len(crossval)) {
        idx_test <- which(folds == i)
        idx_train <- setdiff(seq_len(N), idx_test)

        g_train <- genos$bed[sample_idx[idx_train], , drop = FALSE]
        g_test  <- genos$bed[sample_idx[idx_test], , drop = FALSE]

        s_train <- pheno_sct[sample_idx[idx_train], "s"]
        w_train <- pheno_sct[sample_idx[idx_train], "w"]
        y_train <- pheno_sct[sample_idx[idx_train], "rc_w"]

        # covariate design for training
        cov_train <- cbind(1 * s_train * w_train)
        if (!is.null(covar_mat)) {
            cov_train <- cbind(cov_train, covar_mat[sample_idx[idx_train], , drop = FALSE] * (s_train * w_train))
          }

        fit <- fit_enet_weights(
          genos = g_train * (s_train * w_train),
          pheno = as.matrix(y_train),
          covar = cov_train,
          alpha = alpha,
          intercept = FALSE,
          nfolds = nfold_glmnet
        )
        wgt <- fit$eff_wgt
        wgt[is.na(wgt)] <- 0
        a <- fit$intercept

        # prediction on test fold: (genos * s) %*% wgt
        s_test <- pheno_sct[sample_idx[idx_test], "s"]
        cv_calls[sample_idx[idx_test]] <- as.numeric((g_test * s_test) %*% wgt)

        # compute new_mean used for re-weighting
        if (!is.null(covar_mat)) {
          # coefficients for scaled covariates start after: intercept + first covariate (1*s*w)
          b <- as.matrix(stats::coef(fit$fit, s = "lambda.min"))
          # (Intercept) row is 1; cov_train columns start at row 2
          # covariate coefficients for covar_mat are rows 3:(2 + ncol(covar_mat))
          beta_covar <- NULL
          if (!is.null(covar_mat)) {
            beta_covar <- b[3:(2 + ncol(covar_mat)), 1, drop = FALSE]
          }
          new_mean[sample_idx[idx_test]] <- a +
            as.numeric(g_test %*% wgt) +
            if (!is.null(beta_covar)) as.numeric(covar_mat[sample_idx[idx_test], , drop = FALSE] %*% beta_covar) else 0
        } else {
          new_mean[sample_idx[idx_test]] <- a + as.numeric(g_test %*% wgt)
        }
      }

      # CV performance: weighted regression, mirroring the script
      if (!is.na(stats::sd(cv_calls)) && stats::sd(cv_calls) != 0) {
        reg1 <- summary(stats::lm(pheno_sct[sample_idx, "rc"] ~ pheno_sct[sample_idx, "s"] + cv_calls[sample_idx] - 1,
                                  weights = pheno_sct[sample_idx, "w"]^2))
        reg2 <- summary(stats::lm(pheno_sct[sample_idx, "rc"] - reg1$coefficients[1, 1] * pheno_sct[sample_idx, "s"] ~ cv_calls[sample_idx] - 1,
                                  weights = pheno_sct[sample_idx, "w"]^2))
        cv_performance[1, j] <- reg2$adj.r.squared
        cv_performance[2, j] <- reg2$coefficients[1, 4]
      }
    }

    # Fit weights on full data using current weights
    s_all <- pheno_sct[, "s"]
    w_all <- pheno_sct[, "w"]
    y_all <- pheno_sct[, "rc_w"]

    cov_all <- cbind(1 * s_all * w_all)
    if (!is.null(covar_mat)) cov_all <- cbind(cov_all, covar_mat * (s_all * w_all))

    # set.seed(1) # you can add this for reproducibility in the paper
    fit_all <- fit_enet_weights(
      genos = genos$bed * (s_all * w_all),
      pheno = as.matrix(y_all),
      covar = cov_all,
      alpha = alpha,
      intercept = FALSE,
      nfolds = nfold_glmnet
    )
    wgt_matrix[, j] <- fit_all$eff_wgt
    intercept[j] <- fit_all$intercept

    # update SCT weights (re-weighting)
    if (crossval == 0 || anyNA(new_mean)) {
      # if CV skipped, approximate new_mean using full fit
      if (!is.null(covar_mat)) {
        b <- as.matrix(stats::coef(fit_all$fit, s = "lambda.min"))
        beta_covar <- b[3:(2 + ncol(covar_mat)), 1, drop = FALSE]
        new_mean <- intercept[j] + as.numeric(genos$bed %*% fit_all$eff_wgt) +
          as.numeric(covar_mat %*% beta_covar)
      } else {
        new_mean <- intercept[j] + as.numeric(genos$bed %*% fit_all$eff_wgt)
      }
    }

    new_mu <- pheno_sct[sample_idx, "s"] * new_mean[sample_idx]
    theta <- pheno_sct$theta[1]
    min_var <- pheno_sct$min_var[1]
    new_var <- new_mu + new_mu^2 / theta
    new_var[new_var < min_var] <- min_var
    new_w <- 1 / sqrt(new_var)

    pheno_sct$w[sample_idx] <- new_w
    pheno_sct$rc_w[sample_idx] <- pheno_sct$rc[sample_idx] * new_w
  }

  # cleanup
  if (!keep_tmp) {
    # remove any files starting with tmp_prefix
    tmp_glob <- paste0(tmp_prefix, ".*")
    suppressWarnings(file.remove(Sys.glob(tmp_glob)))
    suppressWarnings(file.remove(keep_file))
  }

  fit <- list(
    wgt_matrix = wgt_matrix,
    snps = genos$bim,
    cv_performance = cv_performance,
    intercept = intercept,
    N = N,
    P = P,
    meta = list(
      bfile = bfile,
      gene = gene,
      alpha = alpha,
      crossval = crossval,
      niter = niter,
      nfold_glmnet = nfold_glmnet,
      plink_bin = plink_bin
    )
  )

  if (!is.null(out_prefix)) {
    # auto-save;
    save_sctwas_fit(fit = fit, out_prefix = out_prefix, format = c("RDat"))
    attr(fit, "out_prefix") <- out_prefix
  }

  fit
}
