#' Stage 2 TWAS using GWAS Z-scores, precomputed weights, and an LD reference panel
#'
#' This function mirrors the logic of FUSION stage 2:
#' - Reads GWAS summary stats (must include SNP, A1, A2, Z)
#' - Reads an LD reference panel (PLINK bed/bim/fam) for one chromosome via plink2R
#' - Aligns/allele-flips Z-scores to LD reference; removes strand-ambiguous SNPs
#' - For each weight RDat file: aligns SNPs, imputes missing Z via LD, computes TWAS Z/P
#' - Reports 3 model strategies: first / max / converge
#'
#' @param sumstats Either a data.frame or a path to a tab-delimited file with headers.
#'   Required columns: SNP, A1, A2, Z.
#' @param weights Either a data.frame or a path to a tab-delimited file with headers.
#'   Required columns: WGT, ID, CHR, P0, P1. Optional: PANEL.
#' @param weights_dir Directory containing the weight RDat files referenced by weights$WGT.
#' @param ref_ld_chr Prefix to LD reference plink files. We suggest analyzing by chromosomes (e.g. "/path/ldref_chr").
#'   The function reads ref_ld_chr via plink2R::read_plink().
#' @param chr Chromosome to analyze (single chromosome).
#' @param out Optional output path (tsv). If provided, writes results; MHC written to paste0(out,".MHC")
#' @param max_impute Maximum fraction of missing SNP Z allowed per gene (default 0.5).
#' @param min_r2pred Minimum average LD-imputation r2 at weight SNPs (default 0.7).
#' @param impute_ld_diag Ridge term added to LD matrix during imputation (default 0.1).
#' @param verbose Verbosity level (0/1).
#'
#' @return A data.frame of results (same columns as your script output table).
#' @export
twas_stage2_sumstats <- function(
    sumstats,
    weights,
    weights_dir,
    ref_ld_chr,
    chr,
    out = NULL,
    max_impute = 0.5,
    min_r2pred = 0.7,
    impute_ld_diag = 0.1,
    verbose = 1
) {
  if (!requireNamespace("plink2R", quietly = TRUE)) {
    stop("plink2R is required. Install it first.")
  }

  # ---- helpers ----
  .make_v7 <- function(snp, a1, a2) {
    a1 <- toupper(a1); a2 <- toupper(a2)
    swap <- a1 > a2
    a1o <- ifelse(swap, a2, a1)
    a2o <- ifelse(swap, a1, a2)
    paste0(snp, ":", a1o, ":", a2o)
  }

  .allele_qc <- function(a1, a2, ref1, ref2) {
    a1 <- toupper(a1); a2 <- toupper(a2)
    ref1 <- toupper(ref1); ref2 <- toupper(ref2)

    flip_base <- function(x) {
      y <- x
      y[x == "A"] <- "T"
      y[x == "T"] <- "A"
      y[x == "G"] <- "C"
      y[x == "C"] <- "G"
      y
    }
    flip1 <- flip_base(ref1)
    flip2 <- flip_base(ref2)

    keep <- !((a1=="A" & a2=="T") | (a1=="T" & a2=="A") | (a1=="C" & a2=="G") | (a1=="G" & a2=="C"))
    keep[a1 %in% c("A","T","G","C") == FALSE] <- FALSE
    keep[a2 %in% c("A","T","G","C") == FALSE] <- FALSE

    flip <- (a1 == ref2 & a2 == ref1) | (a1 == flip2 & a2 == flip1)
    list(keep = keep, flip = flip)
  }

  .read_df_or_path <- function(x) {
    if (is.data.frame(x)) return(x)
    if (!is.character(x) || length(x) != 1) stop("Input must be a data.frame or a single file path.")
    utils::read.table(x, header = TRUE, as.is = TRUE)
  }

  .load_weight_rdat <- function(path) {
    e <- new.env(parent = emptyenv())
    load(path, envir = e)
    # expected objects: wgt.matrix, snps, cv.performance; optional: hsq
    if (!exists("wgt.matrix", envir = e) || !exists("snps", envir = e) || !exists("cv.performance", envir = e)) {
      stop("Weight file missing required objects (wgt.matrix, snps, cv.performance): ", path)
    }
    list(
      wgt.matrix = get("wgt.matrix", envir = e),
      snps = get("snps", envir = e),
      cv.performance = get("cv.performance", envir = e)
    )
  }

  # ---- load inputs ----
  sumstat <- .read_df_or_path(sumstats)
  wgtlist <- .read_df_or_path(weights)

  req_sum <- c("SNP","A1","A2","Z")
  if (!all(req_sum %in% names(sumstat))) stop("sumstats must contain columns: ", paste(req_sum, collapse=", "))
  req_wgt <- c("WGT","ID","CHR","P0","P1")
  if (!all(req_wgt %in% names(wgtlist))) stop("weights must contain columns: ", paste(req_wgt, collapse=", "))

  wgtlist <- wgtlist[as.character(wgtlist$CHR) == as.character(chr), , drop = FALSE]
  if (nrow(wgtlist) == 0) stop("No weight entries found for chr=", chr)

  # ---- load LD reference (one chr) ----
  # ld_prefix <- paste0(ref_ld_chr, chr)
  ld_prefix <- ref_ld_chr
  genos <- plink2R::read_plink(ld_prefix, impute = "avg")

  # ---- align sumstats to LD reference ----
  sumstat <- sumstat[sumstat$SNP %in% genos$bim$V2, , drop = FALSE]
  genos$bim$V7 <- .make_v7(genos$bim$V2, genos$bim$V5, genos$bim$V6)
  sumstat$V7 <- .make_v7(sumstat$SNP, sumstat$A1, sumstat$A2)

  m <- match(genos$bim$V7, sumstat$V7)
  sum_missing <- is.na(m)

  # Reorder sumstat to match bim (NA rows allowed)
  sum_aligned <- sumstat[m, , drop = FALSE]
  # fill missing
  sum_aligned$SNP <- genos$bim$V2
  sum_aligned$A1[sum_missing] <- genos$bim$V5[sum_missing]
  sum_aligned$A2[sum_missing] <- genos$bim$V6[sum_missing]
  sum_aligned$Z[sum_missing]  <- NA_real_
  sum_aligned$V7 <- genos$bim$V7

  qc0 <- .allele_qc(sum_aligned$A1, sum_aligned$A2, genos$bim$V5, genos$bim$V6)
  # flip Z where needed
  sum_aligned$Z[qc0$flip] <- -1 * sum_aligned$Z[qc0$flip]
  sum_aligned$A1[qc0$flip] <- genos$bim$V5[qc0$flip]
  sum_aligned$A2[qc0$flip] <- genos$bim$V6[qc0$flip]

  # remove strand ambiguous
  if (sum(!qc0$keep) > 0) {
    keep <- qc0$keep
    genos$bim <- genos$bim[keep, , drop = FALSE]
    genos$bed <- genos$bed[, keep, drop = FALSE]
    sum_aligned <- sum_aligned[keep, , drop = FALSE]
  }

  # ---- prepare output table (same schema as your script) ----
  N <- nrow(wgtlist)
  out.tbl <- data.frame(
    PANEL = rep(NA, N), FILE = character(N), ID = as.character(wgtlist$ID),
    CHR = as.numeric(wgtlist$CHR), P0 = as.character(wgtlist$P0), P1 = as.character(wgtlist$P1),
    BEST.GWAS.ID = character(N), BEST.GWAS.Z = rep(NA_real_, N),
    NSNP = rep(NA_real_, N),
    NWGT = rep(NA_real_, N), MODELCV.R2 = character(N), MODELCV.PV = character(N),
    TWAS.Z = rep(NA_real_, N), TWAS.P = rep(NA_real_, N),
    NWGT_max = rep(NA_real_, N), MODELCV.R2_max = character(N), MODELCV.PV_max = character(N),
    TWAS.Z_max = rep(NA_real_, N), TWAS.P_max = rep(NA_real_, N),
    NWGT_converge = rep(NA_real_, N), MODELCV.R2_converge = character(N), MODELCV.PV_converge = character(N),
    TWAS.Z_converge = rep(NA_real_, N), TWAS.P_converge = rep(NA_real_, N),
    converge = rep(NA_real_, N),
    stringsAsFactors = FALSE
  )
  if ("PANEL" %in% names(wgtlist)) out.tbl$PANEL <- wgtlist$PANEL

  FAIL.ctr <- 0L

  # ---- iterate weight files ----
  for (w in seq_len(N)) {
    wgt.file <- file.path(weights_dir, as.character(wgtlist$WGT[w]))
    out.tbl$FILE[w] <- wgt.file

    if (verbose >= 1) message("[", w, "/", N, "] ", wgtlist$ID[w])

    cur.FAIL.base <- FALSE

    wobj <- .load_weight_rdat(wgt.file)
    wgt.matrix <- as.matrix(wobj$wgt.matrix)
    snps <- wobj$snps
    cv.performance <- as.matrix(wobj$cv.performance)

    # make sure CV colnames align to wgt.matrix colnames (as in your script)
    colnames(cv.performance) <- colnames(wgt.matrix)

    # fill NA weights with 0
    wgt.matrix[is.na(wgt.matrix)] <- 0
    niter <- ncol(wgt.matrix)
    # convergence flag
    converge_flag <- -9
    if (ncol(cv.performance) >= niter && nrow(cv.performance) >= 1) {
      d <- abs(cv.performance[1,niter] - cv.performance[1,niter-1]) <= 1e-3
      if (is.na(d)) converge_flag <- -9 else if (d) converge_flag <- 1 else converge_flag <- 0
    }
    out.tbl$converge[w] <- converge_flag

    # Build V7 for weight SNPs
    snps$V7 <- .make_v7(snps$V2, snps$V5, snps$V6)

    # match weight SNPs to LD reference SNPs
    m1 <- match(snps$V7, genos$bim$V7)
    keep <- !is.na(m1)
    snps <- snps[keep, , drop = FALSE]
    wgt.matrix <- wgt.matrix[keep, , drop = FALSE]
    if (nrow(snps) == 0) {
      if (verbose >= 1) message("  WARNING: no overlapping SNPs; skipping gene.")
      FAIL.ctr <- FAIL.ctr + 1L
      next
    }

    cur.bim <- genos$bim[m1[keep], , drop = FALSE]
    cur.genos <- scale(genos$bed[, m1[keep], drop = FALSE])

    # allele flip weights if needed
    qc1 <- .allele_qc(snps$V5, snps$V6, cur.bim$V5, cur.bim$V6)
    wgt.matrix[qc1$flip, ] <- -1 * wgt.matrix[qc1$flip, , drop = FALSE]

    # match to aligned summary stats (already aligned to genos$bim)
    m2 <- match(cur.bim$V7, sum_aligned$V7)
    cur.Z <- sum_aligned$Z[m2]

    row.rsq <- which(rownames(cv.performance) == "rsq")
    row.pval <- which(rownames(cv.performance) == "pval")

    if (all(is.na(cv.performance[1, ]))) {
      if (verbose >= 1) message("  WARNING: no predictive model in weights; skipping.")
      FAIL.ctr <- FAIL.ctr + 1L
      next
    }

    # compute LD + optionally impute missing Z
    IMPUTE <- FALSE
    cur.LD <- NULL
    all.r2pred <- rep(1, length(cur.Z))

    if (length(cur.Z) == 0) {
      cur.FAIL.base <- TRUE
      out.tbl$NSNP[w] <- NA
    } else {
      cur.LD <- crossprod(cur.genos) / (nrow(cur.genos) - 1)
      out.tbl$NSNP[w] <- nrow(cur.LD)

      cur.miss <- is.na(cur.Z)
      if (sum(cur.miss) != 0) {
        if (sum(!cur.miss) == 0) {
          cur.FAIL.base <- TRUE
          if (verbose >= 1) message("  WARNING: no overlapping GWAS Z; skipping.")
        } else if (mean(cur.miss) > max_impute) {
          cur.FAIL.base <- TRUE
          if (verbose >= 1) message("  WARNING: too many missing GWAS Z; skipping.")
        } else {
          IMPUTE <- TRUE
          A <- cur.LD[!cur.miss, !cur.miss, drop = FALSE] + impute_ld_diag * diag(sum(!cur.miss))
          B <- cur.LD[cur.miss, !cur.miss, drop = FALSE]
          cur.wgt <- B %*% solve(A)
          cur.impz <- cur.wgt %*% cur.Z[!cur.miss]
          cur.r2pred <- diag(cur.wgt %*% cur.LD[!cur.miss, !cur.miss, drop = FALSE] %*% t(cur.wgt))
          cur.Z[cur.miss] <- as.numeric(cur.impz) / sqrt(cur.r2pred)

          all.r2pred[cur.miss] <- cur.r2pred
          if (any(is.na(all.r2pred))) {
            cur.FAIL.base <- TRUE
            if (verbose >= 1) message("  WARNING: missing Z could not be imputed; skipping.")
          }
        }
      }
    }



    # best GWAS SNP among overlapping
    if (!cur.FAIL.base && length(cur.Z) > 0 && any(!is.na(cur.Z))) {
      topgwas <- which.max(cur.Z^2)
      out.tbl$BEST.GWAS.ID[w] <- snps[topgwas, 2]
      out.tbl$BEST.GWAS.Z[w]  <- cur.Z[topgwas]
    } else {
      out.tbl$BEST.GWAS.ID[w] <- NA
      out.tbl$BEST.GWAS.Z[w]  <- NA
    }

    # ---- per-model evaluation (first / max / converge) ----
    model_list <- c("max","first","converge")

    for (mod in model_list) {
      cur.FAIL <- cur.FAIL.base

      mod.best <- NA_integer_
      if (mod == "first") {
        mod.best <- 1
      } else if (mod == "converge") {
        mod.best <- niter
      } else if (mod == "max") {
        if (length(row.pval) == 0) {
          mod.best <- 1
        } else {
          pv <- cv.performance[row.pval, , drop = FALSE]
          mod.best <- which.min(apply(pv, 2, min, na.rm = TRUE))
        }
      }

      if (is.na(mod.best) || mod.best < 1 || mod.best > ncol(wgt.matrix)) cur.FAIL <- TRUE
      if (!cur.FAIL && is.na(cv.performance[1, mod.best])) cur.FAIL <- TRUE
      if (!cur.FAIL && sum(wgt.matrix[, mod.best] != 0) == 0) cur.FAIL <- TRUE

      if (!cur.FAIL && IMPUTE) {
        w_nonzero <- wgt.matrix[, mod.best] != 0
        if (mean(all.r2pred[w_nonzero]) < min_r2pred) cur.FAIL <- TRUE
      }

      cur.twas <- NA_real_
      cur.nwgt <- NA_real_
      cur.r2txt <- ""
      cur.pvtxt <- ""

      if (!cur.FAIL) {
        cur.twasz <- as.numeric(crossprod(wgt.matrix[, mod.best], cur.Z))
        cur.twasr2pred <- as.numeric(t(wgt.matrix[, mod.best]) %*% cur.LD %*% wgt.matrix[, mod.best])
        if (is.finite(cur.twasr2pred) && cur.twasr2pred > 0) {
          cur.twas <- cur.twasz / sqrt(cur.twasr2pred)
          cur.nwgt <- sum(wgt.matrix[, mod.best] != 0)
        } else {
          cur.FAIL <- TRUE
        }
      }

      # format CV strings (matches your output style)
      if (length(row.rsq) > 0) cur.r2txt <- paste(format(unique(cv.performance[row.rsq, mod.best]), digits = 2, trim = TRUE), collapse = ",")
      if (length(row.pval) > 0) cur.pvtxt <- paste(format(unique(cv.performance[row.pval, mod.best]), digits = 2, trim = TRUE), collapse = ",")

      if (mod == "first") {
        out.tbl$MODELCV.R2[w] <- cur.r2txt
        out.tbl$MODELCV.PV[w] <- cur.pvtxt
        out.tbl$NWGT[w] <- cur.nwgt
        out.tbl$TWAS.Z[w] <- if (!cur.FAIL) cur.twas else NA_real_
        out.tbl$TWAS.P[w] <- if (!cur.FAIL) 2 * stats::pnorm(abs(out.tbl$TWAS.Z[w]), lower.tail = FALSE) else NA_real_
      } else if (mod == "max") {
        out.tbl$MODELCV.R2_max[w] <- cur.r2txt
        out.tbl$MODELCV.PV_max[w] <- cur.pvtxt
        out.tbl$NWGT_max[w] <- cur.nwgt
        out.tbl$TWAS.Z_max[w] <- if (!cur.FAIL) cur.twas else NA_real_
        out.tbl$TWAS.P_max[w] <- if (!cur.FAIL) 2 * stats::pnorm(abs(out.tbl$TWAS.Z_max[w]), lower.tail = FALSE) else NA_real_
      } else if (mod == "converge") {
        out.tbl$MODELCV.R2_converge[w] <- cur.r2txt
        out.tbl$MODELCV.PV_converge[w] <- cur.pvtxt
        out.tbl$NWGT_converge[w] <- cur.nwgt
        out.tbl$TWAS.Z_converge[w] <- if (!cur.FAIL) cur.twas else NA_real_
        out.tbl$TWAS.P_converge[w] <- if (!cur.FAIL) 2 * stats::pnorm(abs(out.tbl$TWAS.Z_converge[w]), lower.tail = FALSE) else NA_real_
      }

      if (cur.FAIL) FAIL.ctr <- FAIL.ctr + 1L
    }
  }

  if (verbose >= 1) {
    message("Analysis completed.")
    message("NOTE: ", FAIL.ctr, " gene-model evaluations were skipped (counts each of first/max/converge separately).")
  }

  # MHC split + optional write
  mhc <- as.numeric(out.tbl$CHR) == 6 & suppressWarnings(as.numeric(out.tbl$P0)) > 26e6 & suppressWarnings(as.numeric(out.tbl$P1)) < 34e6

  if (!is.null(out)) {
    if (sum(mhc, na.rm = TRUE) > 0) {
      utils::write.table(out.tbl[mhc, , drop = FALSE], quote = FALSE, row.names = FALSE,
                         sep = "\t", file = paste0(out, ".MHC"))
    }
    utils::write.table(out.tbl[!mhc, , drop = FALSE], quote = FALSE, row.names = FALSE,
                       sep = "\t", file = out)
  }

  out.tbl
}
