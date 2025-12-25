#' Recode PLINK files to a sample intersection
#' @keywords internal
.plink_recode_keep <- function(bfile, keep_file, out_prefix, plink_bin = "plink", quiet = TRUE) {
  args <- c(
    "--allow-no-sex",
    "--bfile", bfile,
    "--keep", keep_file,
    "--make-bed",
    "--out", out_prefix
  )
  res <- system2(plink_bin, args, stdout = if (quiet) TRUE else "", stderr = if (quiet) TRUE else "")
  invisible(res)
}

#' Read PLINK genotypes via plink2R and standardize them
#' @keywords internal
.read_and_scale_plink <- function(prefix, impute = "avg") {
  dat <- plink2R::read_plink(prefix, impute = impute)

  bed <- dat$bed
  bed <- as.matrix(bed)

  # standardize; monomorphic -> NA; set those columns to 0
  bed_scaled <- scale(bed)
  nasnps <- apply(is.na(bed_scaled), 2, sum)
  if (sum(nasnps) != 0) {
    bed_scaled[, nasnps != 0] <- 0
  }
  dat$bed <- bed_scaled
  dat
}

#' Save sctwas fit to disk
#'
#' @param fit A fitted object from `train_sctwas()`.
#' @param out_prefix Output prefix.
#' @param format Character vector among c("rds","RDat").
#' @export
save_sctwas_fit <- function(fit, out_prefix, format = c("rds", "RDat")) {
  format <- match.arg(format, choices = c("rds", "RDat"), several.ok = TRUE)
  if ("rds" %in% format) {
    saveRDS(fit, file = paste0(out_prefix, ".wgt.rds"))
  }
  if ("RDat" %in% format) {
    # legacy object names
    wgt.matrix <- fit$wgt_matrix
    snps <- fit$snps
    cv.performance <- fit$cv_performance
    N.tot <- fit$N
    # intercept <- fit$intercept
    save(wgt.matrix, snps, cv.performance, N.tot,
         file = paste0(out_prefix, ".wgt.RDat"))
  }
  invisible(TRUE)
}

#' Load a saved sctwas fit
#' @param path Either a .wgt.rds file or a legacy .wgt.RDat file.
#' @export
load_sctwas_fit <- function(path) {
  .check_file_exists(path)
  if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    return(readRDS(path))
  }
  if (grepl("\\.RDat$|\\.RData$", path, ignore.case = TRUE)) {
    e <- new.env(parent = emptyenv())
    load(path, envir = e)
    # normalize to list
    list(
      wgt_matrix = e$wgt.matrix,
      snps = e$snps,
      cv_performance = e$cv.performance,
      hsq = e$hsq,
      hsq_pv = e$hsq.pv,
      N = e$N.tot,
      intercept = e$intercept
    )
  } else {
    stop("Unrecognized file extension. Use .wgt.rds or .wgt.RDat.", call. = FALSE)
  }
}
