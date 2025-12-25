#' Internal helpers
#' @keywords internal
.check_file_exists <- function(path, what = "file") {
  if (is.na(path) || is.null(path)) return(invisible(TRUE))
  if (!file.exists(path)) {
    stop(sprintf("Missing %s: %s", what, path), call. = FALSE)
  }
  invisible(TRUE)
}

#' @keywords internal
.check_plink <- function(plink_bin = "plink") {
  ok <- tryCatch({
    suppressWarnings(system2(plink_bin, "--help", stdout = TRUE, stderr = TRUE))
    TRUE
  }, error = function(e) FALSE)
  if (!ok) stop("Could not execute PLINK. Set `plink_bin` to the correct path.", call. = FALSE)
  invisible(TRUE)
}

#' @keywords internal
.read_fam <- function(bfile) {
  fam_path <- paste0(bfile, ".fam")
  .check_file_exists(fam_path, "PLINK .fam file")
  utils::read.table(fam_path, as.is = TRUE)
}

#' @keywords internal
.match_by_iid <- function(df1, df2, iid_col1 = 2, iid_col2 = 2) {
  key1 <- df1[[iid_col1]]
  key2 <- df2[[iid_col2]]
  m <- match(key1, key2)
  keep <- !is.na(m)
  list(keep = keep, map = m[keep])
}

#' @keywords internal
.match_by_fidiid <- function(df1, df2, fid_col1 = 1, iid_col1 = 2, fid_col2 = 1, iid_col2 = 2) {
  key1 <- paste(df1[[fid_col1]], df1[[iid_col1]])
  key2 <- paste(df2[[fid_col2]], df2[[iid_col2]])
  m <- match(key1, key2)
  keep <- !is.na(m)
  list(keep = keep, map = m[keep])
}

#' @keywords internal
.scale_with_na <- function(x) {
  if (is.null(x)) return(NULL)
  x <- as.matrix(x)
  sx <- apply(x, 2, stats::sd, na.rm = TRUE)
  keep <- !is.na(sx) & sx != 0
  out <- x
  if (any(keep)) out[, keep] <- scale(out[, keep])
  if (any(!keep)) out[, !keep] <- 0
  out
}
