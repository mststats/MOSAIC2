# function to clean up files created by MOSAIC that are no longer needed
cleanup_ff_files=function(t.donates, t.donatesl, t.donatesr, t.nchrno, t.NUMI, t.ffpath, t.prethin=FALSE, 
                          t.prethin_donates=NULL,t.prethin_donatesl=NULL,t.prethin_donatesr=NULL, verbose=FALSE)
{
  if (is.null(t.donates) || length(t.donates) == 0) return(invisible(NULL))
  safe_delete <- function(x) {
    if (inherits(x, "ff")) {
      try(delete(x), silent = TRUE)
    }
  }
  if (verbose) cat("removing all ff files stored in", t.ffpath, "\n")
  for (ch in seq_len(min(t.nchrno, length(t.donates)))) {
    for (ind in seq_len(min(t.NUMI, length(t.donates[[ch]])))) {
      safe_delete(t.donates[[ch]][[ind]])
      if (!is.null(t.donatesl) && length(t.donatesl) >= ch && length(t.donatesl[[ch]]) >= ind)
        safe_delete(t.donatesl[[ch]][[ind]])
      if (!is.null(t.donatesr) && length(t.donatesr) >= ch && length(t.donatesr[[ch]]) >= ind)
        safe_delete(t.donatesr[[ch]][[ind]])
      if (t.prethin && !is.null(t.prethin_donates)) {
        safe_delete(t.prethin_donates[[ch]][[ind]])
        safe_delete(t.prethin_donatesl[[ch]][[ind]])
        safe_delete(t.prethin_donatesr[[ch]][[ind]])
      }
    }
  }
  invisible(NULL)
}
