#' Extract, Bin, and Plot Continuous Ancestry Tract Lengths
#'
#' Identifies contiguous runs of gridpoints where posterior local ancestry
#' exceeds `thresh` (`tract_lengths`), bins tract lengths across ancestries into
#' histogram midpoints (`bin_tracts`), and plots log-scale tract-length
#' distributions using `ggplot2` (`plot_tract_lengths`).
#'
#' @param t.localanc List of `A x NUMA x G` posterior local ancestry arrays.
#' @param thresh Numeric posterior probability threshold for calling an ancestry
#'   segment (default `0.8`).
#' @param tract.lengths Nested list of tract lengths returned by
#'   `tract_lengths()`.
#' @param nh Integer number of histogram bins when `mids` is `NULL`
#'   (default `20`).
#' @param min.length Optional numeric minimum tract length (in gridpoints).
#' @param max.length Optional numeric maximum tract length (in gridpoints).
#' @param mids Optional numeric vector of bin midpoints (in gridpoints).
#' @param binned.tracts Data frame returned by `bin_tracts()`.
#' @param t.scale Numeric factor converting bin `mids` to plotted x-axis units
#'   (default `100`, e.g. Morgans to cM when `mids` are in Morgans, or
#'   `1 / GpcM` when `mids` are in gridpoints).
#' @param xlab Character x-axis label (default `"tract length (cM)"`).
#' @param ylab Character y-axis label (default `"#tracts"`).
#' @param colvec Character vector of ancestry colours.
#'
#' @return
#' \itemize{
#'   \item `tract_lengths`: Nested list `ans[[anc]][[chr]][[hap]]` of numeric
#'     tract lengths (in gridpoints).
#'   \item `bin_tracts`: Data frame with column `mids` and one count column per
#'     ancestry.
#'   \item `plot_tract_lengths`: A `ggplot` object.
#' }
#' @export
#'
#' @examples
#' la <- list(array(c(rep(c(0.95, 0.05), 25), rep(c(0.05, 0.95), 25)),
#'                  dim = c(2, 2, 50)))
#' tl <- tract_lengths(la)
#' bt <- bin_tracts(tl, nh = 5)
#' p <- plot_tract_lengths(bt, t.scale = 1 / 60)
tract_lengths=function(t.localanc, thresh=0.8) {
  ans=list()
  t.A=dim(t.localanc[[1]])[1]
  t.NUMA=dim(t.localanc[[1]])[2]
  for (a in 1:t.A) {
    ans[[a]]=list()
    for (ch in 1:length(t.localanc)) {
      ans[[a]][[ch]]=list()
      G_ch <- dim(t.localanc[[ch]])[3]
      anc.calls <- matrix(t.localanc[[ch]][a,,] > thresh, nrow = t.NUMA, ncol = G_ch)
      for (i in 1:t.NUMA) {
        r <- rle(anc.calls[i, ])
        ans[[a]][[ch]][[i]] <- as.numeric(r$lengths[r$values])
      }
    }
  }
  return(ans)
}

#' @rdname tract_lengths
#' @export
bin_tracts=function(tract.lengths, nh=20, min.length=NULL, max.length=NULL, mids=NULL) {
  all_vals <- unlist(tract.lengths)
  if (is.null(min.length)) min.length=min(all_vals)
  if (is.null(max.length)) max.length=max(all_vals)
  if (is.null(mids)) mids=seq(min.length,max.length,length.out=nh)
  n_mids <- length(mids)
  ans=data.frame(mids=mids)
  t.A=length(tract.lengths)
  for (a in 1:t.A) {
    vals_a <- unlist(tract.lengths[[a]])
    if (length(vals_a) == 0L) {
      ans[, a + 1L] <- integer(n_mids)
    } else {
      bins <- vapply(vals_a, function(y) which.min(abs(mids - y)), 0L)
      ans[, a + 1L] <- tabulate(bins, nbins = n_mids)
    }
  }
  colnames(ans)=c("mids",1:t.A)
  return(ans)
}

#' @rdname tract_lengths
#' @export
plot_tract_lengths=function(binned.tracts, t.scale=100, xlab="tract length (cM)", ylab="#tracts",
                            colvec=c("#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#D55E00", "#F0E442", "#0072B2", "#999999")) {
  t.A <- ncol(binned.tracts) - 1L # first column is mids
  colvec <- mosaic_colors(t.A, colvec)
  df <- do.call(rbind, lapply(seq_len(t.A), function(a) {
    data.frame(
      length_cM = t.scale * binned.tracts$mids,
      count = binned.tracts[, 1L + a],
      ancestry = factor(a, levels = seq_len(t.A))
    )
  }))
  df <- df[df$count > 0, , drop = FALSE]
  ggplot(df, aes(x = .data$length_cM, y = .data$count, colour = .data$ancestry)) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 2) +
    scale_y_log10() +
    scale_colour_manual(values = colvec) +
    labs(x = xlab, y = ylab, colour = "Ancestry") +
    theme_mosaic(base_size = 11)
}
