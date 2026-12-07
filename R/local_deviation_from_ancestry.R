#' Compute and Plot Local Deviations from Genome-Wide Ancestry Proportions
#'
#' Computes locus-specific deviations of each haplotype's posterior local
#' ancestry from its genome-wide average (`deviation`), averages those
#' deviations across haplotypes (`calc.mean.deviations`), and plots a two-panel
#' `ggplot2` genome scan of mean ancestry deviation and two-sided normal
#' \eqn{-\log_{10} p}-values with Bonferroni threshold (`plot_deviation`).
#'
#' @param local.anc List of `A x NUMA x G` posterior local ancestry arrays.
#' @param deviations List of `NUMA x G x A` deviation arrays returned by
#'   `deviation()`.
#' @param w.a Integer ancestry index (or vector of per-haplotype ancestry
#'   indices) to summarise.
#' @param haps Integer vector of haplotype indices to include (defaults to all
#'   haplotypes).
#' @param mean.deviation List of per-chromosome mean deviation vectors returned
#'   by `calc.mean.deviations()`.
#' @param chrnos Integer vector of chromosome labels.
#' @param g.loc List of physical gridpoint coordinate vectors (one per
#'   chromosome).
#'
#' @return
#' \itemize{
#'   \item `deviation`: List (per chromosome) of `NUMA x G x A` deviation
#'     arrays.
#'   \item `calc.mean.deviations`: List (per chromosome) of numeric mean
#'     deviation vectors of length `G`.
#'   \item `plot_deviation`: A `ggplot` object.
#' }
#' @export
#'
#' @examples
#' set.seed(1)
#' la <- list(array(runif(2 * 4 * 50), dim = c(2, 4, 50)))
#' la[[1]][2, , ] <- 1 - la[[1]][1, , ]
#' dev <- deviation(la)
#' mdev <- calc.mean.deviations(dev, w.a = 1)
#' p <- plot_deviation(mdev, chrnos = 22)
deviation=function(local.anc) { 
  nchrnos=length(local.anc)
  A=dim(local.anc[[1]])[1]
  NUMA=dim(local.anc[[1]])[2]
  G=vapply(seq_len(nchrnos), function(ch) dim(local.anc[[ch]])[3], 0L)
  sumG <- sum(G)
  # Explicitly preserve (NUMA x nchrnos x A) dimensions even when nchrnos==1 or NUMA==1
  total.ancs <- array(0, c(NUMA, nchrnos, A))
  for (ch in seq_len(nchrnos)) {
    for (a in seq_len(A)) {
      mat <- matrix(local.anc[[ch]][a, , ], nrow = NUMA, ncol = G[ch])
      total.ancs[, ch, a] <- rowSums(mat)
    }
  }
  # calculate haploid expected ancestry fractions: global.ancs[hap, a]
  global.ancs <- matrix(0, nrow = NUMA, ncol = A)
  for (a in seq_len(A)) {
    global.ancs[, a] <- rowSums(matrix(total.ancs[, , a], nrow = NUMA, ncol = nchrnos)) / sumG
  }
  deviation.chr <- lapply(seq_len(nchrnos), function(ch) {
    dev_ch <- array(0, c(NUMA, G[ch], A))
    for (a in seq_len(A)) {
      mat <- matrix(local.anc[[ch]][a, , ], nrow = NUMA, ncol = G[ch])
      dev_ch[, , a] <- mat - global.ancs[, a]
    }
    dev_ch
  })
  return(deviation.chr)
}

#' @rdname deviation
#' @export
calc.mean.deviations=function(deviations, w.a, haps=1:dim(deviations[[1]])[1]) {
  nchrnos=length(deviations)
  G=vapply(seq_len(nchrnos), function(ch) dim(deviations[[ch]])[2], 0L)
  n_haps=length(haps)
  # Support scalar w.a or per-haplotype vector w.a (aligned either to haps or full haplotype indices)
  if (length(w.a) == 1L) {
    w_vec <- rep(as.integer(w.a), n_haps)
  } else if (length(w.a) == n_haps) {
    w_vec <- as.integer(w.a)
  } else {
    w_vec <- as.integer(w.a[haps])
  }
  ans=lapply(seq_len(nchrnos), function(ch) {
    mat <- matrix(0, nrow = n_haps, ncol = G[ch])
    for (idx in seq_len(n_haps)) {
      mat[idx, ] <- deviations[[ch]][haps[idx], , w_vec[idx]]
    }
    colMeans(mat)
  })
  return(ans)
}

#' @rdname deviation
#' @export
plot_deviation=function(mean.deviation, chrnos=1:length(mean.deviation), g.loc=lapply(lengths(mean.deviation), seq_len)) {
  all_dev <- unlist(mean.deviation)
  sd.dev <- sd(all_dev)
  mm <- mean(all_dev)
  lims <- mm + c(-1, 1) * 2 * sd.dev
  nchrno <- length(mean.deviation)
  G <- lengths(mean.deviation)
  add.loc <- numeric(nchrno)
  if (nchrno > 1L) {
    for (tch in 2:nchrno) {
      add.loc[tch] <- add.loc[tch - 1L] + g.loc[[tch - 1L]][G[tch - 1L]] - g.loc[[tch]][1L]
    }
  }
  chr_mids <- vapply(seq_len(nchrno), function(tch) mean(g.loc[[tch]]) + add.loc[tch], 0.0)

  # Two-tailed normal log10 p-value centered at mm (numerically accurate even for extreme z-scores)
  df_list <- lapply(seq_len(nchrno), function(tch) {
    x_pos <- g.loc[[tch]] + add.loc[tch]
    dev_vals <- mean.deviation[[tch]]
    z <- abs(dev_vals - mm) / sd.dev
    logp <- log(2) + pnorm(z, lower.tail = FALSE, log.p = TRUE)
    nlp_vals <- pmin(20, pmax(0, -logp / log(10)))
    parity <- factor(if (tch %% 2L == 1L) "odd" else "even", levels = c("odd", "even"))
    rbind(
      data.frame(x = x_pos, y = dev_vals, chr = factor(chrnos[tch]), parity = parity, panel = "mean~ancestry", stringsAsFactors = FALSE),
      data.frame(x = x_pos, y = nlp_vals, chr = factor(chrnos[tch]), parity = parity, panel = "-log[10]*p", stringsAsFactors = FALSE)
    )
  })
  df <- do.call(rbind, df_list)
  df$panel <- factor(df$panel, levels = c("mean~ancestry", "-log[10]*p"))

  hline_df <- data.frame(
    panel = factor(c("mean~ancestry", "mean~ancestry", "mean~ancestry", "-log[10]*p"),
                   levels = c("mean~ancestry", "-log[10]*p")),
    yint = c(mm, lims[1L], lims[2L], -log10(0.05 / sum(G))),
    ltype = c("solid", "dashed", "dashed", "dashed"),
    stringsAsFactors = FALSE
  )

  ggplot(df, aes(x = .data$x, y = .data$y, group = .data$chr, colour = .data$parity)) +
    geom_line(linewidth = 0.5) +
    geom_hline(data = hline_df[hline_df$ltype == "solid", , drop = FALSE],
               aes(yintercept = .data$yint), colour = "grey50", linewidth = 0.7, inherit.aes = FALSE) +
    geom_hline(data = hline_df[hline_df$ltype == "dashed", , drop = FALSE],
               aes(yintercept = .data$yint), colour = "grey50", linetype = "dashed", linewidth = 0.6, inherit.aes = FALSE) +
    scale_colour_manual(values = c(odd = "black", even = "blue"), guide = "none") +
    scale_x_continuous(breaks = chr_mids, labels = chrnos, expand = c(0.01, 0)) +
    facet_grid(panel ~ ., scales = "free_y", switch = "y", labeller = label_parsed) +
    labs(x = "chromosome", y = NULL) +
    theme_mosaic(base_size = 11) +
    theme(strip.placement = "outside")
}
