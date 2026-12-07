# various functions that create useful ggplot2 plots of MOSAIC model fit
# such as local ancestry plots, plots of the inferred copying matrix, karyograms, Fst summaries, and admixture maps

#' MOSAIC Ancestry Colour Palette
#'
#' Returns a colourblind-friendly palette of `n` colours for plotting latent
#' ancestries, extending `colvec` with \code{\link[grDevices]{rainbow}} colours
#' when `n > length(colvec)`.
#'
#' @param n Integer number of colours to return.
#' @param colvec Character vector of base hex colours.
#'
#' @return Character vector of length `n` containing colour codes.
#' @export
#'
#' @examples
#' mosaic_colors(3)
mosaic_colors <- function(n, colvec=c("#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#D55E00", "#F0E442", "#0072B2", "#999999")) {
  if (n <= length(colvec)) return(colvec[seq_len(n)])
  c(colvec, rainbow(n - length(colvec)))
}

#' Clean ggplot2 Theme for MOSAIC Figures
#'
#' Applies a clean classic `ggplot2` theme with bold facet labels and crisp
#' black axis labels used across all \pkg{MOSAIC2} plotting functions.
#'
#' @param base_size Numeric base font size in points (default `12`).
#'
#' @return A `ggplot2` theme object.
#' @export
#'
#' @examples
#' theme_mosaic(11)
theme_mosaic <- function(base_size = 12) {
  theme_classic(base_size = base_size) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "bold"),
      axis.text = element_text(colour = "black"),
      legend.background = element_rect(fill = "white", colour = NA)
    )
}

# Collapse flat runs in dense genome tracks to keep ggplot2 rendering fast and PDFs compact
simplify_track_idx <- function(mat, tol = 1e-3, max_base = 2000L) {
  G <- ncol(mat)
  if (G <= max_base) return(seq_len(G))
  diffs <- colSums(abs(mat[, -1L, drop = FALSE] - mat[, -G, drop = FALSE]))
  jumps <- which(diffs > tol)
  skeleton <- unique(as.integer(round(seq(1, G, length.out = max_base))))
  sort(unique(c(1L, skeleton, jumps, jumps + 1L, G)))
}

# Internal helper to convert an A x G ancestry matrix into a stacked ribbon data.frame
build_ribbon_df <- function(x, mat, tol = 1e-3) {
  A <- nrow(mat)
  keep <- simplify_track_idx(mat, tol = tol)
  xk <- x[keep]
  mk <- mat[, keep, drop = FALSE]
  nk <- length(keep)
  cum_hi <- apply(mk, 2L, cumsum)
  if (A == 1L) cum_hi <- matrix(cum_hi, nrow = 1L, ncol = nk)
  cum_lo <- rbind(0, cum_hi[-A, , drop = FALSE])
  data.frame(
    x = rep(xk, each = A),
    ancestry = factor(rep(seq_len(A), times = nk), levels = seq_len(A)),
    ymin = as.numeric(cum_lo),
    ymax = as.numeric(cum_hi)
  )
}

#' Plot Local Ancestry Along a Single Haplotype or Diploid Chromosome
#'
#' Creates a stacked `ggplot2` ribbon plot of posterior local ancestry
#' probabilities along a single chromosome for one haplotype (`happlot`) or one
#' diploid individual (`dipplot`), optionally shaded by donor-panel copying
#' weights (`happlot_Mu`, `dipplot_Mu`).
#'
#' @param ch Integer index into the chromosome list `probs`.
#' @param k Integer haplotype index (`1` to `2 * NUMI`).
#' @param ind Integer diploid individual index (`1` to `NUMI`).
#' @param x Numeric vector of chromosomal positions (e.g. Mb or cM) of length
#'   `G`.
#' @param A Integer number of modelled ancestries.
#' @param probs For `happlot` and `dipplot`, a list of `A x NUMA x G` local
#'   ancestry arrays (one per chromosome). For `happlot_Mu` and `dipplot_Mu`,
#'   a list (per chromosome) of lists (per haplotype) of `G x (A * K)` gridded
#'   forward-backward donor-group copying matrices.
#' @param ylab Character y-axis label (default `"ancestry"`).
#' @param mlab Character plot title.
#' @param xlab Character x-axis label (default `""`).
#' @param t.Mu Numeric `K x A` copying matrix used to weight shading in
#'   `happlot_Mu` and `dipplot_Mu`.
#' @param pow Numeric exponent controlling alpha contrast in `happlot_Mu` and
#'   `dipplot_Mu` (default `4`).
#' @param cexa Numeric font-size scaling factor (default `1`).
#' @param colvec Character vector of ancestry colours.
#'
#' @return A `ggplot` object.
#' @export
#'
#' @examples
#' localanc <- list(array(c(0.9, 0.1), dim = c(2, 2, 50)))
#' pos_mb <- seq(0, 10, length.out = 50)
#' p1 <- happlot(1, 1, pos_mb, 2, localanc, xlab = "Mb")
#' p2 <- dipplot(1, 1, pos_mb, 2, localanc, xlab = "Mb")
happlot<-function(ch,k,x,A,probs,ylab="ancestry",mlab=paste("Haplotype", k),xlab="",cexa=1,
                  colvec=c("#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#D55E00", "#F0E442", "#0072B2", "#999999")) { 
  colvec <- mosaic_colors(A, colvec)
  mat <- matrix(probs[[ch]][seq_len(A), k, ], nrow = A, ncol = length(x))
  df <- build_ribbon_df(x, mat)
  ggplot(df, aes(x = .data$x, ymin = .data$ymin, ymax = .data$ymax, fill = .data$ancestry)) +
    geom_ribbon() +
    scale_fill_manual(values = colvec) +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(title = mlab, x = xlab, y = ylab, fill = "Ancestry") +
    theme_mosaic(base_size = 11 * cexa)
}

#' @rdname happlot
#' @export
dipplot<-function(ch,ind,x,A,probs,ylab="ancestry",mlab=paste("Individual",ind),xlab="",cexa=1,
                  colvec=c("#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#D55E00", "#F0E442", "#0072B2", "#999999")) { 
  colvec <- mosaic_colors(A, colvec)
  hap <- c(ind*2L - 1L, ind*2L)
  mat <- matrix(probs[[ch]][seq_len(A), hap[1L], ] + probs[[ch]][seq_len(A), hap[2L], ], nrow = A, ncol = length(x))
  df <- build_ribbon_df(x, mat)
  ggplot(df, aes(x = .data$x, ymin = .data$ymin, ymax = .data$ymax, fill = .data$ancestry)) +
    geom_ribbon() +
    scale_fill_manual(values = colvec) +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 2)) +
    labs(title = mlab, x = xlab, y = ylab, fill = "Ancestry") +
    theme_mosaic(base_size = 11 * cexa)
}

build_mu_ribbon_df <- function(x, prob_mat, t.Mu, A, pow = 4) {
  kLL <- nrow(t.Mu)
  alpha.Mu <- t.Mu^pow
  alpha.Mu <- t(t(alpha.Mu) / apply(alpha.Mu, 2L, max))
  # prob_mat is G x (A * kLL) -> transpose to (A * kLL) x G
  pm <- t(prob_mat)
  keep <- simplify_track_idx(pm)
  xk <- x[keep]
  mk <- pm[, keep, drop = FALSE]
  nk <- length(keep)
  n_layers <- nrow(mk)
  cum_hi <- apply(mk, 2L, cumsum)
  if (n_layers == 1L) cum_hi <- matrix(cum_hi, nrow = 1L, ncol = nk)
  cum_lo <- rbind(0, cum_hi[-n_layers, , drop = FALSE])
  anc_vec <- rep(seq_len(A), each = kLL)
  pan_vec <- rep(seq_len(kLL), times = A)
  alpha_vec <- as.numeric(alpha.Mu) # column-major: matches (ancestry outer, panel inner)
  data.frame(
    x = rep(xk, each = n_layers),
    ancestry = factor(rep(anc_vec, times = nk), levels = seq_len(A)),
    layer = factor(rep(seq_len(n_layers), times = nk)),
    alpha_val = rep(alpha_vec, times = nk),
    ymin = as.numeric(cum_lo),
    ymax = as.numeric(cum_hi)
  )
}

#' @rdname happlot
#' @export
happlot_Mu<-function(ch,k,x,A,probs,ylab="ancestry",mlab=paste("Haplotype", k),xlab="",t.Mu,pow=4,cexa=1,
                     colvec=c("#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#D55E00", "#F0E442", "#0072B2", "#999999")) { 
  colvec <- mosaic_colors(A, colvec)
  df <- build_mu_ribbon_df(x, probs[[ch]][[k]], t.Mu, A, pow = pow)
  ggplot(df, aes(x = .data$x, ymin = .data$ymin, ymax = .data$ymax, fill = .data$ancestry, alpha = .data$alpha_val, group = .data$layer)) +
    geom_ribbon() +
    scale_fill_manual(values = colvec) +
    scale_alpha_identity() +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(title = mlab, x = xlab, y = ylab, fill = "Ancestry") +
    theme_mosaic(base_size = 11 * cexa)
}

#' @rdname happlot
#' @export
dipplot_Mu<-function(ch,ind,x,A,probs,ylab="ancestry",mlab=paste("Individual", ind),xlab="",t.Mu,pow=4,cexa=1, 
                     colvec=c("#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#D55E00", "#F0E442", "#0072B2", "#999999")) { 
  colvec <- mosaic_colors(A, colvec)
  hap <- c(ind*2L - 1L, ind*2L)
  df <- build_mu_ribbon_df(x, probs[[ch]][[hap[1L]]] + probs[[ch]][[hap[2L]]], t.Mu, A, pow = pow)
  ggplot(df, aes(x = .data$x, ymin = .data$ymin, ymax = .data$ymax, fill = .data$ancestry, alpha = .data$alpha_val, group = .data$layer)) +
    geom_ribbon() +
    scale_fill_manual(values = colvec) +
    scale_alpha_identity() +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 2)) +
    labs(title = mlab, x = xlab, y = ylab, fill = "Ancestry") +
    theme_mosaic(base_size = 11 * cexa)
}

#' Plot Inferred Copying Matrix Mu
#'
#' Visualises the `K x A` copying matrix `Mu` relating donor reference panels
#' to latent ancestral groups using `ggplot2` horizontal bar charts (faceted or
#' stacked) or a shaded tile heatmap (`showgradient = TRUE`).
#'
#' @param t.Mu Numeric `K x A` copying probability matrix with donor panel names
#'   as `rownames(t.Mu)`.
#' @param t.alpha List of per-individual ancestry proportion vectors of length
#'   `A`.
#' @param t.NL Integer vector giving the number of haplotypes in each donor
#'   panel (first `K` entries).
#' @param MODE Character scaling mode: `"scaled"` (default, adjusts for panel
#'   sample sizes `t.NL`), `"joint"`, `"jointscaled"`, or `"raw"`.
#' @param showgradient Logical; if `TRUE`, draw a shaded tile matrix instead of
#'   bar charts (default `FALSE`).
#' @param beside Logical; if `TRUE` (default), facet bars side-by-side by
#'   ancestry; if `FALSE`, stack ancestries per panel.
#' @param ord Logical; if `TRUE` (default), sort donor panels by copying
#'   proportion.
#' @param pow Numeric exponent used to scale tile shading when
#'   `showgradient = TRUE` (default `1`).
#' @param cexa Numeric font-size scaling factor (default `1.5`).
#' @param shiftl Numeric retained for backwards compatibility (default `0`).
#' @param shiftt Numeric retained for backwards compatibility (default `0`).
#' @param cutoff Numeric quantile cutoff (`0` to `1`) for filtering low-copying
#'   panels (default `0`).
#' @param tol Numeric floor applied to entries of `t.Mu` (default `1e-6`).
#' @param colvec Character vector of ancestry colours.
#' @param PLOT Logical; if `TRUE` (default), print the `ggplot` object once and
#'   return the result invisibly.
#'
#' @return Ordered copying proportions (list of vectors when `beside = TRUE`,
#'   matrix when `beside = FALSE`) with the `ggplot` object attached as
#'   `attr(res, "plot")`, or the `ggplot` object when `showgradient = TRUE`.
#'   Returned invisibly when `PLOT = TRUE`.
#' @export
#'
#' @examples
#' Mu <- matrix(c(0.8, 0.2, 0.1, 0.9), nrow = 2,
#'              dimnames = list(c("PanelA", "PanelB"), NULL))
#' alpha <- list(c(0.5, 0.5))
#' res <- plot_Mu(Mu, alpha, c(50, 50), PLOT = FALSE)
plot_Mu<-function(t.Mu, t.alpha, t.NL, MODE="scaled", showgradient=FALSE, beside=TRUE, ord=TRUE, pow=1, cexa=1.5, 
                  shiftl=0, shiftt=0, cutoff=0, tol=1e-6,
                  colvec=c("#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#D55E00", "#F0E442", "#0072B2", "#999999"),
                  PLOT=TRUE) { 
  t.kLL <- nrow(t.Mu)
  if (is.null(rownames(t.Mu))) rownames(t.Mu) <- paste0("Panel", seq_len(t.kLL))
  t.alpha <- Reduce("+", t.alpha) / length(t.alpha)
  if (MODE == "scaled" || MODE == "jointscaled") {
    t.Mu <- t.Mu / t.NL[seq_len(t.kLL)]
    t.Mu <- t(t(t.Mu) / colSums(t.Mu))
  }
  if (MODE == "joint" || MODE == "jointscaled") {
    t.Mu <- t(t(t.Mu) * t.alpha)
  }
  A <- ncol(t.Mu)
  colvec <- mosaic_colors(A, colvec)
  t.Mu[t.Mu < tol] <- tol

  if (ord) {
    vord <- integer(0)
    for (l in seq_len(A)) {
      maxforthis <- which(apply(t.Mu, 1L, which.max) == l)
      if (length(maxforthis) > 0L) {
        vord <- c(vord, maxforthis[order(t.Mu[maxforthis, l])])
      }
    }
    t.Mu <- t.Mu[vord, , drop = FALSE]
  }
  if (!beside) {
    keep_rows <- rep(FALSE, nrow(t.Mu))
    for (l in seq_len(A)) keep_rows <- keep_rows | (t.Mu[, l] >= quantile(t.Mu[, l], cutoff))
    t.Mu <- t.Mu[keep_rows, , drop = FALSE]
  }

  anc_labels <- paste0("Anc ", seq_len(A), " (", round(t.alpha, 3), ")")
  ordMu <- NULL

  if (showgradient) {
    alpha.Mu <- t.Mu^pow
    alpha.Mu <- t(t(alpha.Mu) / apply(alpha.Mu, 2L, max))
    df <- data.frame(
      panel = factor(rep(rownames(t.Mu), times = A), levels = rownames(t.Mu)),
      ancestry = factor(rep(seq_len(A), each = nrow(t.Mu)), levels = seq_len(A)),
      anc_label = factor(rep(anc_labels, each = nrow(t.Mu)), levels = anc_labels),
      shade = as.numeric(alpha.Mu)
    )
    p <- ggplot(df, aes(x = .data$anc_label, y = .data$panel, fill = .data$ancestry, alpha = .data$shade)) +
      geom_tile(colour = NA) +
      scale_fill_manual(values = colvec, guide = "none") +
      scale_alpha_identity() +
      scale_x_discrete(position = "top", expand = c(0, 0)) +
      scale_y_discrete(expand = c(0, 0)) +
      labs(x = NULL, y = NULL) +
      theme_mosaic(base_size = 9 * cexa) +
      theme(axis.line = element_blank(), axis.ticks = element_blank())
  } else if (!beside) {
    df <- data.frame(
      panel = factor(rep(rownames(t.Mu), times = A), levels = rownames(t.Mu)),
      ancestry = factor(rep(anc_labels, each = nrow(t.Mu)), levels = anc_labels),
      value = as.numeric(t.Mu)
    )
    p <- ggplot(df, aes(x = .data$value, y = .data$panel, fill = .data$ancestry)) +
      geom_col(position = "stack") +
      scale_fill_manual(values = colvec) +
      scale_x_continuous(expand = c(0, 0)) +
      labs(x = "Copying proportion", y = NULL, fill = "Ancestry") +
      theme_mosaic(base_size = 10 * cexa)
  } else {
    if (ord) {
      allord <- apply(t.Mu, 2L, order)
      if (is.null(dim(allord))) allord <- matrix(allord, ncol = A)
      ordMu <- lapply(seq_len(A), function(a) t.Mu[allord[, a], a])
    } else {
      ordMu <- lapply(seq_len(A), function(a) t.Mu[, a])
    }
    if (cutoff > 0) {
      for (a in seq_len(A)) {
        ordMu[[a]] <- ordMu[[a]][ordMu[[a]] >= quantile(ordMu[[a]], cutoff)]
      }
    }
    xmax <- max(unlist(ordMu))
    df_list <- lapply(seq_len(A), function(a) {
      vals <- ordMu[[a]]
      pnames <- names(vals)
      if (is.null(pnames)) pnames <- rownames(t.Mu)[seq_along(vals)]
      data.frame(
        panel_key = if (ord) paste0(a, "___", pnames) else pnames,
        ancestry = factor(a, levels = seq_len(A)),
        anc_label = factor(anc_labels[a], levels = anc_labels),
        value = as.numeric(vals),
        stringsAsFactors = FALSE
      )
    })
    df <- do.call(rbind, df_list)
    df$panel_key <- factor(df$panel_key, levels = unique(df$panel_key))
    p <- ggplot(df, aes(x = .data$value, y = .data$panel_key, fill = .data$ancestry)) +
      geom_col() +
      scale_fill_manual(values = colvec, guide = "none") +
      scale_x_continuous(expand = c(0, 0, 0.04, 0)) +
      coord_cartesian(xlim = c(0, xmax)) +
      labs(x = "Copying proportion", y = NULL) +
      theme_mosaic(base_size = 10 * cexa)
    if (ord) {
      p <- p +
        facet_wrap(~anc_label, nrow = 1L, scales = "free_y") +
        scale_y_discrete(labels = function(x) sub("^[0-9]+___", "", x))
    } else {
      p <- p + facet_wrap(~anc_label, nrow = 1L, scales = "fixed")
    }
  }

  if (PLOT) print(p)
  if (showgradient) return(if (PLOT) invisible(p) else p)
  if (beside) {
    attr(ordMu, "plot") <- p
    return(if (PLOT) invisible(ordMu) else ordMu)
  }
  attr(t.Mu, "plot") <- p
  return(if (PLOT) invisible(t.Mu) else t.Mu)
}

#' Plot Fst Estimates Between Latent Ancestries and Donor Panels
#'
#' Creates a faceted horizontal `ggplot2` bar chart of \eqn{1 - F_{ST}} (default,
#' `reverse = TRUE`) or \eqn{F_{ST}} (`reverse = FALSE`) between each inferred
#' latent ancestry and donor reference panels.
#'
#' @param t.Fst Numeric `K x A` matrix of \eqn{F_{ST}} estimates (such as
#'   `all_Fst$panels`).
#' @param ord Logical; if `TRUE` (default), order panels by closeness to each
#'   ancestry.
#' @param cexa Numeric font-size scaling factor (default `1`).
#' @param shiftl Numeric retained for backwards compatibility.
#' @param shiftt Numeric retained for backwards compatibility.
#' @param cutoff Integer maximum number of top panels to display per ancestry
#'   (default `nrow(t.Fst)`).
#' @param reverse Logical; if `TRUE` (default), plot \eqn{1 - F_{ST}} so closer
#'   populations have longer bars.
#' @param colvec Character vector of ancestry colours.
#' @param PLOT Logical; if `TRUE` (default), print the `ggplot` object once and
#'   return the result invisibly.
#'
#' @return When `ord = TRUE`, a list of ordered \eqn{F_{ST}} vectors per
#'   ancestry with `attr(res, "plot")` containing the `ggplot` object; otherwise
#'   the `ggplot` object. Returned invisibly when `PLOT = TRUE`.
#' @export
#'
#' @examples
#' fst_mat <- matrix(c(0.01, 0.08, 0.09, 0.02), nrow = 2,
#'                   dimnames = list(c("PanelA", "PanelB"), c("anc 1", "anc 2")))
#' res <- plot_Fst(fst_mat, PLOT = FALSE)
plot_Fst<-function(t.Fst, ord=TRUE, cexa=1, shiftl=cexa, shiftt=cexa, cutoff=nrow(t.Fst), reverse=TRUE,
                   colvec=c("#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#D55E00", "#F0E442", "#0072B2", "#999999"),
                   PLOT=TRUE) { 
  t.kLL <- nrow(t.Fst)
  if (is.null(rownames(t.Fst))) rownames(t.Fst) <- paste0("Panel", seq_len(t.kLL))
  if ((!ord) & (cutoff != t.kLL)) {
    warning("########## showing all as re-ordering not allowed ##########", immediate.=TRUE)
    cutoff <- t.kLL
  }
  if (cutoff > t.kLL) cutoff <- t.kLL
  A <- ncol(t.Fst)
  colvec <- mosaic_colors(A, colvec)
  anc_labels <- if (!is.null(colnames(t.Fst))) colnames(t.Fst) else paste("anc", seq_len(A))

  if (ord) {
    allord <- apply(t.Fst, 2L, order, decreasing = TRUE)
    if (is.null(dim(allord))) allord <- matrix(allord, ncol = A)
    ordFst <- lapply(seq_len(A), function(a) tail(t.Fst[allord[, a], a], cutoff))
  } else {
    ordFst <- lapply(seq_len(A), function(a) tail(t.Fst[, a], cutoff))
  }

  df_list <- lapply(seq_len(A), function(a) {
    vals_raw <- ordFst[[a]]
    pnames <- names(vals_raw)
    if (is.null(pnames)) pnames <- tail(rownames(t.Fst), length(vals_raw))
    vals_plot <- if (reverse) 1 - as.numeric(vals_raw) else as.numeric(vals_raw)
    data.frame(
      panel_key = if (ord) paste0(a, "___", pnames) else pnames,
      ancestry = factor(a, levels = seq_len(A)),
      anc_label = factor(anc_labels[a], levels = anc_labels),
      value = vals_plot,
      stringsAsFactors = FALSE
    )
  })
  df <- do.call(rbind, df_list)
  df$panel_key <- factor(df$panel_key, levels = unique(df$panel_key))

  val_rng <- range(df$value, na.rm = TRUE)
  span <- max(diff(val_rng), 1e-4)
  xlim_use <- if (reverse) c(val_rng[1L] - 0.04 * span, val_rng[2L] + 0.02 * span) else c(min(0, val_rng[1L]), val_rng[2L] + 0.04 * span)

  p <- ggplot(df, aes(x = .data$value, y = .data$panel_key, fill = .data$ancestry)) +
    geom_col() +
    scale_fill_manual(values = colvec, guide = "none") +
    coord_cartesian(xlim = xlim_use) +
    labs(x = if (reverse) "1 - Fst" else "Fst", y = NULL) +
    theme_mosaic(base_size = 11 * cexa)

  if (ord) {
    p <- p +
      facet_wrap(~anc_label, nrow = 1L, scales = "free_y") +
      scale_y_discrete(labels = function(x) sub("^[0-9]+___", "", x))
  } else {
    p <- p + facet_wrap(~anc_label, nrow = 1L, scales = "fixed")
  }

  if (PLOT) print(p)
  if (ord) {
    attr(ordFst, "plot") <- p
    return(if (PLOT) invisible(ordFst) else ordFst)
  }
  return(if (PLOT) invisible(p) else p)
}

#' Undo Re-Phasing Flips on Local Ancestry Arrays
#'
#' Reverts the phase-flip indicators `t.flips` estimated by \pkg{MOSAIC2} on
#' posterior local ancestry arrays `t.localanc` so that haplotypes align with
#' the original input phasing (required before computing \eqn{F_{ST}} against
#' input haplotype files).
#'
#' @param t.localanc List of `A x NUMA x G` posterior local ancestry arrays
#'   (one per chromosome).
#' @param t.flips Nested list `t.flips[[ind]][[ch]]` of logical vectors of
#'   length `G` indicating phase-flipped gridpoints.
#'
#' @return A list of `A x NUMA x G` local ancestry arrays aligned to the input
#'   haplotype phasing.
#' @export
#'
#' @examples
#' la <- list(array(c(1, 0, 0, 1), dim = c(2, 2, 10)))
#' flips <- list(list(rep(c(FALSE, TRUE), each = 5)))
#' la_orig <- phase_localanc(la, flips)
phase_localanc=function(t.localanc,t.flips) 
{
  nchrno=length(t.localanc)
  A=dim(t.localanc[[1]])[1]
  NUMA=dim(t.localanc[[1]])[2]
  if (NUMA < 2L) return(t.localanc)
  for (ch in 1:nchrno)
    for (ind in 1:(NUMA %/% 2L))
    {
      haps=c(ind*2-1,ind*2)
      ans=t.localanc[[ch]][,haps,,drop=FALSE]
      for (k in haps)
      {
        otherhap=ifelse((k%%2)==0,1,2) # if even look at previous; if odd look at next
        kf=t.flips[[ind]][[ch]] # FALSE and TRUE values
        for (l in 1:A)
          t.localanc[[ch]][l,k,kf]=ans[l,otherhap,kf]
      }
    }
  return(t.localanc)
}

#' Interactively Plot Local Ancestry Tracks Across Chromosomes and Samples
#'
#' Iterates through chromosomes and target individuals (`NCHR = 2`, diploid) or
#' haplotypes (`NCHR = 1`, haploid), displaying stacked ribbon (`MODE = "BAR"`)
#' or line (`MODE = "LINE"`) `ggplot2` local ancestry plots and printing
#' expected \eqn{r^2} (plus true \eqn{r^2}, concordance, and MSE when
#' `t.g.true_anc` is supplied).
#'
#' @param t.chrnos Integer vector of chromosome numbers.
#' @param t.g.loc List of numeric gridpoint physical coordinate vectors (bp),
#'   one per chromosome.
#' @param t.localanc List of `A x NUMA x G` posterior local ancestry arrays.
#' @param t.g.true_anc Optional list of `A x NUMA x G` ground-truth local
#'   ancestry arrays for side-by-side comparison.
#' @param cexa Numeric font-size scaling factor (default `2`).
#' @param pow Numeric retained for backwards compatibility (default `1`).
#' @param y.lab Character y-axis / facet label for estimated ancestry
#'   (default `"expected"`).
#' @param MODE Character `"BAR"` (default, stacked ribbon) or `"LINE"`.
#' @param NCHR Integer `2` (default, diploid individuals) or `1` (haploid
#'   tracks).
#' @param PAUSE Logical; if `TRUE` (default), wait for `<Return>` between
#'   consecutive plots.
#' @param t.Mu Optional copying matrix retained for backwards compatibility.
#' @param colvec Character vector of ancestry colours.
#'
#' @return Invisibly returns a list of generated `ggplot` objects.
#' @export
#'
#' @examples
#' la <- list(array(c(0.8, 0.2), dim = c(2, 2, 30)))
#' gloc <- list(seq(1e6, 3e7, length.out = 30))
#' plots <- plot_localanc(22, gloc, la, PAUSE = FALSE)
plot_localanc=function(t.chrnos, t.g.loc, t.localanc, t.g.true_anc=NULL,cexa=2,pow=1,y.lab="expected",MODE="BAR",NCHR=2,PAUSE=TRUE,t.Mu=NULL,
                       colvec=c("#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#D55E00", "#F0E442", "#0072B2", "#999999")) { 
  NUMA=dim(t.localanc[[1]])[2]
  A=dim(t.localanc[[1]])[1]
  colvec <- mosaic_colors(A, colvec)
  nchrno=length(t.chrnos)
  NUMI=max(1L, as.integer(NUMA / 2L))
  if (NCHR==2 & NUMA==1)
  {
    warning("########## changing NCHR to HAP as only one hap in target ##########",immediate.=TRUE)
    NCHR=1
  }
  plots <- list()
  plot_idx <- 0L

  build_panel_plot <- function(pos_mb, est_mat, true_mat, ymax_lim, title_txt, sub_txt, chr_label) {
    if (MODE == "BAR") {
      df_est <- build_ribbon_df(pos_mb, est_mat)
      df_est$source <- y.lab
      if (!is.null(true_mat)) {
        df_true <- build_ribbon_df(pos_mb, true_mat)
        df_true$source <- "truth"
        df <- rbind(df_true, df_est)
        df$source <- factor(df$source, levels = c("truth", y.lab))
      } else {
        df <- df_est
      }
      p <- ggplot(df, aes(x = .data$x, ymin = .data$ymin, ymax = .data$ymax, fill = .data$ancestry)) +
        geom_ribbon() +
        scale_fill_manual(values = colvec) +
        scale_x_continuous(expand = c(0, 0)) +
        scale_y_continuous(expand = c(0, 0)) +
        coord_cartesian(ylim = c(0, ymax_lim)) +
        labs(title = title_txt, subtitle = sub_txt, x = paste("Mb Position on Chromosome", chr_label),
             y = if (is.null(true_mat)) y.lab else NULL, fill = "Ancestry") +
        theme_mosaic(base_size = 9 * cexa)
    } else {
      to_line_df <- function(mat, src) {
        keep <- simplify_track_idx(mat)
        data.frame(
          x = rep(pos_mb[keep], each = A),
          ancestry = factor(rep(seq_len(A), times = length(keep)), levels = seq_len(A)),
          val = as.numeric(mat[, keep, drop = FALSE]),
          source = src
        )
      }
      df_est <- to_line_df(est_mat, y.lab)
      if (!is.null(true_mat)) {
        df <- rbind(to_line_df(true_mat, "truth"), df_est)
        df$source <- factor(df$source, levels = c("truth", y.lab))
      } else {
        df <- df_est
      }
      p <- ggplot(df, aes(x = .data$x, y = .data$val, colour = .data$ancestry)) +
        geom_line(alpha = 0.7, linewidth = 0.6 * cexa) +
        scale_colour_manual(values = colvec) +
        scale_x_continuous(expand = c(0, 0)) +
        coord_cartesian(ylim = c(0, ymax_lim)) +
        labs(title = title_txt, subtitle = sub_txt, x = paste("Mb Position on Chromosome", chr_label),
             y = if (is.null(true_mat)) y.lab else NULL, colour = "Ancestry") +
        theme_mosaic(base_size = 9 * cexa)
    }
    if (!is.null(true_mat)) {
      p <- p + facet_wrap(~source, ncol = 1L, strip.position = "left") +
        theme(strip.placement = "outside")
    }
    p
  }

  if (NCHR==1)
  {
    for (ch in 1:nchrno) {
      pos_mb <- t.g.loc[[ch]] * 1e-6
      for (k in 1:NUMA) {
        er2 <- hap_expected_fr2_chr_k(t.localanc, ch, k)
        sub_txt <- paste0("E[r2]: ", signif(er2, 3))
        cat("E[r2]: ", er2, "  ", sep="")
        est_mat <- matrix(t.localanc[[ch]][, k, ], nrow = A)
        true_mat <- NULL
        if (!is.null(t.g.true_anc)) {
          true_mat <- matrix(t.g.true_anc[[ch]][, k, ], nrow = A)
          perc <- round(100 * mean(apply(est_mat, 2L, which.max) == apply(true_mat, 2L, which.max)), 2)
          mse <- mean((est_mat - true_mat)^2)
          r2 <- hap_fr2_chr_k(t.localanc, t.g.true_anc, ch, k)
          cat("r2: ", r2, "  correct: ", perc, "%   MSE:", mse, "\n", sep="")
          sub_txt <- paste0(sub_txt, "   r2: ", signif(r2, 3), "   correct: ", perc, "%   MSE: ", signif(mse, 3))
        } else {
          cat("\n")
        }
        p <- build_panel_plot(pos_mb, est_mat, true_mat, 1, paste("Haplotype", k), sub_txt, t.chrnos[ch])
        plot_idx <- plot_idx + 1L
        plots[[plot_idx]] <- p
        print(p)
        if (PAUSE) readline()
      }
    }
  }
  if (NCHR==2)
  {
    for (ch in 1:nchrno) {
      pos_mb <- t.g.loc[[ch]] * 1e-6
      for (ind in 1:NUMI) {
        hap <- c(ind*2L - 1L, ind*2L)
        er2 <- dip_expected_fr2_chr_ind(t.localanc, ch, ind)
        sub_txt <- paste0("E[r2]: ", signif(er2, 3))
        cat("E[r2]: ", er2, "  ", sep="")
        est_mat <- matrix(t.localanc[[ch]][, hap[1L], ] + t.localanc[[ch]][, hap[2L], ], nrow = A)
        true_mat <- NULL
        if (!is.null(t.g.true_anc)) {
          true_mat <- matrix(t.g.true_anc[[ch]][, hap[1L], ] + t.g.true_anc[[ch]][, hap[2L], ], nrow = A)
          perc <- round(100 * mean(as.integer(est_mat + 0.5) == as.integer(true_mat + 0.5)), 2)
          mse <- mean((est_mat - true_mat)^2)
          r2 <- dip_fr2_chr_ind(t.localanc, t.g.true_anc, ch, ind)
          cat("r2: ", r2, "  % correct: ", perc, "  MSE: ", mse, "\n", sep="")
          sub_txt <- paste0(sub_txt, "   r2: ", signif(r2, 3), "   correct: ", perc, "%   MSE: ", signif(mse, 3))
        } else {
          cat("\n")
        }
        p <- build_panel_plot(pos_mb, est_mat, true_mat, 2, paste("Individual", ind), sub_txt, t.chrnos[ch])
        plot_idx <- plot_idx + 1L
        plots[[plot_idx]] <- p
        print(p)
        if (PAUSE) readline()
      }
    }
  }
  invisible(plots)
}

#' Plot Mean Local Ancestry Across Target Haplotypes on a Chromosome
#'
#' Plots the sample-mean local ancestry along chromosome index `ch`, together
#' with dashed \eqn{\pm 1.96} SD horizontal reference lines for each selected
#' ancestry.
#'
#' @param ch Integer index into `chrnos`, `g.loc`, and `localanc`.
#' @param chrnos Integer vector of chromosome numbers.
#' @param g.loc List of physical gridpoint coordinate vectors (bp).
#' @param localanc List of `A x NUMA x G` posterior local ancestry arrays.
#' @param whichhaps Integer vector of target haplotype indices over which to
#'   average (defaults to all haplotypes).
#' @param whicha Integer vector of ancestry indices to plot (defaults to all
#'   ancestries).
#' @param cexa Numeric font-size and line-width scaling factor (default `2`).
#' @param lega Logical; if `TRUE`, display the ancestry colour legend
#'   (default `FALSE`).
#' @param ret Logical; if `TRUE`, print the plot once and return the list of
#'   mean local ancestry vectors invisibly with `attr(m, "plot")` set to the
#'   `ggplot` object (default `FALSE`, which returns the `ggplot` object).
#' @param colvec Character vector of ancestry colours.
#'
#' @return A `ggplot` object when `ret = FALSE`; otherwise (invisibly) a list
#'   of length `A` containing mean local ancestry vectors across gridpoints,
#'   with `attr(m, "plot")` holding the `ggplot` object.
#' @export
#'
#' @examples
#' la <- list(array(runif(2 * 4 * 40), dim = c(2, 4, 40)))
#' la[[1]][2, , ] <- 1 - la[[1]][1, , ]
#' gloc <- list(seq(1e6, 4e7, length.out = 40))
#' p <- plot_mean_localanc(1, 22, gloc, la)
plot_mean_localanc=function(ch, chrnos, g.loc, localanc, whichhaps=1:dim(localanc[[ch]])[2], whicha=1:dim(localanc[[ch]])[1], cexa=2, lega=FALSE, 
                            ret=FALSE, colvec=c("#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#D55E00", "#F0E442", "#0072B2", "#999999")) { 
  A <- dim(localanc[[ch]])[1]
  colvec <- mosaic_colors(A, colvec)
  m <- vector("list", A)
  for (a in seq_len(A)) {
    sub <- matrix(localanc[[ch]][a, whichhaps, ], nrow = length(whichhaps))
    m[[a]] <- colMeans(sub) # mean over target haplotypes
  }
  pos_mb <- g.loc[[ch]] * 1e-6
  df_list <- lapply(whicha, function(a) {
    data.frame(pos_mb = pos_mb, mean_anc = m[[a]], ancestry = factor(a, levels = seq_len(A)))
  })
  df <- do.call(rbind, df_list)
  ci_df <- do.call(rbind, lapply(whicha, function(a) {
    mu <- mean(m[[a]]); s <- sd(m[[a]])
    data.frame(ancestry = factor(a, levels = seq_len(A)), yint = c(mu - 1.96 * s, mu + 1.96 * s))
  }))
  p <- ggplot(df, aes(x = .data$pos_mb, y = .data$mean_anc, colour = .data$ancestry)) +
    geom_line(linewidth = 0.5 * cexa) +
    geom_hline(data = ci_df, aes(yintercept = .data$yint, colour = .data$ancestry),
               linetype = "dashed", linewidth = 0.4 * cexa) +
    scale_colour_manual(values = colvec[whicha], drop = TRUE) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = paste("Mb Position on Chromosome", chrnos[ch]), y = "mean ancestry", colour = "Ancestry") +
    theme_mosaic(base_size = 8 * cexa) +
    theme(legend.position = if (lega) "right" else "none")
  if (ret) {
    print(p)
    attr(m, "plot") <- p
    return(invisible(m))
  }
  return(p)
}

#' Save Standard MOSAIC Diagnostic Plots to PDF
#'
#' Writes the standard suite of \pkg{MOSAIC2} summary PDFs (`_Mu.pdf`,
#' `_karyograms.pdf`, `_Fst.pdf`, `_acoanc.pdf`, and `_EMlog.pdf`) into
#' `pathout`. Called automatically by \code{\link{run_mosaic}} when
#' `PLOT = TRUE`, and can also be called directly after loading or attaching
#' saved \pkg{MOSAIC2} output objects.
#'
#' @param pathout Character directory path where PDF files will be written.
#' @param target Character name of the target population.
#' @param EM Logical indicating whether EM was run (default `TRUE`).
#' @param PHASE Logical indicating whether re-phasing was run (default `TRUE`).
#' @param t.GpcM Integer gridpoints per centiMorgan (defaults to `GpcM` in
#'   the calling environment).
#' @param t.all_Fst Optional list of \eqn{F_{ST}} results from
#'   \code{\link{Fst_combos}} (defaults to `all_Fst` in the calling
#'   environment).
#' @param t.A Integer number of ancestries (defaults to `A` in the calling
#'   environment).
#' @param t.NUMA Integer number of target haplotypes (defaults to `NUMA` in the
#'   calling environment).
#' @param t.Mu Numeric `K x A` copying matrix (defaults to `Mu` in the calling
#'   environment).
#' @param t.chrnos Integer vector of chromosome numbers (defaults to `chrnos` in
#'   the calling environment).
#' @param t.alpha List of per-individual ancestry proportion vectors (defaults
#'   to `alpha` in the calling environment).
#' @param t.NL Integer vector of panel sample sizes (defaults to `NL` in the
#'   calling environment).
#' @param t.acoancs Coancestry curve object from \code{\link{create_coancs}}
#'   (defaults to `acoancs` in the calling environment).
#' @param t.dr Numeric genetic distance step in Morgans between gridpoints
#'   (defaults to `dr` in the calling environment).
#' @param t.logfile Optional path to the EM log file (defaults to `logfile` in
#'   the calling environment).
#' @param t.localanc List of `A x NUMA x G` local ancestry arrays (defaults to
#'   `localanc` in the calling environment).
#' @param t.g.loc List of physical gridpoint coordinate vectors (defaults to
#'   `g.loc` in the calling environment).
#' @param g.true_anc Optional list of ground-truth local ancestry arrays for
#'   simulated data.
#'
#' @return Invisibly returns `NULL`.
#' @export
plot_all_mosaic=function(pathout, target, EM=TRUE, PHASE=TRUE,
                         t.GpcM=get0("GpcM", envir=parent.frame()),
                         t.all_Fst=get0("all_Fst", envir=parent.frame()),
                         t.A=get0("A", envir=parent.frame()),
                         t.NUMA=get0("NUMA", envir=parent.frame()),
                         t.Mu=get0("Mu", envir=parent.frame()),
                         t.chrnos=get0("chrnos", envir=parent.frame()),
                         t.alpha=get0("alpha", envir=parent.frame()),
                         t.NL=get0("NL", envir=parent.frame()),
                         t.acoancs=get0("acoancs", envir=parent.frame()),
                         t.dr=get0("dr", envir=parent.frame()),
                         t.logfile=get0("logfile", envir=parent.frame()),
                         t.localanc=get0("localanc", envir=parent.frame()),
                         t.g.loc=get0("g.loc", envir=parent.frame()),
                         g.true_anc=NULL){
  if (!dir.exists(pathout))
    dir.create(file.path(pathout))
  nchrno=length(t.chrnos)
  targetdetails=paste0(target, "_", t.A, "way_", t.NUMA, "_", paste(t.chrnos[c(1,nchrno)],collapse="-"),
                       "_",sum(t.NL),"_",t.GpcM)

  ord.Mu <- plot_Mu(t.Mu,t.alpha,t.NL,cexa=1.5,beside=TRUE,cutoff=0,ord=TRUE,PLOT=FALSE)
  ggsave(filename=file.path(pathout,paste0(targetdetails,"_Mu.pdf")), plot=attr(ord.Mu, "plot"), width=12, height=7)

  if (t.NUMA >= 2L) {
    pdf(file=file.path(pathout,paste0(targetdetails,"_karyograms.pdf")), width=12, height=12)
    for (ind in 1:(t.NUMA %/% 2L)) 
      print(karyogram(t.A, t.chrnos, t.localanc, t.g.loc, t.GpcM, ind, dist="genetic", g.true_anc=g.true_anc))
    dev.off()
  }

  if (!is.null(t.all_Fst))
    if (all(!is.nan(t.all_Fst$panels))) {
      ord.Fst <- plot_Fst(t.all_Fst$panels,cexa=2,ord=TRUE,cutoff=10,PLOT=FALSE)
      ggsave(filename=file.path(pathout,paste0(targetdetails,"_Fst.pdf")), plot=attr(ord.Fst, "plot"), width=21, height=28)
    }

  if (t.A <= 6L) {
    d1=switch(t.A,NaN,1,2,2,3,3) 
    d2=switch(t.A,NaN,3,3,5,5,7) 
  } else {
    nplots <- choose(t.A + 1L, 2L)
    d1 <- floor(sqrt(nplots))
    d2 <- ceiling(nplots / d1)
  }
  this_acoplots <- plot_coanccurves(t.acoancs,t.dr,lwd=4,cexa=2,verbose=FALSE,axisall=FALSE,samedates=FALSE,asym=FALSE,PLOT=TRUE,draw=FALSE)
  ggsave(filename=file.path(pathout,paste0(targetdetails,"_acoanc.pdf")), plot=this_acoplots$plot, width=5*d2, height=5*d1)

  if ((EM | PHASE) && !is.null(t.logfile) && file.exists(t.logfile)) {
    EMlog <- extract_log(t.logfile)
    p_log <- plot_loglike(EMlog)
    if (!is.null(p_log)) {
      ggsave(filename=file.path(pathout,paste0(targetdetails,"_EMlog.pdf")), plot=p_log, width=14, height=14)
    }
  }
  invisible(NULL)
}

#' Plot World Map of Donor Panel Contributions to Admixture
#'
#' Draws a `ggplot2` world map displaying pie charts at the geographic
#' coordinates of top donor reference populations (weighted either by inverse
#' \eqn{F_{ST}} or copying proportions `Mu`), optionally adding a target
#' population pie chart and directional arrows.
#'
#' @param sources Numeric `K x A` matrix of donor panel weights or \eqn{F_{ST}}
#'   values (`rownames(sources)` must match population names in `geolocs`).
#' @param geolocs Data frame or matrix with at least 3 columns: population name,
#'   longitude, and latitude.
#' @param cexa Numeric radius scaling factor for pie charts (default `1`).
#' @param byFst Logical; if `TRUE` (default), treat `sources` as \eqn{F_{ST}}
#'   values and transform via \eqn{1 / F_{ST}} normalised per ancestry.
#' @param target Optional character name of the admixed target population in
#'   `geolocs`.
#' @param alpha Optional list of per-individual ancestry proportion vectors for
#'   the target pie chart.
#'
#' @return A `ggplot` object.
#' @export
#'
#' @examples
#' src <- matrix(c(0.01, 0.09, 0.08, 0.01), nrow = 2,
#'               dimnames = list(c("French", "Yoruba"), c("anc1", "anc2")))
#' geo <- data.frame(pop = c("French", "Yoruba", "Moroccan"),
#'                   lon = c(2.3, 3.9, -7.6), lat = c(48.8, 7.4, 33.6))
#' p <- plot_admix_map(src, geo, target = "Moroccan", alpha = list(c(0.7, 0.3)))
plot_admix_map=function(sources, geolocs, cexa=1, byFst=TRUE, target=NULL, alpha=NULL) { 
  A <- ncol(sources)
  sourcelocs <- matrix(NaN, nrow(sources), 2L)
  for (i in seq_len(nrow(sources))) {
    k <- which(geolocs[, 1L] == rownames(sources)[i])
    if (length(k) > 0L) {
      sourcelocs[i, 1L] <- as.numeric(geolocs[k[1L], 2L])
      sourcelocs[i, 2L] <- as.numeric(geolocs[k[1L], 3L])
    }
  }
  if (byFst) {
    sources[sources < 1e-4] <- 1e-4
    sources <- 1 / sources
    sources <- t(t(sources) / apply(sources, 2L, max))
  }
  sources <- cexa * sources * ncol(sources) / sum(sources)
  colvec <- mosaic_colors(A)

  make_pie_df <- function(pie_id, center, radius, probs, n = 40L, is_target = FALSE) {
    probs <- as.numeric(probs)
    s <- sum(probs)
    if (!is.finite(s) || s <= 0) return(NULL)
    x_cum <- c(0, cumsum(probs) / s)
    do.call(rbind, lapply(seq_along(probs), function(a) {
      if (probs[a] <= 0) return(NULL)
      t2p <- 2 * pi * seq(x_cum[a], x_cum[a + 1L], length.out = n)
      data.frame(
        pie_group = paste0(pie_id, "_", a),
        ancestry = factor(a, levels = seq_len(A)),
        x = center[1L] + c(cos(t2p), 0) * radius,
        y = center[2L] + c(sin(t2p), 0) * radius,
        is_target = is_target,
        stringsAsFactors = FALSE
      )
    }))
  }

  world_df <- map_data("world")
  showsource <- rep(FALSE, nrow(sources))
  tmax <- 0
  pie_dfs <- list()
  for (i in seq_len(nrow(sources))) {
    if (any(is.na(sourcelocs[i, ]))) next
    if (any(vapply(seq_len(A), function(l) rank(-sources[, l])[i] <= 5, FALSE))) {
      tmax <- max(tmax, sum(sources[i, ]))
      pie_dfs[[length(pie_dfs) + 1L]] <- make_pie_df(paste0("src_", i), sourcelocs[i, ], sum(sources[i, ]) * 10, sources[i, ])
      showsource[i] <- TRUE
    }
  }

  target_pie_df <- NULL
  arrow_df <- NULL
  if (!is.null(target)) {
    ii <- which(geolocs[, 1L] == target)
    if (length(ii) > 0L) {
      t_xy <- c(as.numeric(geolocs[ii[1L], 2L]), as.numeric(geolocs[ii[1L], 3L]))
      rad <- 1.5 * tmax * 10
      t_alpha <- if (!is.null(alpha)) Reduce("+", alpha) / length(alpha) else rep(1 / A, A)
      target_pie_df <- make_pie_df("target", t_xy, rad, t_alpha, is_target = TRUE)
      idx_show <- which(showsource)
      if (length(idx_show) > 0L) {
        dx <- t_xy[1L] - sourcelocs[idx_show, 1L]
        dy <- t_xy[2L] - sourcelocs[idx_show, 2L]
        ang <- atan2(dy, dx)
        arrow_df <- data.frame(
          x = sourcelocs[idx_show, 1L],
          y = sourcelocs[idx_show, 2L],
          xend = t_xy[1L] - rad * cos(ang),
          yend = t_xy[2L] - rad * sin(ang)
        )
      }
    }
  }

  p <- ggplot() +
    geom_polygon(data = world_df, aes(x = .data$long, y = .data$lat, group = .data$group),
                 fill = "lightgray", colour = "darkgray", linewidth = 0.2) +
    coord_quickmap(xlim = c(-125, 155), ylim = c(-46, 63), expand = FALSE) +
    scale_fill_manual(values = colvec) +
    labs(x = NULL, y = NULL, fill = "Ancestry") +
    theme_mosaic(base_size = 11) +
    theme(
      panel.background = element_rect(fill = "lightblue", colour = NA),
      axis.line = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank()
    )

  if (length(pie_dfs) > 0L) {
    src_pies <- do.call(rbind, pie_dfs)
    p <- p + geom_polygon(data = src_pies, aes(x = .data$x, y = .data$y, group = .data$pie_group, fill = .data$ancestry), colour = NA)
  }
  if (!is.null(target_pie_df)) {
    p <- p + geom_polygon(data = target_pie_df, aes(x = .data$x, y = .data$y, group = .data$pie_group, fill = .data$ancestry),
                          colour = "black", linewidth = 0.6)
  }
  if (!is.null(arrow_df)) {
    p <- p + geom_segment(data = arrow_df, aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend),
                          linewidth = 0.7, arrow = arrow(length = unit(0.1, "inches")))
  }
  return(p)
}

#' Plot Multi-Chromosome Local Ancestry Karyogram for One Individual
#'
#' Creates a `ggplot2` genome-wide karyogram of diploid posterior local ancestry
#' segments across all analysed chromosomes for individual `ind`, plotted
#' against genetic (`dist = "genetic"`) or physical (`dist = "physical"`)
#' distance, with optional side-by-side comparison to ground-truth local
#' ancestry `g.true_anc`.
#'
#' @param t.A Integer number of ancestries.
#' @param chrnos Integer vector of chromosome numbers.
#' @param localanc List of `A x NUMA x G` posterior local ancestry arrays.
#' @param g.loc List of physical gridpoint coordinate vectors (bp).
#' @param GpcM Numeric number of gridpoints per centiMorgan.
#' @param ind Integer 1-based diploid individual index.
#' @param dist Character `"genetic"` (default, cM) or `"physical"` (Mb).
#' @param cexa Numeric font-size scaling factor (default `1.5`).
#' @param m.lab Character title / individual label.
#' @param g.true_anc Optional list of ground-truth `A x NUMA x G` local ancestry
#'   arrays.
#'
#' @return A `ggplot` object.
#' @export
#'
#' @examples
#' la <- list(
#'   array(c(0.9, 0.1), dim = c(2, 2, 40)),
#'   array(c(0.2, 0.8), dim = c(2, 2, 30))
#' )
#' gloc <- list(seq(1e6, 4e7, length.out = 40), seq(1e6, 3e7, length.out = 30))
#' p <- karyogram(2, 21:22, la, gloc, GpcM = 60, ind = 1)
karyogram=function(t.A, chrnos, localanc, g.loc, GpcM, ind, dist="genetic", cexa=1.5, m.lab=paste("individual", ind), g.true_anc=NULL) {
  colvec <- mosaic_colors(t.A)
  hap <- c(ind*2L - 1L, ind*2L)

  build_karyo_df <- function(anc_list, src_label) {
    do.call(rbind, lapply(seq_along(chrnos), function(ch) {
      G <- length(g.loc[[ch]])
      pos <- if (dist == "physical") g.loc[[ch]] * 1e-6 else (0:(G - 1L)) / GpcM
      mat <- matrix(anc_list[[ch]][seq_len(t.A), hap[1L], ] + anc_list[[ch]][seq_len(t.A), hap[2L], ], nrow = t.A, ncol = G)
      df_ch <- build_ribbon_df(pos, mat)
      df_ch$ymin <- chrnos[ch] - 0.4 + 0.4 * df_ch$ymin
      df_ch$ymax <- chrnos[ch] - 0.4 + 0.4 * df_ch$ymax
      df_ch$chr <- chrnos[ch]
      df_ch$grp <- paste0(chrnos[ch], "_", df_ch$ancestry)
      df_ch$source <- src_label
      df_ch
    }))
  }

  if (is.null(g.true_anc)) {
    df <- build_karyo_df(localanc, m.lab)
  } else {
    lbl_est <- paste0("E[", m.lab, "]")
    lbl_true <- paste0("truth[", m.lab, "]")
    df <- rbind(build_karyo_df(localanc, lbl_est), build_karyo_df(g.true_anc, lbl_true))
    df$source <- factor(df$source, levels = c(lbl_est, lbl_true))
  }

  xlab_txt <- if (dist == "physical") "position (Mb)" else "genetic position (cM)"
  p <- ggplot(df, aes(x = .data$x, ymin = .data$ymin, ymax = .data$ymax, fill = .data$ancestry, group = .data$grp)) +
    geom_ribbon() +
    scale_fill_manual(values = colvec) +
    scale_x_continuous(expand = c(0, 0, 0.02, 0)) +
    scale_y_continuous(breaks = chrnos, labels = chrnos) +
    labs(x = xlab_txt, y = "chromosome", fill = "Ancestry") +
    theme_mosaic(base_size = 10 * cexa)

  if (is.null(g.true_anc)) {
    p <- p + labs(title = m.lab)
  } else {
    p <- p + facet_wrap(~source, ncol = 2L)
  }
  return(p)
}
