# Helper to assemble coancestry curves from per-chromosome sufficient statistics
coancs_from_stats <- function(stats_list, drange, boot_inds = NULL) {
  nchrno <- length(stats_list)
  A <- dim(stats_list[[1]]$prod_sum)[1]
  U <- dim(stats_list[[1]]$prod_sum)[3]
  D <- length(drange)

  tot_prod <- array(0, c(A, A, U, D))
  tot_left <- array(0, c(A, U, D))
  tot_right <- array(0, c(A, U, D))
  tot_anc <- matrix(0, A, U)
  tot_len <- numeric(D)
  tot_G <- 0

  for (ch in seq_len(nchrno)) {
    st <- stats_list[[ch]]
    if (is.null(boot_inds)) {
      tot_prod <- tot_prod + st$prod_sum
      tot_left <- tot_left + st$left_sum
      tot_right <- tot_right + st$right_sum
      tot_anc <- tot_anc + st$anc_sum
    } else {
      idx <- boot_inds[, ch]
      tot_prod <- tot_prod + st$prod_sum[, , idx, , drop = FALSE]
      tot_left <- tot_left + st$left_sum[, idx, , drop = FALSE]
      tot_right <- tot_right + st$right_sum[, idx, , drop = FALSE]
      tot_anc <- tot_anc + st$anc_sum[, idx, drop = FALSE]
    }
    tot_len <- tot_len + st$len
    tot_G <- tot_G + st$G
  }

  ancprobs <- tot_anc / tot_G
  relprobs <- array(NaN, c(A, A, U, D))
  len_arr <- array(rep(tot_len, each = U), c(U, D))
  for (i in seq_len(A)) {
    li <- matrix(tot_left[i, , ], nrow = U, ncol = D)
    ri <- matrix(tot_right[i, , ], nrow = U, ncol = D)
    pii <- matrix(tot_prod[i, i, , ], nrow = U, ncol = D)
    relprobs[i, i, , ] <- (pii * len_arr) / (li * ri)
    if (i < A) {
      for (j in (i + 1L):A) {
        lj <- matrix(tot_left[j, , ], nrow = U, ncol = D)
        rj <- matrix(tot_right[j, , ], nrow = U, ncol = D)
        pij <- matrix(tot_prod[i, j, , ], nrow = U, ncol = D)
        val <- (pij * len_arr) / (li * rj + lj * ri)
        relprobs[i, j, , ] <- val
        relprobs[j, i, , ] <- val
      }
    }
  }
  relprobs[is.na(relprobs)] <- 1 # remove uninformative ones
  list(relprobs = relprobs, ancprobs = ancprobs, drange = drange)
}

# functions to calculate coancestry curves along target genomes based on relative probabilities of pairs of ancestries at various genomic distances

#' Compute Empirical Coancestry Curves Across Recombination Distances
#'
#' Computes relative probabilities of observing pairs of latent ancestries
#' separated by recombination distances ranging from `min.cM` to `max.cM` cM
#' across all chromosomes and target individuals (or haplotypes).
#'
#' @param t.localanc List of `A x NUMA x G` posterior local ancestry arrays
#'   (one per chromosome).
#' @param gap Numeric genetic distance in Morgans between consecutive
#'   gridpoints (`dr = 1 / (100 * GpcM)`).
#' @param MODE Character `"DIP"` (default, diploid individuals) or `"HAP"`
#'   (haploid chromosomes).
#' @param min.cM Numeric minimum genetic lag in centiMorgans (default `0`).
#' @param max.cM Numeric maximum genetic lag in centiMorgans (default `50`,
#'   clamped to the shortest analysed chromosome if necessary).
#' @param gby Integer gridpoint stride between evaluated lags (default `5`).
#'
#' @return A named list with elements:
#'   \itemize{
#'     \item `relprobs`: `A x A x U x D` array of per-sample relative
#'       coancestry probabilities across `D` distance lags.
#'     \item `ancprobs`: `A x U` matrix of sample-average ancestry dosages.
#'     \item `drange`: Integer vector of evaluated gridpoint lags.
#'   }
#' @export
#'
#' @examples
#' set.seed(1)
#' la <- list(array(runif(2 * 4 * 200), dim = c(2, 4, 200)))
#' la[[1]][2, , ] <- 1 - la[[1]][1, , ]
#' cc <- create_coancs(la, gap = 1 / 6000, max.cM = 2)
create_coancs <- function(t.localanc, gap, MODE="DIP", min.cM=0, max.cM=50, gby=5)
{
  nchrno <- length(t.localanc)
  min_G <- min(vapply(t.localanc, function(x) dim(x)[3], 0L))
  maxconsidered <- as.integer(max.cM / gap / 100)
  if (maxconsidered >= min_G) {
    maxconsidered <- max(0L, min_G - 1L)
    max.cM <- 100 * gap * maxconsidered
    warning("########## trying to fit curves on longer segments than total length of shortest chromosome : changing max.cM to ", max.cM, " cM #########", immediate.=TRUE)
  }
  minconsidered <- as.integer(min.cM / gap / 100)
  drange <- as.integer(seq(minconsidered, maxconsidered, by = gby))
  NUMA <- dim(t.localanc[[1]])[2]
  lpop <- dim(t.localanc[[1]])[1]
  diploid <- (MODE == "DIP")
  if (diploid && NUMA < 2L) {
    warning("########## MODE='DIP' requested with only 1 haplotype; switching to MODE='HAP' ##########", immediate.=TRUE)
    diploid <- FALSE
  }
  stats_list <- lapply(seq_len(nchrno), function(ch) {
    cpp_coancs_chr(t.localanc[[ch]], lpop, NUMA, dim(t.localanc[[ch]])[3], drange, diploid)
  })
  coancs_from_stats(stats_list, drange)
}
r_create_coancs <- create_coancs

#' Fit and Plot Exponential Decay Coancestry Curves to Estimate Admixture Dates
#'
#' Fits single-event (`ndates = 1`) or two-event (`ndates = 2`) exponential
#' decay curves to empirical coancestry curves produced by
#' \code{\link{create_coancs}} to estimate generations since admixture, and
#' optionally displays a faceted `ggplot2` figure showing per-individual,
#' empirical consensus, and fitted decay curves.
#'
#' @param coancs Coancestry list returned by \code{\link{create_coancs}}.
#' @param gap Numeric genetic distance in Morgans between consecutive
#'   gridpoints (`dr`).
#' @param lwd Numeric line-width scaling factor (default `2`).
#' @param cexa Numeric font-size scaling factor (default `2`).
#' @param k Optional integer individual index (`NULL`, the default, fits
#'   weighted consensus curves across individuals).
#' @param popnames Optional character vector of length `A` naming latent
#'   ancestries.
#' @param PLOT Logical; if `TRUE` (default), build the `ggplot` object (and
#'   display it once when `draw = TRUE`, returning the result list invisibly).
#' @param targetname Optional character prefix added to facet strip titles.
#' @param dd Optional integer vector `c(nrow, ncol)` specifying facet grid
#'   dimensions.
#' @param min.cM Numeric minimum distance in cM used for curve fitting
#'   (default `1`).
#' @param max.cM Optional numeric maximum distance in cM used for curve
#'   fitting.
#' @param ylab Character y-axis label (default `"relative prob."`).
#' @param plotall Logical; if `TRUE` (default when `k` is `NULL`), overlay
#'   individual coancestry curves in grey.
#' @param axisall Logical; if `FALSE` (default), restrict y-axis range to the
#'   consensus and fitted curves rather than noisy individual curves.
#' @param transalpha Numeric transparency exponent for individual curves
#'   (default `0.5`).
#' @param verbose Logical; if `TRUE`, print optimiser diagnostics (default
#'   `FALSE`).
#' @param anc.thresh Numeric threshold (as a multiple of mean squared dosage)
#'   for retaining individuals in consensus curves (default `0.2`).
#' @param asym Logical; if `TRUE`, fix the exponential asymptote to `1`
#'   (default `FALSE`).
#' @param samedates Logical; if `TRUE`, constrain all ancestry pairs to share a
#'   single decay rate (default `FALSE`).
#' @param ndates Integer `1` (default) or `2` exponential decay components per
#'   ancestry pair.
#' @param optmethod Character optimisation method passed to
#'   \code{\link[stats]{optim}} (default `"BFGS"`).
#' @param draw Logical; if `TRUE` (defaults to `PLOT`), print the `ggplot`
#'   object when `PLOT = TRUE`.
#'
#' @return A named list containing `params`, `relcurve`, `gens.matrix`,
#'   `kweights`, `keep`, and `plot` (the `ggplot` object when `PLOT = TRUE`).
#'   Returned invisibly when `PLOT && draw` is `TRUE`.
#' @export
#'
#' @examples
#' set.seed(1)
#' la <- list(array(runif(2 * 4 * 300), dim = c(2, 4, 300)))
#' la[[1]][2, , ] <- 1 - la[[1]][1, , ]
#' cc <- create_coancs(la, gap = 1 / 6000, max.cM = 3)
#' fit <- plot_coanccurves(cc, gap = 1 / 6000, min.cM = 0.2, PLOT = FALSE)
plot_coanccurves<-function(coancs,gap,lwd=2,cexa=2,k=NULL,popnames=NULL,PLOT=TRUE,targetname=NULL,dd=NULL,min.cM=1,max.cM=NULL,ylab="relative prob.",
                           plotall=(is.null(k)),axisall=FALSE,transalpha=0.5,verbose=FALSE,anc.thresh=0.2,asym=FALSE,samedates=FALSE,ndates=1,optmethod="BFGS",draw=PLOT)
{
  lpop<-dim(coancs$relprobs)[1]
  # ancprobs sums to 2 in DIP mode and 1 in HAP mode
  anc_scale <- max(1, round(mean(colSums(coancs$ancprobs), na.rm=TRUE)))
  if (any(rowMeans(coancs$ancprobs)/anc_scale < 0.05))
    warning("########## minor ancestry proportions small; may be hard to fit estimate coancestry curves ##########",immediate.=TRUE)
  if (ndates>2) {warning("########## cannot fit more than two dates per pair of ancestries ########## ",immediate.=TRUE);ndates=1}
  if (samedates) {if (ndates==2) warning("########## if samedates specified then cannot fit multiple dates per pair of ancestries ########## ", immediate.=TRUE); ndates=1}
  # plotall indicates whether to plot individual based curves as well as consensus curves
  # axisall indicates whether to use a y-axis limit based on consensus or all curves
  # asym=TRUE fixes asymptote to 1; asym=FALSE (default) estimates asymptote freely
  # samedates=TRUE forces single estimation of all curves; not sensible for (>2)-way
  if (min.cM!=0) 
  {
    drop_min <- which(coancs$drange < (min.cM/gap/100))
    if (length(drop_min) > 0L) {
      coancs$drange <- coancs$drange[-drop_min]
      coancs$relprobs <- coancs$relprobs[, , , -drop_min, drop=FALSE]
    }
  }
  if (!is.null(max.cM))
  {
    drop_max <- which(coancs$drange > (max.cM/gap/100))
    if (length(drop_max) > 0L) {
      coancs$drange <- coancs$drange[-drop_max]
      coancs$relprobs <- coancs$relprobs[, , , -drop_max, drop=FALSE]
    } else {
      warning("########## cannot select this distance (you would need to recompute the coancestry curves); using max distance of ", 
              max(coancs$drange)*100*gap, " ##########", immediate.=TRUE)
    }
  }
  if (samedates & lpop>2)
    warning("########## using samedates for more than 2-way event is not sensible ##########", immediate.=TRUE)
  relcurve=array(0,c(lpop,lpop,dim(coancs$relprobs)[4]))
  kweights=keep=list()
  if (is.null(popnames)) popnames<-1:lpop
  params=array(0,c(lpop,lpop,1+2*ndates))
  if (PLOT && is.null(dd))
  {
    if (lpop==2) {dd <- c(1,3)}
    else if (lpop==3) {dd <- c(2,3)}
    else if (lpop==4) {dd <- c(2,5)}
    else if (lpop==5) {dd <- c(3,5)}
    else if (lpop==6) {dd <- c(3,7)}
    else {
      nplots <- choose(lpop + 1, 2)
      nr <- floor(sqrt(nplots))
      nc <- ceiling(nplots / nr)
      dd <- c(nr, nc)
    }
  }
  for (i in 1:lpop) for (j in 1:lpop)
  {
    if(!is.null(k)) tmpcurve=coancs$relprobs[i,j,k,]
    if (is.null(k))
    { 
      zzi=coancs$ancprobs[i,]
      zzj=coancs$ancprobs[j,]
      zzi=zzi^2;zzj=zzj^2
      kw <- zzi * zzj
      kp <- (zzi > mean(zzi)*anc.thresh & zzj > mean(zzj)*anc.thresh)
      if (all(!kp)) kp[] <- TRUE
      if (verbose) cat("for ancs", i,":",j, "keeping", which(kp), "\n")
      kw[!kp] <- 0
      if (all(kw == 0)) kw[] <- 1
      kw <- kw / sum(kw)
      kweights[[(i-1)*lpop+j]] <- kw
      keep[[(i-1)*lpop+j]] <- kp
      for (kk in seq_along(kw))
        coancs$relprobs[i,j,kk,] <- coancs$relprobs[i,j,kk,] * kw[kk]
      if (dim(coancs$relprobs)[3]==1) tmpcurve=coancs$relprobs[i,j,1,]
      if (dim(coancs$relprobs)[3]>1) tmpcurve=colSums(coancs$relprobs[i,j,,])
    }
    relcurve[i,j,]=tmpcurve
  }
  x=array(NaN,c(lpop,lpop,1+2*ndates));x[,,1]=1 # it'll always be approx 1 for x[1]
  for (i in 1:lpop) for (j in i:lpop)
  {
    closest=relcurve[i,j,which.min(abs(relcurve[i,j,]-1))]
    perc=0.5;someway=(1-perc)*relcurve[i,j,1]+perc*closest # someway b/w closest to 1 and first point on relcurve
    dh=if (relcurve[i,j,1]<1) which((relcurve[i,j,]-someway)>0)[1] else which((relcurve[i,j,]-someway)<0)[1]
    base_amp <- relcurve[i,j,1] - x[i,j,1]
    base_rate <- 5
    if (!is.na(dh) && base_amp != 0) {
      ratio <- (relcurve[i,j,dh] - x[i,j,1]) / base_amp
      if (is.finite(ratio) && ratio > 0) {
        r_est <- sqrt(abs(log(ratio) / coancs$drange[dh] / gap))
        if (is.finite(r_est) && r_est > 0) base_rate <- r_est
      }
    }
    if (!is.finite(base_amp)) base_amp <- 0
    if (ndates == 1L) {
      x[i,j,2] <- base_amp
      x[i,j,3] <- base_rate
    } else {
      # Break symmetry for 2-date exponential mixture so BFGS can separate the two decay rates
      x[i,j,2] <- 0.6 * base_amp
      x[i,j,3] <- 0.5 * base_rate
      x[i,j,4] <- 0.4 * base_amp
      x[i,j,5] <- 1.5 * base_rate
    }
    x[j,i,] <- x[i,j,]
    if (verbose) cat(i,":",j, "before:", x[i,j,],"\n")
  }
  if (!samedates)
  {
    # Exploit symmetry of relcurve: optimize only j >= i and mirror to (j, i)
    for (i in 1:lpop) for (j in i:lpop)
    {
      if (!asym)
      {
        if (ndates==1) {
          mf=function(y) sum((y[2]*exp(-gap*(y[3]^2)*coancs$drange)+y[1]-relcurve[i,j,])^2)
          fit<-optim(x[i,j,], mf, method=optmethod)
        }
        if (ndates==2) {
          mf=function(y) sum((y[2]*exp(-gap*(y[3]^2)*coancs$drange)+y[4]*exp(-gap*(y[5]^2)*coancs$drange)+y[1]-relcurve[i,j,])^2)
          fit<-optim(x[i,j,], mf, method=optmethod)
        }
        x[i,j,]=fit$par
      }
      if (asym)
      {
        if (ndates==1) {
          mf=function(y) sum((y[1]*exp(-gap*(y[2]^2)*coancs$drange)+1-relcurve[i,j,])^2)
          fit<-optim(x[i,j,2:3], mf, method=optmethod)
          x[i,j,2:3]=fit$par
        }
        if (ndates==2) {
          mf=function(y) sum((y[1]*exp(-gap*(y[2]^2)*coancs$drange)+y[3]*exp(-gap*(y[4]^2)*coancs$drange)+1-relcurve[i,j,])^2)
          fit<-optim(x[i,j,2:5], mf, method=optmethod)
          x[i,j,2:5]=fit$par
        }
      }
      x[j,i,] <- x[i,j,]
    }
  }
  if (samedates)
  {
    x[,,3]=mean(x[,,3])
    if (!asym)
    {
      mf=function(y) 
      {
        ans=0;
        l=1
        for (i in 1:lpop) for (j in i:lpop) 
        {
          ans=ans+sum((y[l+1]*exp(-gap*(y[length(y)]^2)*coancs$drange)+y[l]-relcurve[i,j,])^2)
          l=l+2
        }
        ans
      }
      tmp=NULL;for (i in 1:lpop) for (j in i:lpop) tmp=c(tmp,x[i,j,1:2]);tmp=c(tmp,x[1,1,3])
      fit<-optim(tmp, mf, method=optmethod) 
      l=1
      for (i in 1:lpop) for (j in i:lpop) 
      {
        x[i,j,1]=x[j,i,1]=fit$par[l]
        for (d_idx in 1:ndates)
          x[i,j,2*d_idx]=x[j,i,2*d_idx]=fit$par[l+1]
        l=l+2
      }
      x[,,3]=fit$par[length(fit$par)]
    }
    if (asym) 
    {
      mf=function(y) 
      {
        ans=0;
        l=1
        for (i in 1:lpop) for (j in i:lpop) 
        {
          ans=ans+sum((y[l]*exp(-gap*(y[length(y)]^2)*coancs$drange)+1-relcurve[i,j,])^2)
          l=l+1
        }
        ans
      }
      tmp=NULL;for (i in 1:lpop) for (j in i:lpop) tmp=c(tmp,x[i,j,2]);tmp=c(tmp,x[1,1,3])
      fit<-optim(tmp, mf, method=optmethod)
      l=1
      for (i in 1:lpop) for (j in i:lpop) 
      {
        x[i,j,2]=x[j,i,2]=fit$par[l]
        l=l+1
      }
      x[,,3]=fit$par[length(fit$par)]
    }
  }
  for (i in 1:lpop) for (j in 1:lpop)
  {
    if (verbose) cat(i,j, " after:", x[i,j,], "\n")
    for (d_idx in 1:ndates)
      x[i,j,1+d_idx*2]=x[i,j,1+d_idx*2]^2
    params[i,j,]=x[i,j,]
  }
  p <- NULL
  if (PLOT)
  {
    cM_vec <- gap * coancs$drange * 100
    pair_levels <- character(0)
    consensus_dfs <- list()
    ind_dfs <- list()
    for (i in 1:lpop) for (j in i:lpop)
    {
      pair_lbl <- if (ndates == 1L) {
        paste0(targetname, popnames[i], ":", popnames[j], " (", round(x[i, j, 3], 1), ")")
      } else {
        paste0(targetname, popnames[i], ":", popnames[j], " (", round(x[i, j, 3], 1), ",", round(x[i, j, 5], 1), ")")
      }
      pair_levels <- c(pair_levels, pair_lbl)
      fit_vals <- if (ndates == 1L) {
        x[i, j, 2] * exp(-gap * x[i, j, 3] * coancs$drange) + x[i, j, 1]
      } else {
        x[i, j, 2] * exp(-gap * x[i, j, 3] * coancs$drange) + x[i, j, 4] * exp(-gap * x[i, j, 5] * coancs$drange) + x[i, j, 1]
      }
      consensus_dfs[[length(consensus_dfs) + 1L]] <- data.frame(
        pair = pair_lbl,
        cM = cM_vec,
        empirical = relcurve[i, j, ],
        fitted = fit_vals,
        stringsAsFactors = FALSE
      )
      if (is.null(k) && plotall) {
        idx_kp <- which(keep[[(i - 1L) * lpop + j]])
        kw_vec <- kweights[[(i - 1L) * lpop + j]]
        ylim_pair <- range(c(1, relcurve[i, j, ], fit_vals), na.rm = TRUE)
        for (kk in idx_kp) {
          ind_vals <- coancs$relprobs[i, j, kk, ] / kw_vec[kk]
          if (!axisall) {
            ind_vals[ind_vals < ylim_pair[1L] | ind_vals > ylim_pair[2L]] <- NA_real_
          }
          ind_dfs[[length(ind_dfs) + 1L]] <- data.frame(
            pair = pair_lbl,
            cM = cM_vec,
            value = ind_vals,
            ind = kk,
            alpha_w = kw_vec[kk]^(1 - transalpha),
            stringsAsFactors = FALSE
          )
        }
      }
    }
    consensus_df <- do.call(rbind, consensus_dfs)
    consensus_df$pair <- factor(consensus_df$pair, levels = pair_levels)
    lw_main <- max(0.4, 0.35 * lwd)
    p <- ggplot(consensus_df, aes(x = .data$cM))
    if (length(ind_dfs) > 0L) {
      ind_df <- do.call(rbind, ind_dfs)
      ind_df$pair <- factor(ind_df$pair, levels = pair_levels)
      p <- p +
        geom_line(data = ind_df, aes(y = .data$value, group = .data$ind, alpha = .data$alpha_w),
                  colour = "grey65", linewidth = lw_main * 0.5, na.rm = TRUE) +
        scale_alpha_identity()
    }
    p <- p +
      geom_hline(yintercept = 1, colour = "red", linewidth = lw_main * 0.6) +
      geom_line(aes(y = .data$empirical), colour = "black", linewidth = lw_main) +
      geom_line(aes(y = .data$fitted), colour = "#009E73", linewidth = lw_main) +
      facet_wrap(~pair, nrow = dd[1L], ncol = dd[2L], scales = "free_y") +
      labs(x = "cM", y = ylab) +
      theme_mosaic(base_size = 7 * cexa)
    if (draw) print(p)
  }
  res <- list(params=params, relcurve=relcurve, gens.matrix=params[,,c(1+2*(1:ndates))], kweights=kweights, keep=keep, plot=p)
  if (PLOT && draw) return(invisible(res))
  return(res)
}

#' Plot Histogram of Bootstrapped Admixture Date Estimates
#'
#' Creates a `ggplot2` histogram of bootstrapped admixture generation estimates
#' returned by \code{\link{bootstrap_individuals_coanc_curves}} or
#' \code{\link{bootstrap_chromosomes_coanc_curves}}.
#'
#' @param boot_res List returned by
#'   \code{\link{bootstrap_individuals_coanc_curves}} or
#'   \code{\link{bootstrap_chromosomes_coanc_curves}} (or a numeric vector/list
#'   of generation estimates).
#' @param xlab Character x-axis label (default `"generations"`).
#' @param ylab Character y-axis label (default `"count"`).
#' @param main Character plot title (default `"Bootstrapped admixture dates"`).
#' @param bins Integer number of histogram bins (default `20`).
#' @param cexa Numeric font-size scaling factor (default `1`).
#'
#' @return A `ggplot` object.
#' @export
#'
#' @examples
#' p <- plot_bootstrap_dates(list(boot.gens = rnorm(50, mean = 30, sd = 3)))
plot_bootstrap_dates <- function(boot_res, xlab = "generations", ylab = "count", main = "Bootstrapped admixture dates", bins = 20, cexa = 1) {
  vals <- unlist(if (is.list(boot_res) && !is.null(boot_res$boot.gens)) boot_res$boot.gens else boot_res)
  vals <- vals[is.finite(vals)]
  df <- data.frame(gens = vals)
  ggplot(df, aes(x = .data$gens)) +
    geom_histogram(bins = bins, fill = "#56B4E9", colour = "white", alpha = 0.85) +
    labs(title = main, x = xlab, y = ylab) +
    theme_mosaic(base_size = 11 * cexa)
}

#' Bootstrap Coancestry Curve Admixture Dates Across Chromosomes or Individuals
#'
#' Estimates uncertainty around inferred admixture dates (in generations) either
#' by resampling chromosomes across target individuals to form pseudo-individuals
#' (`bootstrap_chromosomes_coanc_curves`) or by resampling target individuals
#' with replacement (`bootstrap_individuals_coanc_curves`).
#'
#' @param coancs Coancestry object returned by \code{\link{create_coancs}}.
#' @param gap Numeric genetic distance in Morgans between consecutive
#'   gridpoints (`dr`).
#' @param localanc List of `A x NUMA x G` posterior local ancestry arrays
#'   (required by `bootstrap_chromosomes_coanc_curves`).
#' @param alpha List of per-individual ancestry proportion vectors of length
#'   `A`.
#' @param nsamps Integer number of bootstrap replicates (default `100`).
#' @param min.cM Numeric minimum genetic distance in cM used for curve fitting
#'   (default `1`).
#' @param max.cM Numeric maximum genetic distance in cM (`50` by default for
#'   chromosome bootstrap; `NULL` for individual bootstrap).
#' @param asym Logical; if `TRUE`, fix exponential asymptote to `1`
#'   (default `FALSE`).
#' @param samedates Logical; if `TRUE`, constrain all ancestry pairs to share a
#'   single decay rate (default `FALSE`).
#' @param optmethod Character optimisation method passed to
#'   \code{\link[stats]{optim}} (default `"BFGS"`).
#' @param thresh Numeric minimum ancestry proportion required to fit an
#'   individual's own date in `kgens` (default `1e-4`).
#' @param gby Integer gridpoint stride between evaluated distance lags
#'   (default `5`).
#'
#' @return A named list with elements:
#'   \itemize{
#'     \item `kgens`: Numeric vector of per-individual date estimates.
#'     \item `boot.gens`: List of `nsamps` `A x A` generation-estimate matrices.
#'   }
#' @export
#'
#' @examples
#' set.seed(1)
#' la <- list(array(runif(2 * 4 * 300), dim = c(2, 4, 300)))
#' la[[1]][2, , ] <- 1 - la[[1]][1, , ]
#' cc <- create_coancs(la, gap = 1 / 6000, max.cM = 3)
#' alpha <- list(c(0.5, 0.5), c(0.5, 0.5))
#' bi <- bootstrap_individuals_coanc_curves(cc, gap = 1 / 6000, alpha = alpha,
#'                                          nsamps = 5, min.cM = 0.2)
bootstrap_chromosomes_coanc_curves=function(coancs,gap,localanc,alpha,nsamps=100,min.cM=1,max.cM=50,asym=FALSE,samedates=FALSE,optmethod="BFGS",thresh=1e-4,gby=5)
{
  NUMA=dim(localanc[[1]])[2]
  NUMI=NUMA/2
  A=dim(localanc[[1]])[1]
  nchrno=length(localanc)
  kgens=rep(NaN,NUMI)
  for (k in 1:NUMI) if (min(alpha[[k]])>thresh) kgens[k]=mean(plot_coanccurves(coancs,gap,k=k,PLOT=FALSE,samedates=samedates,asym=asym,min.cM=min.cM,optmethod=optmethod)$params[,,3],na.rm=TRUE)

  # Precompute per-chromosome, per-individual sufficient statistics ONCE instead of re-scanning localanc nsamps times
  min_G <- min(vapply(localanc, function(x) dim(x)[3], 0L))
  maxconsidered <- as.integer(max.cM / gap / 100)
  if (maxconsidered >= min_G) {
    maxconsidered <- max(0L, min_G - 1L)
    max.cM <- 100 * gap * maxconsidered
    warning("########## trying to fit curves on longer segments than total length of shortest chromosome : changing max.cM to ", max.cM, " cM #########", immediate.=TRUE)
  }
  drange <- as.integer(seq(0L, maxconsidered, by = gby))
  stats_list <- lapply(seq_len(nchrno), function(ch) {
    cpp_coancs_chr(localanc[[ch]], A, NUMA, dim(localanc[[ch]])[3], drange, TRUE)
  })

  boot.gens=vector("list", nsamps)
  pb<-txtProgressBar(min=0,max=nsamps,style=3)
  for (r in 1:nsamps) ## nsamps bootstrap samples
  {
    setTxtProgressBar(pb, r)
    # bootstrap chromosomes; generate NUMI pseudo-individuals using random chromosomes drawn from all inds w/ replacement; see GT S4.4 for details
    boot.inds=matrix(sample.int(NUMI, NUMI*nchrno, replace=TRUE), NUMI, nchrno)
    boot.coancs <- coancs_from_stats(stats_list, drange, boot_inds = boot.inds)
    boot.gens[[r]]=plot_coanccurves(boot.coancs,gap,PLOT=FALSE,samedates=samedates,asym=asym,min.cM=min.cM,optmethod=optmethod)$gens.matrix
  }  
  close(pb)
  return(list(kgens=kgens,boot.gens=boot.gens))
}

#' @rdname bootstrap_chromosomes_coanc_curves
#' @export
bootstrap_individuals_coanc_curves=function(coancs,gap,alpha,nsamps=100,min.cM=1,max.cM=NULL,asym=FALSE,samedates=FALSE,optmethod="BFGS",thresh=1e-4)
{
  NUMI=dim(coancs$ancprobs)[2]
  kgens=rep(NaN,NUMI)
  for (k in 1:NUMI) if (min(alpha[[k]])>thresh) kgens[k]=mean(plot_coanccurves(coancs,gap,k=k,PLOT=FALSE,samedates=samedates,asym=asym,min.cM=min.cM,max.cM=max.cM,optmethod=optmethod)$params[,,3],na.rm=TRUE)
  boot.gens=vector("list", nsamps)
  pb<-txtProgressBar(min=0,max=nsamps,style=3)
  for (r in 1:nsamps) ## nsamps bootstrap samples
  {
    setTxtProgressBar(pb, r)
    boot.inds=sample.int(NUMI, NUMI, replace=TRUE)
    tmp.coancs=coancs
    tmp.coancs$ancprobs=coancs$ancprobs[,boot.inds,drop=FALSE]
    tmp.coancs$relprobs=coancs$relprobs[,,boot.inds,,drop=FALSE]
    boot.gens[[r]]=plot_coanccurves(tmp.coancs,gap,PLOT=FALSE,samedates=samedates,asym=asym,min.cM=min.cM,max.cM=max.cM,optmethod=optmethod)$gens.matrix
  }  
  close(pb)
  return(list(kgens=kgens,boot.gens=boot.gens))
}
