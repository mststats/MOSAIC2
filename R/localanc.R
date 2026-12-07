# function to calculate the local ancestry estimates based on temporarily constructed parts of the gridded forward-backward probabilities 
get_localanc=function(t.NUMP, t.nchrno, t.max.donors, t.donates, t.donatesl, t.donatesr, t.transitions, t.umatch, t.maxmatchsize, t.d.w, t.t.w, 
                      t.gobs, t.mutmat, t.maxmiss, t.initProb, t.label, t.ndonors, t.flips, t.HPC,  
                      t.G,t.A,t.kLL,t.NUMA,t.NUMI,tol=1e-8,t.g.true_anc=NULL) {
  localanc<-vector("list", t.nchrno)
  THIN=ifelse(t.max.donors==t.NUMP, FALSE, TRUE)
  t.NUMI=max(1L, as.integer((t.NUMA + 1L) / 2L))

  collapse_gfb <- function(tmp2, t.A, t.kLL, G_ch) {
    ans <- matrix(0, t.A, G_ch)
    for (j in 1:t.A) {
      cols <- ((j - 1L) * t.kLL + 1L):(j * t.kLL)
      ans[j, ] <- rowSums(tmp2[, cols, drop = FALSE])
    }
    ans
  }

  if (t.HPC==2)
  {
    tmp_all<-foreach(ch_ind=1:(t.nchrno*t.NUMI)) %dopar% 
    {
      ch=as.integer((ch_ind-0.5)/t.NUMI)+1L
      ind=(ch_ind-1L)%%t.NUMI+1L
      haps <- if (t.NUMA == 1L) 1L else c(ind*2L - 1L, ind*2L)
      donates_chr_ind=getdonates_ind(t.donates[[ch]][[ind]])
      donatesl_chr_ind=getdonates_ind(t.donatesl[[ch]][[ind]])
      donatesr_chr_ind=getdonates_ind(t.donatesr[[ch]][[ind]])
      res_ind <- lapply(haps, function(k) {
        t.fors<-rep(0,t.G[ch]*t.max.donors*t.A);t.sumfors<-matrix(0,t.G[ch],t.A);t.scalefactor<-rep(0,t.G[ch]);
        cppforward(k,t.NUMA,t.max.donors,THIN,t.NUMP,t.kLL,t.A,0,t.G[ch],t.G[ch],t.transitions[[ind]],t.umatch[[ch]],t.maxmatchsize[ch],t.d.w[[ch]],t.t.w[[ch]],t.gobs[[ch]][[ind]],
                   t.mutmat,t.maxmiss,t.initProb[k,],t.label,t.ndonors[[ch]][[ind]],donates_chr_ind,donatesl_chr_ind,t.flips[[ind]][[ch]],t.fors,t.sumfors,t.scalefactor)
        t.backs<-rep(0,t.G[ch]*t.max.donors*t.A);t.scalefactorb<-rep(0,t.G[ch]);
        cppbackward(k,t.NUMA,t.max.donors,THIN,t.NUMP,t.A,0,t.G[ch],t.G[ch],t.transitions[[ind]],t.umatch[[ch]],t.maxmatchsize[ch],t.d.w[[ch]],t.t.w[[ch]],t.gobs[[ch]][[ind]],
                    t.mutmat,t.maxmiss,t.label,t.ndonors[[ch]][[ind]],donates_chr_ind,donatesr_chr_ind,t.flips[[ind]][[ch]],t.backs,t.scalefactorb)
        tmp2=cppgforback(t.max.donors,THIN,t.kLL,t.NUMP,t.label,t.A,t.G[ch],t.ndonors[[ch]][[ind]],donates_chr_ind,t.fors,t.backs)
        collapse_gfb(tmp2, t.A, t.kLL, t.G[ch])
      })
      rm(donates_chr_ind,donatesl_chr_ind,donatesr_chr_ind)
      res_ind
    }
    for (ch in 1:t.nchrno) {
      localanc[[ch]] <- array(0, c(t.A, t.NUMA, t.G[ch]))
      for (ind in 1:t.NUMI) {
        ch_ind <- (ch - 1L) * t.NUMI + ind
        haps <- if (t.NUMA == 1L) 1L else c(ind*2L - 1L, ind*2L)
        for (hi in seq_along(haps)) {
          k <- haps[hi]
          mat <- tmp_all[[ch_ind]][[hi]]
          mat[mat < tol] <- tol
          mat[mat > (1 - tol)] <- 1 - tol
          localanc[[ch]][, k, ] <- sweep(mat, 2L, colSums(mat), "/")
        }
      }
    }
  } else {
    for (ch in 1:t.nchrno)
    {
      localanc[[ch]]<-array(0,c(t.A,t.NUMA,t.G[ch]))
      if (t.HPC==1)
      {
        donates_chr=getdonates(t.donates[[ch]],t.NUMI)
        donatesl_chr=getdonates(t.donatesl[[ch]],t.NUMI)
        donatesr_chr=getdonates(t.donatesr[[ch]],t.NUMI)
        tmplocalanc<-foreach(k=1:t.NUMA) %dopar% 
        {
          ind=as.integer((k+1)/2)
          t.fors<-rep(0,t.G[ch]*t.max.donors*t.A);t.sumfors<-matrix(0,t.G[ch],t.A);t.scalefactor<-rep(0,t.G[ch]);
          cppforward(k,t.NUMA,t.max.donors,THIN,t.NUMP,t.kLL,t.A,0,t.G[ch],t.G[ch],t.transitions[[ind]],t.umatch[[ch]],t.maxmatchsize[ch],t.d.w[[ch]],t.t.w[[ch]],t.gobs[[ch]][[ind]],
                     t.mutmat,t.maxmiss,t.initProb[k,],t.label,t.ndonors[[ch]][[ind]],donates_chr[[ind]],donatesl_chr[[ind]],t.flips[[ind]][[ch]],t.fors,t.sumfors,t.scalefactor)
          t.backs<-rep(0,t.G[ch]*t.max.donors*t.A);t.scalefactorb<-rep(0,t.G[ch]);
          cppbackward(k,t.NUMA,t.max.donors,THIN,t.NUMP,t.A,0,t.G[ch],t.G[ch],t.transitions[[ind]],t.umatch[[ch]],t.maxmatchsize[ch],t.d.w[[ch]],t.t.w[[ch]],t.gobs[[ch]][[ind]],
                      t.mutmat,t.maxmiss,t.label,t.ndonors[[ch]][[ind]],donates_chr[[ind]],donatesr_chr[[ind]],t.flips[[ind]][[ch]],t.backs,t.scalefactorb)
          tmp2=cppgforback(t.max.donors,THIN,t.kLL,t.NUMP,t.label,t.A,t.G[ch],t.ndonors[[ch]][[ind]],donates_chr[[ind]],t.fors,t.backs)
          collapse_gfb(tmp2, t.A, t.kLL, t.G[ch])
        }
      }
      if (!t.HPC)
      {
        tmplocalanc<-foreach(k=1:t.NUMA) %dopar% 
        {
          ind=as.integer((k+1)/2)
          t.fors<-rep(0,t.G[ch]*t.max.donors*t.A);t.sumfors<-matrix(0,t.G[ch],t.A);t.scalefactor<-rep(0,t.G[ch]);
          cppforward(k,t.NUMA,t.max.donors,THIN,t.NUMP,t.kLL,t.A,0,t.G[ch],t.G[ch],t.transitions[[ind]],t.umatch[[ch]],t.maxmatchsize[ch],t.d.w[[ch]],t.t.w[[ch]],t.gobs[[ch]][[ind]],
                     t.mutmat,t.maxmiss,t.initProb[k,],t.label,t.ndonors[[ch]][[ind]],t.donates[[ch]][[ind]],t.donatesl[[ch]][[ind]],t.flips[[ind]][[ch]],t.fors,t.sumfors,t.scalefactor)
          t.backs<-rep(0,t.G[ch]*t.max.donors*t.A);t.scalefactorb<-rep(0,t.G[ch]);
          cppbackward(k,t.NUMA,t.max.donors,THIN,t.NUMP,t.A,0,t.G[ch],t.G[ch],t.transitions[[ind]],t.umatch[[ch]],t.maxmatchsize[ch],t.d.w[[ch]],t.t.w[[ch]],t.gobs[[ch]][[ind]],
                      t.mutmat,t.maxmiss,t.label,t.ndonors[[ch]][[ind]],t.donates[[ch]][[ind]],t.donatesr[[ch]][[ind]],t.flips[[ind]][[ch]],t.backs,t.scalefactorb)
          tmp2=cppgforback(t.max.donors,THIN,t.kLL,t.NUMP,t.label,t.A,t.G[ch],t.ndonors[[ch]][[ind]],t.donates[[ch]][[ind]],t.fors,t.backs)
          collapse_gfb(tmp2, t.A, t.kLL, t.G[ch])
        }
      }
      for (k in 1:t.NUMA)
      {
        mat <- tmplocalanc[[k]]
        mat[mat < tol] <- tol
        mat[mat > (1 - tol)] <- 1 - tol
        localanc[[ch]][, k, ] <- sweep(mat, 2L, colSums(mat), "/")
      }
    }
  }

  lans=list(localanc=localanc)
  # re-order truth to be same labels
  if (!is.null(t.g.true_anc))
  {
    r.ord<-function(ord) 
    {
      tmp.anc<-t.g.true_anc
      for (ch in 1:t.nchrno) tmp.anc[[ch]][,,]=t.g.true_anc[[ch]][ord,,]
      return(dip_fr(tmp.anc,localanc))
    }
    all.ord<-permn(t.A)
    best.r <- -Inf
    best.ord <- all.ord[[1]]
    for (i in seq_along(all.ord)) {
      val <- r.ord(all.ord[[i]])
      if (is.finite(val) && val > best.r) {
        best.r <- val
        best.ord <- all.ord[[i]]
      }
    }
    for (ch in 1:t.nchrno) 
      t.g.true_anc[[ch]][,,]<-t.g.true_anc[[ch]][best.ord,,]
    lans$g.true_anc=t.g.true_anc
  }
  return(lans)
}

# function to calculate the local ancestry estimates based on the gridded forward-backward probabilities gfbs
get_localanc_using_gfbs=function(t.NUMP, t.nchrno, t.max.donors, t.donates, t.donatesl, t.donatesr, t.transitions, t.umatch, t.maxmatchsize, t.d.w, t.t.w, 
                      t.gobs, t.mutmat, t.maxmiss, t.initProb, t.label, t.ndonors, t.flips, t.HPC,  
                      t.G,t.A,t.kLL,t.NUMA,t.NUMI,tol=1e-8,t.g.true_anc=NULL) {
  t.gfbs=get_gfbs(t.NUMP, t.nchrno, t.max.donors, t.donates, t.donatesl, t.donatesr, t.NUMA, t.A, t.G, t.kLL, t.transitions, t.umatch, t.maxmatchsize, 
                  t.d.w, t.t.w, t.gobs, t.mutmat, t.maxmiss, t.initProb, t.label, t.ndonors, t.flips, t.HPC)
  localanc<-list()
  for (ch in 1:t.nchrno)
  {
    localanc[[ch]]<-array(1/t.A,c(t.A,t.NUMA,t.G[ch]))
    for (k in 1:t.NUMA)
    {
      mat <- matrix(0, t.A, t.G[ch])
      for (j in 1:t.A) {
        cols <- ((j - 1L) * t.kLL + 1L):(j * t.kLL)
        mat[j, ] <- rowSums(t.gfbs[[ch]][[k]][, cols, drop = FALSE])
      }
      mat[mat < tol] <- tol
      mat[mat > (1 - tol)] <- 1 - tol
      localanc[[ch]][, k, ] <- sweep(mat, 2L, colSums(mat), "/")
    }
  }
  ans=list(localanc=localanc)
  # re-order truth to be same labels
  if (!is.null(t.g.true_anc))
  {
    r.ord<-function(ord) 
    {
      tmp.anc<-t.g.true_anc
      for (ch in 1:t.nchrno) tmp.anc[[ch]][,,]=t.g.true_anc[[ch]][ord,,]
      return(dip_fr(tmp.anc,localanc))
    }
    all.ord<-permn(t.A)
    best.r <- -Inf
    best.ord <- all.ord[[1]]
    for (i in seq_along(all.ord)) {
      val <- r.ord(all.ord[[i]])
      if (is.finite(val) && val > best.r) {
        best.r <- val
        best.ord <- all.ord[[i]]
      }
    }
    for (ch in 1:t.nchrno) 
      t.g.true_anc[[ch]][,,]<-t.g.true_anc[[ch]][best.ord,,]
    ans$g.true_anc=t.g.true_anc
  }
  return(ans)
}

# O(S log G) nearest gridpoint lookup using findInterval on sorted grid locations
nearest_grid_map <- function(pos, glocs) {
  G <- length(glocs)
  if (G <= 1L) return(rep(1L, length(pos)))
  idx <- findInterval(pos, glocs)
  left <- pmax(1L, pmin(idx, G - 1L))
  right <- left + 1L
  use_right <- (idx >= G) | ((idx > 0L) & (abs(pos - glocs[right]) < abs(pos - glocs[left])))
  as.integer(ifelse(use_right, right, left))
}

#' Map Gridded Local Ancestry Arrays Back to Physical SNP Positions
#'
#' Maps values defined on \pkg{MOSAIC2}'s uniform recombination-distance grid
#' onto physical SNP positions by nearest-gridpoint lookup, either for a single
#' chromosome (`grid_to_pos_chr`) or across all analysed chromosomes by reading
#' SNP coordinates from `snpfile.<chr>` (`grid_to_pos`).
#'
#' @param x For `grid_to_pos_chr`, a 2D (`A x G`) or 3D (`A x NUMA x G`) gridded
#'   array on one chromosome. For `grid_to_pos`, a list of such arrays across
#'   `chrnos`.
#' @param pos Numeric vector of physical SNP positions (bp) on one chromosome.
#' @param pathin Character path to directory containing `snpfile.<chr>` files.
#' @param glocs For `grid_to_pos_chr`, numeric vector of gridpoint physical
#'   coordinates (bp); for `grid_to_pos`, a list of such vectors across
#'   `chrnos`.
#' @param chrnos Integer vector of chromosome numbers.
#'
#' @return For `grid_to_pos_chr`, an array matching `x` with its final dimension
#'   indexed by SNP positions `pos`. For `grid_to_pos`, a list of such arrays
#'   across `chrnos`.
#' @export
#'
#' @examples
#' grid_arr <- array(c(0.9, 0.1), dim = c(2, 2, 10))
#' glocs <- seq(100, 1000, by = 100)
#' snp_arr <- grid_to_pos_chr(grid_arr, pos = c(120, 480, 950), glocs = glocs)
grid_to_pos_chr=function(x,pos,glocs) { # arguments are thing-to-map, SNP positions, grid locations
  g.map <- nearest_grid_map(pos, glocs)
  if (length(dim(x))==2)
    ans=x[,g.map,drop=FALSE]
  if (length(dim(x))==3)
    ans=x[,,g.map,drop=FALSE]
  return(ans)
}

#' @rdname grid_to_pos_chr
#' @export
grid_to_pos=function(x,pathin,glocs,chrnos) { # arguments are thing-to-map, SNP positions, grid locations
  ans=list()
  for (ch in 1:length(chrnos)) {
    pos=read.table(file.path(pathin,paste0("snpfile.",chrnos[ch])))[,4]
    ans[[ch]] <- grid_to_pos_chr(x[[ch]], pos, glocs[[ch]])
  }
  return(ans)
}

#' Compute Genome-Wide Ancestry Proportions from Local Ancestry Arrays
#'
#' Calculates overall (`alpha_from_local`) or individual-specific
#' (`alpha_from_local_ind`) ancestry proportions by averaging posterior local
#' ancestry probabilities across all gridpoints and chromosomes.
#'
#' @param y List of `A x NUMA x G` posterior local ancestry arrays (one per
#'   chromosome).
#' @param ind Integer 1-based diploid individual index.
#'
#' @return Numeric vector of length `A` summing to `1`.
#' @export
#'
#' @examples
#' la <- list(array(c(0.7, 0.3), dim = c(2, 4, 20)))
#' alpha_from_local(la)
#' alpha_from_local_ind(la, 1)
alpha_from_local=function(y) {
  A <- dim(y[[1]])[1]
  ans <- rowSums(matrix(sapply(y, function(x) apply(x, 1, sum)), nrow = A))
  return(ans / sum(ans))
}

#' @rdname alpha_from_local
#' @export
alpha_from_local_ind=function(y,ind) {
  A <- dim(y[[1]])[1]
  haps <- if (dim(y[[1]])[2] == 1L) 1L else c(ind*2L - 1L, ind*2L)
  ans <- rowSums(matrix(sapply(y, function(x) apply(x[, haps, , drop = FALSE], 1, sum)), nrow = A))
  return(ans / sum(ans))
}
