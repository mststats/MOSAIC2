# function to compute mapping from markers to evenly spaced (in genetic distance) gridpoints
# t.S_chr is number of observed loci, t.G_chr is number of gridpoints; note this is called for a particular chromosome
create_grid=function(t.target,t.G_chr,t.S_chr,t.g.map, t.chrno, t.NUMA, t.A, t.umatch_chr, t.t.w_chr, t.true_anc_chr=NULL, t.locs, t.NUMI,
                     verbose=TRUE){
  if (verbose) cat("mapping chr", t.chrno, "to a grid...\n")
  # need to evenly spread total gridpoints across chromosomes s.t. each gap is the same #morgans
  # create a map of observed loci to gridded loci; grid is even on rates not physical distances
  if (verbose) cat("Finding number at each location on chr", t.chrno, "...\n")
  # O(S) computation of gridpoint SNP counts and mean physical position per gridpoint
  g_counts <- tabulate(t.g.map, nbins = t.G_chr)
  nonempty <- which(g_counts > 0L)
  g.loc_chr <- numeric(t.G_chr)
  g.loc_chr[nonempty] <- as.numeric(rowsum(t.locs, t.g.map, reorder = TRUE)) / g_counts[nonempty]

  if (t.target == "simulated")
  {
    if (verbose) cat("Mapping true ancestry array for chr", t.chrno, "to the grid\n")
    g.true_anc_chr <- array(0, c(t.A, t.NUMA, t.G_chr))
    inv_counts <- 1 / g_counts[nonempty]
    for (i in 1:t.A) {
      for (k in 1:t.NUMA) {
        g.true_anc_chr[i, k, nonempty] <- as.numeric(rowsum(t.true_anc_chr[i, k, ], t.g.map, reorder = TRUE)) * inv_counts
      }
    }
  }

  emptyg <- which(g_counts == 0L)
  if (length(emptyg) > 0L && length(nonempty) > 0L)
  {
    # Linearly interpolate empty gridpoints from original non-empty gridpoints (rule = 2 clamps ends to nearest non-empty)
    g.loc_chr <- approx(x = nonempty, y = g.loc_chr[nonempty], xout = seq_len(t.G_chr), method = "linear", rule = 2)$y
    if (t.target == "simulated") {
      for (i in 1:t.A) {
        for (k in 1:t.NUMA) {
          g.true_anc_chr[i, k, ] <- approx(x = nonempty, y = g.true_anc_chr[i, k, nonempty],
                                           xout = seq_len(t.G_chr), method = "linear", rule = 2)$y
        }
      }
    }
  }
  rm(emptyg)

  gobs_chr <- list()
  maxmatch_chr <- max(vapply(t.umatch_chr, max, 0L))
  maxmiss_chr <- 0L
  for (ind in 1:t.NUMI) 
  {
    haps <- if (t.NUMA == 1L) 1L else c(ind * 2L - 1L, ind * 2L)
    ind_gobs <- integer(t.G_chr)
    ind_gmin <- integer(t.G_chr)
    for (g in seq_len(t.G_chr)) {
      um <- t.umatch_chr[[g]]
      if (length(um) > 1L || um[1L] > 0L) {
        cols <- t.t.w_chr$w[[g]][haps] + 1L
        vals <- um[, cols, drop = FALSE]
        ind_gobs[g] <- max(vals)
        ind_gmin[g] <- min(vals)
      }
    }
    gobs_chr[[ind]] <- ind_gobs
    maxmiss_chr <- max(maxmiss_chr, max(ind_gobs - ind_gmin))
  }
  if (t.target == "simulated") {
    return(list(g.loc_chr = g.loc_chr, gobs_chr = gobs_chr, maxmatch_chr = maxmatch_chr,
                maxmiss_chr = maxmiss_chr, g.true_anc_chr = g.true_anc_chr))
  }
  return(list(g.loc_chr = g.loc_chr, gobs_chr = gobs_chr, maxmatch_chr = maxmatch_chr, maxmiss_chr = maxmiss_chr))
}

# given unique donor and unique target haplotype lists (from compressed_grid.cpp) calculate the number of matches between them along the genome
r_create_umatch=function(ch.d.w, ch.t.w, g.map, t.G)
{
  cpp_create_umatch(ch.d.w$u, ch.t.w$u, as.integer(t.G))
}
create_umatch=cmpfun(r_create_umatch,list(optimize=3))
