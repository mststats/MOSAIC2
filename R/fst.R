# functions to estimate Fst between genomes and also Rst (see MOSAIC paper)
# use Equation 6 of Bhatia et al Genome Research (2013), but sum numerator and denominator over loci
r_wc_ests=function(p,n) # best comparison b/w Mu and 1/Fst values
{
  sumn=sum(n)
  a=prod(n)/(sumn)
  bcc=sum(n*p*(1-p))/(sumn-2)
  numer=2*a*bcc
  denom=a*((p[1]-p[2])^2)+(2*a-1)*bcc
  return(c(numer,denom))
}

r_calc_freqs=function(s,t.A,t.populations,t.y) 
{
  n=p=rep(0,t.A)
  for (l in 1:t.A) 
  {
    tmppops=which(t.populations[,s]==l)
    vals <- t.y[s, tmppops]
    n[l] <- sum(!is.na(vals)) # count only non-missing genotypes
    p[l] <- if (n[l] > 0L) mean(vals, na.rm=TRUE) else NaN
  }
  return(list(p,n)) # returns two vectors of length t.A; freq and number
}

wc_ests=cmpfun(r_wc_ests,list(optimize=3))
calc_freqs=cmpfun(r_calc_freqs,list(optimize=3))
which.max.thresh=function(x,thresh) {ans=which.max(x); if (x[ans]<thresh) ans=NaN; ans}

#' Assign Ancestral Allele Frequencies from Posterior Local Ancestry
#'
#' Maps gridded posterior local ancestry `t.localanc` onto SNP coordinates and
#' assigns each target haplotype at each SNP to its highest-probability ancestry
#' whenever that probability is at least `thresh`, returning per-ancestry allele
#' frequencies and non-missing haplotype counts across chromosomes.
#'
#' @param t.target Character name of the target population (`<t.target>genofile.<chr>`).
#' @param chrnos Integer vector of chromosome numbers.
#' @param glocs List of physical gridpoint coordinate vectors (bp).
#' @param t.localanc List of `A x NUMA x G` posterior local ancestry arrays
#'   aligned to input phasing (see \code{\link{phase_localanc}}).
#' @param pathin1 Character directory path containing `snpfile.<chr>` files.
#' @param pathin2 Character directory path containing `<t.target>genofile.<chr>`
#'   files.
#' @param thresh Numeric minimum posterior probability required to assign a SNP
#'   allele to a latent ancestry (default `0.8`).
#' @param firstind Integer 1-based index of the first target individual
#'   (default `1L`).
#'
#' @return A named list with `freqs` and `counts`, each a nested list
#'   `[[ancestry]][[chr]]` of per-SNP numeric vectors.
#' @export
maximal_alleles=function(t.target,chrnos,glocs,t.localanc,pathin1,pathin2,thresh=0.8,firstind=1L) # assign each hap locally to an anc and return "ancestral" haps
{
  t.A=dim(t.localanc[[1]])[1]
  NUMA=dim(t.localanc[[1]])[2]
  allp=alln=list()
  for (l in 1:t.A)
    allp[[l]]=alln[[l]]=list()
  col_start_t <- as.integer(2L * (firstind - 1L) + 1L)
  for (ch in 1:length(chrnos))
  {
    snps=read.table(file.path(pathin1,paste0("snpfile.",chrnos[ch])))
    S=nrow(snps)
    tmpfilename=file.path(pathin2,paste0(t.target,"genofile.",chrnos[ch]))
    y <- cpp_read_genofile(tmpfilename, integer(0), col_start = col_start_t, max_cols = as.integer(NUMA))
    tmp <- grid_to_pos_chr(t.localanc[[ch]], snps[, 4], glocs[[ch]]) # A x NUMA x S
    # Vectorized assignment of (hap, SNP) to maximal ancestry >= thresh
    y_obs <- !is.na(y) # S x NUMA
    y_val <- y
    y_val[!y_obs] <- 0L
    # Find max ancestry per (hap, SNP)
    max_val <- tmp[1, , , drop = TRUE]
    if (NUMA == 1L) max_val <- matrix(max_val, nrow = 1L, ncol = S)
    max_anc <- matrix(1L, nrow = NUMA, ncol = S)
    if (t.A > 1L) {
      for (l in 2:t.A) {
        cur <- tmp[l, , , drop = TRUE]
        if (NUMA == 1L) cur <- matrix(cur, nrow = 1L, ncol = S)
        better <- cur > max_val
        max_val[better] <- cur[better]
        max_anc[better] <- l
      }
    }
    max_anc[max_val < thresh] <- NA_integer_
    # Vectorized allele counts & frequencies per ancestry (excludes missing genotypes in both p and n)
    for (l in 1:t.A) {
      mask_t <- t(max_anc == l) # S x NUMA
      mask_t[is.na(mask_t)] <- FALSE
      valid_mask <- mask_t & y_obs
      nl <- rowSums(valid_mask)
      pl <- rowSums(y_val * valid_mask) / nl
      pl[nl == 0L] <- NaN
      alln[[l]][[ch]] <- nl
      allp[[l]][[ch]] <- pl
    }
  }
  return(list("freqs"=allp,"counts"=alln))
}
r_maximal_alleles <- maximal_alleles

r_wc_fst=function(freqs1,counts1,freqs2,counts2) 
{
  Hs=Ht=NULL
  nchrno=length(freqs1)
  if ((length(counts1[[1]])>1) & (length(counts2[[1]])>1))
    f_wc=function(s) wc_ests(c(freqs1[[ch]][s],freqs2[[ch]][s]),c(counts1[[ch]][s],counts2[[ch]][s]))
  if ((length(counts1[[1]])>1) & (length(counts2[[1]])==1))
    f_wc=function(s) wc_ests(c(freqs1[[ch]][s],freqs2[[ch]][s]),c(counts1[[ch]][s],counts2[[ch]]))
  if ((length(counts1[[1]])==1) & (length(counts2[[1]])>1))
    f_wc=function(s) wc_ests(c(freqs1[[ch]][s],freqs2[[ch]][s]),c(counts1[[ch]],counts2[[ch]][s]))
  if ((length(counts1[[1]])==1) & (length(counts2[[1]])==1))
    f_wc=function(s) wc_ests(c(freqs1[[ch]][s],freqs2[[ch]][s]),c(counts1[[ch]],counts2[[ch]]))
  for (ch in 1:nchrno)
  {
    S=length(freqs1[[ch]])
    tmp=sapply(1:S,f_wc)
    ch_Hs=tmp[1,]
    ch_Ht=tmp[2,]
    valid <- is.finite(ch_Hs) & is.finite(ch_Ht)
    Hs=c(Hs,ch_Hs[valid])
    Ht=c(Ht,ch_Ht[valid])
  }
  return((1-sum(Hs)/sum(Ht)))
}

#' Estimate Weir-Cockerham Ratio-of-Averages Fst and Rst Summaries
#'
#' Computes genome-wide ratio-of-averages \eqn{F_{ST}} (Bhatia et al. 2013,
#' Eq. 6) from per-chromosome allele frequencies and sample counts (`wc_fst`),
#' computes \eqn{R_{ST}} ratios across panel \eqn{F_{ST}} columns (`R_Fst`), or
#' loads saved frequency summaries from `pathin` to compute pairwise
#' ancestry/panel \eqn{F_{ST}} matrices (`Fst_combos`, `Fst_panels`).
#'
#' @param freqs1,freqs2 Lists (one vector per chromosome) of SNP allele
#'   frequencies in `[0, 1]`.
#' @param counts1,counts2 Lists (one vector per chromosome) of non-missing
#'   haploid allele counts per SNP.
#' @param x Numeric `K x A` matrix of panel-to-ancestry \eqn{F_{ST}} values.
#' @param target Character name of the target population.
#' @param A Integer number of modelled ancestries.
#' @param NN Integer total number of haplotypes (`sum(NL)`).
#' @param panels Character vector of donor panel names.
#' @param panel1,panel2 Character names of two donor panels to compare.
#' @param pathin Character directory containing saved `*_freqs.rdata` files
#'   (default `"MOSAIC_RESULTS/FREQS"`).
#'
#' @return
#' \itemize{
#'   \item `wc_fst`, `Fst_panels`: Numeric scalar \eqn{F_{ST}} estimate.
#'   \item `R_Fst`: Numeric vector of length `choose(A, 2)` giving \eqn{R_{ST}}
#'     values for each ancestry pair.
#'   \item `Fst_combos`: Named list with `ancs` (between-ancestry \eqn{F_{ST}}),
#'     `Rst`, and `panels` (`K x A` panel-by-ancestry \eqn{F_{ST}} matrix).
#' }
#' @export
#'
#' @examples
#' f1 <- list(c(0.1, 0.2, 0.8))
#' f2 <- list(c(0.7, 0.6, 0.2))
#' n1 <- list(c(40, 40, 40))
#' n2 <- list(c(40, 40, 40))
#' wc_fst(f1, n1, f2, n2)
wc_fst=function(freqs1,counts1,freqs2,counts2) 
{
  sum_Hs <- 0
  sum_Ht <- 0
  nchrno=length(freqs1)
  for (ch in 1:nchrno)
  {
    c1 <- counts1[[ch]]
    c2 <- counts2[[ch]]
    f1 <- freqs1[[ch]]
    f2 <- freqs2[[ch]]
    sumn <- c1 + c2
    a <- (c1 * c2) / sumn
    bcc <- (c1 * f1 * (1 - f1) + c2 * f2 * (1 - f2)) / (sumn - 2)
    numer <- 2 * a * bcc
    denom <- a * ((f1 - f2)^2) + (2 * a - 1) * bcc
    # Sum numerator and denominator over the exact same set of finite/valid SNPs
    valid <- is.finite(numer) & is.finite(denom) & (c1 > 0) & (c2 > 0) & (sumn > 2)
    sum_Hs <- sum_Hs + sum(numer[valid])
    sum_Ht <- sum_Ht + sum(denom[valid])
  }
  if (sum_Ht == 0) return(NaN)
  return(1 - sum_Hs / sum_Ht)
}
v_wc_fst <- wc_fst

#' @rdname wc_fst
#' @export
R_Fst=function(x) 
{ # difference quotient of Fst i.e. (p-q)^2/(0.5*(p+q))
  combn_aa=utils::combn(ncol(x),2)
  laa=ncol(combn_aa)
  d_fst=rep(NaN,laa)
  for (aa in 1:laa) {
    a1=combn_aa[1,aa]
    a2=combn_aa[2,aa]
    # Clamp slightly negative Weir-Cockerham Fst estimates to 0 before taking ratio
    p1 <- pmax(x[, a1], 0)
    p2 <- pmax(x[, a2], 0)
    avg <- 0.5 * (p1 + p2)
    vals <- ifelse(avg > 0, ((p1 - p2)^2) / avg, NaN)
    d_fst[aa]=mean(vals, na.rm=TRUE)
  }
  return(d_fst)
}

#' @rdname wc_fst
#' @export
Fst_combos=function(target, A, NN, panels, pathin="MOSAIC_RESULTS/FREQS") {
  pdata=ancestral_freqs=NULL # placeholder, overwritten by next line
  load(file=file.path(pathin, paste0(target, "_", A, "way_", NN, "_freqs.rdata"))) # use pre-calculated freq / count pairs from running write_admixed_summary
  anc_fst=rep(NaN,choose(A,2))
  Ls=utils::combn(A,2)
  for (l in 1:ncol(Ls))
  {
    l1=Ls[1,l];l2=Ls[2,l]
    anc_fst[l]=wc_fst(ancestral_freqs$freqs[[l1]],ancestral_freqs$counts[[l1]],ancestral_freqs$freqs[[l2]],ancestral_freqs$counts[[l2]]) 
    names(anc_fst)[l]=paste0("anc",l1,"x","anc",l2)
  }
  panels_fst=matrix(NaN,length(panels),A)
  for (l1 in 1:length(panels))
  {
    load(file.path(pathin, paste0(panels[l1],"_freqs.rdata")))
    for (l2 in 1:A) 
      panels_fst[l1,l2]=wc_fst(ancestral_freqs$freqs[[l2]],ancestral_freqs$counts[[l2]],pdata$freqs,pdata$counts)
  }
  rownames(panels_fst)=panels
  colnames(panels_fst)=paste("anc",1:A)
  Rst=R_Fst(panels_fst);names(Rst)=names(anc_fst)
  return(list("ancs"=anc_fst, "Rst"=Rst, "panels"=panels_fst))
}

#' @rdname wc_fst
#' @export
Fst_panels=function(panel1,panel2, pathin="MOSAIC_RESULTS/FREQS") {
  pdata <- NULL
  load(file.path(pathin, paste0(panel1,"_freqs.rdata")))
  tmp1=pdata
  load(file.path(pathin, paste0(panel2,"_freqs.rdata")))
  tmp2=pdata
  return(wc_fst(tmp1$freqs,tmp1$counts,tmp2$freqs,tmp2$counts))
}
