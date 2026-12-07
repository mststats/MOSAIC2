# functions for calculating r^2 between inferred and true local ancestry (if known i.e. in a simulation setting)
# and functions for calculating expected r^2 based on inferred local ancestry alone
# haploid and diploid versions of all functions, for single chromosomes or genome wide

#' Expected Local Ancestry Accuracy (r-squared) Without Ground Truth
#'
#' Computes expected squared correlation \eqn{\mathbf{E}[r^2]} between inferred
#' posterior local ancestry probabilities and unseen true local ancestry, for
#' diploid individuals (`dip_expected_fr2*`) or haploid chromosomes
#' (`hap_expected_fr2*`), genome-wide, per individual/haplotype, or on a single
#' chromosome.
#'
#' @param x List of `A x NUMA x G` posterior local ancestry arrays (one per
#'   chromosome).
#' @param ch Integer index into `x` specifying a single chromosome.
#' @param ind Integer 1-based diploid individual index (`1` to `NUMA / 2`).
#' @param k Integer 1-based haplotype index (`1` to `NUMA`).
#'
#' @return Numeric scalar in `[0, 1]` giving the expected \eqn{r^2} averaged
#'   across ancestries.
#' @export
#'
#' @examples
#' la <- list(array(c(rep(c(0.95, 0.05), 20), rep(c(0.05, 0.95), 20)),
#'                  dim = c(2, 2, 20)))
#' dip_expected_fr2(la)
#' hap_expected_fr2(la)
dip_expected_fr2_chr_ind<-function(x,ch,ind)
{
  tmpG=dim(x[[ch]])[3]
  A=dim(x[[ch]])[1]
  hap<-c(ind*2-1,ind*2)
  ans=0
  for (a in 1:A)
  {
    p0<-(1-x[[ch]][a,hap[1],])*(1-x[[ch]][a,hap[2],]) # prob hom of not anc a
    p1<-x[[ch]][a,hap[1],]*(1-x[[ch]][a,hap[2],])+(1-x[[ch]][a,hap[1],])*x[[ch]][a,hap[2],] # prob het anc a
    p2<-x[[ch]][a,hap[1],]*x[[ch]][a,hap[2],] # prob hom of anc a
    px=p1+2*p2 # expected number of a alleles out of 2
    varp=sum((px)^2)-sum(px)^2/tmpG
    varp=ifelse(varp<0,0,varp) # effectively ignore if no contribution due to no or all a ancestry here
    #varx=(sum(p1*(1-p1)+4*p0*p2)/(tmpG)+varp)
    #ans=varp/varx # not good when tested 
    #acov=sum(px^2)/(tmpG-1)-sum(px)^2/tmpG/(tmpG-1)
    #avarx=sum(p1+4*p2)/(tmpG-1)-sum(px)^2/tmpG/(tmpG-1) # unstable
    avarx = (sum(p1*(1-p1)+4*p0*p2)+varp)
    #acor=sqrt(varp/avarx) # 
    ar2=ifelse(varp<1e-6, 1, varp/avarx) # leave out negligible contributions
    ans=ans+ar2/A
  }
  return(ans)
}

#' @rdname dip_expected_fr2_chr_ind
#' @export
dip_expected_fr2_ind<-function(x,ind)
{
  vecG=sapply(x,function(y) dim(y)[3])
  sumG=sum(vecG)
  nchrno=length(x)
  A=dim(x[[1]])[1]
  ans=0
  for (a in 1:A)
  {
    vecx=matrix(NaN,2,sumG)
    OFFSET=0
    for (ch in 1:nchrno)
    {
      hap<-c(ind*2-1,ind*2)
      vecx[1,(1+OFFSET):(vecG[ch]+OFFSET)]=x[[ch]][a,hap[1],] # all first haps
      vecx[2,(1+OFFSET):(vecG[ch]+OFFSET)]=x[[ch]][a,hap[2],] # all second haps
      OFFSET=OFFSET+vecG[ch]
    }
    p0<-(1-vecx[1,])*(1-vecx[2,]) # prob hom of not anc a
    p1<-vecx[1,]*(1-vecx[2,])+(1-vecx[1,])*vecx[2,] # prob het anc a
    p2<-vecx[1,]*vecx[2,] # prob hom of anc a
    px=p1+2*p2 # expected number of a alleles out of 2
    varp=sum((px)^2)-sum(px)^2/sumG
    varp=ifelse(varp<0,0,varp) # effectively ignore if no contribution due to no or all a ancestry here
    avarx = (sum(p1*(1-p1)+4*p0*p2)+varp)
    ar2=ifelse(varp<1e-6, 1, varp/avarx) # leave out negligible contributions
    ans=ans+ar2/A
  }
  return(ans)
}

#' @rdname dip_expected_fr2_chr_ind
#' @export
dip_expected_fr2<-function(x) 
{
  vecG=sapply(x,function(y) dim(y)[3])
  NUMI=dim(x[[1]])[2]/2
  A=dim(x[[1]])[1]
  nchrno=length(x)
  sumG=sum(vecG)*NUMI
  ans=0
  for (a in 1:A)
  {
    vecx=matrix(NaN,2,sumG)
    OFFSET=0
    for (ch in 1:nchrno)
    {
      for (ind in 1:NUMI)
      {
	hap<-c(ind*2-1,ind*2)
	vecx[1,(vecG[ch]*(ind-1)+1+OFFSET):(vecG[ch]*ind+OFFSET)]=x[[ch]][a,hap[1],] # all first haps
	vecx[2,(vecG[ch]*(ind-1)+1+OFFSET):(vecG[ch]*ind+OFFSET)]=x[[ch]][a,hap[2],] # all second haps
      }
      OFFSET=OFFSET+vecG[ch]*NUMI
    }
    #p0<-(1-vecx[1,])*(1-vecx[2,]) # prob hom of not anc a
    #p1<-vecx[1,]*(1-vecx[2,])+(1-vecx[1,])*vecx[2,] # prob het anc a
    #p2<-vecx[1,]*vecx[2,] # prob hom of anc a
    #px=p1+2*p2 # expected number of a alleles out of 2
    px=vecx[1,]+vecx[2,]
    varp=sum(px^2)-sum(px)^2/sumG
    varp=ifelse(varp<0,0,varp) # effectively ignore if no contribution due to no or all a ancestry here
    #avarx=(sum(vecx[1,]*(1-vecx[1,])+vecx[2,]*(1-vecx[2,]))+varp) # same as below!
    #avarx=sum(p1*(1-p1)+4*p0*p2)+varp
    #avarx=sum(px-px^2+2*vecx[1,]*vecx[2,])+varp # MST Feb2019
    avarx=sum(px+2*vecx[1,]*vecx[2,])-sum(px)^2/sumG # MST Feb2019
    ar2=ifelse(varp<1e-6, 1, varp/avarx) # skip over negligible ancestry contributions
    ans=ans+ar2/A
  }
  return(ans)
}

#' @rdname dip_expected_fr2_chr_ind
#' @export
hap_expected_fr2_chr_k<-function(x,ch,k)
{
  tmpG=dim(x[[ch]])[3]
  A=dim(x[[ch]])[1]
  ans=0
  for (a in 1:A) # average over choices of a and hap(ind)
  {
    px=x[[ch]][a,k,]
    varp=sum((px)^2)-sum(px)^2/tmpG
    varp=ifelse(varp<0,0,varp) # effectively ignore if no contribution due to no or all ancestry a here
    avarx=(sum(px*(1-px))+varp)
    #avarx=sum(px)/tmpG-sum(px^2)/(tmpG)+sum((px)^2)/(tmpG)-sum(px/tmpG)^2 # equivalent to below with extra 1/G^2 terms 
    ar2=ifelse(varp<1e-6, 1, varp/avarx) # leave out negligible contributions
    ans=ans+ar2/A
  }
  return(ans)
}

#' @rdname dip_expected_fr2_chr_ind
#' @export
hap_expected_fr2_hap<-function(x,k)
{
  vecG=sapply(x,function(y) dim(y)[3])
  sumG=sum(vecG)
  A=dim(x[[1]])[1]
  nchrno=length(x)
  ans=0
  for (a in 1:A)
  {
    vecx=rep(NaN,sumG)
    OFFSET=0
    for (ch in 1:nchrno)
    {
      vecx[(1+OFFSET):(vecG[ch]+OFFSET)]=x[[ch]][a,k,] # all first haps
      OFFSET=OFFSET+vecG[ch]
    }
    px=vecx
    varp=sum((px)^2)-sum(px)^2/sumG
    varp=ifelse(varp<0,0,varp) # effectively ignore if no contribution due to no or all a ancestry here
    avarx=(sum(px*(1-px))+varp)
    ar2=ifelse(varp<1e-6, 1, varp/avarx) # leave out negligible contributions
    ans=ans+ar2/A
  }
  return(ans)
}

#' @rdname dip_expected_fr2_chr_ind
#' @export
hap_expected_fr2<-function(x) 
{
  NUMA=dim(x[[1]])[2]
  vecG=sapply(x,function(y) dim(y)[3])
  sumG=sum(vecG)*NUMA
  nchrno=length(x)
  A=dim(x[[1]])[1]
  ans=0
  for (a in 1:A)
  {
    vecx=rep(NaN,sumG)
    OFFSET=0
    for (ch in 1:nchrno)
    {
      for (k in 1:NUMA)
	vecx[(vecG[ch]*(k-1)+1+OFFSET):(vecG[ch]*k+OFFSET)]=x[[ch]][a,k,] 
      OFFSET=OFFSET+vecG[ch]*NUMA
    }
    px=vecx
    varp=sum(px^2)-sum(px)^2/sumG
    varp=ifelse(varp<0,0,varp) # effectively ignore if no contribution due to no or all a ancestry here
    avarx=sum(px*(1-px))+varp # = sum(px*(1-px)) + sum(px^2)-sum(px)^2/sumG = sum(px)-sum(px)^2/sumG
    #avarx=sum(px)-sum(px)^2/sumG-sum(px*(1-px))/sumG # SM Feb2019; same as above but with extra 3rd term
    ar2=ifelse(varp<1e-6, 1, varp/avarx) # leave out negligible contributions
    ans=ans+ar2/A
  }
  return(ans)
}

#' Sum Paired Haploid Local Ancestry Arrays into Diploid Dosages
#'
#' Collapses consecutive pairs of haplotypes `(2 * ind - 1, 2 * ind)` into
#' expected diploid allele dosages in `[0, 2]` across all chromosomes (`dip`),
#' on a single chromosome array (`dip_chr`), or for a single diploid individual
#' on one chromosome (`dip_chr_ind`).
#'
#' @param x For `dip`, a list of `A x (2 * NUMI) x G` haploid local ancestry
#'   arrays. For `dip_chr` and `dip_chr_ind`, a single `A x (2 * NUMI) x G`
#'   array.
#' @param ind Integer 1-based diploid individual index.
#'
#' @return For `dip`, a list of `A x NUMI x G` diploid dosage arrays; for
#'   `dip_chr`, an `A x NUMI x G` array; for `dip_chr_ind`, an `A x 1 x G`
#'   array.
#' @export
#'
#' @examples
#' la <- list(array(c(0.8, 0.2), dim = c(2, 4, 15)))
#' dip_la <- dip(la)
dip<-function(x) {
  ans=list()
  for (ch in 1:length(x)) {
    ans[[ch]]=dip_chr(x[[ch]])
  }
  return(ans)
}

#' @rdname dip
#' @export
dip_chr<-function(x) {
  numa <- dim(x)[2]
  if (numa %% 2L != 0L) stop("dip_chr requires an even number of haplotypes (diploid data)")
  x[, seq(1L, numa, 2L), , drop=FALSE] + x[, seq(2L, numa, 2L), , drop=FALSE]
}

#' @rdname dip
#' @export
dip_chr_ind<-function(x,ind) {
  hap <- c(ind*2L - 1L, ind*2L)
  x[, hap[1L], , drop=FALSE] + x[, hap[2L], , drop=FALSE]
}

#' Correlation and Squared Correlation Between Two Local Ancestry Estimates
#'
#' Computes Pearson correlation (\eqn{r}, `*_fr*`) or squared correlation
#' (\eqn{r^2}, `*_fr2*`) between two local ancestry lists (typically estimated
#' `localanc` vs simulated truth `g.true_anc`), either for diploid dosages
#' (`dip_*`) or haploid probabilities (`hap_*`), genome-wide, per
#' individual/haplotype, or on a single chromosome.
#'
#' @param x,y Lists of `A x NUMA x G` local ancestry arrays of matching
#'   dimensions.
#' @param ch Integer chromosome list index.
#' @param ind Integer 1-based diploid individual index.
#' @param k Integer 1-based haplotype index.
#'
#' @return Numeric scalar giving \eqn{r^2} (`*_fr2*`) or \eqn{r} (`*_fr*`).
#' @export
#'
#' @examples
#' x <- list(array(c(0.9, 0.1, 0.2, 0.8), dim = c(2, 2, 10)))
#' y <- list(array(c(1.0, 0.0, 0.0, 1.0), dim = c(2, 2, 10)))
#' dip_fr2(x, y)
dip_fr2_chr_ind<-function(x,y,ch,ind) 
{
  return(cor(c(dip_chr_ind(x[[ch]],ind)), c(dip_chr_ind(y[[ch]],ind)))^2)
}

#' @rdname dip_fr2_chr_ind
#' @export
dip_fr2_ind<-function(x,y,ind) # correlation across all chromosomes, not average correlation across each chromosome
{
  hap<-c(ind*2-1,ind*2)
  return(cor(c(unlist(lapply(x,function(xchr) dip_chr(xchr[,hap,])))),c(unlist(lapply(y,function(ychr) dip_chr(ychr[,hap,])))))^2)
}

#' @rdname dip_fr2_chr_ind
#' @export
dip_fr2<-function(x,y) 
{
  return(cor(c(unlist(lapply(x,dip_chr))),c(unlist(lapply(y,dip_chr))))^2)
}

#' @rdname dip_fr2_chr_ind
#' @export
hap_fr2_chr_k<-function(x,y,ch,k) # mainly for debugging purposes. MOSAIC doesn't claim to be able to infer haplotypic local ancestry
{
  return(cor(c(x[[ch]][,k,]), c(y[[ch]][,k,]))^2)
}

#' @rdname dip_fr2_chr_ind
#' @export
hap_fr2_k<-function(x,y,k) # mainly for debugging purposes. MOSAIC doesn't claim to be able to infer haplotypic local ancestry
{
  return(cor(c(unlist(lapply(x,function(xchr) xchr[,k,]))),c(unlist(lapply(y,function(ychr) ychr[,k,]))))^2)
}

#' @rdname dip_fr2_chr_ind
#' @export
hap_fr2<-function(x,y) 
{
  return(cor(c(unlist(x)),c(unlist(y)))^2)
}

#' @rdname dip_fr2_chr_ind
#' @export
dip_fr_chr_ind<-function(x,y,ch,ind) 
{
  return(cor(c(dip_chr_ind(x[[ch]],ind)), c(dip_chr_ind(y[[ch]],ind))))
}

#' @rdname dip_fr2_chr_ind
#' @export
dip_fr_ind<-function(x,y,ind) # correlation across all chromosomes, not average correlation across each chromosome
{
  hap<-c(ind*2-1,ind*2)
  return(cor(c(unlist(lapply(x,function(xchr) dip_chr(xchr[,hap,])))),c(unlist(lapply(y,function(ychr) dip_chr(ychr[,hap,]))))))
}

#' @rdname dip_fr2_chr_ind
#' @export
dip_fr<-function(x,y) 
{
  return(cor(c(unlist(lapply(x,dip_chr))),c(unlist(lapply(y,dip_chr)))))
}

#' @rdname dip_fr2_chr_ind
#' @export
hap_fr_chr_k<-function(x,y,ch,k) # mainly for debugging purposes. MOSAIC doesn't claim to be able to infer haplotypic local ancestry
{
  return(cor(c(x[[ch]][,k,]), c(y[[ch]][,k,])))
}

#' @rdname dip_fr2_chr_ind
#' @export
hap_fr_k<-function(x,y,k) # mainly for debugging purposes. MOSAIC doesn't claim to be able to infer haplotypic local ancestry
{
  return(cor(c(unlist(lapply(x,function(xchr) xchr[,k,]))),c(unlist(lapply(y,function(ychr) ychr[,k,])))))
}

#' @rdname dip_fr2_chr_ind
#' @export
hap_fr<-function(x,y) 
{
  return(cor(c(unlist(x)),c(unlist(y))))
}


#' Simulate Realised Local Ancestries and Verify Expected r-squared Calibration
#'
#' Draws `reps` binary 2-way local ancestry realisations from posterior
#' probabilities `t.localanc` (`sim_from_local`) and plots `ggplot2` histograms
#' comparing empirical haploid and diploid \eqn{r^2} values against analytical
#' \eqn{\mathbf{E}[r^2]} (`sim_test_calcs`).
#'
#' @param t.localanc List of `2 x NUMA x G` posterior local ancestry arrays.
#' @param reps Integer number of Monte Carlo replicates (default `100`).
#' @param XLIM Logical retained for backwards compatibility (default `TRUE`).
#'
#' @return
#' \itemize{
#'   \item `sim_from_local`: List of `reps` simulated `2 x NUMA x G` binary
#'     local ancestry lists.
#'   \item `sim_test_calcs`: A faceted `ggplot` object.
#' }
#' @export
#'
#' @examples
#' set.seed(1)
#' la <- list(array(c(rep(c(0.9, 0.1), 15), rep(c(0.2, 0.8), 15)),
#'                  dim = c(2, 2, 30)))
#' p <- sim_test_calcs(la, reps = 20)
sim_from_local=function(t.localanc, reps=100) {
  if (dim(t.localanc[[1]])[1]!=2) 
    stop("only works for 2-way for now")
  ans=list(); 
  for (i in 1:reps){
    ans[[i]]=list()
    for (ch in 1:length(t.localanc)) {
      ans[[i]][[ch]]=array(NaN,dim(t.localanc[[ch]]))
      for (h in 1:dim(t.localanc[[1]])[2]) {
        tmp2=rbinom(dim(t.localanc[[ch]])[3],size=1,prob=t.localanc[[ch]][1,h,])
        ans[[i]][[ch]][1,h,]=tmp2
        ans[[i]][[ch]][2,h,]=1-tmp2
      }
    }
  }
  return(ans)
}

#' @rdname sim_from_local
#' @export
sim_test_calcs=function(t.localanc, reps=100, XLIM=TRUE) {
  tmp=sim_from_local(t.localanc,reps)
  tmp1=sapply(tmp, function(x) hap_fr2(t.localanc,x))
  tmp2=sapply(tmp, function(x) dip_fr2(t.localanc,x))
  v1=hap_expected_fr2(t.localanc)
  v2=dip_expected_fr2(t.localanc)
  df <- rbind(
    data.frame(r2 = tmp1, mode = factor("haploid", levels = c("haploid", "diploid"))),
    data.frame(r2 = tmp2, mode = factor("diploid", levels = c("haploid", "diploid")))
  )
  exp_df <- data.frame(
    expected = c(v1, v2),
    mode = factor(c("haploid", "diploid"), levels = c("haploid", "diploid"))
  )
  ggplot(df, aes(x = .data$r2)) +
    geom_histogram(bins = 20, fill = "grey80", colour = "grey30") +
    geom_vline(data = exp_df, aes(xintercept = .data$expected), colour = "red", linewidth = 1) +
    facet_wrap(~mode, scales = "free") +
    labs(x = expression(r^2), y = "count") +
    theme_mosaic(base_size = 11)
}
