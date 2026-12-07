# function to return Viterbi most likely state paths using Cpp code in viterbi.cpp
get_viterbi<-function(t.NUMP, t.nchrno, t.max.donors, t.donates, t.donatesl, t.NUMA, t.A, t.G, t.kLL, t.transitions, t.umatch, t.maxmatchsize, t.d.w, t.t.w, t.gobs,
                      t.mutmat, t.maxmiss, t.initProb, t.label, t.ndonors, t.flips, t.HPC)
{
  ch_ind <- k <- NULL
  ans<-vector("list", t.nchrno)
  THIN=ifelse(t.max.donors==t.NUMP, FALSE, TRUE)
  t.NUMI=max(1L, as.integer((t.NUMA+1L)/2L))
  if (t.HPC==2)
  {
    tmp_all<-foreach(ch_ind=1:(t.nchrno*t.NUMI)) %dopar%
    {
      ch=as.integer((ch_ind-0.5)/t.NUMI)+1L
      ind=(ch_ind-1L)%%t.NUMI+1L
      haps <- if (t.NUMA == 1L) 1L else c(ind*2L - 1L, ind*2L)
      donates_chr_ind=getdonates_ind(t.donates[[ch]][[ind]])
      donatesl_chr_ind=getdonates_ind(t.donatesl[[ch]][[ind]])
      res_ind <- lapply(haps, function(k) {
        cppviterbi(k,t.NUMA,t.max.donors,THIN,t.NUMP,t.kLL,t.A,t.G[ch],t.transitions[[ind]],t.umatch[[ch]],t.maxmatchsize[ch],t.d.w[[ch]],t.t.w[[ch]],t.gobs[[ch]][[ind]],
                   t.mutmat,t.maxmiss,t.initProb[k,],t.label,t.ndonors[[ch]][[ind]],donates_chr_ind,donatesl_chr_ind,t.flips[[ind]][[ch]])
      })
      rm(donates_chr_ind,donatesl_chr_ind)
      res_ind
    }
    for (ch in 1:t.nchrno) {
      ans[[ch]] <- vector("list", t.NUMA)
      for (ind in 1:t.NUMI) {
        ch_ind <- (ch - 1L) * t.NUMI + ind
        haps <- if (t.NUMA == 1L) 1L else c(ind*2L - 1L, ind*2L)
        for (hi in seq_along(haps)) ans[[ch]][[haps[hi]]] <- tmp_all[[ch_ind]][[hi]]
      }
    }
  } else {
    for (ch in 1:t.nchrno)
    {
      if (t.HPC==1)
      {
        donates_chr=getdonates(t.donates[[ch]],t.NUMI)
        donatesl_chr=getdonates(t.donatesl[[ch]],t.NUMI)
        tmp<-foreach(k=1:t.NUMA) %dopar%
        {
          ind=as.integer((k+1)/2)
          cppviterbi(k,t.NUMA,t.max.donors,THIN,t.NUMP,t.kLL,t.A,t.G[ch],t.transitions[[ind]],t.umatch[[ch]],t.maxmatchsize[ch],t.d.w[[ch]],t.t.w[[ch]],t.gobs[[ch]][[ind]],
                     t.mutmat,t.maxmiss,t.initProb[k,],t.label,t.ndonors[[ch]][[ind]],donates_chr[[ind]],donatesl_chr[[ind]],t.flips[[ind]][[ch]])
        }
      }
      if (!t.HPC)
      {
        tmp<-foreach(k=1:t.NUMA) %dopar%
        {
          ind=as.integer((k+1)/2)
          cppviterbi(k,t.NUMA,t.max.donors,THIN,t.NUMP,t.kLL,t.A,t.G[ch],t.transitions[[ind]],t.umatch[[ch]],t.maxmatchsize[ch],t.d.w[[ch]],t.t.w[[ch]],t.gobs[[ch]][[ind]],
                     t.mutmat,t.maxmiss,t.initProb[k,],t.label,t.ndonors[[ch]][[ind]],t.donates[[ch]][[ind]],t.donatesl[[ch]][[ind]],t.flips[[ind]][[ch]])
        }
      }
      ans[[ch]]<-tmp
    }
  }
  tmp=vector("list", t.nchrno)
  for (ch in 1:t.nchrno) {
    tmp[[ch]]=array(0,c(t.A,t.NUMA,t.G[ch]))
    for (i in 1:t.NUMA) 
      for (a in 1:t.A) 
        tmp[[ch]][a,i,]=1*(ans[[ch]][[i]]$anc==a)
  }
  return(tmp)
}
