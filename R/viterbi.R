# function to return Viterbi most likely state paths using Cpp code in viterbi.cpp
get_viterbi<-function(t.NUMP, t.nchrno, t.max.donors, t.donates, t.donatesl, t.NUMA, t.A, t.G, t.kLL, t.transitions, t.umatch, t.maxmatchsize, t.d.w, t.t.w, t.gobs,
		      t.mutmat, t.maxmiss, t.initProb, t.label, t.ndonors, t.flips, t.HPC)
{
  ans<-list()
  k=NULL # placeholder
  THIN=ifelse(t.max.donors==t.NUMP, FALSE, TRUE)
  t.NUMI=max(1L, as.integer((t.NUMA+1)/2))
  for (ch in 1:t.nchrno)
  {
    if (t.HPC==1)
    {
      donates_chr=getdonates(t.donates[[ch]],t.NUMI)
      donatesl_chr=getdonates(t.donatesl[[ch]],t.NUMI)
      ans[[ch]]<-list()
      tmp<-foreach(k=1:t.NUMA) %dopar%
      {
	ind=as.integer((k+1)/2)
	cppviterbi(k,t.NUMA,t.max.donors,THIN,t.NUMP,t.kLL,t.A,t.G[ch],t.transitions[[ind]],t.umatch[[ch]],t.maxmatchsize[ch],t.d.w[[ch]],t.t.w[[ch]],t.gobs[[ch]][[ind]],
		   t.mutmat,t.maxmiss,t.initProb[k,],t.label,t.ndonors[[ch]][[ind]],donates_chr[[ind]],donatesl_chr[[ind]],t.flips[[ind]][[ch]])
      }
    }
    if (t.HPC==2)
    {
      ans[[ch]]<-list()
      tmp<-foreach(k=1:t.NUMA) %dopar%
      {
	ind=as.integer((k+1)/2)
	donates_chr_ind=getdonates_ind(t.donates[[ch]][[ind]])
	donatesl_chr_ind=getdonates_ind(t.donatesl[[ch]][[ind]])
	tmp2=cppviterbi(k,t.NUMA,t.max.donors,THIN,t.NUMP,t.kLL,t.A,t.G[ch],t.transitions[[ind]],t.umatch[[ch]],t.maxmatchsize[ch],t.d.w[[ch]],t.t.w[[ch]],t.gobs[[ch]][[ind]],
			t.mutmat,t.maxmiss,t.initProb[k,],t.label,t.ndonors[[ch]][[ind]],donates_chr_ind,donatesl_chr_ind,t.flips[[ind]][[ch]])
	rm(donates_chr_ind,donatesl_chr_ind)
	tmp2
      }
    }
    if (!t.HPC)
    {
      ans[[ch]]<-list()
      tmp<-foreach(k=1:t.NUMA) %dopar%
      {
	ind=as.integer((k+1)/2)
	cppviterbi(k,t.NUMA,t.max.donors,THIN,t.NUMP,t.kLL,t.A,t.G[ch],t.transitions[[ind]],t.umatch[[ch]],t.maxmatchsize[ch],t.d.w[[ch]],t.t.w[[ch]],t.gobs[[ch]][[ind]],
		   t.mutmat,t.maxmiss,t.initProb[k,],t.label,t.ndonors[[ch]][[ind]],t.donates[[ch]][[ind]],t.donatesl[[ch]][[ind]],t.flips[[ind]][[ch]])
      }
    }
    ans[[ch]]<-tmp
  }
  tmp=list(); for (ch in 1:t.nchrno) {
    tmp[[ch]]=array(0,c(t.A,2*t.NUMI,t.G[ch]))
    for (i in 1:(t.NUMI*2)) 
      for (a in 1:t.A) 
	tmp[[ch]][a,i,]=1*(ans[[ch]][[i]]$anc==a)}
  ans=tmp # note this overwrites which individual and panel are copied as well as the log-probability
  return(ans)
}
