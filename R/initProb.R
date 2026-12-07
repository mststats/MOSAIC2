# function to calculate the stationary state for the MOSAIC HMM transitions to use as initial probabilities at the first gridpoint in the forward algorithm
initprobs=function(fastcalc_init=TRUE, t.NUMA, t.A, t.NUMP, t.kLL, t.PI, t.Mu, t.rho, t.alpha, t.label, t.NL) 
{
  if (!fastcalc_init)
    allhaps_initProb=matrix(0,t.NUMA,t.A*t.NUMP)
  initProb=matrix(0,t.NUMA,t.kLL*t.A)
  panel_weights=rep(t.NL[1:t.kLL], t.A)
  for (k in 1:t.NUMA)
  {
    ind=as.integer((k+1)/2)
    if (!fastcalc_init)
    {
      trans_matrix<-matrix(0,t.A*t.NUMP,t.A*t.NUMP) # this must hold all haps initial probabilities
      for (ia in 1:t.A) 
        for (l in 1:t.A) 
          for (ik in 1:t.NUMP) 
          {
            trans_matrix[(ia-1)*t.NUMP+ik,(l-1)*t.NUMP+ik]=explicit.trans(t.PI[[ind]],t.Mu,t.rho,t.NL,ia,TRUE,l,t.label[ik]) # same hap
            trans_matrix[(ia-1)*t.NUMP+(1:t.NUMP)[-ik],(l-1)*t.NUMP+ik]=explicit.trans(t.PI[[ind]],t.Mu,t.rho,t.NL,ia,FALSE,l,t.label[ik]) # switch hap
          }
      # from fiveMinuteStats
      lvec=Re(eigen(t(trans_matrix))$vectors) # Get the left eigenvectors of P
      v1 <- lvec[,1]
      if (sum(v1) < 0) v1 <- -v1 # eigenvector sign is arbitrary
      v1[v1 < 0] <- 0            # clamp tiny numerical negative noise without shifting positive entries
      allhaps_initProb[k,] <- v1 / sum(v1)
      for (ia in 1:t.A)
        for (ik in 1:t.kLL)
        {
          idx <- (ia-1)*t.NUMP + which(t.label[1:t.NUMP]==ik)
          initProb[k,(ia-1)*t.kLL+ik] <- sum(allhaps_initProb[k, idx]) / t.NL[ik]
        }
    }
    if (fastcalc_init) # faster version almost the same; checked using fastcalc_init on and off
    {
      for (ia in 1:t.A)
        for (ik in 1:t.kLL)
          initProb[k,(ia-1)*t.kLL+ik]<-t.Mu[ik,ia]/t.NL[ik]*t.alpha[[ind]][ia] 
    }
    # Normalize over all (ancestry, donor haplotype) states so sum_{ia, ik} NL[ik] * initProb[k, ia, ik] == 1
    denom <- sum(initProb[k,] * panel_weights)
    if (is.finite(denom) && denom > 0)
      initProb[k,] <- initProb[k,] / denom
  }
  return(initProb)
}
