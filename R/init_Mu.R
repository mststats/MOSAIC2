# functions used to perform EM inference to initialise copying matrix Mu. First chromopainter style copying is inferred then windowed 
# (0.5cM by default). Then calculate the expected number of switches into each donor group in each window. 
# Finally, fit a mixture model (using EMmult.R) where the number of mixtures is the number of hidden ancestries we wish to model.
window_chunks<-function(nswitches, t.dr, t.G, t.kLL, t.NUMA, ww=0.5, min.switches=0e-4, verbose=FALSE, min.swiches=min.switches) # windows of 0.5cM
{
  nchrno=length(nswitches)
  # convert into window lengths in terms of #gridpoints (always an integer >= 1)
  w=max(1L, as.integer(round(ww/t.dr/100)))
  if (verbose) cat("Initialising copying matrix Mu;", w, "gridpoints per", ww, "cM width window\n") 
  nw=pmax(1L, as.integer(t.G/w));offsetw=cumsum(nw)-nw
  wmat<-list()
  for (h in 1:t.NUMA)
  {
    wmat[[h]]=matrix(0,t.kLL,sum(nw)) # collate switching across chromosomes and haplotypes
    for (ch in 1:nchrno)
    {
      nswitches[[ch]][nswitches[[ch]]<min.swiches]=NaN
      if (t.G[ch] < w) {
        wmat[[h]][,1L+offsetw[ch]]=rowSums(matrix(nswitches[[ch]][,1:t.G[ch],h], nrow=t.kLL), na.rm=TRUE)
      } else {
        for (i in 1:nw[ch])
        {
          wind=((i-1L)*w+1L):(i*w)
          wmat[[h]][,i+offsetw[ch]]=rowSums(matrix(nswitches[[ch]][,wind,h], nrow=t.kLL), na.rm=TRUE) # sum over window 
        }
        if ((nw[ch]*w)<t.G[ch]) # if any left over just add in to last one
        {
          wind<-(nw[ch]*w+1L):t.G[ch]
          last_col <- nw[ch]+offsetw[ch]
          wmat[[h]][,last_col]=wmat[[h]][,last_col]+rowSums(matrix(nswitches[[ch]][,wind,h], nrow=t.kLL), na.rm=TRUE)
        }
      }
    }
  }
  return(list(wmat=wmat,w=w))
}

# Fit a mixture model to windowed switching counts of a chromopainter style model fit 
# where the number of mixtures is the number of hidden ancestries we wish to model.
tmpexp=exp(.Machine$double.min.exp/1.4)
zhclust=function(veccounts,k)
{
  hdists<-dist(veccounts)
  clustering=cutree(hclust(hdists,method="ward.D2"), k) # small spherical clusters
  n=length(clustering)
  groups=sort(unique(clustering))
  groups<-as.numeric(factor(groups))
  clustering<-as.numeric(factor(as.character(clustering)))
  Z=matrix(0, n, k)
  for (j in 1:k) 
    Z[clustering == groups[j], j]=1
  # Z is now the hard clustering matrix; soften to get membership
  membership=Z*0
  for(i in 1:k) {
    centroid <- colMeans(veccounts[Z[,i]==1, , drop=FALSE])
    for (l in 1:n)
    {
      membership[l,i]=1/mean((veccounts[l,]-centroid)^2)
    }
  }
  return(list(membership=membership))
}
ziffy<-function(veccounts, k) 
{
  if (k<as.integer(nrow(veccounts)/2)) 
  {
    tmp=fanny(veccounts, k, memb.exp=1.05);Mu=tmp$membership
  }
  if (k>=as.integer(nrow(veccounts)/2)) 
  {
    tmp=zhclust(veccounts, k);Mu=tmp$membership
  }
  Mu[which(is.nan(Mu))]=1/nrow(Mu) # remove NaNs
  Mu[which(is.infinite(Mu))]=100 # remove infinities
  Mu=t(t(Mu)/colSums(Mu))
  alpha=colSums(Mu)
  alpha=alpha/sum(alpha)
  return(list(Mu=Mu,alpha=alpha))
}

f=function(countscol, t.alpha, logMu, t.kLL, t.A) 
{
  # Use log-sum-exp for numerical stability (prevents underflow to -Inf)
  v <- log(t.alpha) + .colSums(countscol * logMu, t.kLL, t.A)
  m <- max(v)
  if (!is.finite(m)) return(m)
  m + log(sum(exp(v - m)))
}
loglikeMult<-function(counts, t.alpha, logMu, t.kLL, t.A, t.NUMI)
{
  t.NUMA <- length(counts)
  total_ll <- 0
  for (h in seq_len(t.NUMA)) {
    ind <- as.integer((h + 1L) / 2L)
    lp <- sweep(crossprod(counts[[h]], logMu), 2L, log(t.alpha[[ind]]), "+") # nw x A
    m <- apply(lp, 1L, max)
    total_ll <- total_ll + sum(m + log(rowSums(exp(lp - m))))
  }
  return(total_ll)
}

r_EMmult<-function(counts, t.A, t.NUMI, t.NUMA, itmax=200, eps=log(1.01), verbose=FALSE, t.singlePI=FALSE) # i.e. a 1% increase in relative likelihood
{
  t.kLL=nrow(counts[[1]])
  nw=ncol(counts[[1]])
  if (verbose) cat("Fitting mixture model of switch counts in windows\n")
  # initial M-step
  tmp=matrix(0,t.kLL,nw*t.NUMA)
  for (h in 1:t.NUMA)
    tmp[,((h-1)*nw+1):(h*nw)]=counts[[h]] # stack across target haps
  tmp=tmp+1e-3
  tmp=qlogis(tmp/rowSums(tmp))
  tmp<-ziffy(tmp,t.A)
  alpha=list()
  for (h in 1:t.NUMI) 
    alpha[[h]]=tmp$alpha
  Mu=tmp$Mu
  p<-array(NaN,c(nw,t.NUMA,t.A))
  ll=NaN
  for (iter in 1:itmax)
  {
    old.ll=ll
    o.Mu<-Mu
    o.alpha<-alpha
    logMu <- log(Mu)
    # Vectorized E-step using BLAS crossprod
    for (h in 1:t.NUMA) {
      ind <- as.integer((h + 1L) / 2L)
      hp <- sweep(crossprod(counts[[h]], logMu), 2L, log(alpha[[ind]]), "+")
      hp <- hp - apply(hp, 1L, max)
      hp <- exp(hp)
      hp <- hp / rowSums(hp)
      p[,h,] <- hp
    }
    # Vectorized M-step using matrix multiplication
    Mu <- matrix(0, t.kLL, t.A)
    for (h in 1:t.NUMA) {
      Mu <- Mu + counts[[h]] %*% p[,h,]
    }
    Mu[is.nan(Mu)] <- 1 / t.kLL
    for (i in 1:t.A) {
      if (all(Mu[,i] == 0)) Mu[,i] <- 1 / t.kLL
    }
    Mu<-t(t(Mu)/colSums(Mu))
    Mu[Mu<tmpexp]=tmpexp;Mu<-t(t(Mu)/colSums(Mu))
    if (!t.singlePI) {
      for (ind in 1:t.NUMI)
      {
        if (t.NUMA == 1L) {
          alpha[[ind]] <- .colSums(p[,1,], nw, t.A)
        } else {
          hap=c(ind*2-1,ind*2)
          alpha[[ind]]<-.colSums(p[,hap[1],]+p[,hap[2],], nw, t.A)
        }
      }
    }
    if (t.singlePI)
    {
      tmpalpha=rep(0,t.A)
      for (h in 1:t.NUMA)
        tmpalpha=tmpalpha+.colSums(p[,h,], nw, t.A)
      for (ind in 1:t.NUMI)
        alpha[[ind]]<-tmpalpha
    }
    for (ind in 1:t.NUMI)
      alpha[[ind]]<-alpha[[ind]]/sum(alpha[[ind]])
    logMu=log(Mu)
    tmp.ll=loglikeMult(counts, alpha, logMu, t.kLL, t.A, t.NUMI)
    ll=tmp.ll
    if (!is.nan(old.ll))
      if ((ll-old.ll)<eps)
      {
        if (ll<old.ll-eps) {
          if (verbose) warning("########## Decreasing log-likelihood ##########",immediate.=TRUE)
          Mu <- o.Mu
          alpha <- o.alpha
          ll <- old.ll
        }
        if (verbose) cat("EM converged in mixture model for initialising copying matrix Mu\n")
        break
      }
  }
  return(list(Mu=Mu,alpha=alpha,ll=ll,p=p))
}
EMmult<-r_EMmult

cluster_windows<-function(windows,t.dr,t.kLL,t.A,t.NUMI,t.NUMA,t.NL,t.absorbrho,verbose=FALSE)
{
  nw=ncol(windows$wmat[[1]])
  res<-EMmult(windows$wmat, t.A, t.NUMI, t.NUMA, verbose=verbose) # fit the mixture model
  Mu<-res$Mu*t.NL[1:t.kLL];Mu<-t(t(Mu)/colSums(Mu)) # note the use of NL to scale by panel size
  alpha<-res$alpha
  gpw=windows$w # gridpoints per window
  lambda=list()
  PI<-list()
  for (ind in 1:t.NUMI) 
  {
    hap=c(ind,ind);if (t.NUMA>1) hap=c(ind*2-1,ind*2) # haploid or diploid
    PI[[ind]]=matrix(0,t.A,t.A)
    if (nw > 1L) {
      for (i in 1:t.A)
      {
        for (j in 1:t.A)
        {
          # average p(i->j)/p(i) across windows and then average this over both haplotypes
          PI[[ind]][i,j]=0.5*(sum(res$p[-nw,hap[1],i]*res$p[-1,hap[1],j])/sum(res$p[-nw,hap[1],i])+
                              sum(res$p[-nw,hap[2],i]*res$p[-1,hap[2],j])/sum(res$p[-nw,hap[2],i]))
        }
        if (t.absorbrho) PI[[ind]][i,i]=0
      }
    } else {
      PI[[ind]][,] <- NA_real_
    }
    PI[[ind]]=1-(1-PI[[ind]])^(1/gpw) # rescale PI to grid widths from window widths
    PI[[ind]]=PI[[ind]]/5 # ad-hoc reduction as this is typically overestimated
    tmp=which(is.na(PI[[ind]]),arr.ind=TRUE) 
    if (nrow(tmp) > 0L) {
      for (r in seq_len(nrow(tmp))) {
        ii <- tmp[r, 1L]; jj <- tmp[r, 2L]
        PI[[ind]][ii, jj] <- if (t.absorbrho && ii == jj) 0 else alpha[[ind]][jj]
      }
    }
  }
  return(list(Mu=Mu,alpha=alpha,lambda=lambda,PI=PI,ll=res$ll)) 
}
