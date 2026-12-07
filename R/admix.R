# function to simulate admixed genomes at a fixed number of generations ago from different donor genomes
admix_genomes=function(t.chrnos, t.ch, t.NUMI, t.NUMP, t.KNOWN, t.NN, t.multipanels, t.A, t.S, t.G, t.nl, t.kLL, t.NL, 
                       t.sim.alpha, t.sim.lambda, t.rates, t.g.map, t.dr, t.resultsdir, prop.missing=0,verbose=TRUE) {
  if (verbose) cat("creating admixed Chr ", t.chrnos[t.ch], "\n", sep="")

  t.NUMA=2*t.NUMI
  Y<-matrix(NA_integer_, t.NUMA, t.S[t.ch])
  true_anc.ch<-array(0,c(t.A,t.NUMA,t.S[t.ch]))

  for (k in (t.NUMP+(1:t.NUMA))) # these are the admixed target haplotypes
  {
    tmpk=which({1:t.NN}[!t.KNOWN]==k)
    tmp=cumsum(c(1,ifelse((0:tmpk)%%2==0,1,3)))[tmpk]
    haps2=c(tmp,tmp+2) # the +2 ensures we don't use 2 haps from same donor ind
    ind=as.integer((tmpk+1)/2)
    tmps=0L # start at left of chromosome
    tmp2k=haps2[1] # start with double the index of the target minus 1
    while (tmps[length(tmps)]<t.S[t.ch]) # while still in this chromosome
    {
      prev_pos <- tmps[length(tmps)]
      tmpia<-sample(1:t.A,1,prob=t.sim.alpha[[ind]]) # sample an ancestry 
      chunklengthM=rexp(1,t.sim.lambda[[ind]]) # in Morgans as per HapMix
      chunklengthM=round(chunklengthM/t.dr)*t.dr # to the nearest gridpoint
      RHS=which.min(abs(t.rates[prev_pos+1L]+chunklengthM-t.rates)) # in units of the rates map; match to the genetic loci we have
      # make sure all SNPs later assigned to this gridpoint are switched together by taking rightmost SNP on this gridpoint
      RHS=max(which(t.g.map==t.g.map[RHS]))
      if (RHS <= prev_pos) RHS <- max(which(t.g.map == t.g.map[prev_pos + 1L])) # guarantee forward progress
      if (RHS==(t.S[t.ch]-1L)) RHS=t.S[t.ch] # required as sometimes there's a gap of zero appended to the rates
      tmps=c(tmps, RHS)
      tmpil<-t.kLL+tmpia # use one panel in each anc
      l<-(prev_pos+1L):RHS # vector of the markers in this ancestry window
      true_anc.ch[tmpia,tmpk,l]<-1 # write new true ancestry
      tmp2k=haps2[haps2!=tmp2k] # use 2 donors per target; switch to one not last used
      Y[tmpk,l]<-suppressWarnings(as.integer(t.multipanels[[tmpil]][l,tmp2k]))
    }
  }
  # add missing values before writing simulatedgenofile so disk output matches in-memory Y
  if (prop.missing>0)
  {
    H=ifelse(t.NUMA>1, 2, 1)
    for (ind in 1:t.NUMI)
    {
      tmp=sample(1:t.S[t.ch],t.S[t.ch]*prop.missing) # both haps of an ind always missing together
      for (h in 1:H) 
      {
        k=(ind-1)*2+h
        Y[k,tmp]=NA_integer_ # missing values indicated with NA
      }
    }
  }
  tY=t(Y)
  tY_char <- matrix(as.character(tY), nrow=nrow(tY), ncol=ncol(tY))
  tY_char[is.na(tY_char)]="?"
  write.table(tY_char,file=file.path(t.resultsdir,paste0("simulatedgenofile.",t.chrnos[t.ch])),row.names=FALSE,col.names=FALSE,sep="",quote=FALSE) # write out admixed individuals
  rm(tY_char)

  donor_mat <- do.call(cbind, lapply(1:t.kLL, function(l) t.multipanels[[l]][, seq_len(t.NL[l]), drop = FALSE]))
  d.w.ch <- cpp_unique_haps_mat(donor_mat, t.G[t.ch], t.g.map - 1L)
  t.w.ch <- cpp_unique_haps_mat(tY, t.G[t.ch], t.g.map - 1L)
  rm(donor_mat, tY)
  return(list(d.w.ch=d.w.ch, t.w.ch=t.w.ch, true_anc.ch=true_anc.ch))
}

rdirichlet=function(n, t.alpha) {
  y=matrix(rgamma(n*length(t.alpha), t.alpha,1), ncol=length(t.alpha), byrow=TRUE)
  return(y/rowSums(y))
}

# some example simulations of admixture to try out
create_sim=function(t.NUMI, t.A, t.o.lambda, mixers, t.panels, ratios=c(rdirichlet(1, rep(8,t.A))), fewer_ancs=NULL, verbose=TRUE) {
  sim.alpha<-sim.lambda<-list()
  
  for (ind in 1:t.NUMI)
  {
    sim.alpha[[ind]]=c(rdirichlet(1, ratios*t.A*4)) # should provide user control of this
    sim.lambda[[ind]]<-t.o.lambda # should allow varying lambdas aka generations since admixture
  }
  if (!is.null(fewer_ancs)) 
  {
    for (ind in fewer_ancs)
    {
      remanc=sample(1:t.A)[1:sample(1:(t.A-1),1)] # sample a subset of the t.A to remove from this individual, but never all of them
      sim.alpha[[ind]][remanc]=0
      if (t.A>2)
      {
        # never have ancs 1 and 2 both present
        if (sim.alpha[[ind]][1]) sim.alpha[[ind]][2]=0
      }
      sim.alpha[[ind]]=sim.alpha[[ind]]/sum(sim.alpha[[ind]])
    }
  }
  # will take in multipanels and simulates admixed individuals using the first panel in each anc
  # check that the supplied panels to mix are indeed members of panels 
  refs=t.panels[!(t.panels%in%mixers)]
  kLL=length(refs)
  if (verbose) cat("Admixing ", t.NUMI,  " individuals from ", paste(mixers, collapse=" and "),  " genomes ", t.o.lambda, " generations ago\n", sep="")
  return(list(mixers=mixers, panels=refs, kLL=kLL, sim.alpha=sim.alpha, sim.lambda=sim.lambda))
}
