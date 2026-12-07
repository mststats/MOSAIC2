# function that reads in the data and lays on a grid along recombination rates map
read_panels=function(datasource, t.target, t.chrnos, t.NUMI, t.A, pops, t.nl, t.FLAT, dr, t.o.lambda, t.resultsdir, mask=NULL, S=rep(NaN,t.nchrno),
                     firstind=1, ratios=NULL) {
  panels<-read.table(file.path(datasource,"sample.names"), header=FALSE);panels<-as.character(unique(panels[,1]))
  gobs=g.loc=list()
  maxmatch=maxmiss=0L
  t.NUMA=2*t.NUMI
  t.nchrno=length(t.chrnos) 
  if (!is.null(pops))
    if ((length(pops)!=t.A & t.target=="simulated") | (t.target!="simulated"))
  {
    usepanels=NULL;for (usepanel in pops) {
      tmp2=match(usepanel,panels)
      if (is.na(tmp2)) warning("########## cannot find panel '", usepanel, "'; please check the provided list of panel names ##########", immediate.=TRUE)
      if (!is.na(tmp2)) usepanels=c(usepanels,tmp2)
    }
    panels<-panels[usepanels] # use supplied groups 
  }
  if (!is.null(mask))
  {
    maskpanels=NULL;for (maskpanel in mask) {tmp2=match(maskpanel,panels);if (!is.na(tmp2)) maskpanels=c(maskpanels,tmp2)}
    if (length(maskpanels) > 0) panels<-panels[-maskpanels] # remove masked groups 
  }
  tmp=match(t.target,panels); if (!is.na(tmp)) panels=panels[-tmp] # remove target panel
  kLL=length(panels)
  if (is.null(pops)) # take everything else except the target as a potential donor panel
  {
    tmp<-panels
    tmp<-tmp[tmp!=t.target] 
    panels=as.character(tmp)
    kLL=length(panels)
  }
  if (t.target!="simulated") panels[kLL+1]=t.target
  if (t.target=="simulated") 
  {
    true_anc<-g.true_anc<-list()
    tmp=create_sim(t.NUMI, t.A, t.o.lambda, pops[1:t.A], panels, ratios) 
    mixers=tmp$mixers;panels=tmp$panels;kLL=tmp$kLL;sim.alpha=tmp$sim.alpha;sim.lambda=tmp$sim.lambda
  }
  d.w=list() # map to unique donor haps at each gridpoint
  t.w=list() # map to unique target haps at each gridpoint
  umatch=list() # lookup for donor,target to #matches using t.w and d.w
  maxmatchsize=NULL # maximum size of the umatch matrix at any gridpoint on each chromosome
  G=NULL
  for (ch in 1:t.nchrno)
  {
    snps<-read.table(file.path(datasource,paste0("snpfile.",t.chrnos[ch])))
    #### inputs #################################
    if (is.nan(S[ch])) S[ch]<-nrow(snps)
    if (S[ch]<nrow(snps))
    {
      locs_idx<-as.integer(seq(1,nrow(snps),by=as.integer(nrow(snps)/S[ch]))) # take a subset
      S[ch]<-length(locs_idx)
      snps<-snps[locs_idx,]
    } else {
      locs_idx<-integer(0) # read all rows in cpp_read_genofile
    }

    multipanels<-list()
    for (i in 1:kLL)
    {
      tmpfilename<-file.path(datasource,paste0(panels[i],"genofile.",t.chrnos[ch]))
      multipanels[[i]]<-cpp_read_genofile(tmpfilename, locs_idx, col_start=1L, max_cols=as.integer(t.nl))
    }
    if (t.target!="simulated")
    {
      tmpfilename<-file.path(datasource,paste0(panels[kLL+1],"genofile.",t.chrnos[ch]))
      col_start_t <- as.integer(2L * (firstind - 1L) + 1L)
      multipanels[[kLL+1]]<-cpp_read_genofile(tmpfilename, locs_idx, col_start=col_start_t, max_cols=as.integer(t.NUMA))
    }
    if (t.target=="simulated")
    {
      for (i in 1:t.A)
      {
        tmpfilename<-file.path(datasource,paste0(mixers[i],"genofile.",t.chrnos[ch]))
        multipanels[[kLL+i]]<-cpp_read_genofile(tmpfilename, locs_idx, col_start=1L, max_cols=-1L)
        N2<-ncol(multipanels[[kLL+i]])
        if ((t.NUMA*2)>N2) {
          warning("########## Tried to simulate too many admixed individuals; need twice the number of samples in each mixing panel ##########",immediate.=TRUE)
          t.NUMA=2*floor(N2/4) # need twice as many in each population that is admixed
          cat("Reducing the number of simulated individuals to", t.NUMA/2,"\n")
        }
      }
    }
    if (t.target!="simulated") names(multipanels)<-panels
    if (t.target=="simulated") names(multipanels)<-c(panels,mixers)

    NL<-c(rep(t.nl,kLL),t.NUMA)
    LL<-kLL+1
    for (i in 1:kLL)
      NL[i]<-min(NL[i],ncol(multipanels[[i]])) # make sure none are asked for more than they have
    if (t.target!="simulated")
      NL[LL]<-min(NL[LL],ncol(multipanels[[LL]])) # make sure none are asked for more than they have
    NN<-sum(NL)
    t.NUMA=NL[LL] # to make sure it doesn't go over available target haps
    label=integer(NN)
    tmp<-c(0L,cumsum(as.integer(NL)))
    for (ll in 1:LL) {
      if (NL[ll] > 0L)
        label[(tmp[ll]+1L):tmp[ll+1L]]<-ll
    }
    # KNOWN are of known ancestry
    KNOWN<-rep(FALSE,NN)
    KNOWN[label<LL]<-TRUE # last one / group only not known
    NUMP<-sum(KNOWN) # i.e. number in panels
    t.NUMA<-sum(!KNOWN) # i.e. number of targets / admixed
    t.NUMI=max(1,t.NUMA/2)

    all_rates<-matrix(scan(file.path(datasource,paste0("rates.",t.chrnos[ch])),skip=1,quiet=TRUE),ncol=2)
    locs<-as.integer(snps[,4])
    if (all_rates[1,1]>locs[1]) {
      all_rates=rbind(c(locs[1],0),all_rates)
      warning("########## You have used a rates file that starts above the lowest SNP locus on chromosome ", t.chrnos[ch], "; adding zeros to the left ##########",immediate.=TRUE)
    }
    tmp=match(locs, all_rates[,1])
    rates=all_rates[tmp,2] # use ones with hap data; some may be missing if in snps file but not in rates file
    # rates are flat in sections so use rate to the left if missing (O(S log R))
    tmp=which(is.na(tmp))
    if (length(tmp) > 0L) {
      ord_r <- order(all_rates[,1])
      sr_pos <- all_rates[ord_r, 1]
      sr_val <- all_rates[ord_r, 2]
      idx_left <- pmax(1L, findInterval(locs[tmp], sr_pos))
      rates[tmp] <- sr_val[idx_left]
    }
    rates<-rates/100 # /100 to move to morgans from centimorgans 
    if (t.FLAT) 
    {
      rates<-seq(rates[1],2*rates[S[ch]],l=S[ch])
      warning("########## using flat recombination rates map ##########",immediate.=TRUE)
    }
    rm(all_rates)
    # G will be correct / consistent w/in 0.5 and is large so almost exactly the same dr across chromosomes
    G[ch]<-as.integer((rates[S[ch]]-rates[1])/dr+1)
    if (G[ch] <= 1L || rates[S[ch]] == rates[1]) {
      g.map <- rep(1L, S[ch])
    } else {
      g.step <- (rates[S[ch]] - rates[1]) / (G[ch] - 1L)
      g.map <- as.integer(pmin(pmax(round((rates - rates[1]) / g.step) + 1L, 1L), G[ch]))
    }
    if (t.target!="simulated")
    {
      donor_mat <- do.call(cbind, lapply(1:kLL, function(l) multipanels[[l]][, seq_len(NL[l]), drop = FALSE]))
      target_mat <- multipanels[[LL]][, seq_len(NL[LL]), drop = FALSE]
      d.w[[ch]] <- cpp_unique_haps_mat(donor_mat, G[ch], g.map - 1L)
      t.w[[ch]] <- cpp_unique_haps_mat(target_mat, G[ch], g.map - 1L)
      rm(donor_mat, target_mat)
    }
    if (t.target=="simulated")
    {
      tmp=admix_genomes(t.chrnos, ch, t.NUMI, NUMP, KNOWN, NN, multipanels, t.A, S, G, t.nl, kLL, NL, sim.alpha, sim.lambda, rates, g.map, dr, t.resultsdir)
      d.w[[ch]]=tmp$d.w.ch
      t.w[[ch]]=tmp$t.w.ch
      true_anc[[ch]]=tmp$true_anc.ch
    }
    umatch[[ch]]=create_umatch(d.w[[ch]],t.w[[ch]],g.map,G[ch])
    maxmatchsize[ch]=max(sapply(umatch[[ch]],function(x) prod(dim(x))))
    # don't need to keep the haps any more
    d.w[[ch]]$u=NULL;d.w[[ch]]$du=NULL
    t.w[[ch]]$u=NULL;t.w[[ch]]$du=NULL
    rm(multipanels)
    true_anc_arg <- if (t.target == "simulated") true_anc[[ch]] else NULL
    tmp=create_grid(t.target,G[ch],S[ch],g.map, t.chrnos[ch], t.NUMA, t.A, umatch[[ch]], t.w[[ch]], true_anc_arg, locs, t.NUMI)
    g.loc[[ch]]=tmp$g.loc;gobs[[ch]]=tmp$gobs;maxmatch_chr=tmp$maxmatch_chr;maxmiss_chr=tmp$maxmiss_chr 
    if (t.target=="simulated") g.true_anc[[ch]]=tmp$g.true_anc_chr
    maxmatch<-max(maxmatch,maxmatch_chr)
    maxmiss<-max(maxmiss,maxmiss_chr)
    rm(snps,rates) # leave in if planning to re-grid
  }
  ans=list(maxmatch=maxmatch, maxmiss=maxmiss,g.loc=g.loc,gobs=gobs,d.w=d.w,t.w=t.w,umatch=umatch,NUMP=NUMP,LL=LL,NUMI=t.NUMI,NUMA=t.NUMA,
           label=label,KNOWN=KNOWN,NN=NN,kLL=kLL,NL=NL,G=G,maxmatchsize=maxmatchsize,panels=panels)
  if (t.target=="simulated") 
    ans$g.true_anc=g.true_anc
  return(ans)
}
