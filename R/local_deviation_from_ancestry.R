deviation=function(local.anc) { 
  nchrnos=length(local.anc)
  A=dim(local.anc[[1]])[1]
  NUMA=dim(local.anc[[1]])[2]
  G=sapply(1:nchrnos, function(ch) dim(local.anc[[ch]])[3])
  total.ancs=sapply(1:A, function(a) sapply(1:nchrnos, function(ch) rowSums(local.anc[[ch]][a,,])),simplify="array")
  # indexing is total.ancs[ind,nchrno,a]
  # calculate haploid expected ancestry fractions
  global.ancs=sapply(1:A,function(a) rowSums(as.matrix(total.ancs[,,a])/sum(G)))
  # indexing is global.ancs[ind,a]
  deviation.chr=lapply(1:nchrnos, function(ch) {
    sapply(1:A, function(a) deviation.ch=local.anc[[ch]][a,,]-global.ancs[,a],simplify="array")
  }
  )
  return(deviation.chr)
}
#all.deviations=deviation(localanc) # deviation from each anc a for each ind along each chromosome

# alternatively could calculate probability of local ancs as Multinomial with genome-wide 
# ancestry proportions as the probability parameter for each individual. 

# function to calculate discordance relative to different ancestries w.a
calc.mean.deviations=function(deviations, w.a, haps=1:dim(deviations[[1]])[1]) {
  nchrnos=length(deviations)
  G=sapply(1:nchrnos, function(ch) dim(deviations[[ch]])[2])
  NUMI=length(haps)
  ans=lapply(1:nchrnos, function(ch) {
    idx_grid=expand.grid(row=haps, col=1:G[[ch]])
    idx_grid$d3=w.a # [idx_grid$row] # wtf
    colMeans(matrix(deviations[[ch]][as.matrix(idx_grid)], nrow=NUMI, ncol=G[ch]))
  })
  return(ans)
}
#meandeviation=calc.mean.deviations(all.deviations, w.a)

# function to plot the deviation along a chromosome
plot_deviation=function(mean.deviation, chrnos=1:length(mean.deviation), g.loc=sapply(sapply(mean.deviation,length), seq_len)) {
  sd.dev=sd(unlist(mean.deviation))
  mm=mean(unlist(mean.deviation))
  lims=mm+c(-1,1)*2*sd.dev
  nchrno=length(mean.deviation)
  G=sapply(mean.deviation,length)
  add.loc=0;if (nchrno>1) for (tch in 2:nchrno) add.loc[tch]=add.loc[tch-1]+g.loc[[tch-1]][G[tch-1]]-g.loc[[tch]][1]
  XLIM=c(g.loc[[1]][1],add.loc[nchrno]+g.loc[[nchrno]][G[nchrno]])
  par(mfrow=c(2,1))
  par(xaxs="i",xaxt="n")
  cols=c("blue", "black")
  YLIM_all=range(unlist(mean.deviation))
  plot(XLIM,YLIM_all,t='n',ylab="mean ancestry",xlab="chromosome")
  for (tch in 1:nchrno) {
    lines(g.loc[[tch]]+add.loc[tch], mean.deviation[[tch]],col=cols[tch%%2+1])
    mtext(chrnos[tch],side=1,at=mean(g.loc[[tch]])+add.loc[tch],col=cols[tch%%2+1],cex=1.2,line=1.2)
  }
  abline(h=mm,col=8,lwd=2)
  abline(h=lims,lty=2,col=8,lwd=2)
  
  nlp=NULL
  for (tch in 1:nchrno) {
    nlp[[tch]]=vapply(1:G[tch],function(g) -log10(1-pnorm(abs(mean.deviation[[tch]][g]),mm,sd.dev)),0) # normal approximation
    nlp[[tch]][is.infinite(nlp[[tch]])]=20 # if too far out
  }
  pYLIM_all=range(unlist(nlp))
  plot(XLIM,pYLIM_all,t='n',ylab=bquote(paste(-log[.(10)],"p")),xlab="chromosome")
  for (tch in 1:nchrno) {
    lines(g.loc[[tch]]+add.loc[tch], nlp[[tch]],col=cols[tch%%2+1])
    mtext(chrnos[tch],side=1,at=mean(g.loc[[tch]])+add.loc[tch],col=cols[tch%%2+1],cex=1.2,line=1.2)
  }
  abline(h=-log10(0.05/sum(add.loc))) # adjusted for genomewide multiple testing
}
#plot_deviation(meandeviation, chrnos=18:19, g.loc=g.loc) # for chromosomes 18:19 localanc example


