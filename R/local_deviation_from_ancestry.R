deviation=function(local.anc) { 
  nchrnos=length(local.anc)
  A=dim(local.anc[[1]])[1]
  NUMA=dim(local.anc[[1]])[2]
  G=sapply(1:nchrnos, function(ch) dim(local.anc[[ch]])[3])
  total.ancs=sapply(1:A, function(a) sapply(1:nchrnos, function(ch) rowSums(local.anc[[ch]][a,,])),simplify="array")
  # indexing is total.ancs[ind,nchrno,a]
  # calculate haploid expected ancestry fractions
  global.ancs=sapply(1:A,function(a) rowSums(total.ancs[,,a])/sum(G)) 
  # indexing is global.ancs[ind,a]
  deviation.chr=lapply(1:nchrnos, function(ch) {
    sapply(1:A, function(a) deviation.ch=local.anc[[ch]][a,,]-global.ancs[,a],simplify="array")
  }
  )
  return(deviation.chr)
}

# function to calculate discordance relative to different ancestries w.a
calc.mean.deviations=function(deviations, w.a) {
  nchrnos=length(deviations)
  G=sapply(1:nchrnos, function(ch) dim(deviations[[ch]])[2])
  NUMI=dim(deviations[[1]])[1]
  ans=lapply(1:nchrnos, function(ch) {
    idx_grid=expand.grid(row=1:NUMI, col=1:G[[ch]])
    idx_grid$d3=w.a[idx_grid$row]
    colMeans(matrix(all.deviations[[ch]][as.matrix(idx_grid)], nrow=NUMI, ncol=G[ch]))
  })
  return(ans)
}

all.deviations=deviation(localanc) # deviation from each anc a for each ind along each chromosome
ch=1
# all discordance relative to same ancestry a:
# calculate mean deviation from anc a along each chromosome
#mean.deviation=lapply(1:nchrnos, function(ch) colMeans(all.deviations[[ch]][,,a])) 

# suppose we want discordance relative to different ancestry for each haploid
global.ancs=apply(sapply(1:2, function(ch) apply(localanc[[ch]],c(1,2),sum), simplify="array"),1:2,sum)
global.ancs=global.ancs/sum(global.ancs[,1]) # rescale
minor.ancs=apply(global.ancs,2,which.min)
w.a=minor.ancs # discordance relative to minor ancestry always
# or consider haplogroups that are related to ancestries
major.ancs=apply(global.ancs,2,which.max)
# 4 haplogroups occur at differing frequency in each ancestry 
H=LETTERS[1:4]
mito.freq=cbind(c(0.1, 0.5, 0.4, 0), c(0.5, 0, 0.1, 0.4)) # P(H|anc)
# look at discordance with haplogroups which have probabilistic relationship to ancestry
# invert probabilities to get P(anc|H) = P(H|anc)P(anc)/P(H)
# assume anc of major component selects mito.anc
#haplo.groups=sample(H, replace=TRUE, dim(localanc[[1]])[2], mito.freq)
w.a=major.ancs

mean.deviation=calc.mean.deviations(all.deviations, w.a)
# plot the deviation along a chromosome
sd.dev=sd(unlist(mean.deviation))
mm=mean(unlist(mean.deviation))
lims=mm+c(-1,1)*2*sd.dev
plot(mean.deviation[[ch]],t='l',lwd=2,col=2,ylim=range(c(lims,mean.deviation[[ch]])))
abline(h=mm,col=8,lwd=2)
abline(h=lims,lty=2,col=8,lwd=2)

high.mito=(mean.deviation[[ch]]>0.4) # FLAG obviously not how to define this set, just for illustraion purposes
require(ggplot2)
df=data.frame(discordance=mean.deviation[[ch]], gene.cat=high.mito)
ggplot(df, aes(x=gene.cat, y=discordance)) + geom_violin() + geom_boxplot(width=0.1) +
  labs(y="average discordance", x="high-mito")

