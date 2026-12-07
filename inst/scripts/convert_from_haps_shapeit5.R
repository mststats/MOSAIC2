#!/usr/bin/env Rscript
# reads in .haps files (one per chromosome) and outputs MOSAIC haps files (one per population per chromosome)
require(argparser, quiet=TRUE) 
m.args=arg_parser("script to convert shapeit5 .haps files to MOSAIC input files")
######################## required arguments ###############################
m.args=add_argument(m.args, "pathin", help="full path to .haps and samples info datasets", type="character")
m.args=add_argument(m.args, "chrno", help="which chromosome to convert", type="integer")
m.args=add_argument(m.args, "haps_stem", help="part of .haps filename before chrno", type="character")
m.args=add_argument(m.args, "haps_end", help="part of .haps filename after chrno", type="character")
m.args=add_argument(m.args, "samples", help="name of file with details on samples", type="character")
m.args=add_argument(m.args, "pathout", help="full path to folder to store output", type="character")
argv=parse_args(m.args)
pathin=argv$pathin 
chrno=argv$chrno 
hapsfile=paste0(argv$haps_stem,chrno,argv$haps_end)
inds.data=argv$samples 
pathout=argv$pathout 

# read in population information
allpops=read.table(file.path(pathin,inds.data),header=FALSE,skip=2) # skip the header and the 0 0 0 line
keep=(!is.na(allpops[,1]))
allpops=allpops[keep,] # remove those with no population label
pops=as.character(unique(allpops[,1]))
write.table(allpops[,c(1,2,3)],file=file.path(pathout,"sample.names"),row.names=FALSE,col.names=FALSE,quote=FALSE)
dip.pops=rep(allpops[,1],each=1)

col.classes=c(rep("character",9), rep("NULL", length(keep)));col.classes[9+which(keep)]="character"
shapeithaps=read.table(file.path(pathin,hapsfile),colClasses=col.classes,comment.char="#") # skips any number of VCF '#' header lines
for (j in 10:ncol(shapeithaps)) 
  shapeithaps[,j]=gsub("|", "", shapeithaps[,j], fixed=TRUE) # remove "|"s
S=nrow(shapeithaps)
NN=ncol(shapeithaps)-9
locs=shapeithaps[,2]
rsids=shapeithaps[,3]

# create list to store populations
for (i in 1:length(pops)) {
  y=shapeithaps[,9+which(dip.pops==pops[i]),drop=FALSE]
  write.table(y,file=file.path(pathout,paste0(pops[i],"genofile.",chrno)),sep="",col.names=FALSE,row.names=FALSE, quote=FALSE)
}
# create matrix of snps for which we have haplotypes
snps=matrix(NaN, S, 6) # same size as hapmix files, most will be left blank here
snps[,1]=as.character(rsids)
snps[,2]=chrno
snps[,4]=locs
write.table(snps, file=file.path(pathout,paste0("snpfile.", chrno)),quote=FALSE,col.names=FALSE,row.names=FALSE) 


