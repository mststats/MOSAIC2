# Fst calculations computational bottleneck is calculating the frequencies of markers for each population (panel).

#' Compute and Save Per-SNP Allele Frequency Summaries for Fst Estimation
#'
#' Computes per-SNP non-missing allele frequencies and haploid counts for a
#' donor reference panel (`summarise_panels`), writes `*_freqs.rdata` summary
#' files for all specified donor panels (`write_panel_summaries`), or writes
#' ancestry-stratified frequency summaries for admixed target genomes
#' (`write_admixed_summary`).
#'
#' @param panelname Character name of a single reference panel.
#' @param pathin Character path to input data directory containing
#'   `<panelname>genofile.<chr>` files.
#' @param chrnos Integer vector of chromosome numbers (default `1:22` in writer
#'   helpers).
#' @param pathout Character directory path where `*_freqs.rdata` files are saved
#'   (default `"MOSAIC_RESULTS/FREQS"`).
#' @param datasource Character path to input data directory containing
#'   `sample.names`, `snpfile.<chr>`, and panel `genofile`s.
#' @param panels Optional character vector of donor panel names (`NULL`, the
#'   default, summarises all panels listed in `sample.names`).
#' @param target Character name of the admixed target population.
#' @param NL Integer vector of panel and target haplotype counts.
#' @param targetdatasource Character directory containing
#'   `<target>genofile.<chr>` (default `"MOSAIC_RESULTS"` for simulated targets,
#'   or `datasource` for real targets).
#' @param g.loc List of physical gridpoint coordinate vectors (bp).
#' @param t.localanc List of `A x NUMA x G` posterior local ancestry arrays
#'   aligned to input phasing.
#' @param firstind Integer 1-based index of the first target individual
#'   (default `1L`).
#'
#' @return `summarise_panels` returns a named list with `freqs` and `counts`
#'   (lists of per-SNP numeric vectors per chromosome). `write_panel_summaries`
#'   and `write_admixed_summary` write `.rdata` files and return `NULL`.
#' @export
#'
#' @examples
#' fpath <- system.file("extdata", package = "MOSAIC2")
#' eng <- summarise_panels("English", fpath, chrnos = 22)
summarise_panels=function(panelname, pathin, chrnos)
{
  allp=list();alln=list() 
  for (ch in 1:length(chrnos))
  {
    tmpfilename=file.path(pathin,paste0(panelname,"genofile.",chrnos[ch]))
    tmpy <- cpp_read_genofile(tmpfilename, integer(0), col_start = 1L, max_cols = -1L)
    allp[[ch]]=rowMeans(tmpy,na.rm=TRUE)
    alln[[ch]]=rowSums(!is.na(tmpy)) # exact per-SNP non-missing haplotype counts
  }
  return(list("freqs"=allp,"counts"=alln))
}


#' @rdname summarise_panels
#' @export
write_panel_summaries=function(pathout="MOSAIC_RESULTS/FREQS", datasource, chrnos=1:22, panels=NULL) {
  if (!dir.exists(pathout))
    dir.create(file.path(pathout))
  if (is.null(panels)) 
  {
    panels<-read.table(file.path(datasource,"sample.names"), header=FALSE)
    panels<-as.character(unique(panels[,1]))
  }
  for (panel in panels)
  {
    cat("Saving SNP frequencies of", panel, " \n")
    pdata=summarise_panels(panel, datasource, chrnos) 
    save(pdata, file=file.path(pathout, paste0(panel, "_", "freqs.rdata")))
  }
  return(NULL)
}

#' @rdname summarise_panels
#' @export
write_admixed_summary=function(target,NL,pathout="MOSAIC_RESULTS/FREQS",datasource,targetdatasource="MOSAIC_RESULTS",g.loc,t.localanc,chrnos=1:22,firstind=1L)
{
  A=dim(t.localanc[[1]])[1]
  if (!dir.exists(pathout))
    dir.create(file.path(pathout))
  cat("Saving frequencies of", target, "target data\n")
  ancestral_freqs=maximal_alleles(target,chrnos,g.loc,t.localanc,datasource,targetdatasource,firstind=firstind) 
  save(ancestral_freqs, file=file.path(pathout, paste0(target, "_", A, "way_", sum(NL), "_freqs.rdata")))
  return(NULL)
}
