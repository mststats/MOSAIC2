# function to create a logfile for a MOSAIC model run
create_logfile=function(resultsdir,target,kLL,A,NUMI,firstind,chrnos,nchrno,NN,GpcM) {
  lognames<-c("mode", "time")
  for (j in 1:kLL) for (i in 1:A) lognames<-c(lognames, paste0("Mu[",j,",",i,"]"))
  for (i in 1:A) lognames<-c(lognames, paste0("rho[",i,"]"))
  for (ind in 1:NUMI) for (i in 1:A) for (j in 1:A) lognames<-c(lognames, paste0("PI[",ind,",",i,",",j,"]"))
  for (ind in 1:NUMI) for (i in 1:A) lognames<-c(lognames, paste0("alpha[",ind,",",i,"]"))
  for (ind in 1:NUMI) lognames<-c(lognames, paste0("lambda[",ind,"]"))
  for (i in 1:A) lognames<-c(lognames, paste0("theta[",i,"]"))
  lognames<-c(lognames, "loglikelihood")
  logfile=file.path(resultsdir, paste0(target, "_", A, "way_", firstind, "-", firstind+NUMI-1, "_", paste(chrnos[c(1,nchrno)],collapse="-"),"_",NN,"_",GpcM,"_",format(Sys.time(), "%Y_%m_%d_%H-%M-%S"),"_EMlog.out"))
  len=length(lognames) # total number of items to log
  write(file=logfile, lognames, ncolumns=length(lognames)) # start the EM log file
  rtime<-as.numeric(Sys.time())
  return(list(runtime=rtime,logfile=logfile,len=len))
}

#' Read, Extract Parameters From, and Plot MOSAIC EM Log Files
#'
#' Parses an `_EMlog.out` file written by \code{\link{run_mosaic}} into a data
#' frame (`extract_log`), reconstructs the model parameters `(Mu, rho, PI,
#' alpha, lambda, theta)` at a chosen iteration (`extract_paras`), and plots the
#' log-likelihood trajectory over cumulative runtime coloured by step type
#' (`plot_loglike`).
#'
#' @param logfile Character path to a \pkg{MOSAIC2} `_EMlog.out` file.
#' @param EMlog Data frame returned by `extract_log()`.
#' @param iter Integer row index of `EMlog` from which to extract parameters
#'   (defaults to `nrow(EMlog)`, the final logged iteration).
#' @param panelnames Optional character vector of donor panel row names to
#'   assign to `Mu`.
#' @param cexa Numeric font-size and point-size scaling factor (default `2.5`).
#' @param colvec Character vector of step-mode colours.
#' @param ... Additional arguments retained for backwards compatibility.
#'
#' @return
#' \itemize{
#'   \item `extract_log`: Data frame of logged iterations (`mode`, `time`,
#'     parameter columns, and `loglikelihood`).
#'   \item `extract_paras`: Named list with `Mu`, `rho`, `PI`, `alpha`,
#'     `lambda`, and `theta`.
#'   \item `plot_loglike`: A `ggplot` object (or `NULL` invisibly if `EMlog`
#'     has 0 rows).
#' }
#' @export
#'
#' @examples
#' df <- data.frame(
#'   mode = factor(c("thinning", "EM", "EM", "phasing")),
#'   time = c(0.5, 1.0, 1.0, 0.8),
#'   loglikelihood = c(-1200, -1150, -1130, -1105)
#' )
#' p <- plot_loglike(df)
extract_log=function(logfile)
{
  EMlog=read.delim(logfile, sep=" ")
  EMlog$mode=as.factor(EMlog$mode) # required since R 4.0 as stringsAsFactors now defaults to FALSE
  colnames(EMlog)<-gsub("[.]","",colnames(EMlog))
  return(EMlog)
}

#' @rdname extract_log
#' @export
extract_paras=function(EMlog, iter=nrow(EMlog), panelnames=NULL)
{
  paras=as.numeric(c(EMlog[iter,-c(1,2,ncol(EMlog))])) # remove mode, time, and log-likelihood 
  A=length(grep("^theta",colnames(EMlog)))
  NUMI=length(grep("^alpha",colnames(EMlog)))/A
  kLL=length(grep("^Mu",colnames(EMlog)))/A
  t.Mu=t(matrix(paras[1:(A*kLL)],A));paras=paras[-(1:(A*kLL))] 
  rownames(t.Mu)=panelnames
  t.rho=paras[1:A];paras=paras[-(1:A)]
  t.PI=list();for (ind in 1:NUMI) {t.PI[[ind]]=t(matrix(paras[1:(A*A)],A));paras=paras[-(1:(A*A))]}
  t.alpha=list();for (ind in 1:NUMI) {t.alpha[[ind]]=paras[1:A];paras=paras[-(1:A)]}
  t.lambda=list();for (ind in 1:NUMI) {t.lambda[[ind]]=paras[1];paras=paras[-1]}
  t.theta=paras[1:A];paras=paras[-(1:A)]
  return(list(Mu=t.Mu, rho=t.rho, PI=t.PI, alpha=t.alpha, lambda=t.lambda, theta=t.theta))
}

#' @rdname extract_log
#' @export
plot_loglike=function(EMlog,cexa=2.5,
                      colvec=c("#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#D55E00", "#F0E442", "#0072B2", "#999999"),...)
{
  if (nrow(EMlog) == 0) return(invisible(NULL))
  df <- data.frame(
    cum_t = cumsum(EMlog$time),
    loglikelihood = EMlog$loglikelihood,
    mode = EMlog$mode
  )
  n_modes <- length(levels(df$mode))
  cols <- mosaic_colors(n_modes, colvec)
  ggplot(df, aes(x = .data$cum_t, y = .data$loglikelihood)) +
    geom_line(colour = "grey60", linewidth = max(0.5, 0.35 * cexa)) +
    geom_point(aes(colour = .data$mode), size = max(1.5, 1.2 * cexa)) +
    scale_colour_manual(values = cols) +
    labs(x = "time in seconds", y = "log-likelihood", colour = NULL) +
    theme_mosaic(base_size = 7 * cexa) +
    theme(
      legend.position = "inside",
      legend.position.inside = c(0.95, 0.05),
      legend.justification = c(1, 0),
      legend.background = element_rect(fill = "white", colour = "grey70")
    )
}

# function to write a row in the log file
writelog<-function(t.logfile,t.alg,t.diff.time,t.len,t.Mu,t.rho,t.PI,t.alpha,t.lambda,t.theta,t.cloglike) {
  if (length(t.diff.time) == 0 || !is.finite(t.diff.time)) t.diff.time <- 0
  write(file=t.logfile,c(t.alg,signif(t.diff.time,4),signif(t(t.Mu),4),signif(t.rho,4),c(sapply(t.PI, function(x) signif(t(x),4))),
                         sapply(t.alpha, function(x) signif(x,4)),sapply(t.lambda,function(x) round(x,4)),signif(t.theta,4),round(t.cloglike,4)),ncolumns=t.len,append=TRUE)
}
