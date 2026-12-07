#' Run MOSAIC Admixture and Local Ancestry Inference
#'
#' Reads phased haplotype reference panels and target samples, compresses data
#' onto a uniform recombination-distance grid, estimates two-layer Hidden Markov
#' Model parameters via Expectation-Maximisation (EM) and iterative re-phasing,
#' computes posterior local ancestry probabilities and coancestry curves, and
#' optionally calculates \eqn{F_{ST}} / \eqn{R_{ST}} summaries and diagnostic
#' `ggplot2` figures.
#'
#' @param target Character string giving the name of the admixed target
#'   population, or `"simulated"` to simulate admixed genomes from the first
#'   `A` populations in `pops`.
#' @param datasource Character string giving the path to the directory
#'   containing input files (`sample.names`, `popgenofile.chr`, `snpfile.chr`,
#'   and `rates.chr`).
#' @param chrnos Integer vector of chromosome numbers to analyse.
#' @param A Integer (\eqn{\ge 2}) giving the number of latent ancestries to
#'   model.
#' @param NUMI Integer giving the number of target diploid individuals to
#'   analyse.
#' @param pops Optional character vector of donor panel names. When
#'   `target = "simulated"`, the first `A` populations are admixed to create
#'   simulated targets and remaining populations serve as donor panels. Defaults
#'   to `NULL` (all non-target panels in `sample.names`).
#' @param mask Optional character vector of panel names to exclude from donor
#'   panels. Defaults to `NULL`.
#' @param PLOT Logical; if `TRUE` (default), save summary PDF plots to
#'   `resultsdir`.
#' @param doFst Logical; if `TRUE` (default), estimate \eqn{F_{ST}} and
#'   \eqn{R_{ST}} between inferred ancestral groups and donor panels.
#' @param PHASE Logical; if `TRUE` (default), perform ancestry-aware phase
#'   hunting (and optional MCMC re-phasing) on diploid targets.
#' @param gens Optional numeric number of generations since admixture (used to
#'   simulate admixture when `target = "simulated"`, or as an initial value).
#' @param ratios Optional numeric vector of length `A` giving mixing proportions
#'   when `target = "simulated"` (or initial mixing proportions).
#' @param EM Logical; if `TRUE` (default), estimate HMM parameters via EM.
#' @param ffpath Character path to directory used for temporary `ff` fast-files.
#'   Defaults to `tempdir()`.
#' @param MC Integer number of CPU cores to use (`0`, the default, uses half of
#'   detected cores, capped at 2 during `R CMD check`).
#' @param return.res Logical; if `TRUE` (default), return a named list of
#'   inferred parameters, local ancestry arrays, coancestry curves, and
#'   \eqn{F_{ST}} summaries.
#' @param REPS Integer number of thin + re-phase + EM outer rounds (`0`, the
#'   default, uses `2 * A + 1` when `EM = TRUE` and `1` otherwise).
#' @param GpcM Integer number of recombination gridpoints per centiMorgan
#'   (default `60`).
#' @param nl Integer maximum number of haplotypes to read per donor panel
#'   (default `1000`).
#' @param max.donors Integer maximum number of top-ranked donor haplotypes
#'   retained per gridpoint during thinning (default `100`).
#' @param prop.don Numeric cumulative copying-probability threshold (`0` to `1`)
#'   used to select top donors per gridpoint (default `0.99`).
#' @param doMu Logical; if `TRUE` (default), update copying matrix `Mu` during
#'   EM.
#' @param doPI Logical; if `TRUE` (default), update ancestry transition matrices
#'   `PI` during EM.
#' @param dorho Logical; if `TRUE` (default), update within-ancestry
#'   recombination rates `rho` during EM.
#' @param dotheta Logical; if `TRUE` (default), update mutation/error rates
#'   `theta` during EM.
#' @param firstind Integer 1-based index of the first target individual to
#'   analyse (default `1`).
#' @param verbose Logical; if `TRUE` (default), print progress updates.
#' @param Ne Numeric effective population size used to initialise `rho`
#'   (default `9e4`).
#' @param MODE Character `"DIP"` (default, diploid) or `"HAP"` (haploid;
#'   requires `PHASE = FALSE`).
#' @param singlePI Logical; if `TRUE`, constrain all target individuals to share
#'   a single ancestry transition matrix `PI` (default `FALSE`).
#' @param init.rho Optional numeric vector of length `A` providing initial
#'   within-ancestry recombination probabilities `rho`.
#' @param init.theta Optional numeric vector of length `A` providing initial
#'   mutation/miscopying probabilities `theta`.
#' @param init.Mu Optional numeric `K x A` matrix providing initial copying
#'   probabilities `Mu` (columns summing to 1).
#' @param init.PI Optional list of `NUMI` `A x A` matrices providing initial
#'   ancestry transition probabilities `PI`.
#' @param commonrho Logical; if `TRUE` (default), share a single `rho` parameter
#'   across ancestries.
#' @param commontheta Logical; if `TRUE` (default), share a single `theta`
#'   parameter across ancestries.
#' @param resultsdir Character path to output directory for `.RData` results,
#'   EM log files, and plots (default `"MOSAIC_RESULTS"`).
#' @param HPC Integer or logical controlling storage/parallelisation of thinned
#'   donors: `2` (default, per chromosome-individual `ff` files), `1` (per
#'   chromosome `ff` files), or `0` / `FALSE` (in-memory).
#'
#' @return If `return.res = TRUE`, a named list containing `g.loc`, `localanc`,
#'   `viterbi`, `logfile`, `final.flips`, `dr`, `A`, `kLL`, `NUMP`, `NN`, `NL`,
#'   `label`, `chrnos`, `NUMA`, `NUMI`, `GpcM`, `PI`, `lambda`, `alpha`, `Mu`,
#'   `theta`, `rho`, `acoancs`, `target`, `prop.don`, `max.donors`, `all_Fst`,
#'   and (for `target = "simulated"`) `g.true_anc`. Returns `NULL` invisibly
#'   when `return.res = FALSE`.
#'
#' @seealso \code{\link{plot_all_mosaic}}, \code{\link{plot_Mu}},
#'   \code{\link{plot_Fst}}, \code{\link{plot_coanccurves}},
#'   \code{\link{karyogram}}, \code{\link{grid_to_pos}}
#' @export
#'
#' @examples
#' \donttest{
#' fpath <- system.file("extdata", package = "MOSAIC2")
#' out_dir <- tempfile("mosaic_run_")
#' dir.create(out_dir)
#'
#' # Real data example on chromosomes 21-22
#' res <- run_mosaic(
#'   target = "Moroccan",
#'   datasource = fpath,
#'   chrnos = 21:22,
#'   A = 2,
#'   NUMI = 2,
#'   MC = 2,
#'   REPS = 1,
#'   PLOT = FALSE,
#'   doFst = FALSE,
#'   resultsdir = out_dir
#' )
#'
#' # Simulated 2-way admixture example on chromosomes 21-22
#' sim_res <- run_mosaic(
#'   target = "simulated",
#'   datasource = fpath,
#'   chrnos = 21:22,
#'   A = 2,
#'   NUMI = 2,
#'   pops = c("English", "Mandenka"),
#'   MC = 2,
#'   REPS = 1,
#'   PLOT = FALSE,
#'   doFst = FALSE,
#'   resultsdir = out_dir
#' )
#' unlink(out_dir, recursive = TRUE)
#' }
run_mosaic=function(target,datasource,chrnos,A,NUMI,pops=NULL,mask=NULL,PLOT=TRUE,doFst=TRUE,PHASE=TRUE,gens=NULL,ratios=NULL,EM=TRUE, 
                    ffpath=tempdir(),MC=0,return.res=TRUE,REPS=0,GpcM=60,nl=1000,max.donors=100,prop.don=0.99,
                    doMu=TRUE,doPI=TRUE,dorho=TRUE,dotheta=TRUE,firstind=1,verbose=TRUE,Ne=9e4,MODE="DIP",singlePI=FALSE, 
                    init.rho=NULL, init.theta=NULL, init.Mu=NULL, init.PI=NULL, commonrho=TRUE, commontheta=TRUE, resultsdir="MOSAIC_RESULTS", HPC=2) {
  if (!dir.exists(ffpath))
    stop(paste("Requested location ", ffpath, " for fast-file storage not found\n"))
  nchrno=length(chrnos) # number of chromosomes for these target haplotypes
  # sets default parameters, sets up some objects required later, reads in data, and initialises model.
  if (A<2)
    stop("need to fit at least a 2-way model\n")
  if (target=="simulated" & length(pops)<A)
    stop("Please provide ", A, " groups to simulate from\n")
  if (MODE=="HAP") {
    warning("########## Haploid mode is under construction; for now ancestry recombination rates are equal for consecutive haplotypes as per diploid runs  ##########", immediate.=TRUE)
  }
  if (MODE=="HAP" & PHASE)
    stop("are you trying to perform phasing on haploid data?")
  if (!is.null(init.Mu)) {
    if (ncol(init.Mu)!=A)
      stop(paste("There should be A columns of Mu. You have provided", ncol(init.Mu), "columns for", A, "ancestries"))
    if (!isTRUE(all.equal(colSums(init.Mu),rep(1,A), tolerance=0.01)))
      warning("########## column sums of Mu must all be one: rescaling supplied values ##########", immediate.=TRUE)
    init.Mu=t(t(init.Mu)/colSums(init.Mu))
  }
  if (!is.null(init.PI)) {
    if (length(init.PI)!=NUMI)
      stop(paste("There should be NUMI PI matrices. You have provided", length(init.PI), "matrices for", NUMI, "individuals"))
    if (any(sapply(init.PI, dim)!=A))
      stop(paste("All PI matrices should be AxA but you have A =", A, "ancestries and PI dimensions of", toString(sapply(init.PI, function(x) paste0(nrow(x),"x",ncol(x))))))
  }
  on.exit(doParallel::stopImplicitCluster(), add = TRUE)
  setup=setup_data_etc(NUMI,target,chrnos,pops,A,datasource,EM,gens,ratios,MC,prop.don=prop.don,max.donors=max.donors,
                       firstind=firstind,REPS=REPS,GpcM=GpcM,nl=nl,mask=mask,PHASE=PHASE,Ne=Ne,singlePI=singlePI, 
                       init.rho=init.rho, init.theta=init.theta, init.PI=init.PI, commonrho=commonrho, commontheta=commontheta,
                       resultsdir=resultsdir, HPC=HPC, verbose=verbose) 
  resultsdir=setup$resultsdir;PHASE=setup$PHASE;HPC=setup$HPC;GpcM=setup$GpcM;LOG=setup$LOG
  mcmcprog=setup$mcmcprog;absorbrho=setup$absorbrho;commonrho=setup$commonrho;commontheta=setup$commontheta;prethin=setup$prethin
  s.M=setup$s.M;M=setup$M;PI.total=setup$PI.total;s.total=setup$s.total;REPS=setup$REPS
  eps.lower=setup$eps.lower;min.bg=setup$min.bg;max.bg=setup$max.bg;samp_chrnos=setup$samp_chrnos;dr=setup$dr
  FLAT=setup$FLAT;maxmatch=setup$maxmatch;maxmiss=setup$maxmiss;umatch=setup$umatch;d.w=setup$d.w
  t.w=setup$t.w;g.loc=setup$g.loc;gobs=setup$gobs;NUMP=setup$NUMP;NUMI=setup$NUMI;NUMA=setup$NUMA
  label=setup$label;KNOWN=setup$KNOWN;kLL=setup$kLL;NL=setup$NL;G=setup$G;
  NN=setup$NN;maxmatchsize=setup$maxmatchsize;panels=setup$panels;min.donors=setup$min.donors;
  theta=setup$theta;rho=setup$rho;lambda=setup$lambda;alpha=setup$alpha;PI=setup$PI;Mu=setup$Mu
  transitions=setup$transitions;total=setup$total
  o.PI=setup$o.PI;o.alpha=setup$o.alpha;o.rho=setup$o.rho;o.lambda=setup$o.lambda;o.theta=setup$o.theta;o.phi.theta=setup$o.phi.theta 
  flips=setup$flips;prop.don=setup$prop.don;max.donors=setup$max.donors
  if (!is.null(init.Mu)) {
    if (nrow(init.Mu)!=kLL)
      stop(paste("There should be same number of row of Mu as panels. You have provided", nrow(init.Mu), "rows for", kLL, "panels"))
  }
  if (target=="simulated")
    g.true_anc=setup$g.true_anc
  rm(setup)
  old.runtime<-as.numeric(Sys.time())
  o.total=total
  eps=log(1.01) # i.e. a 1% increase in relative likelihood
  Mu<-matrix(rep(1/kLL,A*kLL),kLL)
  initProb=initprobs(TRUE,NUMA,A,NUMP,kLL,PI,Mu,rho,alpha,label,NL)
  donates <- donatesl <- donatesr <- NULL
  on.exit(cleanup_ff_files(donates, donatesl, donatesr, nchrno, NUMI, ffpath), add = TRUE)

  runtime=NaN
  if (any(is.null(init.Mu),is.null(init.theta),is.null(init.rho),is.null(init.PI))) {
    if (verbose) cat("Initialise parameters of MOSAIC based on ancestry unaware copying probabilities\n");
    # run noanc.R b/c need good paras for init_Mu
    tmp=fit_noanc_model(target, samp_chrnos, chrnos, NUMA, NUMP, kLL, A, KNOWN, label, NL, NN, umatch, G, dr, flips, gobs, PI, Mu, rho, theta, alpha, lambda, 
                        prop.don, min.donors, max.donors, maxmatchsize, maxmatch, maxmiss, initProb, d.w, t.w, NUMA, 100, HPC, runtime, resultsdir, GpcM, eps, NaN,
                        doMu, doPI, dorho, dotheta, ffpath, firstind, EM) 
    transitions=tmp$transitions;mutmat=tmp$mutmat;Mu=tmp$Mu
    if (is.null(init.theta)) theta=tmp$theta
    if (is.null(init.rho)) rho=tmp$rho
  }
  initProb=initprobs(TRUE,NUMA,A,NUMP,kLL,PI,Mu,rho,alpha,label,NL)
  runtime<-as.numeric(Sys.time())
  if (is.null(init.Mu)) {
    if (kLL>A) # otherwise can't cluster kLL things into A clusters
    {
      # use this to get #switches in noanc model w/o writelog
      tmp=all_donates(target, A, NUMI, Mu, alpha, kLL, PI, rho, lambda, theta, verbose=TRUE, t.get_switches=TRUE, min.donors, max.donors, prop.don, NUMP, NL, G, umatch, maxmatchsize,
                      maxmatch, maxmiss, d.w, t.w, gobs, flips, label, KNOWN, HPC, prethin=FALSE, NUMA, nchrno, initProb, runtime, NULL,FALSE,transitions,mutmat,NaN,NULL,ffpath)
      ndonors=tmp$ndonors;donates=tmp$donates;donatesl=tmp$donatesl;donatesr=tmp$donatesr;old.runtime=runtime=tmp$runtime;cloglike=tmp$cloglike
      noanc_gswitches=tmp$noanc_gswitches
      rm(tmp)
      windowed_copying<-window_chunks(nswitches=noanc_gswitches,dr,G,kLL,NUMA,ww=0.5,verbose=verbose) # similar in the same windows
      rm(noanc_gswitches) 
      tmp<-cluster_windows(windowed_copying,dr,kLL,A,NUMI,NUMA,NL,absorbrho,verbose=verbose)
      Mu<-tmp$Mu
      if (is.null(init.PI)) {
        PI<-tmp$PI
        tmp=alphalambda_from_PI(PI,dr)
        if (is.null(ratios)) alpha<-tmp$alpha
        if (is.null(gens)) {
          lambda=tmp$lambda
        }
      }
      rm(windowed_copying,tmp)
    } else {diag(Mu)=10*diag(Mu);Mu=t(t(Mu)/colSums(Mu))}
  } else Mu=init.Mu
  rownames(Mu)<-panels[1:kLL]
  o.Mu<-Mu;o.alpha<-alpha;o.lambda=lambda;o.PI=PI # these are the official starting ancestry related parameters now
  mutmat<-fmutmat(theta, A, maxmiss, maxmatch)
  for (ind in 1:NUMI) transitions[[ind]]<-s_trans(A,kLL,PI[[ind]],Mu,rho,NL)
  # Recompute initProb with the initialized Mu, PI, and alpha
  initProb=initprobs(TRUE,NUMA,A,NUMP,kLL,PI,Mu,rho,alpha,label,NL)
  o.M<-M;M<-s.M
  logfile=NULL
  tmp=create_logfile(resultsdir,target,kLL,A,NUMI,firstind,chrnos,nchrno,NN,GpcM)
  runtime=old.runtime=tmp$runtime;diff.time=0;len=tmp$len
  logfile=tmp$logfile
  # decide on donor set using initial parameters
  cleanup_ff_files(donates, donatesl, donatesr, nchrno, NUMI, ffpath)
  tmp=all_donates(target, A, NUMI, Mu, alpha, kLL, PI, rho, lambda, theta, verbose=TRUE, t.get_switches=FALSE, min.donors, max.donors, prop.don, NUMP, NL, G, umatch, maxmatchsize, 
                  maxmatch, maxmiss, d.w, t.w, gobs, flips, label, KNOWN, HPC, prethin=FALSE, NUMA, nchrno, initProb, runtime, len, FALSE, transitions, mutmat,NaN,logfile,ffpath)
  ndonors=tmp$ndonors;donates=tmp$donates;donatesl=tmp$donatesl;donatesr=tmp$donatesr;old.runtime=runtime=tmp$runtime;cloglike=tmp$cloglike

  ############ a few PI only updates first; very useful to do before first re-phasing
  if (PI.total>0 & EM & doPI)
  {
    o.doMu=doMu;o.dotheta=dotheta;o.dorho=dorho;o.doPI=doPI;doPI=TRUE;dorho=dotheta=doMu=FALSE;
    if (verbose) cat("Inferring ancestry switching rates holding other parameters fixed\n");
    total=PI.total
    tmp=run_EM(HPC, nchrno, PI, Mu, rho, theta, alpha, lambda, initProb, label, mutmat, transitions, ndonors, donates, donatesl, donatesr, NUMA, NN, NL, NUMP, kLL, A,
               NUMI, max.donors, G, dr, gobs, maxmatchsize, umatch, flips, maxmatch, maxmiss, d.w, t.w,  total, verbose=FALSE, len, cloglike, LOG, logfile, doPI, doMu, 
               dotheta, dorho, commonrho, commontheta, absorbrho, singlePI, runtime, eps)
    PI=tmp$PI;alpha=tmp$alpha;lambda=tmp$lambda;Mu=tmp$Mu;rho=tmp$rho;theta=tmp$theta;runtime=tmp$runtime;initProb=tmp$initProb;
    cloglike=tmp$cloglike;transitions=tmp$transitions;mutmat=tmp$mutmat
    if (!absorbrho | !commonrho | !commontheta) 
    {
      cleanup_ff_files(donates, donatesl, donatesr, nchrno, NUMI, ffpath)
      tmp=all_donates(target, A, NUMI, Mu, alpha, kLL, PI, rho, lambda, theta, verbose=TRUE, t.get_switches=FALSE, min.donors, max.donors, prop.don, NUMP, NL, G, umatch, 
                      maxmatchsize, maxmatch, maxmiss, d.w, t.w, gobs, flips, label, KNOWN, HPC, prethin=FALSE, NUMA, nchrno, initProb, runtime, len, LOG, transitions, 
                      mutmat,cloglike,logfile,ffpath)
      ndonors=tmp$ndonors;donates=tmp$donates;donatesl=tmp$donatesl;donatesr=tmp$donatesr;old.runtime=runtime=tmp$runtime;cloglike=tmp$cloglike
    }
    doMu=o.doMu;dorho=o.dorho;dotheta=o.dotheta;doPI=o.doPI
  }

  total<-s.total # number of EM steps with repeated loop
  for (reps in 1:REPS) 
  {
    cat("######################## round ", reps, "of ",  REPS, "#######################\n")
    if (reps==REPS) 
      M=o.M # on last rep do more MCMC phasing
    if (EM) {
      tmp=run_EM(HPC, nchrno, PI, Mu, rho, theta, alpha, lambda, initProb, label, mutmat, transitions, ndonors, donates, donatesl, donatesr, NUMA, NN, NL, NUMP, kLL, A,
                 NUMI, max.donors, G, dr, gobs, maxmatchsize, umatch, flips, maxmatch, maxmiss, d.w, t.w,  total, verbose=FALSE, len, cloglike, LOG, logfile, doPI, doMu, 
                 dotheta, dorho, commonrho, commontheta, absorbrho, singlePI, runtime, eps) 
      PI=tmp$PI;alpha=tmp$alpha;lambda=tmp$lambda;Mu=tmp$Mu;rho=tmp$rho;theta=tmp$theta;runtime=tmp$runtime;initProb=tmp$initProb;
      cloglike=tmp$cloglike;transitions=tmp$transitions;mutmat=tmp$mutmat
    }
    if (max.donors<NUMP)
    {
      # decide on donor set using updated parameters
      cleanup_ff_files(donates, donatesl, donatesr, nchrno, NUMI, ffpath)
      tmp=all_donates(target, A, NUMI, Mu, alpha, kLL, PI, rho, lambda, theta, verbose=TRUE, t.get_switches=FALSE, min.donors, max.donors, prop.don, NUMP, NL, G, umatch, 
                      maxmatchsize, maxmatch, maxmiss, d.w, t.w, gobs, flips, label, KNOWN, HPC, prethin=FALSE, NUMA, nchrno, initProb, runtime, len, LOG, transitions, 
                      mutmat,cloglike,logfile,ffpath)
      ndonors=tmp$ndonors;donates=tmp$donates;donatesl=tmp$donatesl;donatesr=tmp$donatesr;old.runtime=runtime=tmp$runtime;cloglike=tmp$cloglike
    }
    if (PHASE) 
    {
      tmp=phase_hunt_all(donates, donatesl, donatesr, ndonors, NUMP, G, A, GpcM, max.donors, nchrno, NUMA, NUMI, kLL, flips, eps.lower, 
                         transitions, umatch, maxmatchsize, d.w, t.w, gobs, mutmat, maxmiss, 
                         initProb, label, min.bg, max.bg, len,Mu,rho,PI,alpha,lambda,theta,runtime, logfile, HPC, verbose, LOG) 
      flips=tmp$flips
      runtime=tmp$runtime
      cloglike=tmp$cloglike
      rm(tmp)
      if (M>0)  # now do MCMC re-phasing w/o output to console (ugly due to txtProgressBar)
      {
        tmp=phase_mcmc_all(donates, donatesl, donatesr, ndonors, NUMP, NUMA, G, A, max.donors, nchrno, NUMI, kLL, flips, 
                           transitions, umatch, maxmatchsize, d.w, t.w, gobs, mutmat, maxmiss, 
                           initProb, label, len,Mu,rho,PI,alpha,lambda,theta,runtime, logfile, HPC, verbose, LOG, M=M, mcmcprog=mcmcprog) 
        flips=tmp$flips
        runtime=tmp$runtime
        cloglike=tmp$cloglike
        rm(tmp)
      }
    }
  }
  if (EM) {
    total=o.total # do longer run EM on last rep
    if (verbose)
      cat("run one final round of EM\n")
    tmp=run_EM(HPC, nchrno, PI, Mu, rho, theta, alpha, lambda, initProb, label, mutmat, transitions, ndonors, donates, donatesl, donatesr, NUMA, NN, NL, NUMP, kLL, A,
               NUMI, max.donors, G, dr, gobs, maxmatchsize, umatch, flips, maxmatch, maxmiss, d.w, t.w,  total, verbose=FALSE, len, cloglike, LOG, logfile, 
               doPI, doMu, dotheta, dorho, commonrho, commontheta, absorbrho, singlePI, runtime, eps) 
    PI=tmp$PI;alpha=tmp$alpha;lambda=tmp$lambda;Mu=tmp$Mu;rho=tmp$rho;theta=tmp$theta;runtime=tmp$runtime;initProb=tmp$initProb;
    cloglike=tmp$cloglike;transitions=tmp$transitions;mutmat=tmp$mutmat
  }
  final.flips=flips

  ######### MOSAIC curves with MOSAIC phasing ############
  if (verbose) cat("saving localanc results to file\n")
  if (target!="simulated") tmp=get_localanc(NUMP, nchrno, max.donors, donates, donatesl, donatesr, transitions, umatch, maxmatchsize, d.w, t.w, 
                                            gobs, mutmat, maxmiss, initProb, label, ndonors, flips, HPC, G, A, kLL, NUMA, NUMI)
  if (target=="simulated") tmp=get_localanc(NUMP, nchrno, max.donors, donates, donatesl, donatesr, transitions, umatch, maxmatchsize, d.w, t.w, 
                                            gobs, mutmat, maxmiss, initProb, label, ndonors, flips, HPC, G, A, kLL, NUMA, NUMI, t.g.true_anc=g.true_anc)
  localanc=tmp$localanc
  viterbi=get_viterbi(NUMP, nchrno, max.donors, donates, donatesl, NUMA, A, G, kLL, transitions, umatch, maxmatchsize, d.w, t.w, gobs,
                      mutmat, maxmiss, initProb, label, ndonors, flips, HPC)
  if (target=="simulated") 
    g.true_anc=tmp$g.true_anc

  if (target!="simulated")
    save(file=file.path(resultsdir,paste0("localanc_",target,"_", A, "way_", firstind, "-", firstind+NUMI-1, "_", paste(chrnos[c(1,nchrno)],collapse="-"),
                                          "_",NN,"_",GpcM,"_",prop.don,"_",max.donors,".RData")), localanc, viterbi, final.flips, g.loc)
  if (target=="simulated")
    save(file=file.path(resultsdir,paste0("localanc_",target,"_", A, "way_", firstind, "-", firstind+NUMI-1, "_", paste(chrnos[c(1,nchrno)],collapse="-"),
                                          "_",NN,"_",GpcM,"_",prop.don,"_",max.donors,".RData")), localanc, viterbi, g.true_anc, final.flips, g.loc)
  if (verbose) cat("calculating ancestry aware re-phased coancestry curves\n"); acoancs=create_coancs(localanc,dr,MODE);
  all_Fst=NULL
  if (doFst) {
    if (verbose) cat("calculating Fst values\n")
    flocalanc=phase_localanc(localanc,final.flips) 
    if (target=="simulated")
      write_admixed_summary(target,NL,pathout=file.path(resultsdir,"FREQS"),targetdatasource=resultsdir,datasource=datasource,g.loc=g.loc,t.localanc=flocalanc,chrnos=chrnos,firstind=1L)
    if (target!="simulated")
      write_admixed_summary(target,NL,pathout=file.path(resultsdir,"FREQS"),targetdatasource=datasource,datasource=datasource,g.loc=g.loc,t.localanc=flocalanc,chrnos=chrnos,firstind=firstind)
    write_panel_summaries(pathout=file.path(resultsdir,"FREQS"), panels=rownames(Mu), datasource=datasource,chrnos=chrnos)
    all_Fst=Fst_combos(target, A, sum(NL), rownames(Mu), pathin=file.path(resultsdir, "FREQS"))
  }


  if (verbose) cat("saving final results to file\n")
  save(file=file.path(resultsdir,paste0(target,"_", A, "way_", firstind, "-", firstind+NUMI-1, "_", paste(chrnos[c(1,nchrno)],collapse="-"),"_",NN,"_",
                                        GpcM,"_",prop.don,"_",max.donors,".RData")), target, logfile,
       Mu, lambda, theta, alpha, PI, rho, A, NUMA, nchrno, chrnos, dr, NL, kLL, acoancs, all_Fst, GpcM)

  cat("Expected r-squared (genomewide):", dip_expected_fr2(localanc),"\n")
  if (target=="simulated") 
    cat("Actual r-squared (genomewide):", dip_fr2(localanc,g.true_anc),"\n")
  if (!is.null(all_Fst)) {
    if (all(!is.nan(all_Fst$ancs))) {
      cat("Fst between mixing groups:\n")
      print(all_Fst$ancs)
    } 
    if (all(!is.nan(all_Fst$Rst))) {
      cat("Rst between mixing groups:\n")
      print(all_Fst$Rst)
    } 
    if (any(is.nan(all_Fst$ancs)) | any(is.nan(all_Fst$Rst))) {
      warning("########## cannot estimate Fst: insufficient loci mapped to different ancestries across target individuals ##########", immediate.=TRUE)
      cat("average alpha=", Reduce("+",alpha)/length(alpha),"\n")
    }
  }
  if (PLOT) {
    if (verbose) cat("saving plots to ", resultsdir, "folder\n")
    if (target!="simulated")
      plot_all_mosaic(resultsdir,target,EM,PHASE,t.GpcM=GpcM,t.all_Fst=all_Fst,t.A=A,t.NUMA=NUMA,
                      t.Mu=Mu,t.chrnos=chrnos,t.alpha=alpha,t.NL=NL,t.acoancs=acoancs,t.dr=dr,t.logfile=logfile,localanc, g.loc)
    if (target=="simulated")
      plot_all_mosaic(resultsdir,target,EM,PHASE,t.GpcM=GpcM,t.all_Fst=all_Fst,t.A=A,t.NUMA=NUMA,
                      t.Mu=Mu,t.chrnos=chrnos,t.alpha=alpha,t.NL=NL,t.acoancs=acoancs,t.dr=dr,t.logfile=logfile,localanc,g.loc,g.true_anc)
  }

  if (return.res & target!="simulated")
    return(list(g.loc=g.loc,localanc=localanc,viterbi=viterbi,logfile=logfile,final.flips=final.flips,dr=dr,A=A,kLL=kLL,NUMP=NUMP,NN=NN,NL=NL,label=label,chrnos=chrnos,
                NUMA=NUMA,NUMI=NUMI,GpcM=GpcM,PI=PI,lambda=lambda,alpha=alpha,Mu=Mu,theta=theta,rho=rho,acoancs=acoancs,target=target,
                prop.don=prop.don,max.donors=max.donors,all_Fst=all_Fst))
  if (return.res & target=="simulated")
    return(list(g.loc=g.loc,localanc=localanc,viterbi=viterbi,logfile=logfile,g.true_anc=g.true_anc,final.flips=final.flips,dr=dr,A=A,kLL=kLL,NUMP=NUMP,NN=NN,NL=NL,label=label,chrnos=chrnos,
                NUMA=NUMA,NUMI=NUMI,GpcM=GpcM,PI=PI,lambda=lambda,alpha=alpha,Mu=Mu,theta=theta,rho=rho,acoancs=acoancs,target=target,
                prop.don=prop.don,max.donors=max.donors,all_Fst=all_Fst))
}
