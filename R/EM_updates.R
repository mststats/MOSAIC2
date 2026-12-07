# base alpha and lambda off PI
alphalambda_from_PI=function(t.PI,t.dr) {
  t.A=nrow(t.PI[[1]])
  t.alpha=t.lambda=list()
  for (ind in 1:length(t.PI))
  {
    trans=t.PI[[ind]]-diag(rowSums(t.PI[[ind]])) # strictly speaking this should include an initial condition
    w=prcomp(t(trans),center=FALSE)$rotation[,t.A]
    if (sum(w) == 0) {
      t.alpha[[ind]] <- rep(1/t.A, t.A)
    } else {
      t.alpha[[ind]] <- w / sum(w)
      t.alpha[[ind]][t.alpha[[ind]] < 0] <- 0
      sa <- sum(t.alpha[[ind]])
      t.alpha[[ind]] <- if (sa > 0) t.alpha[[ind]] / sa else rep(1/t.A, t.A)
    }
    # PI[i, j] = (1 - exp(-dr * lambda)) * alpha[j], so divide columns by alpha[j]
    tmp <- 1 - t(t(t.PI[[ind]]) / t.alpha[[ind]])
    tmp[tmp == 0 | tmp == 1 | is.infinite(tmp) | tmp < 0] <- NaN
    diag(tmp) <- NaN # gives same off diagonals for t.A=2
    tmp <- -log(tmp) / t.dr
    t.lambda[[ind]] <- mean(tmp, na.rm = TRUE)
  }
  return(list(alpha=t.alpha,lambda=t.lambda))
}

# function that performs the EM updates for MOSAIC's parameters. First some statistics that are used in multiple EM updates are calculated
# using functions in intermediate_calcs.R using Cpp code. These amount to counts of various switch types along the target genomes
update_params=function(t.HPC, t.nchrno, t.donates, t.donatesl, t.donatesr, t.NUMA, t.A, t.max.donors, t.NN, t.NUMP, t.NUMI, t.G, t.dr, t.transitions, 
                       t.flips,t.umatch, t.maxmatchsize, t.d.w,t.t.w,t.gobs,t.mutmat,t.maxmatch,t.maxmiss,t.kLL, t.PI, t.alpha, t.lambda, t.Mu, t.rho, t.theta, 
                       t.ndonors, t.doPI, t.dorho, t.dotheta, t.doMu, t.label, t.NL, t.initProbs, t.commonrho, t.commontheta, t.absorbrho, t.singlePI=FALSE)
{
  E.n<-list()
  if (t.HPC!=2)
  {
    for (ch in 1:t.nchrno)
    {
      if (t.HPC==1)
      {
        donates_chr=getdonates(t.donates[[ch]],t.NUMI)
        donatesl_chr=getdonates(t.donatesl[[ch]],t.NUMI)
        donatesr_chr=getdonates(t.donatesr[[ch]],t.NUMI)
        E.n[[ch]]<-foreach(k=1:t.NUMA) %dopar% 
        {
          ind<-as.integer((k+1)*0.5)
          calc_E.n(ch,k,t.max.donors,t.NN,t.NUMP,t.NL,t.NUMA,t.G[ch],t.transitions[[ind]],t.flips[[ind]][[ch]],t.umatch[[ch]],t.maxmatchsize[ch],t.d.w[[ch]],t.t.w[[ch]],t.gobs[[ch]][[ind]],
                   t.mutmat,t.maxmiss,t.kLL,t.A,t.PI,t.rho,t.Mu,t.ndonors[[ch]][[ind]],donates_chr[[ind]],donatesl_chr[[ind]],donatesr_chr[[ind]],t.initProbs,t.label,t.doMu)
        }
      }
      if (!t.HPC)
      {
        E.n[[ch]]<-foreach(k=1:t.NUMA) %dopar% 
        {
          ind<-as.integer((k+1)*0.5)
          calc_E.n(ch,k,t.max.donors,t.NN,t.NUMP,t.NL,t.NUMA,t.G[ch],t.transitions[[ind]],t.flips[[ind]][[ch]],t.umatch[[ch]],t.maxmatchsize[ch],t.d.w[[ch]],t.t.w[[ch]],t.gobs[[ch]][[ind]],
                   t.mutmat,t.maxmiss,t.kLL,t.A,t.PI,t.rho,t.Mu,t.ndonors[[ch]][[ind]],t.donates[[ch]][[ind]],t.donatesl[[ch]][[ind]],t.donatesr[[ch]][[ind]],t.initProbs,t.label,t.doMu)
        }
      }
    }
  }
  if (t.HPC==2)
  {
    # Process both haplotypes of each (ch, ind) together to halve .ff file opens/reads
    tmp<-foreach(ch_ind=(1:(t.NUMI*t.nchrno))) %dopar% 
    {
      ch=as.integer((ch_ind-0.5)/t.NUMI)+1L
      ind=(ch_ind-1L)%%t.NUMI+1L
      haps <- if (t.NUMA == 1L) 1L else c(ind*2L - 1L, ind*2L)
      donates_chr_ind=getdonates_ind(t.donates[[ch]][[ind]])
      donatesl_chr_ind=getdonates_ind(t.donatesl[[ch]][[ind]])
      donatesr_chr_ind=getdonates_ind(t.donatesr[[ch]][[ind]])
      res_ind <- lapply(haps, function(k) {
        calc_E.n(ch,k,t.max.donors,t.NN,t.NUMP,t.NL,t.NUMA,t.G[ch],t.transitions[[ind]],t.flips[[ind]][[ch]],t.umatch[[ch]],t.maxmatchsize[ch],t.d.w[[ch]],t.t.w[[ch]],
                 t.gobs[[ch]][[ind]],t.mutmat,t.maxmiss,t.kLL,t.A,t.PI,t.rho,t.Mu,t.ndonors[[ch]][[ind]],donates_chr_ind,donatesl_chr_ind,donatesr_chr_ind,t.initProbs,t.label,t.doMu)
      })
      rm(donates_chr_ind,donatesl_chr_ind,donatesr_chr_ind)
      res_ind
    }
    for (ch in 1:t.nchrno)
    {
      E.n[[ch]]=vector("list", t.NUMA)
      for (ind in 1:t.NUMI) {
        ch_ind <- (ch - 1L) * t.NUMI + ind
        haps <- if (t.NUMA == 1L) 1L else c(ind*2L - 1L, ind*2L)
        for (hi in seq_along(haps)) {
          E.n[[ch]][[haps[hi]]] <- tmp[[ch_ind]][[hi]]
        }
      }
    }
  }
  cloglike=0;for(ch in 1:t.nchrno) for (k in 1:t.NUMA) cloglike=cloglike+E.n[[ch]][[k]]$loglike
  # parameter updates are very fast given E.n[[]]
  if (t.doMu)
  {
    initi<-array(0,c(t.nchrno,t.NUMA,t.A,t.NUMP)) # a-posteriori first probs
    for (ch in 1:t.nchrno) 
      for (k in 1:t.NUMA) {
        initi[ch,k,,]<-E.n[[ch]][[k]]$initi
      }
    initg=array(0, c(t.nchrno,t.NUMA,t.A,t.kLL))
    for (p_idx in 1:t.kLL) {
      cols_p <- which(t.label[1:t.NUMP] == p_idx)
      initg[,,,p_idx] <- rowSums(initi[,,,cols_p,drop=FALSE], dims=3L)
    }
    t.Mu[]<-0
    for (ja in 1:t.A)
    {
      for (jl in 1:t.kLL)
        for (ch in 1:t.nchrno)
          for (k in 1:t.NUMA)
            t.Mu[jl,ja]<-t.Mu[jl,ja]+initg[ch,k,ja,jl]+sum(E.n[[ch]][[k]]$a[,jl,ja]) + E.n[[ch]][[k]]$r[jl,ja]
      t.Mu[which(is.nan(t.Mu))]=1/t.kLL # remove NaNs
      if (all(t.Mu[,ja]==0)) t.Mu[,ja]=1/t.kLL # if all zero replace with 1/t.kLL
    }
    t.Mu<-t(t(t.Mu)/colSums(t.Mu))
  }
  if (t.doPI) # note that unlike the other parameters, each individual gets their own t.PI matrix 
  {
    compute_pi_for_haps <- function(hap, ind_ref) {
      pi_mat <- matrix(0, t.A, t.A)
      for (i in 1:t.A) {
        denom <- 0
        for (k in hap)
          for (ch in 1:t.nchrno)
            denom <- denom + sum(E.n[[ch]][[k]]$na[,i]) + sum(E.n[[ch]][[k]]$a[i,,])
        for (j in 1:t.A) {
          numer <- 0
          for (k in hap)
            for (ch in 1:t.nchrno)
              numer <- numer + sum(E.n[[ch]][[k]]$a[i,,j])
          pi_mat[i,j] <- numer / denom
        }
        if (t.absorbrho) pi_mat[i,i] <- 0 # absorb into t.rho
      }
      tmp <- which(is.na(pi_mat), arr.ind=TRUE)
      if (nrow(tmp) > 0L) {
        for (r in seq_len(nrow(tmp))) {
          ii <- tmp[r, 1L]; jj <- tmp[r, 2L]
          pi_mat[ii, jj] <- if (t.absorbrho && ii == jj) 0 else t.alpha[[ind_ref]][jj]
        }
      }
      pi_mat
    }
    if (t.singlePI) {
      shared_PI <- compute_pi_for_haps(1:t.NUMA, 1L)
      for (ind in 1:t.NUMI) t.PI[[ind]] <- shared_PI
    } else {
      for (ind in 1:t.NUMI) {
        hap <- if (t.NUMA > 1L) c(ind*2L - 1L, ind*2L) else 1L
        t.PI[[ind]] <- compute_pi_for_haps(hap, ind)
      }
    }
    tmp=alphalambda_from_PI(t.PI,t.dr)
    t.alpha=tmp$alpha
    t.lambda=tmp$lambda
  }
  if (t.dorho)
  {
    numer=denom=rep(0,t.A)
    for (ch in 1:t.nchrno)
      for (k in 1:t.NUMA)
      {
        numer=numer+colSums(E.n[[ch]][[k]]$r) # E.n[[ch]][[k]][i,,i] all zero now
        denom=denom+colSums(E.n[[ch]][[k]]$r)+colSums(E.n[[ch]][[k]]$n)+apply(E.n[[ch]][[k]]$a,1,sum)
      }
    if (!t.commonrho) {t.rho<-numer/denom;t.rho[denom==0]=mean(t.rho[denom>0])}
    if (t.commonrho) t.rho[]<-sum(numer)/sum(denom) 
  }
  if (t.dotheta)
  {
    misses=0;matches=0
    for (k in 1:t.NUMA)
    {
      for (ch in 1:t.nchrno) 
      {
        misses=misses+E.n[[ch]][[k]]$e
        matches=matches+E.n[[ch]][[k]]$h
      }
    }
    if (!t.commontheta) {t.theta<-misses/(misses+matches);t.theta[(misses+matches)==0]=mean(t.theta[(misses+matches)>0])}
    if (t.commontheta) t.theta[]<-sum(misses)/sum(misses+matches) 
    mutmat<-fmutmat(t.theta, t.A, t.maxmiss, t.maxmatch)
  } else mutmat=t.mutmat
  rm(E.n) 
  initProb <- t.initProbs
  if (t.dorho || t.doPI || t.doMu) 
  {
    for (ind in 1:t.NUMI)
      t.transitions[[ind]]<-s_trans(t.A,t.kLL,t.PI[[ind]],t.Mu,t.rho,t.NL)
    initProb=initprobs(TRUE,t.NUMA,t.A,t.NUMP,t.kLL,t.PI,t.Mu,t.rho,t.alpha,t.label,t.NL)
  }
  return(list(PI=t.PI, alpha=t.alpha, lambda=t.lambda, Mu=t.Mu, rho=t.rho, theta=t.theta,
              transitions=t.transitions, mutmat=mutmat, initProb=initProb, cloglike=cloglike))
}


# run EM algorithm for total iterations or until convergence
# Reuses E-step log-likelihood from update_params to avoid redundant get_loglike forward passes.
run_EM=function(t.HPC, t.nchrno, t.PI, t.Mu, t.rho, t.theta, t.alpha, t.lambda, t.initProb, t.label, t.mutmat, t.transitions, t.ndonors, t.donates, t.donatesl, 
                t.donatesr, t.NUMA, t.NN, t.NL, t.NUMP, t.kLL, t.A, t.NUMI, t.max.donors, t.G, t.dr, t.gobs, t.maxmatchsize, t.umatch, t.flips, t.maxmatch, t.maxmiss, 
                t.d.w, t.t.w,  t.total, verbose=FALSE, t.len, t.cloglike, t.LOG, t.logfile, t.doPI, t.doMu, t.dotheta, t.dorho, t.commonrho, t.commontheta, t.absorbrho,
                t.singlePI, t.old.runtime, t.eps) {
  if (verbose && t.total > 1L) pb <- txtProgressBar(min=1, max=t.total, style=3)
  runtime <- as.numeric(Sys.time())
  if (is.null(t.old.runtime) || length(t.old.runtime) == 0L || !is.finite(t.old.runtime)) {
    t.old.runtime <- runtime
  }
  prev.Mu <- t.Mu; prev.PI <- t.PI; prev.lambda <- t.lambda; prev.alpha <- t.alpha
  prev.rho <- t.rho; prev.theta <- t.theta; prev.mutmat <- t.mutmat
  prev.transitions <- t.transitions; prev.initProb <- t.initProb
  prev.cloglike <- t.cloglike
  stopped_early <- FALSE

  for (ITER in seq_len(t.total))
  {
    cur.Mu <- t.Mu; cur.PI <- t.PI; cur.lambda <- t.lambda; cur.alpha <- t.alpha
    cur.rho <- t.rho; cur.theta <- t.theta; cur.mutmat <- t.mutmat
    cur.transitions <- t.transitions; cur.initProb <- t.initProb

    tmp <- update_params(t.HPC, t.nchrno, t.donates, t.donatesl, t.donatesr, t.NUMA, t.A, t.max.donors, t.NN, t.NUMP, t.NUMI, t.G, t.dr, t.transitions, t.flips, t.umatch,
                         t.maxmatchsize, t.d.w, t.t.w, t.gobs, t.mutmat, t.maxmatch, t.maxmiss, t.kLL, t.PI, t.alpha, t.lambda, t.Mu, t.rho, t.theta, t.ndonors, t.doPI, t.dorho, 
                         t.dotheta, t.doMu, t.label, t.NL, t.initProb, t.commonrho, t.commontheta, t.absorbrho, t.singlePI)
    # tmp$cloglike is the exact log-likelihood of cur.* (i.e. parameters produced at iteration ITER - 1)
    cur.ll <- tmp$cloglike

    if (ITER == 1L) {
      # Record exact starting log-likelihood before iteration 1's update
      prev.cloglike <- cur.ll
      prev.Mu <- cur.Mu; prev.PI <- cur.PI; prev.lambda <- cur.lambda; prev.alpha <- cur.alpha
      prev.rho <- cur.rho; prev.theta <- cur.theta; prev.mutmat <- cur.mutmat
      prev.transitions <- cur.transitions; prev.initProb <- cur.initProb
    } else {
      step_idx <- ITER - 1L
      cat(round(100 * step_idx / t.total), "%: ", cur.ll, "(", cur.ll - prev.cloglike, ")", "\n")
      if (!is.na(prev.cloglike) && (prev.cloglike - cur.ll) > 1e-3) {
        t.Mu <- prev.Mu; t.PI <- prev.PI; t.lambda <- prev.lambda; t.alpha <- prev.alpha
        t.rho <- prev.rho; t.theta <- prev.theta; t.transitions <- prev.transitions
        t.mutmat <- prev.mutmat; t.initProb <- prev.initProb; t.cloglike <- prev.cloglike
        warning("########## loglikelihood has decreased; abandoning EM ##########", immediate.=TRUE)
        stopped_early <- TRUE
        break
      }
      runtime <- as.numeric(Sys.time()); diff.time <- runtime - t.old.runtime; t.old.runtime <- runtime
      if (t.LOG)
        writelog(t.logfile, "EM", diff.time, t.len, cur.Mu, cur.rho, cur.PI, cur.alpha, cur.lambda, cur.theta, cur.ll)
      if (!is.na(prev.cloglike) && (cur.ll - prev.cloglike) < t.eps) {
        t.Mu <- cur.Mu; t.PI <- cur.PI; t.lambda <- cur.lambda; t.alpha <- cur.alpha
        t.rho <- cur.rho; t.theta <- cur.theta; t.transitions <- cur.transitions
        t.mutmat <- cur.mutmat; t.initProb <- cur.initProb; t.cloglike <- cur.ll
        cat("EM iterations have converged\n")
        stopped_early <- TRUE
        break
      }
      prev.cloglike <- cur.ll
      prev.Mu <- cur.Mu; prev.PI <- cur.PI; prev.lambda <- cur.lambda; prev.alpha <- cur.alpha
      prev.rho <- cur.rho; prev.theta <- cur.theta; prev.mutmat <- cur.mutmat
      prev.transitions <- cur.transitions; prev.initProb <- cur.initProb
    }

    t.PI <- tmp$PI; t.alpha <- tmp$alpha; t.lambda <- tmp$lambda; t.Mu <- tmp$Mu
    t.rho <- tmp$rho; t.theta <- tmp$theta; t.transitions <- tmp$transitions
    t.mutmat <- tmp$mutmat; t.initProb <- tmp$initProb
    if (verbose && t.total > 1L) setTxtProgressBar(pb, ITER)
  }

  # Evaluate the final M-step parameters (single forward pass) if we ran all t.total iterations
  if (!stopped_early && t.total > 0L) {
    final.ll <- get_loglike(t.NUMA, t.nchrno, t.G, t.A, t.kLL, t.max.donors, t.NUMP, t.ndonors, t.donates, t.donatesl,
                            t.transitions, t.maxmatchsize, t.umatch, t.flips, t.mutmat, t.maxmiss, t.initProb,
                            t.d.w, t.t.w, t.gobs, t.label, t.HPC)
    cat(round(100), "%: ", final.ll, "(", final.ll - prev.cloglike, ")", "\n")
    if (!is.na(prev.cloglike) && (prev.cloglike - final.ll) > 1e-3) {
      t.Mu <- prev.Mu; t.PI <- prev.PI; t.lambda <- prev.lambda; t.alpha <- prev.alpha
      t.rho <- prev.rho; t.theta <- prev.theta; t.transitions <- prev.transitions
      t.mutmat <- prev.mutmat; t.initProb <- prev.initProb; t.cloglike <- prev.cloglike
      warning("########## loglikelihood has decreased; abandoning EM ##########", immediate.=TRUE)
    } else {
      t.cloglike <- final.ll
      runtime <- as.numeric(Sys.time()); diff.time <- runtime - t.old.runtime; t.old.runtime <- runtime
      if (t.LOG)
        writelog(t.logfile, "EM", diff.time, t.len, t.Mu, t.rho, t.PI, t.alpha, t.lambda, t.theta, t.cloglike)
      if (!is.na(prev.cloglike) && (t.cloglike - prev.cloglike) < t.eps) {
        cat("EM iterations have converged\n")
      }
    }
  }
  if (verbose && t.total > 1L) close(pb)
  return(list(PI=t.PI,alpha=t.alpha,lambda=t.lambda,Mu=t.Mu,rho=t.rho,theta=t.theta,runtime=runtime,initProb=t.initProb,cloglike=t.cloglike,transitions=t.transitions,mutmat=t.mutmat))
}
