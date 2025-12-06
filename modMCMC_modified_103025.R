modMCMC_modified = function (f, p, ..., jump = NULL, lower = -Inf, upper = +Inf, 
          prior = NULL, var0 = NULL, wvar0 = NULL, n0 = NULL, niter = 1000, 
          outputlength = niter, burninlength = 0, updatecov = niter, 
          covscale = 2.4^2/length(p), ntrydr = 1, drscale = NULL, verbose = TRUE) 
{
  npar <- length(p)
  pnames <- names(p)
  if (length(lower) != npar & length(lower) != 1) 
    stop("length of 'lower' should be either 1 or = number of parameters")
  if (length(upper) != npar & length(upper) != 1) 
    stop("length of 'upper' should be either 1 or = number of parameters")
  lower[is.na(lower)] <- -Inf
  upper[is.na(upper)] <- Inf
  limits <- (any(lower != -Inf) || any(upper != Inf))
  if (any(p < lower) | any(p > upper)) 
    stop("values of 'p' should be inbetween 'lower' and 'upper'")
  if (outputlength > (niter - burninlength)) 
    outputlength <- niter - burninlength
  if (burninlength >= niter) 
    stop("burninlenght is larger than niter")
  ou <- ceiling((niter - burninlength)/outputlength)
  niter <- niter - (niter - burninlength)%%ou
  outputlength <- (niter - burninlength)%/%ou
  ou1 <- burninlength + ou
  ntrydr <- max(1, ntrydr)
  if (is.null(drscale)) 
    drscale = c(1/5, 1/4, 1/3)
  ldr <- length(drscale)
  if (ldr < ntrydr) 
    drscale <- c(drscale, rep(drscale[ldr], ntrydr - ldr))
  if (updatecov == 0) 
    updatecov <- niter
  isR <- updatecov < niter
  nupdate <- updatecov
  NewParsMN <- function(p, R) {
    pp <- as.vector(p + rnorm(npar) %*% R)
    names(pp) <- pnames
    return(pp)
  }
  if (is.null(jump)) {
    jump <- 0.1 * abs(p)
    NewPars <- function(p, ...) p + rnorm(npar, sd = jump)
    R <- diag(jump)
  }
  else if (is.matrix(jump)) {
    R <- chol(jump)
    NewPars <- NewParsMN
  }
  else if (is.numeric(jump)) {
    NewPars <- function(p, ...) p + rnorm(npar, sd = jump)
    ii <- which(jump < 0)
    jump[ii] <- 0.1 * abs(p[ii])
    R <- diag(nrow = npar, jump)
  }
  else {
    NewPars <- jump
    if (ntrydr > 1) 
      stop("cannot combine jump function with delayed rejection")
  }
  if (is.null(prior)) 
    Prior <- function(p) return(0)
  else Prior <- function(p) return(prior(p))
  PPnew <- Prior(p)
  useSigma <- !is.null(var0)
  if (useSigma) 
    divsigma <- 1/var0
  else divsigma <- 1
  updateSigma <- (useSigma & !is.null(wvar0) | (useSigma & 
                                                  !is.null(n0)))
  lenvar0 <- length(var0)
  SSnew <- f(p, ...)
  if (is.numeric(SSnew) & !useSigma) {
    N <- length(SSnew)
    if (N > 1) 
      stop("if 'var0' is NULL, 'f' should either return -2*log of the model probability, OR an instance of class 'modCost'")
    logP <- function(...) logP_type1(...)
    SSold <- SSnew
  }
  else if (is.numeric(SSnew) & useSigma) {
    N <- length(SSnew)
    if (N == 1) 
      stop("if 'var0' has a value, 'f' should return the model residuals OR an instance of class 'modCost'")
    if (lenvar0 != 1 && lenvar0 != N) 
      stop("length of 'var0' should either 1 or = length of model residuals as returned by 'f'")
    if (lenvar0 == 1) {
      logP <- function(...) logP_type2(...)
      SSold <- sum(SSnew^2)
    }
    else {
      logP <- function(...) logP_type2b(...)
      SSold <- SSnew^2
    }
  }
  else if (!inherits(SSnew, "modCost")) 
    stop("'f' should either return the -2*log of the model probability OR an instance of class 'modCost'")
  else if (!useSigma) {
    N <- nrow(SSnew$residuals)
    logP <- function(...) logP_type3(...)
    SSold <- SSnew$minlogp
  }
  else {
    if (lenvar0 == nrow(SSnew$residuals)) {
      N <- nrow(SSnew$residuals)
      logP <- function(...) logP_type4(...)
      SSold <- (SSnew$residuals$res)^2
    }
    else if (lenvar0 != 1 && lenvar0 != nrow(SSnew$var)) 
      stop("function 'f' is not compatible with length of var0")
    else {
      N <- SSnew$var$N
      logP <- function(...) logP_type5(...)
      SSold <- SSnew$var$SSR.unweighted
    }
  }
  if (is.null(n0)) 
    n0 <- wvar0 * N
  if (updateSigma) 
    divsigma <- rgamma(lenvar0, shape = 0.5 * (n0 + N), rate = 0.5 * 
                         (n0 * var0 + SSold))
  parold <- p
  PPold <- PPnew
  sigold <- divsigma
  funpold <- 0.5 * (sum(SSold * divsigma) + PPold)
  SSnew <- Inf
  A_count <- 0
  dr_steps <- 0
  AlphaFun <- function(arg) {
    stage <- length(arg) - 1
    A_count <<- A_count + 1
    a1 <- 1
    a2 <- 1
    if (stage > 1) {
      for (k in 1:(stage - 1)) {
        a1 <- a1 * (1 - AlphaFun(arg[1:(k + 1)]))
        a2 <- a2 * (1 - AlphaFun(arg[seq(from = stage + 
                                           1, to = stage + 1 - k, by = -1)]))
        if (is.null(a2) | is.na(a2)) 
          return(0)
        if (a2 == 0) 
          return(0)
      }
    }
    ss2 <- arg[[stage + 1]]$ss
    ss1 <- arg[[1]]$ss
    pri2 <- arg[[stage + 1]]$pri
    pri1 <- arg[[1]]$pri
    y <- -0.5 * (sum((ss2 - ss1) * divsigma) + (pri2 - pri1))
    for (k in 1:stage) y <- y + qfun(k, arg)
    y <- min(1, exp(y) * a2/a1)
    return(y)
  }
  qfun <- function(iq, arg) {
    LL <- function(x) sum(x * x)
    stage <- length(arg) - 1
    if (stage == iq) 
      return(0)
    else {
      iR <- invR[[iq]]
      y1 <- arg[[1]]$p
      y2 <- arg[[iq + 1]]$p
      y3 <- arg[[stage + 1]]$p
      y4 <- arg[[stage - iq + 1]]$p
      z <- -0.5 * (LL((y4 - y3) %*% iR) - LL((y2 - y1) %*% 
                                               iR))
    }
    return(z)
  }
  pars <- matrix(nrow = npar, ncol = outputlength)
  SSpars <- vector(length = outputlength)
  priorpars <- vector(length = outputlength)
  if (useSigma) 
    sig <- matrix(nrow = outputlength, ncol = lenvar0)
  else sig <- NULL
  bestPar <- parold
  bestfunp <- funpold
  naccepted <- 0
  ii <- 0
  naccsave <- 0
  ipos <- 0
  icov <- 0
  Rold <- 0
  Rnew <- 1
  if (isR & burninlength > 0) {
    SaveIni <- TRUE
    naccsave2 <- 0
    burnupdate <- updatecov
  }
  else SaveIni <- FALSE
  if (ntrydr > 1) {
    Rw <- list()
    invR <- list()
    trypath <- list()
    x <- list()
    y <- list()
    z <- list()
  }
  t_start <- Sys.time()
  for (i in 1:niter) {
    if ((verbose > 1) & !(i%%floor(verbose))) {
      cat("iteration =", i, "   runtime =", round((as.numeric(Sys.time()) - 
                                                     as.numeric(t_start))/60, 2), "min \n")
      cat("number of accepted runs: ", naccepted, " out of ", 
          niter, " (", 100 * naccepted/niter, "%) \n", sep = "")
    }
    accept <- FALSE
    parnew <- NewPars(parold, R)
    if (any(parnew < lower) | any(parnew > upper)) {
      accept <- FALSE
      funpnew <- Inf
    }
    else {
      PPnew <- Prior(parnew)
      logfun <- logP(f, parnew, PPnew, divsigma, ...)
      funpnew <- logfun$pnew
      SSnew <- logfun$SSnew
      if (is.infinite(funpnew)) {
        alpha <- 0
        accept <- FALSE
      }
      else {
        if (!is.na(funpnew)) 
          if (funpnew < bestfunp) {
            bestfunp <- funpnew
            bestPar <- parnew
          }
        alpha <- Test(funpnew, funpold, SSnew, SSold, 
                      useSigma, divsigma, PPnew, PPold)
        accept <- Accept(alpha)
        if (accept) {
          SSold <- SSnew
          PPold <- PPnew
          if (useSigma) 
            sigold <- divsigma
        }
      }
    }
    itry <- 1
    if (ntrydr > 1 & !accept) {
      x$p <- parold
      x$ss <- SSold
      x$pri <- PPold
      y$p <- parnew
      y$ss <- SSnew
      y$pri <- PPnew
      trypath[[1]] <- x
      trypath[[2]] <- y
      if (Rnew != Rold) {
        invR[[1]] <- ginv(R)
        Rw[[1]] <- R
        for (j in 2:ntrydr) {
          Rw[[j]] <- Rw[[j - 1]] * drscale[j - 1]
          invR[[j]] <- ginv(Rw[[j]])
        }
        Rold <- Rnew
      }
      while (!accept & itry < ntrydr) {
        itry <- itry + 1
        parnew <- NewPars(parold, Rw[[itry]])
        z$p <- parnew
        if (any(parnew < lower) | any(parnew > upper)) {
          funpnew <- Inf
          z$pri <- 0
          z$ss <- Inf
        }
        else {
          PPnew <- Prior(parnew)
          logfun <- logP(f, parnew, PPnew, divsigma, 
                         ...)
          funpnew <- logfun$pnew
          SSnew <- logfun$SSnew
          z$pri <- PPnew
          z$ss <- SSnew
        }
        trypath[[itry + 1]] <- z
        if (is.infinite(funpnew)) {
          accept <- FALSE
          break
        }
        else {
          alpha <- AlphaFun(trypath[1:(itry + 1)])
          dr_steps <- dr_steps + 1
          accept <- Accept(alpha)
          if (accept) {
            SSold <- SSnew
            PPold <- PPnew
            if (useSigma) 
              sigold <- divsigma
          }
        }
      }
    }
    if (accept) {
      naccepted <- naccepted + 1
      parold <- parnew
      funpold <- funpnew
    }
    if (updateSigma) 
      divsigma <- rgamma(lenvar0, shape = 0.5 * (n0 + N), 
                         rate = 0.5 * (n0 * var0 + SSold))
    if (SaveIni) {
      ipos <- ipos + 1
      if (ipos > outputlength) {
        ipos <- 1
        icov <- outputlength
      }
      pars[, ipos] <- parold
      if (accept) 
        naccsave2 <- naccsave2 + 1
      if (i > burnupdate & naccsave2 > 5) {
        jj <- max(ipos, icov)
        if (npar > 1) 
          Covar <- (cov(t(pars[, 1:jj])) + diag(1e-16, 
                                                npar)) * covscale
        else Covar <- var(pars[, 1:jj]) + 1e-16 * covscale
        RR <- try(chol(Covar))
        if (is.numeric(RR)) {
          R <- RR
          NewPars <- NewParsMN
          burnupdate <- i + updatecov
          Rnew <- Rnew + 1
        }
      }
    }
    if (i == ou1) {
      if (SaveIni) 
        isR <- FALSE
      SaveIni <- FALSE
      ii <- ii + 1
      pars[, ii] <- parold
      SSpars[ii] <- sum(SSold)
      priorpars[ii] <- PPold
      if (accept) 
        naccsave <- naccsave + 1
      ou1 <- i + ou
      if (useSigma) 
        sig[ii, ] <- 1/sigold
      if (isR & ii > nupdate & naccsave > 5) {
        ie <- max(ipos, icov, ii)
        if (npar > 1) 
          Covar <- (cov(t(pars[, 1:ie])) + diag(1e-16, 
                                                npar)) * covscale
        else Covar <- var(pars[, 1:ie]) + 1e-16 * covscale
        RR <- try(chol(Covar))
        if (is.numeric(RR)) {
          R <- RR
          NewPars <- NewParsMN
          nupdate <- ii + updatecov
          Rnew <- Rnew + 1
        }
      }
    }
    
    dev.off()
    layout(matrix(1:4,2,2))
    plot(pars[,1],type="l",ylim=c(-8,-4))
    plot(pars[,2],type="l",ylim=c(-8,-4))
    plot(pars[,3],type="l",ylim=c(-8,-4))
    plot(SSpars,type="l")
    
  }
  if (is.null(pnames)) 
    pnames <- paste("p", 1:npar, sep = "")
  if (useSigma) {
    if (length(var0) == ncol(sig)) 
      colnames(sig) <- names(var0)
    else colnames(sig) <- paste("var", 1:ncol(sig), del = "")
  }
  if (updateSigma) 
    settings <- data.frame(var0 = var0, n0 = n0, N = N)
  else if (useSigma) 
    settings <- paste("constant variance =", var0)
  else settings <- "Constant variance = 1"
  rownames(pars) <- pnames
  if (verbose) 
    cat("number of accepted runs: ", naccepted, " out of ", 
        niter, " (", 100 * naccepted/niter, "%) \n", sep = "")
  count <- c(dr_steps = dr_steps, Alfasteps = A_count, num_accepted = naccepted, 
             num_covupdate = Rnew - 1)
  if (!is.null(sig)) {
    if (is.null(colnames(sig))) 
      colnames(sig) <- rep("model", ncol(sig))
    colnames(sig) <- paste("var_", colnames(sig), sep = "")
  }
  res <- list(pars = t(pars), SS = SSpars, naccepted = naccepted, 
              sig = sig, bestpar = bestPar, bestfunp = bestfunp, prior = priorpars, 
              count = count, settings = settings)
  class(res) <- "modMCMC"
  return(res)
}