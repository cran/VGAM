# 1998-2026 T. W. Yee, University of Auckland.




















 dgftobit <-
     function(x, mdivs, rsdev = 1,
              Lower = 0, Upper = Inf,
              pobsL = 0, pobsU = 0,
              log = FALSE) {
  if (!isFALSE(log.arg <- log) && !isTRUE(log))
    stop("bad input for argument 'log'")
  rm(log)

  L <- max(length(x), length(mdivs), length(rsdev),
           length(Lower), length(Upper),
           length(pobsL), length(pobsU))
  if (length(x)     < L) x      <- rep_len(x,     L)
  if (length(mdivs) < L) mdivs  <- rep_len(mdivs, L)
  if (length(rsdev) < L) rsdev  <- rep_len(rsdev, L)
  if (length(pobsL) < L) pobsL  <- rep_len(pobsL, L)
  if (length(pobsU) < L) pobsU  <- rep_len(pobsU, L)
  if (length(Lower) < L) Lower  <- rep_len(Lower, L)
  if (length(Upper) < L) Upper  <- rep_len(Upper, L)
  ans <- numeric(L)

  if (!is.Numeric(pobsL) ||
      any(pobsL < 0) || any(pobsL > 1))
    stop("argument 'pobsL' must be in [0,1]")
  if (!is.Numeric(pobsU) ||
      any(pobsU < 0) || any(pobsU > 1))
    stop("argument 'pobsU' must be in [0,1]")

  indexL <- abs(x - Lower) < 1e-8
  indexU <- abs(x - Upper) < 1e-8
  indexN <- !indexL & !indexU
  if (any(indexN)) {
    mum <- mdivs[indexN] / rsdev[indexN]
    sdv <- 1 / rsdev[indexN]
    Delta <- pnorm(Upper[indexN], mum, sdv) -
             pnorm(Lower[indexN], mum, sdv)
  }

  if (log.arg) {
    ans[indexL] <- log(pobsL[indexL])
    ans[indexU] <- log(pobsU[indexU])
    if (any(indexN))
      ans[indexN] <- -log(Delta) +
        log1p(-pobsL[indexN] - pobsU[indexN]) +
        dnorm(x[indexN], mum, sdv, log = TRUE)
  } else {
    ans[indexL] <- pobsL[indexL]
    ans[indexU] <- pobsU[indexU]
    if (any(indexN))
    ans[indexN] <- (1 - pobsL[indexN] - pobsU[indexN]) *
        dnorm(x[indexN], mum, sdv) / Delta
  }
  ans
}  # dgftobit








 gftobit <-
  function(Lower = 0,
           Upper = Inf,  # See the trick described below.
           H1trick = TRUE,  #20261208
           parallel = TRUE,  # Rename later (T == admiss)
           lpobsL = "probitlink",
           lpobsU = "probitlink",
           lmdivs = "identitylink",  # mu div sigma
           lrsdev = "identitylink",   #"reciprocalink",
           ipobsL = NULL, ipobsU = NULL,
           imdivs = NULL, irsdev = NULL,
           type.fitted = c("uncensored",
                           "censored", "mean.obs"),
           byrow.arg = FALSE,
           imethod = 1,
           zero = "rsdev") {

  if (!isFALSE(H1trick) && !isTRUE(H1trick))
    stop("bad input for argument 'H1trick'")
  stopifnot(is.numeric(Lower), length(Lower) == 1)
  stopifnot(is.numeric(Upper), length(Upper) == 1)
  stopifnot(Lower < Upper)  # Usually recyles, over y

  if (is.character(lmdivs))
    lmdivs <- substitute(y9, list(y9 = lmdivs))
  lmdivs <- as.list(substitute(lmdivs))
  emdivs <- link2list(lmdivs)
  lmdivs <- attr(emdivs, "function.name")

  if (is.character(lrsdev))
    lrsdev <- substitute(y9, list(y9 = lrsdev))
  lrsdev <- as.list(substitute(lrsdev))
  ersdev <- link2list(lrsdev)
  lrsdev <- attr(ersdev, "function.name")


  if (!is.Numeric(imethod, length.arg = 1,
        integer.valued = TRUE, positive = TRUE) ||
    imethod > 3)
    stop("argument 'imethod' must be 1 or 2 or 3")
  if ( # length(Lower) != 1 || length(Upper) != 1 ||
      !is.numeric(Lower) ||
      !is.numeric(Upper) ||
      any(Lower >= Upper))
    stop("args 'Lower' and 'Upper' must be numeric ",
         "and satisfy Lower < Upper")

  if (mode(type.fitted) != "character" &&
      mode(type.fitted) != "name")
    type.fitted <- as.character(substitute(type.fitted))
  type.fitted <- match.arg(type.fitted,
                           c("uncensored", "censored",
                             "mean.obs"))[1]

  stdTobit <- all(Lower == 0.0) &&
              all(is.infinite(Upper)) &&
              all(lmdivs == "identitylink")

  if (is.character(lpobsL))
    lpobsL <- substitute(y9, list(y9 = lpobsL))
  lpobsL <- as.list(substitute(lpobsL))
  epobsL <- link2list(lpobsL)
  lpobsL <- attr(epobsL, "function.name")

  if (is.character(lpobsU))
    lpobsU <- substitute(y9, list(y9 = lpobsU))
  lpobsU <- as.list(substitute(lpobsU))
  epobsU <- link2list(lpobsU)
  lpobsU <- attr(epobsU, "function.name")

  blurb.vec <- c(
    if ((is.lower <- is.finite(Lower)))
      namesof("pobsL", lpobsL, epobsL),
    if ((is.upper <- is.finite(Upper)))
      namesof("pobsU", lpobsU, epobsU),
    namesof("mdivs", lmdivs, emdivs),
    namesof("rsdev", lrsdev, ersdev))



  new("vglmff",
    blurb = c("{",
    if (is.finite(Lower)) format(Lower) else "L",
    if (is.finite(Lower) && is.finite(Upper)) ",",
    if (is.finite(Upper)) format(Upper) else "U",
    "}-flated ",
    "Tobit model (Olsen 1978, censored normal)\n\n",
    "Links:    ",
    paste(blurb.vec, collapse = ", ")),
  constraints = eval(substitute(expression({
 print("in constraints9")
    M1 <- 2 + ( .is.lower ) +( .is.upper )
   if (length( .Lower ) > 1)
      warning("recycling problems:")
    Hkmat <- matrix(c(-1, 1, 1, 0,
                      .Lower , -( .Upper ), 0, 1), 4, 2)
    if ( !( .is.upper )) Hkmat <- Hkmat[-2, ]
    if ( !( .is.lower )) Hkmat <- Hkmat[-1, ]
    Hkmat <- kronecker(diag(M / M1), Hkmat)
 print("Hkmat in constraints3")
 print( Hkmat )
    constraints <- cm.VGAM(Hkmat, x = x,
                           apply.int = TRUE,
                           bool = .parallel ,
                           constraints = constraints)


    if ( FALSE && .H1trick ) {
 print("in constraints3")
      if (!any(names(constraints) == "(Intercept)"))
        stop("the intercept term is missing")
      constraints[["(Intercept)"]] <-
        kronecker(diag(M/2), matrix(+c(1, 0, 1, 1), 2))
    }
  

    constraints <- cm.zero.VGAM(constraints, x = x,
                    .zero , M = M, M1 = M1,
                    predictors.names = predictors.names)
  }),
  list( .zero = zero, .stdTobit = stdTobit,
        .parallel = parallel, .H1trick = H1trick,
        .is.lower = is.lower, .is.upper = is.upper,
        .Lower = Lower, .Upper = Upper))),
  infos = eval(substitute(function(...) {
    list(M1 = 2 + .is.lower + .is.upper ,
         Q1 = 1,
        .is.lower = is.lower, .is.upper = is.upper ,
         type.fitted = .type.fitted ,
         zero = .zero , parallel = .parallel ,
         H1trick = .H1trick ,
         imethod = .imethod , 
         multiple.responses = FALSE,  #TRUE,
         parameters.names = c(
         if ( .is.lower ) "pobsL",
         if ( .is.upper ) "pobsU",
         "mdivs", "rsdev"),
         byrow.arg = .byr ,
         stdTobit = .stdTobit ,
         expected = TRUE )
  },
  list( .zero = zero, .byr = byrow.arg,
        .H1trick = H1trick , .parallel = parallel,
        .is.lower = is.lower, .is.upper = is.upper,
        .stdTobit = stdTobit, .imethod = imethod, 
        .type.fitted = type.fitted ))),
  initialize = eval(substitute(expression({
    F <- FALSE; T <- TRUE

    temp5 <-
    w.y.check(w = w, y = y,
              ncol.w.max = 1,   #Inf,
              ncol.y.max = 1,   #Inf,
              out.wy = TRUE,
              maximize = TRUE)
    w <- temp5$w
    y <- temp5$y


    xtra.par <- sum(c( .is.lower , .is.upper ))
    if ((ncy <- ncoly <- ncol(y)) > 1)
      stop("multiple responses not supported")
    M1 <- 2 + xtra.par
    M <- M1 * ncoly

    Lowmat <- matrix( .Lower , n, ncy, byrow = .byr )
    Uppmat <- matrix( .Upper , n, ncy, byrow = .byr )

    extra$NOS <- NOS <- extra$ncoly <- ncoly
    extra$M1 <- M1; extra$M <- M
    extra$type.fitted <- .type.fitted
    extra$colnames.y  <- colnames(y)
    extra$censoredL <- abs(y - Lowmat) < 1e-8
    extra$censoredU <- abs(Uppmat - y) < 1e-8
    if (any(matTF <- y < Lowmat)) {
      warning("replacing y values < 'Lower' by 'Lower'")
      y[matTF] <- Lowmat[matTF]
    }
    if (any(matTF <- y > Uppmat)) {
      warning("replacing y values > 'Upper' by 'Upper'")
      y[matTF] <- Uppmat[matTF]
    }
    extra$yL <- yL <- as.numeric(extra$censoredL)
    extra$yU <- yU <- as.numeric(extra$censoredU)
    extra$skipL <- matrix(as.logical(yL), n, NOS)
    extra$skipU <- matrix(as.logical(yU), n, NOS)


    if (!any(extra$censoredL))
        stop("no lower-censored data")
    if (!any(extra$censoredU))
        stop("no upper-censored data")
    
    mynames1 <- param.names("pobsL", ncy, skip1 = T)
    mynames2 <- param.names("pobsU", ncy, skip1 = T)
    mynames3 <- param.names("mdivs", ncy, skip1 = T)
    mynames4 <- param.names("rsdev", ncy, skip1 = T)
    predictors.names <- c(
      if ( .is.lower )
        namesof(mynames1, .lpobsL , .epobsL , tag = F),
      if ( .is.upper )            
        namesof(mynames2, .lpobsU , .epobsU , tag = F),
      namesof(mynames3, .lmdivs , .emdivs , tag = F),
      namesof(mynames4, .lrsdev , .ersdev , tag = F))
    predictors.names <- predictors.names[
        interleave.VGAM(M, M1 = M1)]


    if (!length(etastart)) {  # Lots from tobit():
      anyc <- cbind(extra$censoredL | extra$censoredU)
      i11 <- if ( .imethod == 1) anyc else
             matrix(FALSE, n, 1)  # can be all data

      mu.init <-
      sd.init <- matrix(0.0, n, ncoly)
      for (jay in 1:ncol(y)) {
        if ( .imethod >  2) {
 print("hi77 ,,,,,,,,,,,,,,,,,,")
          mu.init[, jay] <- (y[, jay] + 
            weighted.mean(y[, jay], w[, jay])) / 2
          sd.init[, jay] <- pmax(
            weighted.mean((y[, jay] - mu.init[, jay])^2,
                           w[, jay]) ** 0.5, 0.001)
        } else {  # .imethod <= 2
          use.i11 <- i11[, jay]

          if (sum(!use.i11) < ncol(x)) {
            use.i11 <- rep_len(FALSE, n)
          }
 print("hi45")
          mylm <- lm.wfit(x = x[!use.i11,  , drop = F],
                          y = y[!use.i11, jay],
                          w = w[!use.i11, jay])



          sd.init[, jay] <-
            sqrt( sum(w[!use.i11, jay] * mylm$resid^2)
                  / mylm$df.residual ) * 1.5
 print("hi54")
          mu.init[!use.i11, jay] <- mylm$fitted.values
          if (any(anyc[, jay]))
            mu.init[anyc[, jay], jay] <-
                  x[anyc[, jay],, drop = FALSE] %*%
                                         mylm$coeff
        }  # .imethod <= 2
      }  # for (jay in 1:ncol(y))
 print("hi7a")

      if (length( .imdivs ))
        mu.init <- matrix( .imdivs , n, ncy, byrow = .byr )
      if (length( .irsdev ))
        sd.init <- matrix( .irsdev , n, ncy, byrow = .byr )

      mdivs.init <- mu.init / sd.init
      rsdev.init <- 1 / sd.init

      pobsL.init <-
        matrix(if (length( .ipobsL )) .ipobsL else 0.1,
               n, ncoly, byrow = TRUE)
      pobsU.init <-
        matrix(if (length( .ipobsU )) .ipobsU else 0.1,
               n, ncoly, byrow = TRUE)
      etastart <- NULL  # Start off with this
      etastart <- cbind(etastart,
      if ( .is.lower )
        theta2eta(pobsL.init, .lpobsL , .epobsL ),
      if ( .is.upper )
        theta2eta(pobsU.init, .lpobsU , .epobsU ))
 print("head(etastart) 2a")
 print( head(etastart) )
      
      etastart <-
        cbind(etastart,
              theta2eta(mdivs.init, .lmdivs , .emdivs ),
              theta2eta(rsdev.init, .lrsdev , .ersdev ))
      etastart <- etastart[, interleave.VGAM(M, M1 = M1),
                           drop = FALSE]
 print("head(etastart)4w")
 print( head(etastart) )
    }   # if (!length(etastart))
  }),
  list( .Lower = Lower, .Upper = Upper,
        .lmdivs = lmdivs, .lrsdev = lrsdev,
        .emdivs = emdivs, .ersdev = ersdev,
        .imdivs = imdivs, .irsdev = irsdev,
        .lpobsL = lpobsL, .lpobsU = lpobsU,
        .epobsL = epobsL, .epobsU = epobsU,
        .ipobsL = ipobsL, .ipobsU = ipobsU,
        .type.fitted = type.fitted,
        .is.lower = is.lower, .is.upper = is.upper,
        .stdTobit = stdTobit,  .byr = byrow.arg,
        .imethod = imethod ))),
  linkinv = eval(substitute( function(eta, extra = NULL) {
    NOS <- extra$NOS; F <- FALSE; T <- TRUE
    M1 <- extra$M1; n <- nrow(eta)
    pobsL <- if ( .is.lower )
      eta2theta(eta[, M1*(0:(NOS-1))+1, drop = F],
                .lpobsL , .epobsL ) else numeric(n)
    pobsU <- if ( .is.upper )
      eta2theta(eta[, M1*(0:(NOS-1))+1 + .is.lower ,
                    drop = FALSE],
                .lpobsU , .epobsU ) else numeric(n) 
    mdivs <- eta2theta(eta[, M1*(1:NOS) - 1, drop = F])
    rsdev <- eta2theta(eta[, M1*(1:NOS)    , drop = F])


    NOS <- ncy <- ncoly <- ncol(eta) / M1
    mdivs <- eta2theta(eta[, M1 * (1:ncy) - 1, drop = F],
                     .lmdivs , earg = .emdivs )
    rsdev <- eta2theta(eta[, M1 * (1:ncy) - 0, drop = F],
                     .lrsdev , earg = .ersdev )
    mdivs <- label.cols.y(mdivs, NOS = NOS,
                        colnames.y = extra$colnames.y)
    mum <- mdivs / rsdev 

    type.fitted <-
      if (length(extra$type.fitted)) {
        extra$type.fitted
      } else {
        warning("no 'type.fitted'. Using 'uncensored'.")
        "uncensored"
      }

    type.fitted <- match.arg(type.fitted,
                             c("uncensored", "censored",
                               "mean.obs"))[1]

    if (type.fitted == "uncensored")
      return(mum)

    Lowmat <- matrix( .Lower , nrow(eta), ncol = ncoly,
                      byrow = .byr )
    Uppmat <- matrix( .Upper , nrow(eta), ncol = ncoly,
                      byrow = .byr )
    if ( type.fitted == "censored") {
      mum[mum < Lowmat] <- Lowmat[mum < Lowmat]
      mum[mum > Uppmat] <- Uppmat[mum > Uppmat]
      return(mum)
    } else {
      sdv <- 1 / rsdev
      zeddL <- (Lowmat - mum) / sdv
      zeddU <- (Uppmat - mum) / sdv
      Phi.L <- pnorm(zeddL)
      phi.L <- dnorm(zeddL)
      Phi.U <- pnorm(zeddU)
      phi.U <- dnorm(zeddU)

      mum * (Phi.U - Phi.L) +
      sdv * (phi.L - phi.U) +
      ifelse(is.infinite(Lowmat), 0, Lowmat * Phi.U ) +
      ifelse(is.infinite(Uppmat), 0, Uppmat * (1-Phi.U))
    }
  },
  list( .lmdivs = lmdivs, .lrsdev = lrsdev,
        .emdivs = emdivs, .ersdev = ersdev,
        .is.lower = is.lower, .is.upper = is.upper,
        .lpobsL = lpobsL, .lpobsU = lpobsU,
        .epobsL = epobsL, .epobsU = epobsU,
        .byr = byrow.arg,
        .Lower = Lower, .Upper = Upper ))),
  last = eval(substitute(expression({
    avec <- c(
      if ( .is.lower ) rep_len( .lpobsL , ncoly),
      if ( .is.upper ) rep_len( .lpobsU , ncoly),
      rep_len( .lmdivs , ncoly),
      rep_len( .lrsdev , ncoly))
    misc$link <- avec[interleave.VGAM(M, M1 = M1)]
    temp.names <- c(if ( .is.lower ) mynames1,
                    if ( .is.upper ) mynames2,
                    mynames3, mynames4)[
        interleave.VGAM(M, M1 = M1)]
    names(misc$link) <- temp.names


    misc$earg <- vector("list", M)
    names(misc$earg) <- temp.names
    for (ii in 1:ncoly) {
      misc$earg[[M1*ii - 1]] <- ( .emdivs )
      misc$earg[[M1*ii    ]] <- ( .ersdev )
      if ( .is.lower )
        misc$earg[[M1 * (ii - 1) + 1]] <- ( .epobsL  )
      if ( .is.upper )
        misc$earg[[M1 * (ii - 1) + 1 + .is.lower ]] <-
           ( .epobsU )
    }  # for ii


    misc$Lower <- Lowmat
    misc$Upper <- Uppmat
  }),
  list( .lmdivs = lmdivs, .lrsdev = lrsdev,
        .emdivs = emdivs, .ersdev = ersdev,
        .lpobsL = lpobsL, .lpobsU = lpobsU,
        .epobsL = epobsL, .epobsU = epobsU,
        .is.lower = is.lower, .is.upper = is.upper,
        .Lower = Lower, .Upper = Upper ))),
  loglikelihood = eval(substitute(
    function(mu, y, w, residuals = FALSE, eta,
             extra = NULL, summation = TRUE) {
    NOS <- extra$NOS; F <- FALSE; T <- TRUE
    M1 <- extra$M1; n <- nrow(eta)
    pobsL <- if ( .is.lower )
      eta2theta(eta[, M1*(0:(NOS-1))+1, drop = F],
                .lpobsL , .epobsL ) else numeric(n)
    pobsU <- if ( .is.upper )
      eta2theta(eta[, M1*(0:(NOS-1))+1 + .is.lower ,
                    drop = FALSE],
                .lpobsU , .epobsU ) else numeric(n) 
    mdivs <- eta2theta(eta[, M1*(1:NOS) - 1, drop = F])
    rsdev <- eta2theta(eta[, M1*(1:NOS)    , drop = F])

    if (residuals) {
      stop("loglikelihood residuals not implemented yet")
    } else {
      ll.elts <- dgftobit(y, mdivs = mdivs, rsdev = rsdev,
                          Lower = .Lower , log = TRUE,
                          Upper = .Upper ,
                          pobsL = pobsL, pobsU = pobsU)
      if (summation) {
        sum(ll.elts)
      } else {
        ll.elts
      }
    }
  },
  list( .lmdivs = lmdivs, .lrsdev = lrsdev,
        .emdivs = emdivs, .ersdev = ersdev,
        .is.lower = is.lower, .is.upper = is.upper,
        .lpobsL = lpobsL, .lpobsU = lpobsU,
        .epobsL = epobsL, .epobsU = epobsU,
        .Lower = Lower, .Upper = Upper ))),

  vfamily = c("qftobit", "VGAMcategorical"),  # margeff()
  validparams = eval(substitute(function(eta, y, extra = NULL) {
    NOS <- extra$NOS; F <- FALSE; T <- TRUE
    M1 <- extra$M1; n <- nrow(eta)
    pobsL <- if ( .is.lower )
      eta2theta(eta[, M1*(0:(NOS-1))+1, drop = F],
                .lpobsL , .epobsL ) else numeric(n)
    pobsU <- if ( .is.upper )
      eta2theta(eta[, M1*(0:(NOS-1))+1 + .is.lower ,
                    drop = FALSE],
                .lpobsU , .epobsU ) else numeric(n) 
    mdivs <- eta2theta(eta[, M1*(1:NOS) - 1, drop = F])
    rsdev <- eta2theta(eta[, M1*(1:NOS)    , drop = F])


    okay1 <- all(is.finite(mdivs)) &&
      all(is.finite(rsdev)) && all(0 < rsdev) &&
      all(is.finite(pobsL)) && all(is.finite(pobsU)) &&
      min(pobsL) > 0 && max(pobsL) < 1 &&
      min(pobsU) > 0 && max(pobsU) < 1
    okay1
  },
  list( .lmdivs = lmdivs, .lrsdev = lrsdev,
        .emdivs = emdivs, .ersdev = ersdev,
        .lpobsL = lpobsL, .lpobsU = lpobsU,
        .epobsL = epobsL, .epobsU = epobsU,
        .byr = byrow.arg,
        .is.lower = is.lower, .is.upper = is.upper,
        .Lower = Lower, .Upper = Upper ))),
  deriv = eval(substitute(expression({
    NOS <- extra$NOS; F <- FALSE; T <- TRUE
    M1 <- extra$M1; n <- nrow(eta); M <- NOS * M1
    skipL <- extra$skipL; skipU <- extra$skipU
    pobsL <- if ( .is.lower )
      eta2theta(eta[, M1*(0:(NOS-1))+1, drop = F],
                .lpobsL , .epobsL ) else numeric(n)
    pobsU <- if ( .is.upper )
      eta2theta(eta[, M1*(0:(NOS-1))+1 + .is.lower ,
                    drop = FALSE],
                .lpobsU , .epobsU ) else numeric(n) 
    mdivs <- eta2theta(eta[, M1*(1:NOS) - 1, drop = F])
    rsdev <- eta2theta(eta[, M1*(1:NOS)    , drop = F])
    y <- cbind(y)
    ncy <- ncoly <- ncol(y)

    mum <- mdivs / rsdev
    sdv <- 1 / rsdev
    A.i <-  (Lowmat - mum) / sdv
    B.i <-  (Uppmat - mum) / sdv   # Negated is used
    phivec.A  <- dnorm( A.i)
    phivec.B  <- dnorm( B.i)
    phivec.BB <- dnorm(-B.i)
    Phivec.A  <- pnorm( A.i)
    Phivec.B  <- pnorm( B.i)

    cenL <- extra$censoredL
    cenU <- extra$censoredU
    cen0 <- !cenL & !cenU  # uncensored obsns
    Lower <- matrix( .Lower , nr = nrow(eta), nc = ncy,
                      byrow = .byr )
    Upper <- matrix( .Upper , nr = nrow(eta), nc = ncy,
                      byrow = .byr )

    Delta <- pnorm(Upper, mum, sdv) -
             pnorm(Lower, mum, sdv)
    dl.dmdivs <- y * rsdev - mdivs - (
      dnorm( Lower * rsdev - mdivs) -
      dnorm(-Upper * rsdev + mdivs)) / Delta
    dl.drsdev <- mdivs - y * rsdev + sdv - (
     -dnorm( Lower * rsdev - mdivs) * Lower +
      dnorm(-Upper * rsdev + mdivs) * Upper) / Delta



    dl.dpobsU <- -1 / (1 - pobsU)
    dl.dpobsL <- -1 / (1 - pobsL)
    for (spp. in 1:NOS) {
      dl.dpobsL[skipL[, spp.], spp.] <-
        1 / pobsL[skipL[, spp.], spp.]
      dl.dpobsU[skipL[, spp.], spp.] <-
      dl.dmdivs[skipL[, spp.], spp.] <-
      dl.drsdev[skipL[, spp.], spp.] <- 0
      dl.dpobsU[skipU[, spp.], spp.] <-
        1 / pobsU[skipU[, spp.], spp.]
      dl.dpobsL[skipU[, spp.], spp.] <-
      dl.dmdivs[skipU[, spp.], spp.] <-
      dl.drsdev[skipU[, spp.], spp.] <- 0
    }



    Lowmat <- matrix( .Lower , nrow = nrow(eta),
                      ncol = ncoly, byrow = .byr )
    Uppmat <- matrix( .Upper , nrow = nrow(eta),
                      ncol = ncoly, byrow = .byr )

    cenL <- extra$censoredL
    cenU <- extra$censoredU
    cen0 <- !cenL & !cenU  # uncensored obsns

    dpobsL.deta <- dtheta.deta(pobsL, .lpobsL , .epobsL )
    dpobsU.deta <- dtheta.deta(pobsU, .lpobsU , .epobsU )
    dmdivs.deta <- dtheta.deta(mdivs, .lmdivs , .emdivs )
    drsdev.deta <- dtheta.deta(rsdev, .lrsdev , .ersdev )



    dthetas.detas <-
      cbind(if ( .is.lower ) dpobsL.deta,
            if ( .is.upper ) dpobsU.deta,
            dmdivs.deta, drsdev.deta)
    dThetas.detas <- dthetas.detas[,
                     interleave.VGAM(M, M1 = M1)]

    myderiv <- c(w) * dthetas.detas * cbind(
      if ( .is.lower ) dl.dpobsL,
      if ( .is.upper ) dl.dpobsU,
      dl.dmdivs,
      dl.drsdev)
    myderiv[, interleave.VGAM(M, M1 = M1)]
  }),
  list( .lmdivs = lmdivs, .lrsdev = lrsdev,
        .emdivs = emdivs, .ersdev = ersdev,
        .lpobsL = lpobsL, .lpobsU = lpobsU,
        .epobsL = epobsL, .epobsU = epobsU,
        .is.lower = is.lower, .is.upper = is.upper,
        .byr = byrow.arg,
        .Lower = Lower, .Upper = Upper ))),
  weight = eval(substitute(expression({

    tmp5 <- (phivec.B - phivec.A) / (Phivec.B - Phivec.A)
    EY1 <- mum - sdv * tmp5
    VarY <- sdv ** 2 * (1 - (B.i * phivec.B -
            A.i * phivec.A) / (Phivec.B - Phivec.A) -
            tmp5 ** 2)
    EY2 <- VarY + EY1 ** 2
    wz <- matrix(0.0, n, 2 * M)   # Tridiagonal




    if ( .is.lower ) {
      tmp6 <- pobsL * (1 - pobsL)
      ned2l.detaL <-
      wz[, 1:NOS] <- cbind(c(w) *
        dtheta.deta(pobsL, .lpobsL , .epobsL )^2) / tmp6
    }
    if ( .is.upper ) {
      tmp6 <- pobsU * (1 - pobsU)
      ned2l.detaU <-
      wz[, .is.lower + (1:NOS)] <- cbind(c(w) *
        dtheta.deta(pobsU, .lpobsU , .epobsU )^2) / tmp6
    }

    v.large <-  5.5
    v.small <- -6.5  # pnorm(-5) == 3e-07




      ned2l.dmdivs <- 1 - (((
        phivec.A - phivec.BB) ** 2) / Delta -
        (A.i * phivec.A - B.i * phivec.BB)) / Delta

      ned2l.drsdev <- EY2 + 1 / rsdev ** 2 + (((
          -Lower * phivec.A +
           Upper * phivec.B) ** 2) / Delta +
        (Lower ** 2 * A.i * phivec.A -
         Upper ** 2 * B.i * phivec.BB)) / Delta

      ned2l.dboth <- -EY1 - ((
        (phivec.A - phivec.BB) *
        (-Lower * phivec.A +
          Upper * phivec.BB)) / Delta -
        (-Lower * A.i * phivec.A +
          Upper * B.i * phivec.BB)) / Delta



      if (F && any(index1 <- (A.i < v.small))) {
        ned2l.dmdivs[index1] <- 0
      }
      if (F && any(index1 <- (B.i > v.large))) {
        ned2l.dmdivs[index1] <- 0
      }



      prob.uncensored <- 1 - pobsL - pobsU
      ned2l.dmdivs <- ned2l.dmdivs * prob.uncensored
      ned2l.drsdev <- ned2l.drsdev * prob.uncensored
      ned2l.dboth  <- ned2l.dboth  * prob.uncensored
      wz <- cbind(if ( .is.lower ) ned2l.detaL,
                  if ( .is.upper ) ned2l.detaU,
                  ned2l.dmdivs * dmdivs.deta ** 2,
                  ned2l.drsdev * drsdev.deta ** 2,
                  matrix(0, n, .is.lower + .is.upper ),
                  ned2l.dboth  * dmdivs.deta * drsdev.deta)


 print("head(c(w) * wz)")
 print( head(c(w) * wz) )

    c(w) * wz
  }),
  list( .lmdivs = lmdivs, .lrsdev = lrsdev,
        .lpobsL = lpobsL, .lpobsU = lpobsU,
        .epobsL = epobsL, .epobsU = epobsU,
        .is.lower = is.lower, .is.upper = is.upper,
        .Lower = Lower, .Upper = Upper,
        .stdTobit = stdTobit ))))
}  # End of gftobit()


















 dofzeta <-
  function(x, shape, pobs1 = 0, log = FALSE) {
  if (!isFALSE(log.arg <- log) && !isTRUE(log))
    stop("bad input for argument 'log'")
  rm(log)

  L <- max(length(x), length(shape), length(pobs1))
  if (length(x)     < L) x     <- rep_len(x,     L)
  if (length(shape) < L) shape <- rep_len(shape, L)
  if (length(pobs1) < L) pobs1 <- rep_len(pobs1, L)
  ans <- rep_len(if (log.arg) log(0) else 0, L)

  ox <- !is.finite(x)
  zero <- ox | round(x) != x | x < 1

  index1 <- !zero & x == 1
  if (log.arg) {
    ans[!zero] <- log1p(-pobs1[!zero]) +
      dzeta(x[!zero], shape[!zero], log = TRUE) -
      log1p(-dzeta(1, shape[!zero]))
    ans[index1] <- log(pobs1[index1])  # Last
  } else {
    ans[!zero] <- (1 - pobs1[!zero]) *
        dzeta(x[!zero], shape[!zero]) / (1 -
        dzeta(1, shape[!zero]))
    ans[index1] <- pobs1[index1]  # Last
  }
  if (any(ox))
    ans[ox] <- if (log.arg) log(0) else 0
  ans[shape <= 0] <- NaN
  ans
}  # dofzeta




 ofzeta <-    # one flated zetaff
  function(lpobs1 = "zeta1link",
           lshape = "loglink",
           parallel = TRUE,  #20261201
           H1trick = TRUE,  #20261201
           type.fitted = c("mean", "shape", "pobs1",
                           "onempobs1"),
           imethod = 1,
           ipobs1 = NULL, ishape = NULL,
           gshape = seq(0.9, 2, len = 4),
           zero = NULL) {



  if (!isFALSE(H1trick) && !isTRUE(H1trick))
    stop("bad input for argument 'H1trick'")

  if (is.character(lpobs1))
    lpobs1 <- substitute(y9, list(y9 = lpobs1))
  lpobs1 <- as.list(substitute(lpobs1))
  epobs1 <- link2list(lpobs1)
  lpobs1 <- attr(epobs1, "function.name")

  yflated <- if (isTRUE(parallel) &&
    H1trick && is.zero(zero)) 1 else NULL

  type.fitted <- match.arg(type.fitted,
                           c("mean", "shape", "pobs1",
                             "onempobs1"))[1]

  if (length(ishape) &&
      !is.Numeric(ishape, positive = TRUE))
    stop("argument 'ishape' must be > 0")

  if (!is.Numeric(imethod, length.arg = 1,
      integer.valued = TRUE, positive = TRUE) ||
      imethod > 9)
    stop("argument 'imethod' must be 1, 2, ..., 9")

  if (is.character(lshape))
    lshape <- substitute(y9, list(y9 = lshape))
  lshape <- as.list(substitute(lshape))
  eshape <- link2list(lshape)
  lshape <- attr(eshape, "function.name")

  new("vglmff",
  blurb = c("One-altered Zeta distribution ",
    "(Bernoulli and one-truncated zeta conditional ",
    "model)\n\n",
    "Links:    ",
    namesof("pobs1", lpobs1, epobs1, tag = FALSE), ", ",
    namesof("shape", lshape, eshape, tag = FALSE)),
  constraints = eval(substitute(expression({
    parmat <- kronecker(diag(M / 2), rbind(1, 1))
    constraints <- cm.VGAM(parmat, x = x,
                           apply.int = TRUE,
                           bool = .parallel ,
                           constraints = constraints)


    if ( .H1trick ) {
      if (!any(names(constraints) == "(Intercept)"))
        stop("the intercept term is missing")
      constraints[["(Intercept)"]] <-
        kronecker(diag(M/2), matrix(+c(1, 0, 1, 1), 2))
    }
  

    constraints <- cm.zero.VGAM(constraints, x = x,
                     .zero , M = M, M1 = 2,
                     predictors.names = predictors.names)
  }),
  list( .parallel = parallel, .H1trick = H1trick,
        .zero = zero ))),

  infos = eval(substitute(function(...) {
    list(M1 = 2,
         Q1 = 1, imethod = .imethod ,
         dpqrfun = "ofzeta",
         multipleResponses = TRUE,
         H1trick = .H1trick ,
         parallel = .parallel ,
         yflated = .yflated ,
         parameters.names = c("pobs1", "shape"),
         zero = .zero ,
         lshape = .lshape )
  },
  list( .parallel = parallel, .H1trick = H1trick,
        .yflated = yflated, .imethod = imethod,
        .lshape = lshape, .zero = zero ))),

  initialize = eval(substitute(expression({
   M1 <- 2

   temp5 <-
    w.y.check(w = w, y = y,
              ncol.w.max = Inf,
              ncol.y.max = Inf,
              Is.integer.y = TRUE,
              Is.positive.y = TRUE,
              out.wy = TRUE,
              colsyperw = 1,
              maximize = TRUE)
    w <- temp5$w
    y <- temp5$y

    y1 <- ifelse(y == 1, 1, 0)
    extra$NOS <- NOS <- ncoly <- ncol(y)
    extra$skip.these <- skip.these <-
      matrix(as.logical(y1), n, NOS)
    extra$type.fitted <- ( .type.fitted )
    extra$colnames.y  <- colnames(y)
    T <- TRUE; F <- FALSE


    mynames1 <- param.names("pobs1", ncoly, skip1 = T)
    mynames2 <- param.names("shape", ncoly, skip1 = T)
    predictors.names <-
    c(namesof(mynames1, .lpobs1 , .epobs1 , tag = F),
      namesof(mynames2, .lshape , .eshape , tag = F))[
          interleave.VGAM(M1*NOS, M1 = M1)]

    extra$ncoly <- ncoly
    extra$M1 <- M1
    M <- M1 * ncoly


   if (!length(etastart)) {
    ivector <- seq( .imethod )  # Unbounded
    phat <- numeric(ncoly)


    zetaff.Loglikfun <-
      function(shape, y, x, w, extraargs)
          sum(c(w) * dofzeta(y, pobs1 = extraargs$phat,
                             shape = shape, log = TRUE))

      gshape <- ( .gshape )
      if (!length( .ishape )) {
        shape.init <- matrix(NA_real_, n, NOS)
        for (jay in 1:ncoly) {
          phat[jay] <-  # Average over ivector
              weighted.mean(y[, jay] %in% ivector,
                w = w[, jay]) / length(ivector)
          phat[jay] <- max(0.05, min(0.95, phat[jay]))
            shape.init[, jay] <-
              grid.search(gshape, w = w[, jay],
                 objfun = zetaff.Loglikfun,
                 y = y[, jay], x = x,
                 extraargs = list(phat = phat[jay]))
        }  # for jay
      } else {
        shape.init <- matrix( .ishape , n, NOS, byrow = T)
      }
      tmp7 <- matrix(
          if (length( .ipobs1 )) .ipobs1 else phat,
          n, NOS, byrow = TRUE)
      tmp7 <- theta2eta(tmp7, .lpobs1 , .epobs1 )
      dim(tmp7) <- c(n, NOS)  # dims lost by zeta1link
      etastart <- cbind(tmp7,
        theta2eta(shape.init, .lshape , .eshape ))
      if (ncoly > 1)  # Interleave wrt colns
        etastart <-
          etastart[, c(matrix(1:M, nr = M1, byrow = T))] 
    }
  }),
  list( .lshape = lshape, .eshape = eshape,
        .ishape = ishape, .gshape = gshape,
        .lpobs1 = lpobs1, .epobs1 = epobs1,
        .ipobs1 = ipobs1, .imethod = imethod,
        .type.fitted = type.fitted ))),
  linkinv = eval(substitute(function(eta, extra = NULL) {
   type.fitted <- if (length(extra$type.fitted))
        extra$type.fitted else {
             warning("cannot find 'type.fitted'. ",
                     "Returning the 'mean'.")
                     "mean"
                   }

    type.fitted <- match.arg(type.fitted,
            c("mean", "shape", "pobs1", "onempobs1"))[1]
    M1 <- 2
    NOS <- ncol(eta) / M1
    pobs1 <-
      cbind(eta2theta(eta[, M1*(1:NOS)-1, drop = FALSE],
                      .lpobs1 , earg = .epobs1 ))
    muzeta <- shape <-
      cbind(eta2theta(eta[, M1*(1:NOS)  , drop = FALSE],
                      .lshape , earg = .eshape ))
    if (type.fitted == "mean") {
      prob1 <- 1 / zeta(shape + 1)
      muzeta[shape > 1] <- zeta(shape[shape > 1]) / (
        zeta(shape[shape > 1] + 1))
      muzeta[shape <= 1] <- NA
      mualtzeta <- pobs1 + (1 - pobs1) * (
                   muzeta - prob1) / (1 - prob1)
    }
    ans <- switch(type.fitted,
    "mean"      = mualtzeta,
    "shape"     = shape,
    "pobs1"     =      pobs1,  # P(Y=1)
    "onempobs1" =  1 - pobs1)  # P(Y>1)
   label.cols.y(ans, colnames.y = extra$colnames.y,
                NOS = NOS)
  },
  list( .lpobs1 = lpobs1, .lshape = lshape,
        .epobs1 = epobs1, .eshape = eshape ))),
  last = eval(substitute(expression({
    temp.names <- c(rep_len( .lpobs1 , NOS),
                    rep_len( .lshape , NOS))
    temp.names <- temp.names[interleave.VGAM(M1*NOS,
                                             M1 = M1)]
    misc$link  <- temp.names
    names(misc$link) <-
        c(mynames1, mynames2)[interleave.VGAM(M1 * NOS,
                                              M1 = M1)]

    misc$earg <- vector("list", M1 * NOS)
    names(misc$earg) <- names(misc$link)
    for (ii in 1:NOS) {
      misc$earg[[M1*ii-1]] <- ( .epobs1 )
      misc$earg[[M1*ii  ]] <- ( .eshape )
    }
  }),
  list( .lpobs1 = lpobs1, .lshape = lshape,
        .epobs1 = epobs1, .eshape = eshape ))),
  loglikelihood = eval(substitute(
    function(mu, y, w, residuals = FALSE,
             eta, extra = NULL, summation = TRUE) {
    TFvec <- c(TRUE, FALSE)
    pobs1 <- eta2theta(eta[,  TFvec, drop = FALSE],
                       .lpobs1 , earg = .epobs1 )
    shape <- eta2theta(eta[, !TFvec, drop = FALSE],
                       .lshape , earg = .eshape )
    if (residuals) {
      stop("loglikelihood residuals not implemented yet")
    } else {
      ll.elts <- c(w) * dofzeta(y, pobs1 = pobs1,
                                shape, log = TRUE)
      if (summation) {
        sum(ll.elts)
      } else {
        ll.elts
      }
    }
  },
  list( .lpobs1 = lpobs1, .lshape = lshape,
        .epobs1 = epobs1, .eshape = eshape ))),
  vfamily = c("ofzeta"),



  validparams = eval(substitute(function(eta, y, extra = NULL) {
    TFvec <- c(TRUE, FALSE)
    pobs1 <- eta2theta(eta[,  TFvec, drop = FALSE],
                       .lpobs1 , earg = .epobs1 )
    shape <- eta2theta(eta[, !TFvec, drop = FALSE],
                       .lshape , earg = .eshape )
    okay1 <- all(is.finite(shape)) && all(0 < shape) &&
             all(is.finite(pobs1)) &&
             all(0 < pobs1 & pobs1 < 1)
    okay1
  },
  list( .lpobs1 = lpobs1, .lshape = lshape,
        .epobs1 = epobs1, .eshape = eshape ))),
  deriv = eval(substitute(expression({
    M1 <- 2
    NOS <- ncol(eta) / M1  # extra$NOS
    skip <- extra$skip.these

    TFvec <- c(TRUE, FALSE)
    pobs1 <- eta2theta(eta[,  TFvec, drop = FALSE],
                       .lpobs1 , earg = .epobs1 )
    shape <- eta2theta(eta[, !TFvec, drop = FALSE],
                       .lshape , earg = .eshape )

    fred0 <- zeta(shape + 1)
    fred1 <- zeta(shape + 1, deriv = 1)
    fred2 <- zeta(shape + 1, deriv = 2)
    temp6 <- fred1 / ((fred0 - 1) * fred0)  # 20261201
    temp8 <- 1 - dzeta(1, shape)  # Pr(Y > 1)
    NOS <- NCOL(y)

    dl.dshape <- -log(y) - fred1 / fred0
    dl.dshape  <- dl.dshape - temp6  # Adjustment
    dshape.deta <- dtheta.deta(shape, .lshape , .eshape )


    dl.dpobs1 <- -1 / (1 - pobs1)  # For y > 1 obsns
    for (spp. in 1:NOS) {
      dl.dpobs1[skip[, spp.], spp.] <-
        1 / pobs1[skip[, spp.], spp.]
      dl.dshape[skip[, spp.], spp.] <- 0
    }

    temp3 <- c(w) * dl.dpobs1 *  # Not logitlink()
      dtheta.deta(pobs1, .lpobs1 , .epobs1 )

    ans <- cbind(temp3,
                 c(w) * dl.dshape * dshape.deta)
    ans <- ans[, interleave.VGAM(ncol(ans), M1 = M1)]
    ans
  }),
  list( .lpobs1 = lpobs1, .lshape = lshape,
        .epobs1 = epobs1, .eshape = eshape ))),
  weight = eval(substitute(expression({
    wz <- matrix(0.0, n, M1 * NOS)


  if (TRUE) {
    ned2l.dshape2 <- (fred2 -  fred1 ** 2 / (
       fred0 - 1)) / (fred0 - 1)
  } else {
    ned2l.dshape2 <- fred2 / fred0 -
        (fred1 / fred0)^2    # Usual EIM
    ned2l.dshape2 <- 
    ned2l.dshape2 + fred2 / ((fred0 - 1) * fred0) -
      fred1 ** 2 * (2 * fred0 - 1) / (
          (fred0 - 1) * fred0) ** 2
  }



    ned2l.dshape2 <- (1 - pobs1) *   # Last adjustment
    ned2l.dshape2


    wz[, NOS + (1:NOS)] <- c(w) *  # Ready 4 interleave
      ned2l.dshape2 * dshape.deta^2


    tmp100 <- pobs1 * (1 - pobs1)
    tmp200 <- if ( .lpobs1 == "logitlink" &&
                   is.empty.list( .epobs1 )) {
        cbind(c(w) * tmp100)
    } else {
      cbind(c(w) * (1 / tmp100) *
            dtheta.deta(pobs1, .lpobs1 , .epobs1 )^2)
    }
    wz[, 1:NOS] <-  tmp200

    wz <- wz[, interleave.VGAM(ncol(wz), M1 = M1)]
    wz
  }),
  list( .lpobs1 = lpobs1,
        .epobs1 = epobs1 ))))
}  # ofzeta







 dweib <-
  function(x, shape, scale = 1, log = FALSE)
      dweibull(x, shape,
               scale = 1 / scale ** (1 / shape),
               log = log)

 pweib <-
     function(q, shape, scale = 1,
              lower.tail = TRUE, log.p = FALSE)
      pweibull(q, shape,
               scale = 1 / scale ** (1 / shape),
               lower.tail = lower.tail,
               log.p = log.p)

 qweib <-
     function(p, shape, scale = 1,
              lower.tail = TRUE, log.p = FALSE)
      qweibull(p, shape,
               scale = 1 / scale ** (1 / shape),
               lower.tail = lower.tail,
               log.p = log.p)

 rweib <-
  function(n, shape, scale = 1)
      rweibull(n, shape,
               scale = 1 / scale ** (1 / shape))






 weibull <-
  function(lscale = "loglink", lshape = "loglink",
           iscale = NULL,   ishape = NULL,
           lss = TRUE,
           probs.y = c(0.2, 0.5, 0.8),
           imethod = 1, zero = "shape") {



  if (is.character(lshape))
    lshape <- substitute(y9, list(y9 = lshape))
  lshape <- as.list(substitute(lshape))
  eshape <- link2list(lshape)
  lshape <- attr(eshape, "function.name")

  if (is.character(lscale))
    lscale <- substitute(y9, list(y9 = lscale))
  lscale <- as.list(substitute(lscale))
  escale <- link2list(lscale)
  lscale <- attr(escale, "function.name")


  if (!is.Numeric(imethod, length.arg = 1,
      integer.valued = TRUE, positive = TRUE) ||
      imethod > 2)
    stop("argument 'imethod' must be 1 or 2")

  if (!is.Numeric(probs.y, positive  = TRUE) ||
      length(probs.y) < 2 ||
      max(probs.y) >= 1)
    stop("bad input for argument 'probs.y'")

  if (length(ishape))
    if (!is.Numeric(ishape, positive = TRUE))
      stop("argument 'ishape' values must be positive")

  if (length(iscale))
    if (!is.Numeric(iscale, positive = TRUE))
      stop("argument 'iscale' values must be positive")

  scale.TF <- if (lss) c(TRUE, FALSE) else c(FALSE, TRUE)
  scale.12 <- if (lss) 1:2 else 2:1
  blurb.vec <- c(namesof("scale", lscale, escale),
                 namesof("shape", lshape, eshape))
  blurb.vec <- blurb.vec[scale.12]

  new("vglmff",
  blurb = c("Weibull regression (admissible version)n\n",
    "Links:    ",
    blurb.vec[1], ", ",
    blurb.vec[2], "\n", "Mean:     ",
    "gamma(1 + 1/shape) / scale ** (1/shape)\n",
    "Variance: (gamma(1 + 2/shape) - ",
    "gamma(1 + 1/shape)^2) / scale ** (2/shape)"),
  constraints = eval(substitute(expression({
   constraints <-
     cm.zero.VGAM(constraints, x = x, .zero , M = M,
                  predictors.names = predictors.names,
                  M1 = 2)
  }),
  list( .zero = zero,
       .scale.12 = scale.12,
       .scale.TF = scale.TF, .lss = lss ))),

  infos = eval(substitute(function(...) {
    list(M1 = 2,
         Q1 = 1,
         dpqrfun = "weib",
         expected = TRUE,
         imethod = .imethod ,
         multipleResponses = TRUE,
         parameters.names = if ( .lss )
           c("scale", "shape") else
           c("shape", "scale"),
         lss = .lss ,
         lscale = .lscale ,
         lshape = .lshape ,
         zero = .zero )
  },
  list( .zero = zero, .scale.12 = scale.12,
        .scale.TF = scale.TF,
        .lscale = lscale ,
        .lshape = lshape , .imethod = imethod,
        .lss = lss ))),

  initialize = eval(substitute(expression({
    F <- FALSE; T <- TRUE

    temp5 <-
    w.y.check(w = w, y = y,
              Is.positive.y = TRUE,
              ncol.w.max = Inf,
              ncol.y.max = Inf,
              out.wy = TRUE,
              colsyperw = 1,
              maximize = TRUE)
    w <- temp5$w
    y <- temp5$y

    ncoly <- ncol(y)
    M1 <- 2
    extra$ncoly <- ncoly
    extra$M1 <- M1
    M <- M1 * ncoly


    if (is.SurvS4(y))
      stop("only uncensored observations are allowed; ",
           "do not use SurvS4()")


    if ( .lss ) {
      mynames1 <- param.names("scale", ncoly, skip1 = T)
      mynames2 <- param.names("shape", ncoly, skip1 = T)
      predictors.names <-
        c(namesof(mynames1, .lscale , .escale , tag = T),
          namesof(mynames2, .lshape , .eshape , tag = F))

    } else {
      mynames1 <- param.names("shape", ncoly, skip1 = T)
      mynames2 <- param.names("scale", ncoly, skip1 = T)
      predictors.names <-
        c(namesof(mynames1, .lshape , .eshape , tag = F),
          namesof(mynames2, .lscale , .escale , tag = F))
    }
    predictors.names <- predictors.names[
          interleave.VGAM(M, M1 = M1)]


    Shape.init <-
      matrix(if (length( .ishape )) .ishape else 0 + NA,
             n, ncoly, byrow = TRUE)
    Scale.init <-
      matrix(if (length( .iscale )) .iscale else 0 + NA,
             n, ncoly, byrow = TRUE)

    if (!length(etastart)) {
      if (!length( .ishape ) ||
          !length( .iscale )) {
        for (ilocal in 1:ncoly) {

          anyc <- F  # extra$leftcensored |
          i11 <- if ( .imethod == 1)
                 anyc else FALSE  # Can be all data
          probs.y <- ( .probs.y )
          xvec <- log(-log1p(-probs.y))
          fit0 <- lsfit(x = xvec,
                        log(quantile(y[!i11, ilocal],
                            probs = probs.y )))


          if (!is.Numeric(Shape.init[, ilocal]))
      Shape.init[, ilocal] <- 1 / fit0$coef["X"]
          if (!is.Numeric(Scale.init[, ilocal]))
      Scale.init[, ilocal] <- exp(fit0$coef["Intercept"])
      Scale.init[, ilocal] <- 1 / (
      Scale.init[, ilocal] ** (Shape.init[, ilocal]))
        }  # ilocal

        etastart <- if ( .lss )
      cbind(theta2eta(Scale.init, .lscale , .escale ),
            theta2eta(Shape.init, .lshape , .eshape ))[,
            interleave.VGAM(M, M1 = M1)] else
      cbind(theta2eta(Shape.init, .lshape , .eshape ),
            theta2eta(Scale.init, .lscale , .escale ))[,
            interleave.VGAM(M, M1 = M1)]
      }
    }
  }),
  list( .lscale = lscale, .lshape = lshape,
        .escale = escale, .eshape = eshape,
        .iscale = iscale, .ishape = ishape,
        .probs.y = probs.y,
        .scale.12 = scale.12,
        .scale.TF = scale.TF, .lss = lss,
        .imethod = imethod ) )),
  linkinv = eval(substitute(function(eta, extra = NULL) {
    Scale <- eta2theta(eta[,    .scale.TF  ],
                       .lscale , earg = .escale )
    Shape <- eta2theta(eta[, !( .scale.TF )],
                       .lshape , earg = .eshape )
    gamma(1 + 1 / Shape) / Scale ** (1 / Shape)
  },
  list( .lscale = lscale, .lshape = lshape,
        .escale = escale, .eshape = eshape,
        .scale.12 = scale.12,
        .scale.TF = scale.TF, .lss = lss ) )),
  last = eval(substitute(expression({
    regnotok <- any(Shape <= 2)
    if (any(Shape <= 1)) {
      warning("MLE regularity conditions are violated",
              "(shape <= 1) at the final iteration: ",
              "MLEs are not consistent")
    } else if (any(1 < Shape & Shape < 2)) {
      warning("MLE regularity conditions are violated",
      "(1 < shape < 2) at the final iteration: ",
      "MLEs exist but are not asymptotically normal")
    } else if (any(2 == Shape)) {
      warning("MLE regularity conditions are violated",
      "(shape == 2) at the final iteration: ",
      "MLEs exist and are normal and asymptotically ",
      "efficient but with a slower convergence rate",
              " than when shape > 2")
    }




    M1 <- extra$M1
    avec <- if ( .lss )
      c(rep_len( .lscale , ncoly),
        rep_len( .lshape , ncoly)) else
      c(rep_len( .lshape , ncoly),
        rep_len( .lscale , ncoly))
    misc$link <- avec[interleave.VGAM(M, M1 = M1)]
    temp.names <- c(mynames1, mynames2)[
        interleave.VGAM(M, M1 = M1)]
    names(misc$link) <- temp.names

    misc$earg <- vector("list", M)
    names(misc$earg) <- temp.names
    for (ii in 1:ncoly) {
        misc$earg[[M1*ii-1]] <-
            if ( .lss ) .escale else .eshape
        misc$earg[[M1*ii  ]] <-
            if ( .lss ) .eshape else .escale
    }

    misc$RegCondOK <- !regnotok  # Save this for later
  }),
  list( .lscale = lscale, .lshape = lshape,
        .escale = escale, .eshape = eshape,
        .scale.12 = scale.12,
        .scale.TF = scale.TF, .lss = lss ) )),
  loglikelihood = eval(substitute(function(mu, y,
     w, residuals = FALSE, eta, extra = NULL) {
     Scale <- eta2theta(eta[,    .scale.TF  ],
                        .lscale , earg = .escale )
     Shape <- eta2theta(eta[, !( .scale.TF )],
                        .lshape , earg = .eshape )

    if (residuals) stop("loglikelihood residuals not ",
                        "implemented yet") else {
      sum(c(w) * dweib(y, Shape, Scale, log = TRUE))
    }
  },
  list( .lscale = lscale, .lshape = lshape,
        .escale = escale, .eshape = eshape,
        .scale.12 = scale.12, .scale.TF = scale.TF,
        .lss = lss ) )),
  vfamily = c("weibull"),
  validparams = eval(substitute(function(eta, y,
    extra = NULL) {
    Scale <- eta2theta(eta[,    .scale.TF  ],
                       .lscale , earg = .escale )
    Shape <- eta2theta(eta[, !( .scale.TF )],
                       .lshape , earg = .eshape )
    okay1 <- all(is.finite(Scale)) && all(0 < Scale) &&
             all(is.finite(Shape)) && all(0 < Shape)
    okay1
  },
  list( .lscale = lscale, .lshape = lshape,
        .escale = escale, .eshape = eshape,
        .scale.12 = scale.12,
        .scale.TF = scale.TF, .lss = lss ) )),
  deriv = eval(substitute(expression({
    M1 <- 2
    Scale <- eta2theta(eta[,    .scale.TF  ],
                       .lscale , earg = .escale )
    Shape <- eta2theta(eta[, !( .scale.TF )],
                       .lshape , earg = .eshape )

    oscale <- 1 / Scale ** (1 / Shape)
    oshape <- Shape




    J11 <- -1 / (Shape * Scale ** (1 + 1 / Shape))
    J12 <-  0
    J21 <- log(Scale) / ((Scale ** (1 / Shape)) *
           Shape ** 2)
    J22 <- 1


    dl.dshape <- 1 / oshape + log(y / oscale) -
        log(y / oscale) * (y / oscale) ** oshape
    dl.dscale <- (oshape / oscale) *
        (-1.0 + (y / oscale) ** oshape)
    dl.dscale <- dl.dscale * J11

    dshape.deta <- dtheta.deta(Shape, .lshape , .eshape )
    dscale.deta <- dtheta.deta(Scale, .lscale , .escale )

    myderiv <- if ( .lss )
        c(w) * cbind(dl.dscale * dscale.deta,
                     dl.dshape * dshape.deta) else
        c(w) * cbind(dl.dshape * dshape.deta,
                     dl.dscale * dscale.deta)
    myderiv[, interleave.VGAM(M, M1 = M1)]
  }),
  list( .lscale = lscale, .lshape = lshape,
        .escale = escale, .eshape = eshape,
        .scale.12 = scale.12,
        .scale.TF = scale.TF, .lss = lss ) )),
  weight = eval(substitute(expression({
    EulerM <- -digamma(1.0)



    ned2l.dscale <- (oshape / oscale)^2
    ned2l.dshape <- (6 * (EulerM - 1)^2 + pi^2) / (
        6 * oshape^2)  # KK (2003)
    ned2l.dshapescale <- (EulerM - 1) / oscale



    Ned2l.dscale <- 
    ned2l.dscale * J11 ** 2
    Ned2l.dshape <-
    ned2l.dshape + ned2l.dscale * J21 ** 2 +
    2 * ned2l.dshapescale * J21
    Ned2l.dshapescale <- J11 * (
    ned2l.dshapescale + J21 * ned2l.dscale)



    wz <- if ( .lss )
        array(c(c(w) * Ned2l.dscale * dscale.deta^2,
                c(w) * Ned2l.dshape * dshape.deta^2,
                c(w) * Ned2l.dshapescale *
                       dscale.deta * dshape.deta),
              dim = c(n, M / M1, 3)) else
        array(c(c(w) * Ned2l.dshape * dshape.deta^2,
                c(w) * Ned2l.dscale * dscale.deta^2,
                c(w) * Ned2l.dshapescale *
                       dscale.deta * dshape.deta),
              dim = c(n, M / M1, 3))
    wz <- arwz2wz(wz, M = M, M1 = M1)
    wz
  }),
  list( .eshape = eshape, .lss = lss,
        .scale.12 = scale.12, .scale.TF = scale.TF ))))
}  # weibull






 dgfweib <-
     function(x, shape, scale = 1,
              Lower = -Inf, Upper = Inf, 
              log = FALSE) {
  L <- max(length(x), length(shape), length(scale),
           length(Lower), length(Upper))
  if (length(x)     < L) x     <- rep_len(x,     L)
  if (length(scale) < L) shape <- rep_len(scale, L)
  if (length(shape) < L) shape <- rep_len(shape, L)
  if (length(Lower) < L) Lower <- rep_len(Lower, L)
  if (length(Upper) < L) Upper <- rep_len(Upper, L)

  ans <- dweib(x, shape, log = log, scale = scale)
  if (any(ind <- abs(x - Lower) < 1e-9))
    ans[ind] <-
        pweib(Lower[ind], shape[ind],
              scale = scale[ind], log.p = log)
  if (any(ind <- abs(x - Upper) < 1e-9))
    ans[ind] <-
        pweib(Upper[ind], shape[ind],
              scale = scale[ind], log.p = log,
              lower.tail = FALSE)
  ans
}



 pgfweib <-
     function(q, shape, scale = 1,
              Lower = -Inf, Upper = Inf, 
              lower.tail = TRUE, log.p = FALSE) {
  ans <- pweib(q, shape, log.p = log.p,
               scale = scale, lower.tail = lower.tail)
  log0 <- if (log.p) log(0) else 0
  log1 <- if (log.p) log(1) else 1
  ans[q < Lower] <- if (lower.tail) log0 else log1
  ans[q > Upper] <- if (lower.tail) log1 else log0
  ans
}


 qgfweib <-
     function(p, shape, scale = 1,
              Lower = -Inf, Upper = Inf, 
              lower.tail = TRUE, log.p = FALSE) {
  ans <- qweib(p, shape, log.p = log.p,
               scale = scale, lower.tail = lower.tail)
  ans[ans < Lower] <- Lower[ans < Lower]
  ans[ans > Upper] <- Upper[ans > Upper]
  ans
}


 rgfweib <-
     function(n, shape, scale = 1,
              Lower = -Inf, Upper = Inf
              ) {
  ans <- rweib(n, shape, scale = scale)
  ans <- pmax(Lower, pmin(Upper, ans))  # Censored
  ans[Lower >= Upper] <- NaN
  ans
}









  if (FALSE)
 gfweibull <-
  function(Lower = -Inf, Upper = Inf,
           lpobsL = "lognegloglink",
           lpobsU = "cloglink",
           lscale = "loglink",
           lshape = "loglink",
           ipobsL = NULL,   ipobsU = NULL,
           iscale = NULL,   ishape = NULL,
           lss = TRUE,
           probs.y = c(0.2, 0.5, 0.8),
           imethod = 1,
           zero = "shape") {

  warning("20261205 @ 22:25: need to complete @deriv ",
          "and @weight only, I think")


  if (is.character(lshape))
    lshape <- substitute(y9, list(y9 = lshape))
  lshape <- as.list(substitute(lshape))
  eshape <- link2list(lshape)
  lshape <- attr(eshape, "function.name")

  if (is.character(lscale))
    lscale <- substitute(y9, list(y9 = lscale))
  lscale <- as.list(substitute(lscale))
  escale <- link2list(lscale)
  lscale <- attr(escale, "function.name")

  if (is.character(lpobsL))
    lpobsL <- substitute(y9, list(y9 = lpobsL))
  lpobsL <- as.list(substitute(lpobsL))
  epobsL <- link2list(lpobsL)
  lpobsL <- attr(epobsL, "function.name")

  if (is.character(lpobsU))
    lpobsU <- substitute(y9, list(y9 = lpobsU))
  lpobsU <- as.list(substitute(lpobsU))
  epobsU <- link2list(lpobsU)
  lpobsU <- attr(epobsU, "function.name")



  if (!is.Numeric(imethod, length.arg = 1,
      integer.valued = TRUE, positive = TRUE) ||
      imethod > 2)
    stop("argument 'imethod' must be 1 or 2")

  if (!is.Numeric(probs.y, positive  = TRUE) ||
      length(probs.y) < 2 ||
      max(probs.y) >= 1)
    stop("bad input for argument 'probs.y'")

  if (length(ishape))
    if (!is.Numeric(ishape, positive = TRUE))
      stop("argument 'ishape' values must be positive")

  if (length(iscale))
    if (!is.Numeric(iscale, positive = TRUE))
      stop("argument 'iscale' values must be positive")

  scale.TF <- if (lss) c(TRUE, FALSE) else c(FALSE, TRUE)
  scale.12 <- if (lss) 1:2 else 2:1
  blurb.vec <- c(namesof("scale", lscale, escale),
                 namesof("shape", lshape, eshape))
  blurb.vec <- blurb.vec[scale.12]


  stopifnot(length(Lower) == 1, is.numeric(Lower))
  stopifnot(length(Upper) == 1, is.numeric(Upper))
  stopifnot(Lower < Upper)
  blurb.vec <- c(
    if ((is.upper <- is.finite(Upper)))
      namesof("pobsU", lpobsU, epobsU),
    if ((is.lower <- is.finite(Lower)))
      c(namesof("pobsL", lpobsL, epobsL)), blurb.vec)
 print("blurb.vec")
 print( blurb.vec )

  if (FALSE && !is.lower && !is.upper)
    stop("no censoring, hence call weibull()")


  new("vglmff",
  blurb = c("Weibull regression ",
            "(generally flated admissible version)\n\n",
  "Links:    ",
  paste(blurb.vec, collapse = ", "), "\n",
  "Mean:     gamma(1 + 1/shape) / scale ** (1/shape)\n",
  "Variance: (gamma(1 + 2/shape) - ",
  "gamma(1 + 1/shape)^2) / scale ** (2/shape)"),
  constraints = eval(substitute(expression({
   constraints <-
     cm.zero.VGAM(constraints, x = x, .zero , M = M,
                  predictors.names = predictors.names,
                  M1 = M1)
  }),
  list( .zero = zero,
       .scale.12 = scale.12,
       .scale.TF = scale.TF, .lss = lss ))),

  infos = eval(substitute(function(...) {
    list(M1 = 2 + .is.lower + .is.upper ,
         Q1 = 1,
         expected = TRUE,
         imethod = .imethod ,
         multipleResponses = TRUE,
         parameters.names = if ( .lss )
           c("scale", "shape") else
           c("shape", "scale"),
         lss = .lss ,
         lscale = .lscale ,
         lshape = .lshape ,
         zero = .zero )
  },
  list( .zero = zero, .scale.12 = scale.12,
        .scale.TF = scale.TF,
        .is.lower = is.lower, .is.upper = is.upper ,
        .lscale = lscale ,
        .lshape = lshape , .imethod = imethod,
        .lss = lss ))),

  initialize = eval(substitute(expression({
    F <- FALSE; T <- TRUE

    temp5 <-
    w.y.check(w = w, y = y,
              Is.positive.y = TRUE,
              ncol.w.max = Inf,
              ncol.y.max = Inf,
              out.wy = TRUE,
              colsyperw = 1,
              maximize = TRUE)
    w <- temp5$w
    y <- temp5$y

    xtra.par <- sum(c( .is.lower , .is.upper ))
    ncoly <- ncol(y)
    M1 <- 2 + xtra.par
    extra$NOS <- extra$ncoly <- ncoly
    extra$M1 <- M1
    M <- M1 * ncoly


    if (is.SurvS4(y))
      stop("only uncensored observations are allowed; ",
           "do not use SurvS4()")


    if ( .lss ) {
      mynames1 <- param.names("scale", ncoly, skip1 = T)
      mynames2 <- param.names("shape", ncoly, skip1 = T)
      predictors.names <- c(
        namesof(mynames1, .lscale , .escale , tag = T),
        namesof(mynames2, .lshape , .eshape , tag = F))
    } else {
      mynames1 <- param.names("shape", ncoly, skip1 = T)
      mynames2 <- param.names("scale", ncoly, skip1 = T)
      predictors.names <- c(
        namesof(mynames1, .lshape , .eshape , tag = F),
        namesof(mynames2, .lscale , .escale , tag = F))
    }
    mynames3 <- param.names("pobsL", ncoly, skip1 = T)
    mynames4 <- param.names("pobsU", ncoly, skip1 = T)
    predictors.names <- c( if ( .is.lower )
      namesof(mynames3, .lpobsL , .epobsL , tag = T),
      if ( .is.upper )            
      namesof(mynames4, .lpobsU , .epobsU , tag = T),
      predictors.names)

    predictors.names <- predictors.names[
          interleave.VGAM(M, M1 = M1)]


    pobsL.init <-
      matrix(if (length( .ipobsL )) .ipobsL else 0.1,
             n, ncoly, byrow = TRUE)
    pobsU.init <-
      matrix(if (length( .ipobsU )) .ipobsU else 0.1,
             n, ncoly, byrow = TRUE)
    Shape.init <-
      matrix(if (length( .ishape )) .ishape else 0 + NA,
             n, ncoly, byrow = TRUE)
    Scale.init <-
      matrix(if (length( .iscale )) .iscale else 0 + NA,
             n, ncoly, byrow = TRUE)

    if (!length(etastart)) {
      if (!length( .ishape ) ||
          !length( .iscale )) {
        for (ilocal in 1:ncoly) {
 print("ilocal 20120807; hi a")

          anyc <- F  # extra$leftcensored |
          i11 <- if ( .imethod == 1)
                 anyc else FALSE  # Can be all data
          probs.y <- ( .probs.y )
          xvec <- log(-log1p(-probs.y))
          fit0 <- lsfit(x = xvec,
                        log(quantile(y[!i11, ilocal],
                            probs = probs.y )))


          if (!is.Numeric(Shape.init[, ilocal]))
      Shape.init[, ilocal] <- 1 / fit0$coef["X"]
          if (!is.Numeric(Scale.init[, ilocal]))
      Scale.init[, ilocal] <- exp(fit0$coef["Intercept"])
      Scale.init[, ilocal] <- 1 / (
      Scale.init[, ilocal] ** (Shape.init[, ilocal]))
 print("head(Shape.init)")
 print( head(Shape.init) )
 print("head(Scale.init)")
 print( head(Scale.init) )
        }  # ilocal

      etastart <- NULL  # Start off with this
      etastart <- cbind(etastart,
      if ( .is.lower )
        theta2eta(pobsL.init, .lpobsL , .epobsL ),
      if ( .is.upper )
        theta2eta(pobsU.init, .lpobsU , .epobsU ))

      etastart <- if ( .lss )
      cbind(etastart,
            theta2eta(Scale.init, .lscale , .escale ),
            theta2eta(Shape.init, .lshape , .eshape ))[,
            interleave.VGAM(M, M1 = M1)] else
      cbind(etastart,
            theta2eta(Shape.init, .lshape , .eshape ),
            theta2eta(Scale.init, .lscale , .escale ))[,
            interleave.VGAM(M, M1 = M1)]
      }
    }
 print("hi8")

 print("head(etastart)")
 print( head(etastart) )
    etastart
  }),
  list( .lscale = lscale, .lshape = lshape,
        .escale = escale, .eshape = eshape,
        .lpobsL = lpobsL, .lpobsU = lpobsU,
        .epobsL = epobsL, .epobsU = epobsU,
        .ipobsL = ipobsL, .ipobsU = ipobsU,
        .iscale = iscale, .ishape = ishape,
        .probs.y = probs.y,
        .scale.12 = scale.12,
        .scale.TF = scale.TF, .lss = lss,
        .is.lower = is.lower, 
        .is.upper = is.upper, 
        .imethod = imethod ) )),
  linkinv = eval(substitute(function(eta, extra = NULL) {
    Scale <- eta2theta(eta[,    .scale.TF  ],
                       .lscale , earg = .escale )
    Shape <- eta2theta(eta[, !( .scale.TF )],
                       .lshape , earg = .eshape )
    gamma(1 + 1 / Shape) / Scale ** (1 / Shape)
  },
  list( .lscale = lscale, .lshape = lshape,
        .escale = escale, .eshape = eshape,
        .scale.12 = scale.12,
        .scale.TF = scale.TF, .lss = lss ) )),
  last = eval(substitute(expression({
    regnotok <- any(Shape <= 2)
    if (any(Shape <= 1)) {
      warning("MLE regularity conditions are violated",
              "(shape <= 1) at the final iteration: ",
              "MLEs are not consistent")
    } else if (any(1 < Shape & Shape < 2)) {
      warning("MLE regularity conditions are violated",
      "(1 < shape < 2) at the final iteration: ",
      "MLEs exist but are not asymptotically normal")
    } else if (any(2 == Shape)) {
      warning("MLE regularity conditions are violated",
      "(shape == 2) at the final iteration: ",
      "MLEs exist and are normal and asymptotically ",
      "efficient but with a slower convergence rate",
              " than when shape > 2")
    }




    M1 <- extra$M1
    avec <- if ( .lss )
      c(rep_len( .lscale , ncoly),
        rep_len( .lshape , ncoly)) else
      c(rep_len( .lshape , ncoly),
        rep_len( .lscale , ncoly))
    avec <- c(
      if ( .is.lower ) rep_len( .lpobsL , ncoly),
      if ( .is.upper ) rep_len( .lpobsU , ncoly),
      avec)
    misc$link <- avec[interleave.VGAM(M, M1 = M1)]
    temp.names <- c(if ( .is.lower ) mynames3,
                    if ( .is.upper ) mynames4,
                    mynames1, mynames2)[
        interleave.VGAM(M, M1 = M1)]
    names(misc$link) <- temp.names

    misc$earg <- vector("list", M)
    names(misc$earg) <- temp.names
    for (ii in 1:ncoly) {
      misc$earg[[M1*ii - 1]] <-
        if ( .lss ) .escale else .eshape
      misc$earg[[M1*ii    ]] <-
        if ( .lss ) .eshape else .escale
      if ( .is.lower )
        misc$earg[[M1 * (ii - 1) + 1]] <- .epobsL 
      if ( .is.upper )
        misc$earg[[M1 * (ii - 1) + 1 + .is.lower ]] <-
           .epobsU
    }  # for ii



    misc$RegCondOK <- !regnotok  # Save this for later
  }),
  list( .lscale = lscale, .lshape = lshape,
        .escale = escale, .eshape = eshape,
        .scale.12 = scale.12,
        .is.lower = is.lower, .is.upper = is.upper,
        .scale.TF = scale.TF, .lss = lss ) )),
  loglikelihood = eval(substitute(function(mu, y,
     w, residuals = FALSE, eta, extra = NULL) {
    NOS <- extra$NOS; F <- FALSE; T <- TRUE
    M1 <- extra$M1; n <- nrow(eta)
    pobsL <- if ( .is.lower )
      eta2theta(eta[, M1*(0:(NOS-1))+1, drop = F],
                .lpobsL , .epobsL ) else numeric(n)
    pobsU <- if ( .is.upper )
      eta2theta(eta[, M1*(0:(NOS-1))+1 + .is.lower ,
                    drop = FALSE],
                .lpobsU , .epobsU ) else numeric(n) 
    Scale <- eta2theta(eta[, M1*(1:NOS) - 1, drop = F])
    Shape <- eta2theta(eta[, M1*(1:NOS)    , drop = F])
    if (!( .lss )) {
      tmp8 <- Shape
      Shape <- Scale
      Scale <- tmp8
    }

    if (residuals) stop("loglikelihood residuals not ",
                        "implemented yet") else {
      sum(c(w) * dgfweib(y, Shape, Scale, log = TRUE))
    }
  },
  list( .lscale = lscale, .lshape = lshape,
        .escale = escale, .eshape = eshape,
        .scale.12 = scale.12, .scale.TF = scale.TF,
        .is.lower = is.lower, .is.upper = is.upper,
        .lss = lss ) )),
  vfamily = c("gfweibull"),
  validparams = eval(substitute(function(eta, y,
    extra = NULL) {
    NOS <- extra$NOS; F <- FALSE; T <- TRUE
    M1 <- extra$M1; n <- nrow(eta)
    pobsL <- if ( .is.lower )
      eta2theta(eta[, M1*(0:(NOS-1))+1, drop = F],
                .lpobsL , .epobsL ) else numeric(n)
    pobsU <- if ( .is.upper )
      eta2theta(eta[, M1*(0:(NOS-1))+1 + .is.lower ,
                    drop = FALSE],
                .lpobsU , .epobsU ) else numeric(n) 
    Scale <- eta2theta(eta[, M1*(1:NOS) - 1, drop = F])
    Shape <- eta2theta(eta[, M1*(1:NOS)    , drop = F])
    if (!( .lss )) {
      tmp8 <- Shape
      Shape <- Scale
      Scale <- tmp8
    }


    okay1 <- all(is.finite(Scale)) && all(0 < Scale) &&
             all(is.finite(Shape)) && all(0 < Shape)
    okay1
  },
  list( .lscale = lscale, .lshape = lshape,
        .escale = escale, .eshape = eshape,
        .is.lower = is.lower, .is.upper = is.upper,
        .scale.12 = scale.12,
        .scale.TF = scale.TF, .lss = lss ) )),
  deriv = eval(substitute(expression({
    NOS <- extra$NOS; F <- FALSE; T <- TRUE
    M1 <- extra$M1; n <- nrow(eta)
    pobsL <- if ( .is.lower )
      eta2theta(eta[, M1*(0:(NOS-1))+1, drop = F],
                .lpobsL , .epobsL ) else numeric(n)
    pobsU <- if ( .is.upper )
      eta2theta(eta[, M1*(0:(NOS-1))+1 + .is.lower ,
                    drop = FALSE],
                .lpobsU , .epobsU ) else numeric(n) 
    Scale <- eta2theta(eta[, M1*(1:NOS) - 1, drop = F])
    Shape <- eta2theta(eta[, M1*(1:NOS)    , drop = F])
    if (!( .lss )) {
      tmp8 <- Shape
      Shape <- Scale
      Scale <- tmp8
    }

 print("in @deriv")

    oscale <- 1 / Scale ** (1 / Shape)
    oshape <- Shape




    J11 <- -1 / (Shape * Scale ** (1 + 1 / Shape))
    J12 <-  0
    J21 <- log(Scale) / ((Scale ** (1 / Shape)) *
           Shape ** 2)
    J22 <- 1


    dl.dshape <- 1 / oshape + log(y / oscale) -
        log(y / oscale) * (y / oscale) ** oshape
    dl.dscale <- (oshape / oscale) *
        (-1.0 + (y / oscale) ** oshape)
    dl.dscale <- dl.dscale * J11

    dshape.deta <- dtheta.deta(Shape, .lshape , .eshape )
    dscale.deta <- dtheta.deta(Scale, .lscale , .escale )

    myderiv <- if ( .lss )
        c(w) * cbind(dl.dscale * dscale.deta,
                     dl.dshape * dshape.deta) else
        c(w) * cbind(dl.dshape * dshape.deta,
                     dl.dscale * dscale.deta)
 print("head(myderiv)")
 print( head(myderiv) )
 stop("hi7")
    myderiv[, interleave.VGAM(M, M1 = M1)]
  }),
  list( .lscale = lscale, .lshape = lshape,
        .escale = escale, .eshape = eshape,
        .is.lower = is.lower, .is.upper = is.upper,
        .scale.12 = scale.12,
        .scale.TF = scale.TF, .lss = lss ) )),
  weight = eval(substitute(expression({
    EulerM <- -digamma(1.0)



    ned2l.dscale <- (oshape / oscale)^2
    ned2l.dshape <- (6 * (EulerM - 1)^2 + pi^2) / (
        6 * oshape^2)  # KK (2003)
    ned2l.dshapescale <- (EulerM - 1) / oscale



    Ned2l.dscale <- 
    ned2l.dscale * J11 ** 2
    Ned2l.dshape <-
    ned2l.dshape + ned2l.dscale * J21 ** 2 +
    2 * ned2l.dshapescale * J21
    Ned2l.dshapescale <- J11 * (
    ned2l.dshapescale + J21 * ned2l.dscale)



    wz <- if ( .lss )
        array(c(c(w) * Ned2l.dscale * dscale.deta^2,
                c(w) * Ned2l.dshape * dshape.deta^2,
                c(w) * Ned2l.dshapescale *
                       dscale.deta * dshape.deta),
              dim = c(n, M / M1, 3)) else
        array(c(c(w) * Ned2l.dshape * dshape.deta^2,
                c(w) * Ned2l.dscale * dscale.deta^2,
                c(w) * Ned2l.dshapescale *
                       dscale.deta * dshape.deta),
              dim = c(n, M / M1, 3))
    wz <- arwz2wz(wz, M = M, M1 = M1)
    wz
  }),
  list( .eshape = eshape, .lss = lss,
        .is.lower = is.lower, .is.upper = is.upper,
        .scale.12 = scale.12, .scale.TF = scale.TF ))))
}  # gfweibull























    moment.k.dnorm <- function(z, k = 0) {
      if (any(k < 0))
        stop("this function works only for 'k' >= 0")
      ans <- dnorm(z) * z^k
      ans[is.infinite(z)] <- 0
      ans
    }



    moment.millsratio2 <- function(zedd) {
      ans <- exp(2 * (log(abs(zedd)) +
                      dnorm(zedd, log = TRUE)) -
                 pnorm(zedd, log.p = TRUE))
      ans[is.infinite(zedd)] <- 0  # For zedd==\pm Inf
      ans
    }




    if (F && any(cenL)) {
      mumL <- Lowmat - mum
      temp21L <- mumL[cenL] / sdv[cenL]
      fred21 <- mills.ratio(temp21L)
      dl.dmu[cenL] <- -fred21 / sdv[cenL]
      dl.dsd[cenL] <-  fred21 * (-temp21L / sdv[cenL])
    }
    if (F && any(cenU)) {
      mumU <- Uppmat - mum
      temp21U <- mumU[cenU] / sdv[cenU]
      fred21 <- -mills.ratio(-temp21U)
      dl.dmu[cenU] <- -fred21 / sdv[cenU]  # Negated
      dl.dsd[cenU] <-  fred21 * (-temp21U / sdv[cenU])
    }





    if ( F && .stdTobit ) {
      wz  <- matrix(0.0, n, M + M - 1)  # 'tridiagonal'
      wz1 <- matrix(0.0, n, dimm(M1))
      ind1 <- iam(NA, NA, M = M1, both = T, diag = T)

      for (spp. in 1:ncoly) {
        zedd0 <- (mum[, spp.]) / sdv[, spp.]
        phivec  <- dnorm(zedd0)
        Phivec  <- pnorm(zedd0)
        phicPhi <- mills.ratio(-zedd0)

        wz1[, iam(1, 2, M = M1)] <- phivec *
              (1 + zedd0 * (zedd0 - phicPhi))


        wz1[, iam(1, 1, M = M1)] <- Phivec +
                           mills.ratio2(-zedd0) +
                           moment.k.dnorm(-zedd0, k = 1)
        wz1[, iam(2, 2, M = M1)] <- 2 * Phivec +
                   moment.k.dnorm(-zedd0, k = 2) *
                   mills.ratio(-zedd0) +
                   moment.k.dnorm(-zedd0, k = 1) +
                   moment.k.dnorm(-zedd0, k = 3)



        wz1 <- wz1 *
        dThetas.detas[, M1 * (spp. - 1) + ind1$row] *
        dThetas.detas[, M1 * (spp. - 1) + ind1$col]

      for (jay in 1:M1)
        for (kay in jay:M1) {
          cptr <- iam((spp. - 1) * M1 + jay,
                      (spp. - 1) * M1 + kay,
                      M = M)
          wz[, cptr] <- wz1[, iam(jay, kay, M = M1)]
        }
      }  # End of for (spp.) loop
}  # F && .stdTobit



if (F) {


      ned2l.dmumu <- Phivec.B - Phivec.A +
      moment.k.dnorm( A.i, k = 1) + mills.ratio2( A.i) +
      moment.k.dnorm(-B.i, k = 1) + mills.ratio2(-B.i)

      ned2l.dsdsd <-
            2 * (Phivec.B - Phivec.A) +
            3 * (moment.k.dnorm( A.i, k = 1) +
                 moment.k.dnorm(-B.i, k = 1)) -
            2 * moment.k.dnorm(-B.i, k = 1) +
                moment.k.dnorm(-B.i, k = 3) +
                moment.millsratio2(-B.i) -
            2 * moment.k.dnorm( A.i, k = 1) +
                moment.k.dnorm( A.i, k = 3) +
                moment.millsratio2( A.i)


      ned2l.dmusd <- phivec.A - phivec.B +
       moment.k.dnorm( A.i, k = 2) +
       moment.k.dnorm( A.i, k = 1) * mills.ratio( A.i) +
       moment.k.dnorm( B.i, k = 2) +
       moment.k.dnorm(-B.i, k = 1) * mills.ratio(-B.i)








}







































