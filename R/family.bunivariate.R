# 1998-2026 T. W. Yee, University of Auckland.




















 if (FALSE)
 alttobit <-
  function(Lower = 0,
           Upper = Inf,  # See the trick described below.
           lpobsL = "probitlink",
           lmds = "identitylink",  # mu div sigma
           lsd = "reciprocallink",
           lpobsU = "probitlink",
           imds = NULL,        isd = NULL,
           type.fitted = c("uncensored", "censored",
                           "mean.obs"),
           byrow.arg = FALSE,
           imethod = 1, zero = "sd") {







  if (is.character(lmds))
    lmds <- substitute(y9, list(y9 = lmds))
  lmds <- as.list(substitute(lmds))
  emu <- link2list(lmds)
  lmds <- attr(emu, "function.name")

  if (is.character(lsd))
    lsd <- substitute(y9, list(y9 = lsd))
  lsd <- as.list(substitute(lsd))
  esd <- link2list(lsd)
  lsd <- attr(esd, "function.name")



  if (!is.Numeric(imethod, length.arg = 1,
    integer.valued = TRUE, positive = TRUE) ||
    imethod > 3)
    stop("argument 'imethod' must be 1 or 2 or 3")
  if ( # length(Lower) != 1 || length(Upper) != 1 ||
      !is.numeric(Lower) ||
      !is.numeric(Upper) ||
      any(Lower >= Upper))
    stop("'Lower' and 'Upper' must be numeric and ",
         "satisfy Lower < Upper")


  if (mode(type.fitted) != "character" &&
      mode(type.fitted) != "name")
    type.fitted <- as.character(substitute(type.fitted))
  type.fitted <- match.arg(type.fitted,
                           c("uncensored", "censored",
                             "mean.obs"))[1]


  stdTobit <- all(Lower == 0.0) &&
              all(is.infinite(Upper)) &&
              all(lmds == "identitylink")


  new("vglmff",
  blurb = c("Tobit model (censored normal)\n\n",
            "Links:    ",
            namesof("mu", lmds, emu, tag = TRUE), "; ",
            namesof("sd", lsd,  esd, tag = TRUE), "\n",
            "Mean:                 mu", "\n",
            "Conditional variance: sd^2"),
  constraints = eval(substitute(expression({

    constraints <-
      cm.zero.VGAM(constraints, x = x, .zero , M = M,
                   predictors.names = predictors.names,
                   M1 = 2)

  }),
  list( .zero = zero ))),

  infos = eval(substitute(function(...) {
    list(M1 = 2,
         Q1 = 1,
         type.fitted = .type.fitted ,
         zero = .zero ,
         multiple.responses = TRUE,
         parameters.names = c("mu", "sd"),
         byrow.arg = .byrow.arg ,
         stdTobit = .stdTobit ,
         expected = TRUE )
  },
  list( .zero = zero,
        .byrow.arg = byrow.arg,
        .stdTobit = stdTobit,
        .type.fitted = type.fitted ))),

  initialize = eval(substitute(expression({
    M1 <- 2


    temp5 <-
    w.y.check(w = w, y = y,
              ncol.w.max = Inf,
              ncol.y.max = Inf,
              out.wy = TRUE,
              maximize = TRUE)
    w <- temp5$w
    y <- temp5$y



    ncoly <- ncol(y)
    M <- M1 * ncoly

    Lowmat <- matrix( .Lower , n, ncoly, byr= .byrow.arg )
    Uppmat <- matrix( .Upper , n, ncoly, byr= .byrow.arg )

    extra$type.fitted <- .type.fitted
    extra$colnames.y  <- colnames(y)
    extra$censoredL <- (y <= Lowmat)
    extra$censoredU <- (y >= Uppmat)
    if (any(matTF <- (y < Lowmat))) {
      warning("replacing y values < 'Lower' by 'Lower'")
      y[matTF] <- Lowmat[matTF]
    }
    if (any(matTF <- (y > Uppmat))) {
      warning("replacing y values > 'Upper' by 'Upper'")
      y[matTF] <- Uppmat[matTF]
    }

    temp1.names <- param.names("mu", ncoly, skip1 = TRUE)
    temp2.names <- param.names("sd", ncoly, skip1 = TRUE)
    predictors.names <-
      c(namesof(temp1.names, .lmds , .emu , tag = FALSE),
        namesof(temp2.names, .lsd , .esd , tag = FALSE))
    predictors.names <-
        predictors.names[interleave.VGAM(M, M1 = M1)]


    if (!length(etastart)) {
      anyc <- cbind(extra$censoredL | extra$censoredU)
      i11 <- if ( .imethod == 1) anyc else
             matrix(FALSE, n, 1)  # can be all data

      mu.init <-
      sd.init <- matrix(0.0, n, ncoly)
      for (jay in 1:ncol(y)) {
        if ( .imethod >  2) {
          mu.init[, jay] <-
              (y[, jay] + weighted.mean(y[, jay],
                                        w[, jay])) / 2
          sd.init[, jay] <-
              pmax(weighted.mean((y[, jay] -
                                  mu.init[, jay])^2,
                                w[, jay])^0.5, 0.001)
        } else {  # .imethod <= 2

          use.i11 <- i11[, jay]

          if (sum(!use.i11) < ncol(x)) {
            use.i11 <- rep_len(FALSE, n)
          }
          mylm <- lm.wfit(x = x[!use.i11,, drop = FALSE],
                          y = y[!use.i11, jay],
                          w = w[!use.i11, jay])



          sd.init[, jay] <-
            sqrt( sum(w[!use.i11, jay] * mylm$resid^2)
                  / mylm$df.residual ) * 1.5
          mu.init[!use.i11, jay] <- mylm$fitted.values
          if (any(anyc[, jay]))
            mu.init[anyc[, jay], jay] <-
                  x[anyc[, jay],, drop = FALSE] %*%
                                         mylm$coeff
        }  # .imethod <= 2
      }  # for (jay in 1:ncol(y))

      if (length( .Imu ))
        mu.init <- matrix( .Imu , n, ncoly,
                            byrow = .byrow.arg )
      if (length( .isd ))
        sd.init <- matrix( .isd , n, ncoly,
                            byrow = .byrow.arg )

      etastart <- cbind(theta2eta(mu.init, .lmds , .emu ),
                        theta2eta(sd.init, .lsd , .esd ))

      etastart <- etastart[, interleave.VGAM(M, M1 = M1),
                           drop = FALSE]
    }   # if (!length(etastart))
  }),
  list( .Lower = Lower, .Upper = Upper,
        .lmds = lmds, .lsd = lsd,
        .emu = emu, .esd = esd,
        .Imu = imds, .isd = isd,
        .type.fitted = type.fitted,
        .stdTobit = stdTobit,
        .byrow.arg = byrow.arg,
        .imethod = imethod ))),
  linkinv = eval(substitute(function(eta, extra = NULL) {
    M1 <- 2
    NOS <- ncoly <- ncol(eta) / M1
    mum <- eta2theta(eta[, M1 * (1:ncoly) - 1, drop = FALSE],
                     .lmds , earg = .emu )
    mum <- label.cols.y(mum, colnames.y = extra$colnames.y,
                        NOS = NOS)

    type.fitted <-
      if (length(extra$type.fitted)) {
        extra$type.fitted
      } else {
        warning("cannot find 'type.fitted'. Returning 'uncensored'.")
        "uncensored"
      }

    type.fitted <- match.arg(type.fitted,
                             c("uncensored", "censored",
                               "mean.obs"))[1]

    if (type.fitted == "uncensored")
      return(mum)

    Lowmat <- matrix( .Lower , nrow(eta), ncol = ncoly,
                      byrow = .byrow.arg )
    Uppmat <- matrix( .Upper , nrow(eta), ncol = ncoly,
                      byrow = .byrow.arg )
    if ( type.fitted == "censored") {
      mum[mum < Lowmat] <- Lowmat[mum < Lowmat]
      mum[mum > Uppmat] <- Uppmat[mum > Uppmat]
      return(mum)
    } else {
      sdm <- eta2theta(eta[, M1 * (1:ncoly) - 0,
                           drop = FALSE],
                       .lsd , earg = .esd )
      zeddL <- (Lowmat - mum) / sdm
      zeddU <- (Uppmat - mum) / sdm
      Phi.L <- pnorm(zeddL)
      phi.L <- dnorm(zeddL)
      Phi.U <- pnorm(zeddU)
      phi.U <- dnorm(zeddU)

      mum * (Phi.U - Phi.L) +
      sdm * (phi.L - phi.U) +
      ifelse(is.infinite(Lowmat), 0, Lowmat * Phi.U ) +
      ifelse(is.infinite(Uppmat), 0, Uppmat * (1 - Phi.U))
    }
  },
  list( .lmds = lmds, .lsd = lsd,
        .emu = emu, .esd = esd,
        .byrow.arg = byrow.arg,
        .Lower = Lower, .Upper = Upper ))),
  last = eval(substitute(expression({

    temp0303 <- c(rep_len( .lmds , ncoly),
                  rep_len( .lsd , ncoly))
    names(temp0303) <-
        c(param.names("mu", ncoly, skip1 = TRUE),
          param.names("sd", ncoly, skip1 = TRUE))
    temp0303 <- temp0303[interleave.VGAM(M, M1 = M1)]
    misc$link <- temp0303  # Already named

    misc$earg <- vector("list", M)
    names(misc$earg) <- names(misc$link)
    for (ii in 1:ncoly) {
      misc$earg[[M1*ii-1]] <- .emu
      misc$earg[[M1*ii  ]] <- .esd
    }

    misc$imethod <- .imethod
    misc$M1 <- M1
    misc$stdTobit <- .stdTobit
    misc$Lower <- Lowmat
    misc$Upper <- Uppmat


  }),
  list( .lmds = lmds, .lsd = lsd,
        .emu = emu, .esd = esd,
        .imethod = imethod,
        .stdTobit = stdTobit,
        .Lower = Lower,
        .Upper = Upper ))),
  loglikelihood = eval(substitute(
    function(mu, y, w, residuals = FALSE, eta,
             extra = NULL,
             summation = TRUE) {
    M1 <- 2
    y <- cbind(y)
    ncoly <- ncol(y)

    cenL <- extra$censoredL
    cenU <- extra$censoredU
    cen0 <- !cenL & !cenU  # uncensored obsns
    Lowmat <- matrix( .Lower , nr = nrow(eta), nc = ncoly,
                      byrow = .byrow.arg )
    Uppmat <- matrix( .Upper , nr = nrow(eta), nc = ncoly,
                      byrow = .byrow.arg )


    mum <- eta2theta(eta[, M1*(1:ncoly)-1, drop = FALSE],
                     .lmds , earg = .emu )
    sdm <- eta2theta(eta[, M1*(1:ncoly)-0, drop = FALSE],
                     .lsd , earg = .esd )

    ell0 <- dnorm(     y[cen0], mum[cen0], sd = sdm[cen0],
                  log = TRUE)
    ellL <- pnorm(Lowmat[cenL], mum[cenL], sd = sdm[cenL],
                  log.p = TRUE, lower.tail = TRUE)
    ellU <- pnorm(Uppmat[cenU], mum[cenU], sd = sdm[cenU],
                  log.p = TRUE, lower.tail = FALSE)

    wmat <- matrix(w, nrow = nrow(eta), ncol = ncoly)
    if (residuals) {
      stop("loglikelihood residuals not implemented yet")
    } else {
      ll.elts <- y  # Right dimension only
      ll.elts[cen0] <- wmat[cen0] * ell0
      ll.elts[cenL] <- wmat[cenL] * ellL
      ll.elts[cenU] <- wmat[cenU] * ellU
      if (summation) {
        sum(ll.elts)
      } else {
        ll.elts
      }
    }
  },
  list( .lmds = lmds, .lsd = lsd,
        .emu = emu, .esd = esd,
         .byrow.arg = byrow.arg,
         .Lower = Lower, .Upper = Upper ))),

  vfamily = c("alttobit", "VGAMcategorical"),  #4 margeff
  validparams = eval(substitute(function(eta, y, extra = NULL) {
    M1 <- 2
    ncoly <- NCOL(y)
    mum <- eta2theta(eta[, M1*(1:ncoly)-1, drop = FALSE],
                     .lmds , earg = .emu )
    sdm <- eta2theta(eta[, M1*(1:ncoly)-0, drop = FALSE],
                     .lsd , earg = .esd )
    okay1 <- all(is.finite(mum)) &&
             all(is.finite(sdm)) && all(0 < sdm)
    okay1
  },
  list( .lmds = lmds, .lsd = lsd,
        .emu = emu, .esd = esd,
        .byrow.arg = byrow.arg,
        .Lower = Lower, .Upper = Upper ))),


  deriv = eval(substitute(expression({
    M1 <- 2
    y <- cbind(y)
    ncoly <- ncol(y)


moment.k.dnorm <- function(z, k = 0) {
  if (any(k < 0))
    stop("this function works only for non-negative 'k'")
  ans <- dnorm(z) * z^k
  ans[is.infinite(z)] <- 0
  ans
}



moment.millsratio2 <- function(zedd) {
  ans <- exp(2 * (log(abs(zedd)) +
             dnorm(zedd, log = TRUE)) -
             pnorm(zedd, log = TRUE))
  ans[is.infinite(zedd)] <- 0  # For zedd == Inf and -Inf
  ans
}



    Lowmat <- matrix( .Lower , nrow = nrow(eta),
                      ncol = ncoly,
                      byrow = .byrow.arg )
    Uppmat <- matrix( .Upper , nrow = nrow(eta),
                      ncol = ncoly,
                      byrow = .byrow.arg )

    cenL <- extra$censoredL
    cenU <- extra$censoredU
    cen0 <- !cenL & !cenU  # uncensored obsns

    mum <- eta2theta(eta[, M1*(1:ncoly)-1, drop = FALSE],
                     .lmds , earg = .emu )
    sdm <- eta2theta(eta[, M1*(1:ncoly)-0, drop = FALSE],
                     .lsd , earg = .esd )

    zedd <- (y - mum) / sdm
    dl.dmu <- zedd / sdm
    dl.dsd <- (zedd^2 - 1) / sdm

    dmu.deta <- dtheta.deta(mum, .lmds , earg = .emu )
    dsd.deta <- dtheta.deta(sdm, .lsd , earg = .esd )

    if (any(cenL)) {
      mumL <- Lowmat - mum
      temp21L <- mumL[cenL] / sdm[cenL]
      fred21 <- mills.ratio(temp21L)
      dl.dmu[cenL] <- -fred21 / sdm[cenL]
      dl.dsd[cenL] <-  fred21 * (-temp21L / sdm[cenL])
    }
    if (any(cenU)) {
      mumU <- Uppmat - mum
      temp21U <- mumU[cenU] / sdm[cenU]
      fred21 <- -mills.ratio(-temp21U)
      dl.dmu[cenU] <- -fred21 / sdm[cenU]  # Negated
      dl.dsd[cenU] <-  fred21 * (-temp21U / sdm[cenU])
    }

    dthetas.detas <- cbind(dmu.deta, dsd.deta)
    dThetas.detas <- dthetas.detas[, interleave.VGAM(M, M1 = M1)]

    myderiv <- cbind(c(w) * dl.dmu,
                     c(w) * dl.dsd) * dthetas.detas
    myderiv[, interleave.VGAM(M, M1 = M1)]
  }),
  list( .lmds = lmds, .lsd = lsd,
        .emu = emu, .esd = esd,
        .byrow.arg = byrow.arg,
        .Lower = Lower, .Upper = Upper ))),
  weight = eval(substitute(expression({


    v.large <-  3.5
    v.small <- -5.0  # pnorm(-5) == 3e-07

    v.large <-  5.5; T <- TRUE
    v.small <- -6.5  # pnorm(-5) == 3e-07

    if ( .stdTobit ) {
      wz  <- matrix(0.0, n, M + M - 1)  # 'tridiagonal'
      wz1 <- matrix(0.0, n, dimm(M1))
      ind1 <- iam(NA, NA, M = M1, both = T, diag = T)

      for (spp. in 1:ncoly) {
        zedd0 <- (            mum[, spp.]) / sdm[, spp.]
        phivec  <- dnorm(zedd0)
        Phivec  <- pnorm(zedd0)
        phicPhi <- mills.ratio(-zedd0)

        wz1[, iam(1, 2, M = M1)] <- phivec * (1 + zedd0 *
                                    (zedd0 - phicPhi))


        wz1[, iam(1, 1, M = M1)] <-
          Phivec + mills.ratio2(-zedd0) +
          moment.k.dnorm(-zedd0, k = 1)
        wz1[, iam(2, 2, M = M1)] <-
          2 * Phivec + moment.k.dnorm(-zedd0, k = 2) *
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

    } else {  # Not a standard Tobit model ,,,,,,



      A.i <- (Lowmat - mum) / sdm
      B.i <- (Uppmat - mum) / sdm
      phivec.A  <- dnorm(A.i)
      phivec.B  <- dnorm(B.i)
      Phivec.A  <- pnorm(A.i)
      Phivec.B  <- pnorm(B.i)
      Phivec.BB <- pnorm(-B.i)
      phiPhi.A  <- mills.ratio( A.i)
      phicPhi.B <- mills.ratio(-B.i)


      ned2l.dmumu <- Phivec.B - Phivec.A +
        moment.k.dnorm( A.i, k = 1) + mills.ratio2( A.i) +
        moment.k.dnorm(-B.i, k = 1) + mills.ratio2(-B.i)
      ned2l.dsdsd <- 2 * (Phivec.B - Phivec.A) +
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
           moment.k.dnorm( A.i, k = 1) *
           mills.ratio( A.i) +
           moment.k.dnorm( B.i, k = 2) +
           moment.k.dnorm(-B.i, k = 1) *
           mills.ratio(-B.i)



      if (TRUE && any(index1 <- (A.i < v.small))) {
        ned2l.dmusd[index1] <- 0
      }
      if (TRUE && any(index1 <- (B.i > v.large))) {
        ned2l.dmusd[index1] <- 0
      }

      wz <- array(c(ned2l.dmumu * dmu.deta^2,
                    ned2l.dsdsd * dsd.deta^2,
                    ned2l.dmusd * dmu.deta * dsd.deta),
                    dim = c(n, M / M1, 3))
      wz <- arwz2wz(wz, M = M, M1 = M1)


    }  # Not a standard Tobit model

    w.wz.merge(w = w / sdm^2, wz = wz, n = n,
               M = M, ndepy = ncoly)
  }),
  list( .lmds = lmds, .lsd = lsd,
        .Lower = Lower, .Upper = Upper,
        .stdTobit = stdTobit ))))
}  # End of alttobit()
















 zetainv <- function(y) {

  ans <- rep_len(0, length(y))

  lowsup <- 1
  lo <- rep_len(lowsup - 0.0, length(y))
  hi <- lo
  dont.iterate <- is.infinite(y) | is.na(y) | y <= 1
  done <- dont.iterate
  while (!all(done)) {
    lo[!done] <- hi[!done]  # Decreasing, so comment out
    hi[!done] <- 1.5 * hi[!done] + 0.5  # Slowly increase
    done[!done] <- y[!done] > zeta(hi[!done])
  }


  foo <- function(q, y) zeta(q) - y

  lhs <- dont.iterate    # | (zeta(lo) <= y)
  if (any(!lhs))
    ans[!lhs] <-
    bisection.basic(foo, lo[!lhs], hi[!lhs],
                    tol = 1e-12,
                    y = y[!lhs])

  ans[y <  1] <- NaN
  ans[y == 1] <- Inf
  ans[is.infinite(y) & y > 0] <- 1    #+Inf
  ans[is.infinite(y) & y < 0] <- NaN  #-Inf
  ans[is.na(y)] <- NA
  ans[is.nan(y)] <- NaN
  ans
}  # zetainv














 dgensh <-
  function(x, shape,
           location = 0, scale = 1,
           tol0 = 1e-4,
           log = FALSE) {
  if (!isFALSE(log.arg <- log) && !isTRUE(log))
    stop("bad input for argument 'log'")
  rm(log)

  L <- max(length(x), length(location),
           length(scale), length(shape))
  if (length(x)        < L) x        <- rep_len(x,        L)
  if (length(location) < L) location <- rep_len(location, L)
  if (length(scale)    < L) scale    <- rep_len(scale,    L)
  if (length(shape)    < L) shape    <- rep_len(shape,    L)
  z <- (x - location) / scale

  bad0 <- !is.finite(location) |
          !is.finite(scale) |
          !is.finite(shape) |
          scale <= 0 | shape <= -pi
  bad <- bad0 | !is.finite(x)
  c2 <- c1 <- aa <-
  logpdf <- x + shape + scale + location
 
  if (any(!bad)) {
    ind1 <- !bad & shape <= 0  # ,,,,,,,,,,,
    sintt <- ifelse(abs(shape[ind1]) < tol0,
                    rep(1, sum(ind1)),  # limit
                    sin(shape[ind1]) / shape[ind1])
    aa[ind1] <- cos(shape[ind1])
    c2[ind1] <- sqrt((pi^2 - shape[ind1]^2) / 3)
    c1[ind1] <- c2[ind1] * sintt
    ind2 <- !bad & shape > 0  # ,,,,,,,,,,,
    sinhtt <- ifelse(abs(shape[ind2]) < tol0,
                 rep(1, sum(ind2)),  # limit
                 sinh(shape[ind2]) / shape[ind2])
    aa[ind2] <- cosh(shape[ind2])
    c2[ind2] <- sqrt((pi^2 + shape[ind2]^2) / 3)
    c1[ind2] <- c2[ind2] * sinhtt
    logpdf[!bad] <-
       -log(exp( c2[!bad] * z[!bad]) +
            2 * aa[!bad] +
            exp(-c2[!bad] * z[!bad])) +
        log(c1[!bad]) - log(scale[!bad])
  }  # any(!bad)
  
  logpdf[!bad0 & is.infinite(x)] <- log(0)
  logpdf[ bad0] <- NaN
  if (log.arg) logpdf else exp(logpdf)
}  # dgensh




 pgensh <-
  function(q, shape,
           location = 0, scale = 1,
           tol0 = 1e-4,
           lower.tail = TRUE) {
  if (!isFALSE(lower.tail) && !isTRUE(lower.tail))
    stop("bad input for argument 'lower.tail'")

  L <- max(length(q), length(location),
           length(scale), length(shape))
  if (length(q)        < L) q        <- rep_len(q,        L)
  if (length(location) < L) location <- rep_len(location, L)
  if (length(scale)    < L) scale    <- rep_len(scale,    L)
  if (length(shape)    < L) shape    <- rep_len(shape,    L)
  z <- (q - location) / scale

  bad0 <- !is.finite(location) |
          !is.finite(scale) |
          !is.finite(shape) |
          scale <= 0 | shape <= -pi
  bad <- bad0 | !is.finite(q)
  c2 <-   # c1 <- aa <-
  ans <- z + shape + scale + location

  if (any(!bad)) {
    ind1 <- !bad & shape <= -tol0 &
                   -pi < shape  # ,,,,,,,,,,,
    if (any(ind1)) {
      c2[ind1] <- sqrt((pi^2 - shape[ind1]^2) / 3)
      tmp3a <- -(exp(c2[ind1] * z[ind1]) +
                 cos(shape[ind1])) / (
                 sin(shape[ind1]))
      tmp3a <- atan(1 / tmp3a)
      ans[ind1] <- 1 + tmp3a / shape[ind1]
      if (any(shape[ind1] < -pi / 2)) {
        tmp3b <- -(exp(c2[ind1] * abs(z[ind1])) +
                   cos(shape[ind1])) / (
                   sin(shape[ind1]))
        tmp3b <- atan(1 / tmp3b)
        ans3b <- 1 + tmp3b / shape[ind1]
      }  # any(shape[ind1] < -pi / 2)
      ans[ind1] <-
        ifelse(shape[ind1] < -pi / 2,
               ifelse(z[ind1] < 0, 
                      1 - ans3b, # Fix
                      ans[ind1]),
               ans[ind1])
    }  # any(ind1)
    ind2 <- !bad & tol0 <= shape  # ,,,,,,,,,,,
    acoth <- function(x)
        0.5 * log((-1 - x) / (1 - x))
    c2[ind2] <- sqrt((pi^2 + shape[ind2]^2) / 3)
    ans[ind2] <- 1 - acoth( (exp(c2[ind2] *
                                  z[ind2]) +
          cosh(shape[ind2])) / sinh(shape[ind2])
          ) / shape[ind2]
    ind3 <- !bad & abs(shape) <= tol0  # ,,,,,,,
    ans[ind3] <- logitlink(pi * z[ind3] / sqrt(3),
                           inverse = TRUE)
  }  # any(!bad)
  ans[!bad0 & is.infinite(q) & q > 0] <- 1
  ans[!bad0 & is.infinite(q) & q < 0] <- 0
  ans[ bad0] <- NaN
  if (lower.tail) ans else 1 - ans
}  # pgensh
  
  



 qgensh <-
  function(p, shape,
           location = 0, scale = 1,
           tol0 = 1e-4) {
  L <- max(length(p), length(location),
           length(scale), length(shape))
  if (length(p)        < L) p        <- rep_len(p,        L)
  if (length(location) < L) location <- rep_len(location, L)
  if (length(scale)    < L) scale    <- rep_len(scale,    L)
  if (length(shape)    < L) shape    <- rep_len(shape,    L)

  bad0 <- !is.finite(location) |
          !is.finite(scale) |
          !is.finite(shape) |
          scale <= 0 | shape <= -pi
  bad <- bad0 | !is.finite(p) | p <= 0 | 1 <= p
  c2 <-    # c1 <- aa <-
  ans <- p + shape + scale + location


  if (any(!bad)) {
    ind1 <- !bad & shape <= -tol0 &
                   -pi < shape  # ,,,,,,,,,,,
    c2[ind1] <- sqrt((pi^2 - shape[ind1]^2) / 3)
    ans[ind1] <- log(sin(shape[ind1] * p[ind1])
    / sin(shape[ind1] * (1 - p[ind1]))) / c2[ind1]
    ind2 <- !bad & tol0 <= shape  # ,,,,,,,,,,,
    c2[ind2] <- sqrt((pi^2 + shape[ind2]^2) / 3)
    ans[ind2] <- log(sinh(shape[ind2] * p[ind2])
    / sinh(shape[ind2] * (1 - p[ind2]))) / c2[ind2]
    ind3 <- !bad & abs(shape) <= tol0  # ,,,,,,,
    ans[ind3] <- logitlink(p[ind3]) * sqrt(3) / pi

    ans[!bad] <- location[!bad] +
                 scale[!bad] * ans[!bad]
  }  # any(!bad)

  ans[!bad0 & !is.na(p) & p == 0] <- -Inf
  ans[!bad0 & !is.na(p) & p == 1] <- Inf
  ans[!bad0 & !is.na(p) & p <  0] <- NaN
  ans[!bad0 & !is.na(p) & p >  1] <- NaN
  ans[ bad0] <- NaN
  ans
}  # qgensh
  
  

rgensh <-
  function(n, shape,
           location = 0, scale = 1,
           tol0 = 1e-04) {

  use.n <- if ((length.n <- length(n)) > 1)
             length.n else n
  qgensh(runif(use.n), shape = shape,
         location = location, scale = scale,
         tol0 = tol0)         
}  # rgensh











 gensh <-
  function(shape,
           llocation = "identitylink",
           lscale = "loglink",
           zero = "scale",
           ilocation = NULL, iscale = NULL,
           imethod = 1,
           glocation.mux = exp((-4:4)/2),
           gscale.mux = exp((-4:4)/2),
           probs.y = 0.3,
           tol0 = 1e-4) {

  if (!is.Numeric(shape, length.arg = 1) ||
      shape < -pi)
    stop("bad input for argument 'shape'")
  if (length(iscale) &&
     !is.Numeric(iscale, positive = TRUE))
    stop("bad input for argument 'iscale'")


  if (is.character(llocation))
    llocation <- substitute(y9, list(y9 = llocation))
  llocat <- as.list(substitute(llocation))
  elocat <- link2list(llocat)
  llocat <- attr(elocat, "function.name")
  ilocat <- ilocation

  if (is.character(lscale))
    lscale <- substitute(y9, list(y9 = lscale))
  lscale <- as.list(substitute(lscale))
  escale <- link2list(lscale)
  lscale <- attr(escale, "function.name")



  new("vglmff",
  blurb = c("Generalized secant hyperbolic ",
        "distribution (Vaughan, 2002)\n",
        "f(y; aa, b, shape) = (c1/b) ",
        "/ (exp(c2*z) + 2*aa + exp(-c2*",
        "z)),", "\n",
        "z = (y - a) / b,\n",
   "aa = cos(shape) or cosh(shape),\n",
   "c1 = c2 * sin(shape) / shape or ",
        "c2 * sinh(shape) / shape,\n",
   "c2 = sqrt((pi^2 - shape^2) / 3) or ",
        "sqrt((pi^2 + shape^2) / 3),\n",
   "location = a, scale = b > 0, shape > -pi\n\n",
            "Links:    ",
       namesof("location", llocat, elocat), ", ",
       namesof("scale",    lscale, escale),
       "\n"),
  constraints = eval(substitute(expression({
    constraints <- cm.zero.VGAM(constraints,
             x = x, .zero , M = M, M1 = 2,
             predictors.names = predictors.names)
  }), list( .zero = zero ))),

  infos = eval(substitute(function(...) {
    list(M1 = 2,
         Q1 = 1,
         dpqrfun = "gensh",
         expected = TRUE,
         multipleResponses = TRUE,
         parameters.names = c("location", "scale"),
         imethod = .imethod ,
         llocation  = .llocat ,
         lscale     = .lscale ,
         shape      = .shape ,
         zero = .zero )
  }, list( .zero = zero,
           .imethod = imethod ,
           .llocat  = llocat ,
           .lscale  = lscale ,
           .shape   = shape ))),

  initialize = eval(substitute(expression({
    M1 <- 2; T <- TRUE
    Q1 <- 1

    temp5 <-
    w.y.check(w = w, y = y,
              Is.positive.y = FALSE,
              Is.integer.y = FALSE,
              ncol.w.max = Inf,
              ncol.y.max = Inf,
              out.wy = TRUE,
              colsyperw = 1,
              maximize = TRUE)
    w <- temp5$w
    y <- temp5$y


    NOS <- ncoly <- ncol(y)  # Number of species
    M <- M1 * ncoly


    tm1 <- param.names("location", NOS, skip1 = T)
    tm2 <- param.names("scale",    NOS, skip1 = T)
    predictors.names <-
      c(namesof(tm1, .llocat , .elocat ,
                tag = FALSE),
        namesof(tm2, .lscale , .escale ,
                tag = FALSE))
    predictors.names <-
    predictors.names[interleave.VGAM(M, M1 = M1)]



    if (!length(etastart)) {
      lo.init <-
      sc.init <- matrix(NA_real_, n, NOS)
      if (length( .ilocat ))
      lo.init <- matrix( .ilocat , n, NOS, by = T)
      if (length( .iscale ))
      sc.init <- matrix( .iscale , n, NOS, by = T)

      for (spp. in 1:NOS) {  # For each 'y_spp.':
        yvec <- y[, spp.]
        wvec <- w[, spp.]
        mu.init <- switch( .imethod ,
           weighted.mean(yvec, w = wvec),
           median(yvec),  # More reliable?
           quantile(yvec, prob = .probs.y ),
           stop("argument 'imethod' unmatched"))

          glocat  <- .glocat.mux * mu.init
          gscale  <- .gscale.mux * abs(mu.init)
   if (length( .ilocat ))
     glocat  <- rep_len( .ilocat , NOS)
   if (length( .iscale ))
     gscale  <- rep_len( .iscale , NOS)


    ll.gensh <- function(scaleval, locn,
      x = x, y = y, w = w, extraargs) {
      ans <- sum(c(w) * dgensh(y,
                        scale = scaleval,
                        locat = locn,
                        shape = extraargs$shape,
                        log = TRUE))
      ans
    }
    try.this <-
      grid.search2(gscale, glocat,
          objfun = ll.gensh,
          y = yvec, w = wvec,
          extraargs = list(shape = .shape ),
          ret.objfun = TRUE)  # Last val is \ell

      sc.init[, spp.] <- try.this["Value1" ]
      lo.init[, spp.] <- try.this["Value2" ]


      }  # End of for (spp. ...)


  etastart <-
    cbind(theta2eta(lo.init, .llocat , .elocat ),
          theta2eta(sc.init, .lscale , .escale ))
  etastart <- etastart[, interleave.VGAM(M,
                                         M1 = M1)]
    }
  }),
  list( .llocat = llocat, .lscale = lscale,
        .elocat = elocat, .escale = escale,
        .ilocat = ilocat, .iscale = iscale,
        .imethod = imethod ,
        .glocat.mux = glocation.mux,
        .gscale.mux = gscale.mux,
        .shape      = shape,
        .probs.y = probs.y
        ))),
  linkinv = eval(substitute(
    function(eta, extra = NULL) {
      eta2theta(eta[, c(TRUE, FALSE)],
                .llocat , .elocat )
    },
  list( .llocat = llocat, .lscale = lscale,
        .elocat = elocat, .escale = escale ))),
  last = eval(substitute(expression({
    tmp34 <- c(rep_len( .llocat , NOS),
               rep_len( .lscale , NOS))
    names(tmp34) <- c(tm1, tm2)
    tmp34 <- tmp34[interleave.VGAM(M, M1 = M1)]
    misc$link <- tmp34  # Already named

    misc$earg <- vector("list", M)
    names(misc$earg) <- names(misc$link)
    for (ii in 1:NOS) {
      misc$earg[[M1*ii-1]] <- ( .elocat )
      misc$earg[[M1*ii  ]] <- ( .escale )
    }
  }),
  list( .llocat = llocat, .lscale = lscale,
        .elocat = elocat, .escale = escale,
        .shape  = shape))),
  loglikelihood = eval(substitute(
    function(mu, y, w, residuals = FALSE, eta,
             extra = NULL, summation = TRUE) {
    TF1 <- c(TRUE, FALSE)
    TF2 <- c(FALSE, TRUE)
    a <- eta2theta(eta[, TF1], .llocat , .elocat )
    b <- eta2theta(eta[, TF2], .lscale , .escale )
    if (residuals) {
      stop("loglikelihood resids not implemented")
    } else {
      ll.elts <-
        c(w) * dgensh(y, loc = a, scale = b,
                      shape = .shape , log = TRUE)
      if (summation) {
        sum(ll.elts)
      } else {
        ll.elts
      }
    }
  },
  list( .llocat = llocat, .lscale = lscale,
        .shape = shape,
        .elocat = elocat, .escale = escale))),
  vfamily = c("gensh"),
  validparams = eval(substitute(
      function(eta, y, extra = NULL) {
    TF1 <- c(TRUE, FALSE)
    TF2 <- c(FALSE, TRUE)
    aa <- eta2theta(eta[, TF1], .llocat , .elocat )
    bb <- eta2theta(eta[, TF2], .lscale , .escale )
    kk <- c( .shape )
    okay1 <- 
        all(is.finite(bb)) && all(0 < bb) &&
        all(is.finite(aa))  # &&
    okay1
  },
  list( .llocat = llocat, .lscale = lscale,
        .shape  = shape,
        .elocat = elocat, .escale = escale))),




  deriv = eval(substitute(expression({
    M1 <- 2
    NOS <- M / M1
    TF1 <- c(TRUE, FALSE)
    TF2 <- c(FALSE, TRUE)
    locat <- eta2theta(eta[, TF1, drop = FALSE],
                       .llocat , .elocat )
    Scale <- eta2theta(eta[, TF2, drop = FALSE],
                       .lscale , .escale )
    shape <- c( .shape )
    zedd <- as.matrix((y - locat) / Scale)

    ind1 <- shape <= 0  # ,,,,,,,,,,,
    if (ind1) {
      sintt <- ifelse(abs(shape) < .tol0 ,
                      1,  # limit
                      sin(shape) / shape)
      aa <- cos(shape)
      c2 <- sqrt((pi^2 - shape^2) / 3)
      c1 <- c2 * sintt
    } else {
      sinhtt <- ifelse(abs(shape) < .tol0 ,
                       1,  # limit
                       sinh(shape) / shape)
      aa <- cosh(shape)
      c2 <- sqrt((pi^2 + shape^2) / 3)
      c1 <- c2 * sinhtt
    }


    dl.dzedd <-
        -c2 * (exp( c2 * zedd)  -
               exp(-c2 * zedd)) / (
       exp( c2 * zedd) + 2 * aa +
       exp(-c2 * zedd))
    dz.dlocat <-    -1 / Scale
    dz.dscale <- -zedd / Scale
    dl.dlocat <- dl.dzedd * dz.dlocat
    dl.dscale <- -1 / Scale + dl.dzedd * dz.dscale

    dlocat.deta <- dtheta.deta(locat, .llocat ,
                               .elocat )
    dscale.deta <- dtheta.deta(Scale, .lscale ,
                               .escale )

    myderiv <-
      c(w) * cbind(dl.dlocat * dlocat.deta,
                   dl.dscale * dscale.deta)
    myderiv[, interleave.VGAM(M, M1 = M1)]
  }),
  list( .llocat = llocat, .lscale = lscale,
        .elocat = elocat, .escale = escale,
        .shape  = shape,  .tol0   = tol0))),
  weight = eval(substitute(expression({

    if (ind1) {
     ned2l.dlocat2 <-  c2^2 * (
        shape - sin(shape) * cos(shape)) / (
        2 * Scale^2 * shape * (sin(shape))^2)
      ned2l.dscale2 <-
        ((pi^2 - shape^2) / (sin(shape))^2 -
        ((pi^2 - 3 * shape^2) * cos(shape)) / (
         shape * sin(shape))) / ( 6 * Scale^2)
    } else {
      ned2l.dlocat2 <- -c2^2 * (
        shape - sinh(shape) * cosh(shape)) / (
        2 * Scale^2 * shape * (sinh(shape))^2)
      ned2l.dscale2 <-
        ((pi^2 + shape^2) / (sinh(shape))^2 -
        ((pi^2 + 3 * shape^2) * cosh(shape)) / (
         shape * sinh(shape))) / (-6 * Scale^2)
    }

    if (abs(shape) < .tol0 ) {
      ned2l.dlocat2 <- (pi^2 / 3) / (3 * Scale^2)
      ned2l.dscale2 <- (3 + pi^2) / (9 * Scale^2)
    }
    

    wz <- 
    array(c(c(w) * ned2l.dlocat2 * dlocat.deta^2,
            c(w) * ned2l.dscale2 * dscale.deta^2),
          dim = c(n, M / M1, 2))
    wz <- arwz2wz(wz, M = M, M1 = M1)
    wz
  }),
  list( .tol0 = tol0))))
}  # gensh































