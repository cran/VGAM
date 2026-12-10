\name{zapoisson}
\alias{zapoisson}
\alias{zapoissonff}
\alias{zfpoisson}
\alias{zfpoissonff}
%- Also NEED an '\alias' for EACH other topic
%- documented here.
\title{ Zero-Altered Poisson Distribution and
        0-Flation Detection Family Functions}
\description{
  Fits a zero-altered Poisson distribution
  based on a conditional model involving a
  Bernoulli distribution and a positive-Poisson
  distribution.  Allows 0-flation (0-inflation
  and 0-deflation) to be detected upon
  0-congruent link function pairing.



}
\usage{
zapoisson(lpobs0 = "logitlink", llambda = "loglink",
  type.fitted = c("mean", "lambda", "pobs0", "onempobs0"),
  parallel = FALSE, H1trick = FALSE,
  imethod = 1, ipobs0 = NULL, ilambda = NULL,
  ishrinkage = 0.95, probs.y = 0.35, zero = NULL)
zapoissonff(parallel = FALSE, H1trick = FALSE,
  llambda = "loglink", lonempobs0 = "logitlink",
  type.fitted = c("mean", "lambda", "pobs0", "onempobs0"),
  imethod = 1, ilambda = NULL, ionempobs0 = NULL,
  ishrinkage = 0.95, probs.y = 0.35, zero = "onempobs0")
zfpoisson(H1trick = TRUE, \dots)
zfpoissonff(H1trick = TRUE, \dots)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{parallel}{
  See \code{\link{CommonVGAMffArguments}}
  for information.
  Applies to the intercept if \code{TRUE},
  provided \code{H1trick = FALSE}.
  It only makes sense to set
  \code{lonempobs0 = "clogloglink"} if
  \code{parallel = TRUE}, and
  then both link functions are concordant.



  }
  \item{H1trick}{
  Logical.
  For example, if \code{TRUE} then
  \code{-matrix(-c(1, 0, 1, 1), 2)}
  is the constraint matrix for the intercept term,
  i.e., \eqn{H_1}.
  It overrides other arguments such as
  \code{parallel}.  To make it easier for the
  user, these arguments select the intercept of
  the \eqn{P[Y=0]} or \eqn{1 - P[Y=0]} linear
  predictor as the \emph{first} regression
  coefficient.  And \eqn{H_1} has some negative
  elements so that that regression coefficient
  is positive if there is 0-inflation.



% cbind(c(0, 1), c(1, 1))


  }
  \item{lpobs0}{
  Link function for the parameter
  \eqn{p_0}{pobs0}, called \code{pobs0} here.
  See \code{\link{Links}} for more choices.
  \bold{Note}: the default link is
  incongruent with the Poisson distribution
  at \eqn{P[Y=0]}.  Ideally, it ought to be
  something like \code{\link{lognegloglink}}
  or \code{\link{clogloglink}}.




  }
  \item{lonempobs0}{
  Corresponding argument  for the other
  parameterization.  See details below.
  The default is not 0-congruent.


  }
  \item{llambda}{
  Link function for the usual
  \eqn{\lambda}{lambda} parameter.
  See \code{\link{Links}} for more choices.

  }

  \item{type.fitted}{
  See \code{\link{CommonVGAMffArguments}}
  and \code{\link{fittedvlm}} for information.


  }



% \item{epobs0, elambda}{ epobs0 = list(),
% elambda = list(), Extra argument for the
% respective links.  See \code{earg} in
% \code{\link{Links}} for general information.
% }


  \item{imethod, ipobs0, ionempobs0,
  ilambda, ishrinkage}{
  See \code{\link{CommonVGAMffArguments}}
  for information.



  }
  \item{probs.y, zero}{
  See \code{\link{CommonVGAMffArguments}}
  for information.


% Integer valued vector, usually assigned
% \eqn{-1} or \eqn{1} if used at all.
% Specifies which of the two linear/additive
% predictors are modelled as an intercept
% only.  By default, both linear/additive
% predictors are modelled using the
% explanatory variables.  If \code{zero = 1}
% then the \eqn{p_0}{pobs0} parameter (after
% \code{lpobs0} is applied) is modelled as a
% single unknown number that is estimated. It
% is modelled as a function of the explanatory
% variables by \code{zero = NULL}. A negative
% value means that the value is recycled, so
% setting \eqn{-1} means all \eqn{p_0}{pobs0}
% are intercept-only (for multiple responses).


  }
  \item{\dots}{
  Other arguments passed in.

  }
}
\details{
  The response \eqn{Y} is zero with probability
  \eqn{p_0}{pobs0}, else \eqn{Y} has a
  positive-Poisson(\eqn{\lambda)}{lambda)}
  distribution with probability
  \eqn{1-p_0}{1-pobs0}.  Thus \eqn{0 < p_0 <
  1}{0 < pobs0 < 1}, which is modelled as a
  function of the covariates.  The zero-altered
  Poisson distribution differs from the
  zero-inflated Poisson (ZIP) distribution in that
  the former has zeros coming from one source,
  whereas the latter has zeros coming from the
  Poisson distribution too. Some people call the
  zero-altered Poisson (ZAP) a \emph{hurdle} model.


  
  For one response/species, by default,
  the two linear/additive predictors for
  \code{zapoisson()} are \eqn{(logit(p_0),
  \log(\lambda))^T}{(logit(pobs0),
  log(lambda))^T}.
  For
  \code{zapoissonff()} the order is
\eqn{(\log(\lambda), logit(1-p_0))^T}{
      (log(lambda), logit(onempobs0))^T} and
  \code{onempobs0} is intercept-only.




  The \pkg{VGAM} family function
  \code{zapoissonff()} has a few changes
  compared to \code{zapoisson()}.
  These are:
  (i)   the order of the linear/additive
  predictors is switched so the
  Poisson mean comes first;
  (ii)  argument \code{onempobs0} is now 1
  minus the probability of an observed 0,
  i.e., the probability of the
  positive Poisson distribution, i.e.,
  \code{onempobs0} is \code{1-pobs0};
  (iii) argument \code{zero} has a new default
  so that the \code{onempobs0}
  is intercept-only by default.
  Now \code{zapoissonff()} is generally
  recommended over \code{zapoisson()}.
  Both functions implement Fisher scoring and
  can handle multiple responses.


% 20261121:

  For convenience, the \pkg{VGAM} family function
  \code{zfpoisson()} serves like
  a wrapper function,
  and if \code{fit} is such a model,
  then \code{coef(fit)[1]} measures how much
  0-flation there is.
  A positive estimate indicates 0-inflation,
  a negative estimate indicates 0-deflation.
  Unfortunately to get this,
  the \eqn{H_1} constraint matrix has
  \eqn{-1} elements to reverse the sign, because
  \code{\link{clogloglink}} applies
  to \eqn{P[Y>0]}.
  So if a large spike indicating 0-inflation
  is anticipated before the data is collected,
  halve the \code{\link{summaryvglm}} p-value
  (and the first coefficient should be positive).
  See \code{\link{is.0flated}}.


  
  Function \code{zfpoisson()}
  calls \code{zapoisson()} while
  \code{zfpoissonff()}
  calls \code{zapoissonff()}.
  They are a slightly different
  parameterization of the same model.  Using
  \code{zfpoisson(H1trick = FALSE)} should be
  equivalent to using \code{poissonff()} on the
  entire data set, since \code{parallel = TRUE}.


%  and \code{zfpoissonff(H1trick = FALSE)}

  
}
\value{
  An object of class \code{"vglmff"} (see
  \code{\link{vglmff-class}}).  The object
  is used by modelling functions such as
  \code{\link{vglm}}, and \code{\link{vgam}}.


  The \code{fitted.values} slot of the fitted
  object, which should be extracted by the
  generic function \code{fitted}, returns the
  mean \eqn{\mu}{mu} (default) which is given by
\deqn{\mu = (1-p_0)  \lambda / [1 - \exp(-\lambda)].}{
       mu = (1-pobs0) * lambda / [1 - exp(-lambda)].}
  If \code{type.fitted = "pobs0"} then
  \eqn{p_0}{pobs0} is returned.



}
\references{


Angers, J-F. and Biswas, A. (2003).
A Bayesian analysis of zero-inflated generalized
Poisson model.
\emph{Computational Statistics & Data Analysis},
\bold{42}, 37--46.


Boehning, D. and Ogden, H. E. (2021).
General flation models for count data.
\emph{Metrika},
\bold{84}, 245--261.



Welsh, A. H., Cunningham, R. B., Donnelly,
C. F. and Lindenmayer, D. B. (1996).
Modelling the abundances of rare species:
statistical models for counts with extra zeros.
\emph{Ecological Modelling},
\bold{88},
297--308.



Yee, T. W. (2014).
Reduced-rank vector generalized linear models
with two linear predictors.
\emph{Computational Statistics and Data Analysis},
\bold{71}, 889--902.



%Documentation accompanying the
%\pkg{VGAM} package at
%\url{http://www.stat.auckland.ac.nz/~yee}
%contains further information and examples.


}



%20111123; this has been fixed up
%with proper FS using EIM.
\section{Warning }{
  The default settings
  \code{zapoisson(lpobs0 = "logitlink")}
  and
  \code{zapoissonff(lonempobs0 = "logitlink")}
  are not 0-congruent
  so \code{\link{zfpoisson}} and
  \code{\link{zfpoissonff}} are recommended
  instead (they are essentially equivalent).




%  Inference obtained from \code{summary.vglm}
%  and \code{summary.vgam} may or
%  may not be correct.
%  In particular, the p-values,
%  standard errors and degrees of
%  freedom may need adjustment.
%  Use simulation on artificial
%  data to check that these are reasonable.


}


\author{ T. W. Yee }
\note{
  There are subtle differences between this
  family function and \code{\link{zipoisson}}
  and \code{\link[VGAMdata]{yip88}}.
  In particular, \code{\link{zipoisson}}
  is a \emph{mixture} model
  whereas \code{zapoisson()} and
  \code{\link[VGAMdata]{yip88}} are
  \emph{conditional} or separate models.


  

  Note: \code{zapoisson} has
  \eqn{p_0}{pobs0} modelled with the covariates
  by default.
  It effectively
  combines \code{\link{pospoisson}} and
  \code{\link{binomialff}} into one family
  function.  This family function can handle
  multiple responses, e.g., more than one
  species.

  
% It can be thought of an extension of
% \code{\link[VGAMdata]{yip88}}, which is also
% a conditional model but its \eqn{\phi}{phi}
% parameter is a scalar only.


  It is recommended that \code{\link{Gaitdpois}}
  be used, e.g., \code{rgaitdpois(nn, lambda,
  pobs.mlm = pobs0, a.mlm = 0)} instead of
  \code{rzapois(nn, lambda, pobs0 = pobs0)}.




}

\seealso{
  \code{\link{zfgenpoisson0}},
  \code{\link{is.0flated}},
  \code{\link{Gaitdpois}},
  \code{\link{rzapois}},
  \code{\link{zipoisson}},
  \code{\link{gaitdpoisson}},
  \code{\link{pospoisson}},
  \code{\link{ofzeta}},
  \code{\link{posnegbinomial}},
  \code{\link{lognegloglink}},
  \code{\link{spikeplot}},
  \code{\link{binomialff}},
  \code{\link{CommonVGAMffArguments}},
  \code{\link{simulate.vlm}}.


% \code{\link{rpospois}},



}

\examples{
\dontrun{
zdata <- data.frame(x2 = runif(nn <- 10000))
zdata <- transform(zdata,
  pobs0  = logitlink( -1 + 1*x2, inverse = TRUE),
  eta2   = -1 + 2 * x2,
  lambda = loglink(-0.5 + 2*x2, inverse = TRUE))
zdata <- transform(zdata,
  y1 = rgaitdpois(nn, lambda, pobs.mlm = pobs0, a.mlm = 0))

with(zdata, table(y1))
fit1 <- vglm(y1 ~ x2, zapoisson, zdata, trace = TRUE)
fit1 <- vglm(y1 ~ x2, zapoisson, zdata, trace = TRUE, crit = "coef")
head(fitted(fit1))
head(predict(fit1))
head(predict(fit1, untransform = TRUE))
coef(fit1, matrix = TRUE)
summary(fit1)

# Another example ------------------------------
inf0.amt <-  0.3  # Amount of 0-inflation
zdata <- transform(zdata,
  pobs02  = 1 - clogloglink(eta2 - inf0.amt, inverse = TRUE),
  lambda2 = loglink(eta2, inv = TRUE))
zdata <- transform(zdata, y2 = rzapois(nn, lambda2, pobs0 = pobs02))
with(zdata, table(y2))
with(zdata, spikeplot(y2, col = 'blue'))
fit2 <- vglm(y2 ~ x2, zfpoisson, zdata, trace = TRUE)
coef(fit2, matrix = TRUE)
constraints(fit2, matrix = TRUE)
summary(fit2)  # Look at the first p-value
is.0flated(fit2)  # Confirms this

# Another example ------------------------------
# Data from Angers and Biswas (2003)
abdata <- data.frame(y = 0:7, w = c(182, 41, 12, 2, 2, 0, 0, 1))
abdata <- subset(abdata, w > 0)
Abdata <- data.frame(yy = with(abdata, rep(y, w)))
fit3 <- vglm(yy ~ 1, zapoisson, Abdata, trace = TRUE)
coef(fit3, matrix = TRUE)
Coef(fit3)  # Estimate lambda (they get 0.6997 with SE 0.1520)
head(fitted(fit3), 1)
with(Abdata, mean(yy))  # Compare this with fitted(fit3)
with(Abdata, spikeplot(yy, col = 'blue'))
fit4 <- vglm(yy ~ 1, zfpoisson, Abdata, trace = TRUE)
summary(fit4)  # 0-inflation looks real
is.0inflated(fit4)  # Confirms this
coef(fit4, matrix = TRUE)
constraints(fit4, matrix = TRUE)  # H1 uses a trick
}
}
\keyword{models}
\keyword{regression}


%zapoisson(lpobs0 = "logitlink", llambda =
% "loglink", type.fitted = c("mean", "pobs0",
% "onempobs0"), zero = NULL)
% zapoissonff(llambda = "loglink", lonempobs0
% = "logitlink", type.fitted = c("mean",
% "pobs0", "onempobs0"), zero = "onempobs0")



