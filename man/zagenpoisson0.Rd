\name{zagenpoisson0}
\alias{zagenpoisson0}
\alias{zfgenpoisson0}
%- Also NEED an '\alias' for EACH other topic
%- documented here.
\title{ Zero-Altered Generalized Poisson-0
        Distribution and 0-Flation Detection}
\description{
  Fits a zero-altered generalized Poisson
  distribution (original GP-0 variant)
  based on a conditional model involving a
  Bernoulli distribution and a
  zero truncated generalized Poisson
  distribution.
  This allows 0-flation (0-inflation and 0-deflation)
  to be detected in overdispersed data
  (relative to the Poisson).



}
\usage{
zagenpoisson0(lpobs0 = "lognegloglink",
  ltheta = "loglink", llambda = "logitlink",
  type.fitted = c("mean", "lambda", "pobs0"),
  parallel = TRUE, H1trick = TRUE,
  ipobs0 = NULL, zero = "lambda", itheta = NULL,
  ilambda = NULL, imethod = 1)
zfgenpoisson0(H1trick = TRUE, \dots)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{parallel}{
  See \code{\link{CommonVGAMffArguments}}
  for information.
  It only makes sense to set
  \code{lpobs0 = "lognegloglink"} if
  \code{parallel = TRUE}, and
  then both link functions are 0-congruent since
  \code{ltheta = "loglink"}.


% Applies to the intercept if \code{TRUE},
% provided \code{H1trick = FALSE}.

  }
  \item{H1trick}{
  Logical.
  For example, if \code{TRUE} then
  \code{-rbind(c(1, 1,  0),
               c(0, 1,  0),
               c(0, 0, -1))}
  is the constraint matrix for the intercept term,
  i.e., \eqn{H_1}.
  Note that the parallelism applies to the first
  two linear predictors only.
  It overrides other arguments such as \code{parallel}.
  To make it easier for the user, this argument
  selects the intercept of the
  \eqn{P[Y=0]} (first)
  linear predictor as the \emph{first}
  regression coefficient.
  And \eqn{H_1} has some negative elements so that
  that regression coefficient is
  positive when there is 0-inflation, etc.




  }
  \item{lpobs0}{
  Link function for the parameter
  \eqn{p_0}{pobs0}, called \code{pobs0} here.
  See \code{\link{Links}} for more choices.
  \bold{Note}: the default links are 0-congruent.
  That is, with \code{\link{lognegloglink}}
  applied to \code{pobs0},
  the ZA-GP0 distribution at \eqn{P[Y=0]}
  is fully concordant.


  }
  \item{llambda, ltheta}{
  Link functions for the usual
  \eqn{\lambda}{lambda}  and
  \eqn{\theta}{theta} parameters.
  See \code{\link{Links}} for more choices.

  }
  \item{itheta}{
  See \code{\link{genpoisson0}}.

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


  \item{imethod, ipobs0, ilambda}{
  See \code{\link{CommonVGAMffArguments}}
  for information.



  }
  \item{\dots}{
  Other arguments passed in.

  }
  \item{zero}{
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
}
\details{
  The response \eqn{Y} is zero with probability
  \eqn{p_0}{pobs0}, else \eqn{Y} has a
  positive-generalized
  Poisson-0(\eqn{\theta}{theta}, \eqn{\lambda}{lambda})
  distribution with probability
  \eqn{1-p_0}{1-pobs0}.  Thus \eqn{0 < p_0 <
  1}{0 < pobs0 < 1}, which is modelled as a
  function of the covariates.  The zero-altered
  GP0 distribution differs from the
  zero-inflated GP-0 distribution in that
  the former has zeros coming from one source,
  whereas the latter has zeros coming from the
  GP-0 distribution too. Some people would call the
  zero-altered GP-0 a \emph{hurdle} model.



  For one response/species, by default,
  the three linear/additive predictors for
  \code{zagenpoisson0()} are \eqn{(\log(-\log(p_0)),
  \log(\theta), logit(\lambda))^T}{(log(-log(pobs0)),
  log(theta), logit(lambda))^T}.
  There is no \pkg{VGAM} family function
  \code{zagenpoisson0ff()}.



% 20261121: For convenience,

  Not needed really,
  the \pkg{VGAM} family function
  \code{zfgenpoisson0()} serves like
  a redundant wrapper function,
  and if \code{fit} is such a model,
  then \code{coef(fit)[1]} also measures how much
  0-flation there is.
  A positive estimate indicates 0-inflation, and
  a negative estimate indicates 0-deflation.
  Unfortunately to get this,
  the \eqn{H_1} constraint matrix has
  \eqn{-1} elements to reverse the sign, because
  as the GP-0 mean increases, 
  \eqn{P[Y=0]} decreases.
  So if a large spike indicating 0-inflation
  is anticipated before the data is collected,
  halve the \code{\link{summaryvglm}} p-value
  (and the first coefficient should be positive).
  See \code{\link{is.0flated}} for more convenience.


  
  Function \code{zfgenpoisson0()}
  calls \code{zagenpoisson0()} and the latter
  combines \code{\link{binomialff}}
  with \code{\link{ztgenpoisson0}}.


}
\value{
  An object of class \code{"vglmff"} (see
  \code{\link{vglmff-class}}).  The object
  is used by modelling functions such as
  \code{\link{vglm}}, and \code{\link{vgam}}.


  The \code{fitted.values} slot of the fitted
  object, which should be extracted by the
  generic function \code{fitted},
  is analogous to \code{\link{genpoisson0}}.
  If \code{type.fitted = "pobs0"} then
  \eqn{p_0}{pobs0} is returned.



}
\references{


  Joe, H. and Zhu, R. (2005).
  Generalized Poisson distribution:
  the property of mixture of Poisson and comparison
  with negative binomial distribution.
  \emph{Biometrical Journal},
  \bold{47}, 219--229.


% Number   = {2},


}



\author{ T. W. Yee }
\note{
  The default settings are nonstandard compared to
  other \code{za}-type family functions.
  Indeed, \code{zfgenpoisson0()} is redundant.
  The reason is that the defaults make it ready for
  \code{\link{is.0flated}} straightaway,
  as well as having both links being 0-congruent.



  I think this family function is an important one,
  because it tests for 0-flation so easily in data
  that is overdispersed with respect to the Poisson.
  One just needs to look at the
  first regression coefficient
  produced by \code{\link{zfgenpoisson0}}.
  Even easier, use \code{\link{is.0flated}}.
  The GP-0 and negative binomial (NB)
  distributions are
  very similar, but from the \pkg{VGAM} perspective,
  GP variants have a very tractable EIM so are
  preferred over NB regression.
  Indeed, one cannot use \code{\link{is.0flated}}
  with a \code{\link{negbinomial}} fit.


  
  This family function effectively
  combines \code{\link{ztgenpoisson0}} and
  \code{\link{binomialff}} into one.
  Multiple responses can be handled.

  %e.g., more than one species.



}

\seealso{
  \code{\link{is.0flated}},
  \code{\link{rzagenpois0}},
  \code{\link{ztgenpoisson0}},
  \code{\link{zfpoisson}},
  \code{\link{lognegloglink}},
  \code{\link{zipoisson}},
  \code{\link{gaitdpoisson}},
  \code{\link{pospoisson}},
  \code{\link{posnegbinomial}},
  \code{\link{spikeplot}},
  \code{\link{binomialff}},
  \code{\link{CommonVGAMffArguments}}.



%  \code{\link{simulate.vlm}}.


% \code{\link{rpospois}},



}

\examples{
\dontrun{
zdata <- data.frame(x2 = runif(nn <- 10000))
zdata <- transform(transform(transform(zdata,
  eta2   = -1 + 2 * x2),
  pobs0  = 1 - clogloglink(eta2, inv = TRUE),
  theta = loglink(eta2, inverse = TRUE),
  lambda = logitlink(-0.5, inverse = TRUE)),
  y1 = rzagenpois0(nn, theta = theta, lambda, pobs0 = pobs0))
with(zdata, table(y1))
with(zdata, spikeplot(y1, col = 'blue'))
fit1 <- vglm(y1 ~ x2, zfgenpoisson0, zdata, trace = TRUE)
fit1 <- vglm(y1 ~ x2, zfgenpoisson0, zdata, trace = TRUE, crit = "coef")
head(fitted(fit1))
head(predict(fit1))
head(predict(fit1, untransform = TRUE))
coef(fit1, matrix = TRUE)
constraints(fit1, matrix = TRUE)
summary(fit1)  # First p-value should be > 0.05, say
is.0flated(fit1)

# Example continued ------------------------------
inf0.amt <- 0.3  # 0-inflation amount (< 0 is deflation)
zdata <- transform(zdata,
  pobs02  = 1 - clogloglink(eta2 - inf0.amt, inv = TRUE),
  theta2  = loglink(eta2, inv = TRUE),
  lambda2 = logitlink(0.75, inv = TRUE))
zdata <- transform(zdata, y2 = rzagenpois0(nn, theta2, lambda2, pobs02))
with(zdata, table(y2))
with(zdata, spikeplot(y2, col = 'blue'))
fit2 <- vglm(y2 ~ x2, zfgenpoisson0, zdata, trace = TRUE)
coef(fit2, matrix = TRUE)
constraints(fit2, matrix = TRUE)
summary(fit2)  # Look at the first p-value
is.0flated(fit2)  # Confirmation
}
}
\keyword{models}
\keyword{regression}



%zagenpoisson0(lpobs0 = "logitlink", llambda =
% "loglink", type.fitted = c("mean", "pobs0",
% "onempobs0"), zero = NULL)
% zagenpoisson0(llambda = "loglink", lonempobs0
% = "logitlink", type.fitted = c("mean",
% "pobs0", "onempobs0"), zero = "onempobs0")

%# pobs0  = lognegloglink(eta2, inverse = TRUE),


