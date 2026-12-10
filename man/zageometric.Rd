\name{zageometric}
\alias{zageometric}
\alias{zfgeometric}
%\alias{zageometricff}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{ Zero-Altered Geometric Distribution and
  0-Flation Detection Family Functions
}
\description{
  Fits a zero-altered geometric distribution
  based on a conditional model involving
  a Bernoulli distribution and a
  positive-geometric distribution.
  Allows 0-flation (0-inflation and 0-deflation)
  to be detected
  upon 0-congruent link function pairing.

}
\usage{
zageometric(lpobs0 = "logitlink", lprob = "logitlink",
  type.fitted = c("mean", "prob", "pobs0", "onempobs0"),
  parallel = FALSE, H1trick = FALSE,
  imethod = 1, ipobs0 = NULL, iprob = NULL, zero = NULL)
zfgeometric(H1trick = TRUE, \dots)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{lpobs0}{
    Link function for the parameter
    \eqn{p_0}{pobs0} or \eqn{\phi}{phi},
    called \code{pobs0} or \code{phi} here.
    See \code{\link{Links}} for more choices.

  }
  \item{lprob}{
    Parameter link function applied to the
    probability of success, called \code{prob}
    or \eqn{p}.  See \code{\link{Links}} for
    more choices.

  }

  \item{type.fitted}{
  See \code{\link{CommonVGAMffArguments}}
  and \code{\link{fittedvlm}} for information.


  }
  \item{parallel, H1trick}{
  Similar to \code{\link{zfpoisson}}.


  }


% \item{epobs0, eprob}{
% List. Extra argument for the respective links.
% See \code{earg} in \code{\link{Links}} for general
%    information. epobs0 = list(), eprob = list(),
% }

  \item{ipobs0, iprob}{
    Optional initial values for the parameters.
    If given, they must be in range.
    For multi-column responses, these are
    recycled sideways.

  }

% \item{lonempobs0, ionempobs0}{
% Corresponding argument  for the other
% parameterization.  See details below.
% }


  \item{zero, imethod}{
  See
  \code{\link{CommonVGAMffArguments}}.

  }
  \item{\dots}{
  Other arguments passed in.

  }
}

\details{
  The response \eqn{Y} is zero with
  probability \eqn{p_0}{pobs0}, or \eqn{Y}
  has a positive-geometric distribution
  with probability \eqn{1-p_0}{1-pobs0}.
  Thus \eqn{0 < p_0 < 1}{0 < pobs0 < 1}, which
  is modelled as a function of the covariates.
  The zero-altered geometric distribution
  differs from the zero-inflated geometric
  distribution in that the former has zeros
  coming from one source, whereas the latter has
  zeros coming from the geometric distribution
  too. The zero-inflated geometric distribution
  is implemented in the \pkg{VGAM} package.
  Some people call the zero-altered geometric
  a \emph{hurdle} model.


  The input can be a matrix
  (multiple responses).  By default,
  the two linear/additive predictors of
  \code{zageometric} are \eqn{(logit(\phi),
  logit(p))^T}{(logit(phi), logit(prob))^T}.


  Now \code{zfgeometric()} is generally recommended
  over \code{zageometric()}.
  Both functions implement Fisher scoring and can handle
  multiple responses but the former is 0-congruent.



}
\value{
  An object of class \code{"vglmff"} (see
  \code{\link{vglmff-class}}).  The object
  is used by modelling functions such as
  \code{\link{vglm}}, and \code{\link{vgam}}.


  The \code{fitted.values} slot of the fitted object,
  which should be extracted by the
  generic function \code{fitted}, returns
  the mean \eqn{\mu}{mu} (default) which is given by
  \deqn{\mu = (1-\phi) / p.}{%
         mu = (1- phi) / p.}
  If \code{type.fitted = "pobs0"} then
  \eqn{p_0}{pobs0} is returned.



}
%\references{
%
%
%}
\section{Warning }{
  It is strongly recommended that \code{lpobs0}
  and \code{lprob}
  be identical and \code{parallel = TRUE},
  else the model is not 0-congruent.
  Use \code{\link{zfgeometric}} for a more
  interpretable model, similar to
  \code{\link{zapoisson}}, where you can focus on
  the first regression coefficient.


  
  Convergence for these \pkg{VGAM} family
  functions seem to depend quite strongly on
  providing good initial values.

  

  Inference obtained from \code{summary.vglm}
  and \code{summary.vgam} may or may not
  be correct.  In particular, the p-values,
  standard errors and degrees of freedom may
  need adjustment. Use simulation on artificial
  data to check that these are reasonable.


}

\author{ T. W. Yee }
\note{

  Note this family function allows
  \eqn{p_0}{pobs0} to be modelled as functions
  of the covariates. It is a conditional model,
  not a mixture model.


  This family function effectively combines
  \code{\link{binomialff}} and
  \code{posgeometric()} and \code{\link{geometric}} into
  one family function.
  However, \code{posgeometric()} is not
  written because it is trivially related to
  \code{\link{geometric}}.


}

\seealso{
  \code{\link{dzageom}},
  \code{\link{geometric}},
  \code{\link{zigeometric}},
  \code{\link{spikeplot}},
  \code{\link[stats:Geometric]{dgeom}},
  \code{\link{CommonVGAMffArguments}},
  \code{\link{simulate.vlm}}.


}
% \code{\link{posgeometric}},


\examples{
zdata <- data.frame(x2 = runif(nn <- 1000))
zdata <- transform(zdata, pobs0 = logitlink(-1 + 2*x2, inverse = TRUE),
                          prob  = logitlink(-2 + 3*x2, inverse = TRUE))
zdata <- transform(zdata, y1 = rzageom(nn, prob = prob, pobs0 = pobs0),
                          y2 = rzageom(nn, prob = prob, pobs0 = pobs0))
with(zdata, table(y1))

fit <- vglm(cbind(y1, y2) ~ x2, zageometric, data = zdata, trace = TRUE)
coef(fit, matrix = TRUE)
head(fitted(fit))
head(predict(fit))
summary(fit)
}
\keyword{models}
\keyword{regression}




%zageometricff(lprob = "logitlink",
%  lonempobs0 = "logitlink",
%  type.fitted=c("mean", "prob", "pobs0", "onempobs0"),
%  parallel = FALSE, H1trick = FALSE,
%  imethod = 1, iprob = NULL, ionempobs0 = NULL,
%  zero = "onempobs0")
%zfgeometricff(H1trick = TRUE)
% The \pkg{VGAM} family function
% \code{zageometricff()} has a few changes
% compared to \code{zageometric()}.
% These are:
% (i)   the order of the linear/additive
%       predictors is switched so the
%       geometric probability comes first;
% (ii)  argument \code{onempobs0} is now 1
%       minus the probability of an observed 0,
%       i.e., the probability of the positive
%       geometric distribution,
%       i.e., \code{onempobs0} is \code{1-pobs0};
%       (iii) argument \code{zero} has a new default
%       so that the \code{pobs0}
%       is intercept-only by default.
