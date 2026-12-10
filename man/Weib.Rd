% File src/library/stats/man/Weibull.Rd
% Part of the R package, https://www.R-project.org
% Copyright 1995-2014 R Core Team
% Distributed under GPL 2 or later

\name{Weib}
\alias{Weib}
\alias{dweib}
\alias{pweib}
\alias{qweib}
\alias{rweib}
\title{The Weibull Distribution (Admissible Parameterization)}
\description{
  Density, distribution function, quantile function and random
  generation for the Weibull distribution with
  admissible
  parameters \code{shape}
  and \code{scale}.
}
\usage{
dweib(x, shape, scale = 1, log = FALSE)
pweib(q, shape, scale = 1, lower.tail = TRUE, log.p = FALSE)
qweib(p, shape, scale = 1, lower.tail = TRUE, log.p = FALSE)
rweib(n, shape, scale = 1)
}
\arguments{
  \item{x, q}{vector of quantiles.}
  \item{p}{vector of probabilities.}
  \item{n}{number of observations.
    If \code{length(n) > 1}, the length
    is taken to be the number required.}
  \item{shape, scale}{shape and scale parameters,
    the latter defaulting to 1.
    Only \code{scale} differs from
    the standard R definition.
  }
  \item{log, log.p}{logical; if \code{TRUE},
    probabilities/densities
    are given as logarithms.}
  \item{lower.tail}{logical;
    if \code{TRUE} (default), probabilities are
    \eqn{P[X \le x]}, otherwise, \eqn{P[X > x]}.}
}
\value{
  Similar to \code{\link[stats:Weibull]{Weibull}}.

}
\details{
  This parameterization of the Weibull distribution
  with \code{shape} parameter \eqn{a} and
  \code{scale} parameter \eqn{b}{b} has
  density given by
  \deqn{f(x) = a b  {x}^{a-1} \exp (- b {x}^{a})}{
        f(x) = a b  x^(a-1) exp(- b x^a)}
  for \eqn{x > 0}.
  The cumulative distribution function is
  \eqn{F(x) = 1 - \exp(- b {x}^a)}{F(x) = 1 - exp(- b x^a)}
  on \eqn{x > 0}.



  Compared to \code{\link[stats:Weibull]{Weibull}},
  the scale parameter \eqn{b}{b} is
  \eqn{1 / b^a}{1 / b^a}.
  The reason for this is that the original
  is inadmissable when one wishes
  to model the probability of censorship.
  For example, if the data is left-censored
  by \code{y <- max(L, ystar)} where \code{ystar}
  has an underlying ordinary Weibull distribution and
  \code{L} is a positive, finite, fixed and known
  lower bound, then modelling the probability
  that \code{y} equals \code{L} requires
  the parameterization given here,
  using the VGLM framework.



  The mean is
  \eqn{E(X) = \Gamma(1 + 1/a)
    / b^(1/a)}{E(X) = \Gamma(1 + 1/a) / b^(1/a) },
  and the variance is
  \eqn{Var(X) = (\Gamma(1 + 2/a)-(\Gamma(1 + 1/a))^2)
    / b^(2/a) }{Var(X) =
    (\Gamma(1 + 2/a) - (\Gamma(1 + 1/a))^2)
    / b^(2/a) }.




}
%\note{
%  The cumulative hazard
%  \eqn{H(t) = - \log(1 - F(t))}{H(t) = - log(1 - F(t))}
%  is
%\preformatted{
%    -pweib(t, a, b, lower = FALSE, log = TRUE)
%}
%which is just
%\eqn{H(t) = {(t/b)}^a}{H(t) = (t/b)^a}.
%}
%\source{
%  \code{[dpq]weibull} are calculated directly
%  from the definitions.
%  \code{rweib} uses inversion.
%}


\references{
  See \code{\link[stats:Weibull]{Weibull}}.

}
\seealso{
  \code{\link[stats:Weibull]{Weibull}},
  \code{\link{weibullR}}.


%\link{Distributions} for other standard
%distributions, including the
%\link{Exponential} which is a special case
%of the Weibull distribution.



}
\examples{
x <- 0:3; shape <- 0.5; sc <- 2
dweibull(x, shape, sc)
dweibull(x, shape, 1 / sc ** shape)
dweib(x, shape, sc)
}
\keyword{distribution}
