\name{is.flated}
\alias{is.flated}
\alias{is.0flated}
%\alias{is.0flat}
\alias{is.0inflated}
\alias{is.0inf}
\alias{is.0deflated}
\alias{is.0def}
\title{Testing Zero-flation, Zero-Inflation,
  Zero-Deflation and Other Types of Flation}
\description{
  Returns a logical from a Wald test of whether
  the \eqn{y}-flation regression coefficient,
  from an object such as a fitted
  ZF-GP0 VGLM, is statistically
  significant.

}
\usage{
is.flated(y, object, level = 0.05,
   alternative = c("two.sided", "less", "greater"), \dots)
is.0flated(object, level = 0.05,
   alternative = c("two.sided", "less", "greater"), \dots)
is.0inflated(object, level = 0.05, \dots)
is.0inf(object, level = 0.05, \dots)
is.0deflated(object, level = 0.05, \dots)
is.0def(object, level = 0.05, \dots)
}

%is.0flat(object, level = 0.05,
%alternative = c("two.sided", "less", "greater"), \dots)


\arguments{
  \item{object}{
  a \code{\link{vglm}} object implementing the
  zero-altered regression, e.g.,
  \code{\link{zfpoisson}},
  \code{\link{zapoisson}}.

  }
  \item{y}{
    numeric, usually a single value such as 0 or 1,
    so that \code{object}
    is a \eqn{y}-altered VGLM.


  }
  \item{level}{
  numeric, the significant level. A common
  alternative is \code{0.01}.

  }
  \item{alternative}{
  character, the direction of the test,
  i.e., one or two sided?
  The first choice is the default.
  If the estimate does not match the choice,
  an \code{NA} is returned.

  }
  \item{\dots}{
  additional optional arguments.
  Currently unused.

  }
}
\details{
  The central function
  \code{\link{is.flated}}
  interprets the first regression
  coefficient in a fitted model having
  \eqn{y}-congruent link functions and an
  underlying \eqn{y}-altered (e.g., ZA) model.
  A \code{\link{summaryvglm}}
  is called and the Wald statistic p-value
  extracted out, checked and then compared
  to \code{level}.


  Since the primary function is \code{is.flated()},
  the others call it using a subset of options.
  To make life easier,
  \code{is.0inflated()} and \code{is.0inf()} are
  identical and for convenience,
  and ditto for \code{is.0deflated()}
  and \code{is.0def()}.


  Some checking is performed for
  \eqn{y}-congruence. For example,
  it is required that \code{H1trick = TRUE}
  for \code{object}, since that arranges the
  first regression coefficient to measure the
  \eqn{y}-flation,
  e.g., a positive value for \eqn{y}-inflation.


}
\value{
  A logical, however an \code{NA} is returned
  if the sign of the estimate does not match
  \code{alternative},
  e.g., if the estimate is negative
  for \code{"greater"}.


}
\note{
  One day in the future, it is hoped a likelihood
  ratio test will be included here.
  You can currently do this manually by fitting
  the ordinary distribution and apply
  \code{\link{lrtest_vglm}}.


}

\seealso{
  \code{\link{zfpoisson}},
  \code{\link{zfgenpoisson0}},
  \code{\link{zfgeometric}},
  \code{\link{summaryvglm}},
  \code{\link{coefvlm}},
  \code{\link{constraints}}.


% \code{\link{vglm}}.


}


\examples{
\dontrun{ require("VGAMdata")
fit <- vglm(pub1stAuthor ~ I(2014 - firstyear),
            zfgenpoisson0, profs.nz)
is.0inflated(fit)
is.0deflated(fit)
is.0flated(fit)
constraints(fit, matrix = TRUE)  # H1trick operates
}
}

\keyword{models}
\keyword{regression}
