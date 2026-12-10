\name{lognegloglink}
\alias{lognegloglink}
\alias{nonclogloglink}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{ Log-negative-log Link Function }
\description{
  Computes the
  log-negative-log 
  (noncomplementary log-log)
  transformation,
  including its inverse and the
  first few derivatives.


}
\usage{
lognegloglink(theta, bvalue = NULL, inverse = FALSE, deriv = 0,
              short = TRUE, tag = FALSE)
nonclogloglink(theta, bvalue = NULL, inverse = FALSE, deriv = 0,
               short = TRUE, tag = FALSE)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{theta}{
    Numeric or character.
    See below for further details.

  }
  \item{bvalue}{
    See \code{\link{Links}} for general
    information about links.

  }
  \item{inverse, deriv, short, tag}{
  Details at \code{\link{Links}}.


  }
}
\details{
  This is a small change to the
  complementary log-log link function
  where \code{1 - theta} becomes \code{theta}.
  Consequently,
  \code{noncloglink} is an alternative and
  equivalent nickname.



  The purpose of this function is to
  handle the sign reversal between the
  Poisson mean and the probability of obtaining
  a zero value.
  For example, in
  \code{\link{zfpoisson}} and
  \code{\link{zapoisson}},
  we want 0-inflation to be measured as
  a positive value, and likewise,
  0-deflation is negative valued.
  Consequently, this link is nonstandard in that
  it is monotonically \emph{decreasing}.




}
\value{
  For \code{deriv = 0}, the noncomplementary log-log
  of \code{theta},
  i.e., \code{log(-log(theta))} when
  \code{inverse = FALSE}, and if
  \code{inverse = TRUE} then
  \code{exp(-exp(theta))}.


  For \code{deriv = 1}, then the function returns
  \emph{d} \code{eta} / \emph{d} \code{theta}
  as a function of \code{theta}
  if \code{inverse = FALSE},
  else if \code{inverse = TRUE} then it
  returns the reciprocal.


  Here, all logarithms are natural logarithms,
  i.e., to base \eqn{e}.


}
%\references{

%Concordant Link Functions
%in Zero-Altered Count Regression
%For
%Testing 0-inflation,
%0-deflation and 0-flation




%}
\author{ Thomas W. Yee }

%\note{


%}

\seealso{
  \code{\link{Links}},
  \code{\link{clogloglink}},
  \code{\link{zapoisson}},
  \code{\link{zfpoisson}}.


  
% \code{\link{is.0inflated}}.
% \code{\link{zfpoisson}}.
% \code{\link{zapoisson}}.
% \code{\link{}}.
% \code{\link{}}.
% \code{\link{}}.
% \code{\link{}}.
% \code{\link{}}.
% \code{\link{}}.


}
\examples{
p <- seq(0.01, 0.99, by = 0.01)
lognegloglink(p)
max(abs(nonclogloglink(nonclogloglink(p), inv = TRUE) - p))  # Should be 0

\dontrun{
p <- seq(0.01, 0.99, by = 0.01)
plot(p, logitlink(p), type = "l", col = "limegreen", lwd = 2, las = 1,
     main = "Some probability link functions", ylab = "transformation")
lines(p, probitlink(p), col = "purple", lwd = 2)
lines(p, clogloglink(p), col = "chocolate", lwd = 2)
lines(p, cauchitlink(p), col = "tan", lwd = 2)
lines(p, lognegloglink(p), col = "red", lwd = 2)
abline(v = 0.5, h = 0, lty = "dashed")
legend(0.1, 4, c("logitlink", "probitlink", "clogloglink",
"cauchitlink", "lognegloglink"),
       col = c("limegreen", "purple", "chocolate", "tan", "red"), lwd = 2)
}
}
\keyword{math}
\keyword{models}
\keyword{regression}
