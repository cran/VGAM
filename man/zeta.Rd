\name{zeta}
\alias{zeta}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{ Riemann's (and the Hurwitz) Zeta
        Function, With Derivatives and Inverse
}

\description{
  Computes Riemann's zeta function and its first
  two derivatives.  Can also compute the inverse
  zeta function and the Hurwitz zeta function.

}
\usage{
zeta(x, deriv = 0, shift = 1, inverse = FALSE)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{x}{
   A complex-valued vector/matrix whose real values must be
   \eqn{\geq 1}{>= 1}. Otherwise, \code{x} may be real.
   It is called \eqn{s} below.
   If \code{deriv} is 1 or 2 then \code{x}
   must be real and positive.

  }
  \item{deriv}{
  An integer equalling 0 or 1 or 2, which is
  the order of the derivative.  The default
  means it is computed ordinarily.

  }
  \item{shift}{
  Positive and numeric, called \eqn{A} below.
  Allows for the Hurwitz zeta to be returned.
  The default corresponds to the Riemann
  formula.

  }
  \item{inverse}{
  Logical. If \code{TRUE}, the inverse zeta
  function is returned. For this, \code{x} >
  1 is needed, and so are \code{deriv = 0} and
  \code{shift = 1}, i.e., a vanilla call only.
  Currently the computation is slow and fragile.
  For the attempt, \code{x} > 1 is needed.
  The accuracy should be approximately
  \code{1e-10} for moderate \code{x} values.

  }
}
\details{
  The (Riemann) formula for real \eqn{s} is
  \deqn{\sum_{n=1}^{\infty} 1 / n^s.}{%
         sum_{n=1}^Inf      1 / n^s.}
  While the usual definition involves an
  infinite series that converges when the
  real part of the argument is \eqn{> 1}, more
  efficient methods have been devised to compute
  the value. In particular, this function uses
  Euler--Maclaurin summation. Theoretically,
  the zeta function can be computed over the
  whole complex plane because of analytic
  continuation.



  The (Riemann) formula used here for analytic
  continuation is
  \deqn{\zeta(s) = 2^s \pi^{s-1} \sin(\pi s/2) \Gamma(1-s) \zeta(1-s).}{%
      zeta(s)  = 2^s * pi^(s-1) * sin(pi*s/2) * gamma(1-s) *  zeta(1-s).}
  This is actually one of several formulas,
  but this one was discovered by Riemann himself
  and is called the \emph{functional equation}.



  The Hurwitz zeta function for real \eqn{s > 0} is
  \deqn{\sum_{n=0}^{\infty} 1 / (A + n)^s.}{%
         sum_{n=0}^Inf      1 / (A + n)^s.}
  where \eqn{0 < A} is known here as the \code{shift}.
  Since \eqn{A=1} by default, this function
  will therefore return Riemann's zeta function.
  The derivatives are available only for integer
  \code{shift} but have not been fully tested.


% Currently derivatives are unavailable.  %Pre20261114


}

\section{Warning}{
  This function has undergone limited
  testing, especially the derivatives.
  In particular, analytic continuation
  does not work here for complex \code{x}
  with \code{Re(x)<1} because currently the
  \code{\link[base:Special]{gamma}} function
  does not handle complex arguments.



}

\value{
  The default is a vector/matrix of
  computed values of Riemann's zeta function.
  If \code{shift} contains values not equal to
  1, then this is Hurwitz's zeta function.



%  The derivative is attached as an attribute zz.


}
\references{


Riemann, B. (1859).
Ueber die Anzahl der Primzahlen unter einer
gegebenen Grosse.  \emph{Monatsberichte der
Berliner Akademie, November 1859}.


Edwards, H. M. (1974).
\emph{Riemann's Zeta Function}.
Academic Press: New York.


Markman, B. (1965).
The Riemann zeta function.
\emph{BIT},
\bold{5},
138--141.


Abramowitz, M. and Stegun, I. A. (1972).
\emph{Handbook of Mathematical Functions with
Formulas, Graphs, and Mathematical Tables},
New York: Dover Publications Inc.


}
\author{ T. W. Yee, with the help of Garry J. Tee. }
\note{
  Estimation of the parameter of the
  zeta distribution can be achieved with
  \code{\link{zetaff}}.



}

\seealso{
  \code{\link{zetaff}},
  \code{\link{Zeta}},
  \code{\link[VGAMdata]{oazeta}},
  \code{\link[VGAMdata]{oizeta}},
  \code{\link[VGAMdata]{otzeta}},
  \code{\link{lerch}},
  \code{\link[base:Special]{gamma}}.



}
\examples{
zeta(2:10)

\dontrun{
curve(zeta, -13, 0.8, xlim = c(-12, 10), ylim = c(-1, 4),
      col = "orange", las = 1, main = expression({zeta}(x)))
curve(zeta, 1.2,  12, add = TRUE, col = "orange")
abline(v = 0, h = c(0, 1), lty = "dashed", col = "gray")

curve(zeta, -14, -0.4, col = "orange", main = expression({zeta}(x)))
abline(v = 0, h = 0, lty = "dashed", col = "gray")  # Close up plot

x <- seq(0.04, 0.8, len = 100)  # Plot of the first derivative
plot(x, zeta(x, deriv = 1), type = "l", las = 1, col = "blue",
     xlim = c(0.04, 3), ylim = c(-6, 0), main = "zeta'(x)")
x <- seq(1.2, 3, len = 100)
lines(x, zeta(x, deriv = 1), col = "blue")
abline(v = 0, h = 0, lty = "dashed", col = "gray") }

zeta(2) - pi^2 / 6     # Should be 0
zeta(4) - pi^4 / 90    # Should be 0
zeta(6) - pi^6 / 945   # Should be 0
zeta(8) - pi^8 / 9450  # Should be 0
zeta(pi^2 / 6, inv = TRUE) - 2  # Should be 0
zeta(0, deriv = 1) + 0.5 * log(2*pi)  # Should be 0
gamma0 <-  0.5772156649
gamma1 <- -0.07281584548
zeta(0, deriv = 2) -
  gamma1 + 0.5 * (log(2*pi))^2 + pi^2/24 - gamma0^2 / 2  # 0?
zeta(0.5, deriv = 1) + 3.92264613  # Should be 0
zeta(2.0, deriv = 1) + 0.93754825431  # Should be 0
}
\keyword{math}

% curve(zeta, -13, 0.8, xlim = c(-12, 10), ylim = c(-1, 4),
%      col = "orange")
% curve(zeta, 1.2,  12, add = TRUE, col = "orange")
% abline(v = 0, h = c(0,1), lty = "dashed")


%c(zeta(2) - pi^2 / 6, zeta(4) - pi^4 / 90, zeta(6) - pi^6 / 945,
%  zeta(8) - pi^8 / 9450, zeta(0, deriv = 1) + 0.5 * log(2*pi))  # 0?









