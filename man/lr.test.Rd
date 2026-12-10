\name{lr.test}
\alias{lr.test}
%\alias{update_formula}
%\alias{update_default}
% \bold{}
\title{A Likelihood Ratio Test Alternative to
  chisq.test() Based on the Poisson Distribution
}

% Alternative to chisq.test()
% Also Tests
% for Row and Column Effects for a Few Other
% Count Distributions.

\description{
  For contingency tables, this function is an
  alternative to \code{chisq.test} based on the
  likelihood ratio test and Poisson distribution.
  That is, an alternative to Pearson's chi-squared
  test for association.
  Additionally, it can test
  for significant row and/or column effects
  based on three other distributions allowing for
  overdispersion
  relative to the Poisson distribution.

}

%For contingency tables, this function is an
%alternative to \code{chisq.test} based on the
%likelihood ratio test.
%It offers several advantages, such as more accuracy,
%the ability to handle low counts and overdispersion
%relative to the Poisson distribution.


% zz yettodo: change \kappa to \eta_2





\usage{
lr.test(x, y = NULL,
        family = c("Poisson", "GP1", "GP2", "NB2"),
        null.eq.1 = FALSE, reffects = TRUE, ceffects = TRUE,
        trace = FALSE, warn = -1,
        p = rep(1/length(x), length(x)), 
        rescale.p = FALSE)

}
%\method{lrtest}{default}(object, \dots, name = NULL)

%\method{lrtest}{formula}(object, \dots, data = list())



\arguments{
  \item{x, y, p, rescale.p}{
    Same as \code{\link[stats]{chisq.test}}.



  }
  \item{family}{ Character.
    The underlying distribution where
    the first is the default.
    The choices map to the following \pkg{VGAM}
    family functions.
    The variances are also given.
    \tabular{lll}{
      \bold{Choice} \tab \bold{Family function}
      \tab \bold{Variance}  \cr
      \code{"Poisson"}: \tab \code{\link{poissonff}}
      \tab \eqn{\mu}, \cr
      \code{"GP1"}: \tab \code{\link{genpoisson1}}
      \tab \eqn{\mu \exp(e^{\eta_2})}
      with real \eqn{\eta_2}, \cr
      \code{"GP2"}: \tab \code{\link{genpoisson2}}
      \tab \eqn{\mu (1 + e^{\eta_2} \mu)^2}
      with real \eqn{\eta_2}, \cr
      \code{"NB2"}: \tab \code{\link{negbinomial}}
      \tab \eqn{\mu (1 + \mu / e^{\eta_2})}
      with real \eqn{\eta_2}. \cr
    }
    More families may be added in the future.
    If \code{family} is not \code{"Poisson"} then it
    is necessary to set \code{null.eq.1 = TRUE}
    because a saturated model is never used;
    we test a loglinear model in the mean
    with row and/or column effects versus an
    intercept-only model.



%  and their order may change.


  }
  \item{null.eq.1}{Logical.
  If \code{TRUE} then the null hypothesis is that the
  model is intercept-only.
  That is, the regression is of the
  form \code{vglm(c(x) ~ 1, ...)}.
  The default is a Poisson regression
  loglinear model with row and column effects
  (i.e., no interactions) as the null hypothesis
  and a saturated model as the alternative hypothesis.



  }
  \item{reffects, ceffects}{Logical.
    Used only when \code{null.eq.1 = TRUE}.
    Are there row or column effects
    (for the alternative hypothesis)?
    At least one must be \code{TRUE}.


  }
  \item{trace}{Logical.
    Fed into \code{\link{vglm.control}}.


  }
  \item{warn}{
    Fed into the \code{warn} component of
    \code{\link[base]{options}}.
    By default, any warnings are suppressed during
    estimation by \code{\link{vglm}}.
    Setting \code{0} is often the \pkg{R} default,
    and \code{2} creates an error.
    Setting \code{trace = TRUE} is another way to
    monitor convergence.


  }


% \item{data}{
% a data frame containing the variables in the model.
%
% }


}

\details{
  Pearson's chi-squared test for count data is
  foundational to contingency table analysis.
  For a two way table,
  the null hypothesis is that the factors are
  independent, i.e., there is no association.
  Alternatively, a vector of probabilities \code{p}
  can be specified, and then a \emph{goodness-of-fit
  test} is conducted.
By default, this function should return a similar
result as \code{\link{chisq.test}}
for a test of independence or
for an association between two factors or
for a goodness-of-fit test.



When \code{family} is not \code{"Poisson"}
this function tests whether the factor(s) are
statistically significant.
Compared to \code{\link{chisq.test}},
the input is the same and many of the components
of the \code{\link[base]{list}} are the
LRT equivalents.



The LRT has a mixture of good and bad properties.
Firstly, since a likelihood function is central,
one knows exactly what distribution the data
is assumed to come from.
In contrast, Pearson's chi-squared test is
rather heuristic because he did not mention
any count distribution such as the Poisson.
Secondly, the LRT seems empirically not
able to handle low counts as
well as Pearson's chi-squared statistic.
Thirdly,
some dispersion-like parameter and its
standard error is available, depending on \code{family}.
So one can get some idea how close to equidispersion
the data is compared to the Poisson.


%under the null hypothesis.



For the goodness-of-fit test, offsets are used
since each \code{family} member uses
\code{\link{loglink}} for the mean.
The LRT employs the test statistic
\eqn{2(\ell_{max}-\ell_0)}
where \eqn{\ell_{max}}
is an additive model on the log scale.
Always,
\eqn{\ell_{0}} is an intercept-only model
if \code{null.eq.1 = TRUE}.


In each case, a single dispersion parameter
(via the second linear predictor \eqn{\eta_2})
is estimated, over the entire data set.
It is intercept-only.


}


\note{
  Initially, the code was adapted directly from
  \code{\link[stats]{chisq.test}}.
  This function can only test for independence
  between the two factors of a two-way table
  by choosing \code{family = "Poisson"}.
  Testing for an association can be done
  heuristically by \code{\link[stats]{chisq.test}}.


% This function implicitly assumes independence
% between the two factors of a two-way table.


% Simulations show that large tables are needed
% for the p-values to become accurate for models
% having \eqn{M=2} parameters. For example,
% \eqn{10 \times 10$.
% For smaller tables, \code{family = "Poisson"}
% is recommended.




}

\section{Warning }{
  If \code{family} is not \code{"Poisson"}
  sometimes convergence problems will occur, especially
  if the data is approximately equidispersed
  with respect to the Poisson.
  Failure to convergence will definitely occur for
  underdispersed data.
  It pays to try all \code{family}s for a sensitivity
  analysis.
  Setting \code{trace = TRUE} is a method to
  monitor convergence.


% This function calls
% \code{\link[stats]{chisq.test}} which may give
% a warning that can be ignored because the result
% is not really used.
  



}


\value{
  An object similar to what
  \code{\link[stats]{chisq.test}} returns.
  Some additional components are as follows:
  \code{arg.p} is the vector \code{p} after
  possible scaling;
  \code{fit0} and \code{fit1}
  are the two \code{\link{vglm}} models
  (\code{0} under the null hypothesis and
  \code{1} for the saturated model).
  For matrix \code{x},
  dummy variables for the rows and columns
  are given by variables
  \code{factor(row(x))} and 
  \code{factor(col(x))}.
  By default, the first level of
  each is the reference group.
  


  The following component returned by
  \code{\link[stats]{chisq.test}} is \emph{not}
  returned: \code{stdres}. 


}
\references{
Pearson, K. (1900).
X. On the criterion that a given system of
deviations from the probable in the case of a
correlated system of variables is such that it can
be reasonably supposed to have arisen from random
sampling.
\emph{Philosophical Magazine. Series 5},
\bold{50}, 157--175.
\doi{10.1080/14786440009463897}.

}


\seealso{
  \code{\link[stats]{chisq.test}},
  \code{\link{vglm}},
  \code{\link{poissonff}},
  \code{\link{genpoisson1}},
  \code{\link{genpoisson2}},
  \code{\link{negbinomial}},
  \code{\link[base]{row}},
  \code{\link[base]{col}}.

% Want fit1 and fit0 components to be "vglm"s:
%  \code{\link[stats]{glm}},
%  \code{\link[stats]{poisson}}.


}

\examples{# A GOF example from chisq.test():
x <- c(89,37,30,28,2)
p <- c(40,20,20,15,5)
chisq.test(x, p = p, rescale.p = TRUE)
lr.test(x, p = p, rescale.p = TRUE)
lr.test(x, p = p, rescale.p = TRUE, family = "GP2",
        null.eq.1 = TRUE)

# Artificial data
mytab <- matrix(rpois(4 * 4, exp(3)), 4, 4)
chisq.test(mytab)
(Lrt <- lr.test(mytab))
Lrt$observed
Lrt$expected
Lrt$fit0  # Under the null hypothesis
#Lrt$fit1  # Under the alternative hypothesis
}

\keyword{htest}



