\name{glubb}
\alias{glubb}
\docType{data}
\title{ Glubb's Life of Empires Data }
\description{
  Glubb's (1976) essay on the rise and fall of empires 
  included a data set of the lifetime of almost
  a dozen empires (great nations).


}
\usage{data(glubb)}
\format{
  A vector of length 11, in units of a year.
  They cover a period of 3,000 years, around
  the time period of recorded written history.


}
\details{
The vector has names which are abbreviated for convenience.
In full, they are (in order):
Assyria,
Persia (Cyrus and his descendants),
Greece (Alexander and his successors),
Roman Republic,
Roman Empire,
Arab Empire,
Mameluke Empire,
Ottoman Empire,
Spain,
Romanov Russia,
Britain.
The exact time periods for these are given in his essay.
He attributed 250 years to ten generations.



His six stages are:
The Age of Pioneers (outburst),
The Age of Conquests,
The Age of Commerce,
The Age of Affluence,
The Age of Intellect,
The Age of Decadence.



}
\source{
  The document can be obtained in \code{.pdf} form
  from the internet.


}
\references{
  Glubb, J. (1976).
  The Fate of Empires and Search for Survival.
  \emph{William Blackwood & Sons Ltd}, 
  Edinburgh, Scotland.
  pp. 1--23.


}
\examples{
stem(glubb, 5)
t.test(glubb, mu = 250)
}
\keyword{datasets}

