\name{fitSKM}
\alias{fitSKM}
\title{Fair Interpolated Transport, Centroid Variant}

\usage{
fitSKM(
  dataMat,
  groupVec,
  numClusters,
  deltaFair = 0.05,
  alpha = "uniform",
  tSeq = seq(0, 1, by = 0.02),
  fuzzifier = 2,
  numStartBaseline = 5,
  warmStart = TRUE,
  verbose = TRUE
)
}

\arguments{
\item{dataMat}{A numeric matrix of observations, \eqn{n \times p}.}

\item{groupVec}{An integer or factor vector of protected-group labels of
length \eqn{n}.}

\item{numClusters}{The number of clusters, \eqn{K}.}

\item{deltaFair}{The soft-fairness tolerance in the interval from zero to one.}

\item{alpha}{The barycenter weight specification, passed to
\code{resolveAlpha}.}

\item{tSeq}{A numeric grid of transport intensities in the unit interval.}

\item{fuzzifier}{The fuzzy c-means fuzziness exponent.}

\item{numStartBaseline}{The number of random restarts for the baseline fit
at intensity zero.}

\item{warmStart}{Logical, whether to warm-start each intensity from the
previous solution along the grid.}

\item{verbose}{Logical, whether to print barycenter progress.}
}

\value{
A list describing the selected solution, with components including
\code{clusters}, \code{centers}, \code{membership}, the baseline
quantities \code{clustersBaseline}, \code{centersBaseline}, and
\code{membershipBaseline}, the selected intensity \code{tOptimal}, the
swept diagnostics in \code{history}, and the transported data
\code{dataTransported}.
}

\description{
Applies the Fair Interpolated Transport framework with a fuzzy \eqn{c}-means
clustering family. The data are transported toward the Wasserstein-2
barycenter along a grid of intensities, and the smallest intensity at which
the soft-fairness violation falls within the tolerance is selected.
}

\details{
When no grid intensity satisfies the tolerance, the solution at the
intensity minimizing the soft violation is returned with a warning. Warm
starting follows the McCann interpolation path so that adjacent
intensities give similar clusterings.
}

\references{
     Bezdek, J. C. (1981), \emph{Pattern Recognition with Fuzzy Objective Function Algorithms}, Plenum Press, New York.

     McCann, R. J. (1997), A convexity principle for interacting gases, \emph{Advances in Mathematics 128(1)}, 153–179.
}

\seealso{
\code{\link{fitSMM}}, \code{\link{fitSSC}}
}

\examples{
dataMat <- rbind(matrix(rnorm(60), ncol = 2), matrix(rnorm(60) + 4, ncol = 2))
groupVec <- rep(1:2, times = 30)
fit <- fitSKM(dataMat, groupVec, numClusters = 2, tSeq = seq(0, 1, by = 0.1),
              verbose = FALSE)
fit$tOptimal
}
