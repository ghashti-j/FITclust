\name{fitSMM}
\alias{fitSMM}
\title{Fair Interpolated Transport, Model Variant}

\usage{
fitSMM(
  dataMat,
  groupVec,
  numClusters,
  deltaFair = 0.05,
  alpha = "uniform",
  tSeq = seq(0, 1, by = 0.02),
  numStartBaseline = 5,
  warmStart = TRUE,
  regLambda = 1e-06,
  verbose = TRUE
)
}

\arguments{
\item{dataMat}{A numeric matrix of observations, \eqn{n \times p}.}

\item{groupVec}{An integer or factor vector of protected-group labels of
length \eqn{n}.}

\item{numClusters}{The number of mixture components, \eqn{K}.}

\item{deltaFair}{The soft-fairness tolerance in the interval from zero to one.}

\item{alpha}{The barycenter weight specification, passed to
\code{resolveAlpha}.}

\item{tSeq}{A numeric grid of transport intensities in the unit interval.}

\item{numStartBaseline}{The number of random restarts for the baseline fit.}

\item{warmStart}{Logical, whether to warm-start the mixture from the previous
intensity along the grid.}

\item{regLambda}{Ridge value added to component covariances for stability.}

\item{verbose}{Logical, whether to print barycenter progress.}
}

\value{
A list describing the selected solution, with components including
\code{clusters}, the posterior \code{membership}, the mixture parameters
\code{weights}, \code{means}, and \code{covariances}, the baseline
quantities \code{clustersBaseline} and \code{membershipBaseline}, the
selected intensity \code{tOptimal}, the swept diagnostics in
\code{history}, and the transported data \code{dataTransported}.
}

\description{
Applies the Fair Interpolated Transport framework with a Gaussian mixture
clustering family. The mixture posteriors serve as the soft memberships, and
the expectation maximization fit is warm-started along the intensity grid.
}

\references{
  Dempster, A. P., Laird, N. M. and Rubin, D. B. (1977), Maximum likelihood from incomplete data via the EM
algorithm, \emph{Journal of the Royal Statistical Society, Series B 39}(1), 1–38.

  McCann, R. J. (1997), A convexity principle for interacting gases, \emph{Advances in Mathematics 128(1)}, 153–179.
}

\seealso{
\code{\link{fitSSC}}, \code{\link{fitSKM}}
}

\examples{
dataMat <- rbind(matrix(rnorm(80), ncol = 2), matrix(rnorm(80) + 4, ncol = 2))
groupVec <- rep(1:2, times = 40)
fit <- fitSMM(dataMat, groupVec, numClusters = 2, tSeq = seq(0, 1, by = 0.1),
              verbose = FALSE)
fit$tOptimal
}
