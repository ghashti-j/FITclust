\name{fitSSC}
\alias{fitSSC}
\title{Fair Interpolated Transport, Graph Variant}

\usage{
fitSSC(
  dataMat,
  groupVec,
  numClusters,
  deltaFair = 0.05,
  alpha = "uniform",
  tSeq = seq(0, 1, by = 0.02),
  numNeighbors = 7,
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

\item{numNeighbors}{The neighbor rank for local scaling in the embedding.}

\item{fuzzifier}{The fuzzy \eqn{c}-means fuzziness exponent applied on the
embedding.}

\item{numStartBaseline}{The number of random restarts for the baseline fit.}

\item{warmStart}{Logical, whether to align embeddings and warm-start
centroids across the grid.}

\item{verbose}{Logical, whether to print barycenter progress.}
}

\value{
A list describing the selected solution, with components including
\code{clusters}, \code{membership}, the embedding \code{embedding} and
affinity \code{affinity}, the baseline quantities \code{clustersBaseline},
\code{membershipBaseline}, \code{embeddingBaseline}, and
\code{affinityBaseline}, the selected intensity \code{tOptimal}, the swept
diagnostics in \code{history}, and the transported data
\code{dataTransported}.
}

\description{
Applies the Fair Interpolated Transport framework with a soft normalized
spectral clustering family. The spectral embedding is recomputed at each
intensity and aligned to the previous intensity for basis
continuity, and fuzzy \eqn{c}-means is run on the embedding.
}

\references{
  Bezdek, J. C. (1981), \emph{Pattern Recognition with Fuzzy Objective Function Algorithms}, Plenum Press, New York.

  McCann, R. J. (1997), A convexity principle for interacting gases, \emph{Advances in Mathematics 128(1)}, 153–179.

  Zelnik-Manor, L. and Perona, P. (2004), Self-tuning spectral clustering, in \emph{Advances in Neural Information Processing
Systems}, Vol. 17.
}

\seealso{
\code{\link{fitSMM}}, \code{\link{fitSKM}}
}

\examples{
dataMat <- rbind(matrix(rnorm(60), ncol = 2), matrix(rnorm(60) + 5, ncol = 2))
groupVec <- rep(1:2, times = 30)
fit <- fitSSC(dataMat, groupVec, numClusters = 2, tSeq = seq(0, 1, by = 0.1),
              verbose = FALSE)
fit$tOptimal
}
