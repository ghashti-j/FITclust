\name{fcm}
\alias{fcm}
\title{Fuzzy c-means Clustering}

\usage{
fcm(
  dataMat,
  numClusters,
  fuzzifier = 2,
  initCenters = NULL,
  numStart = 5,
  maxIter = 100,
  tol = 1e-06
)
}

\arguments{
\item{dataMat}{A numeric matrix of observations, \eqn{n \times p}.}

\item{numClusters}{The number of clusters, \eqn{K}.}

\item{fuzzifier}{The fuzziness exponent, greater than one.}

\item{initCenters}{An optional \eqn{K \times p} matrix of initial centroids. When
supplied, \code{numStart} is ignored and one run is performed.}

\item{numStart}{The number of random restarts when \code{initCenters} is
\code{NULL}.}

\item{maxIter}{Maximum number of iterations per run.}

\item{tol}{Convergence tolerance on the largest centroid change.}
}

\value{
A list with components \code{membership} (the \eqn{n \times K} soft membership
matrix), \code{centers} (the \eqn{K \times p} centroid matrix), \code{objective}
(the fuzzy objective value), and \code{clusters} (the integer vector of
hard assignments obtained by maximum membership).
}

\description{
Fits fuzzy \eqn{c}-means with an optional warm start from supplied centroids. When
initial centroids are given a single run is performed, otherwise the best of
several random restarts is returned.
}

\references{
  Bezdek, J. C. (1981), \emph{Pattern Recognition with Fuzzy Objective Function Algorithms}, Plenum Press, New York.
}

\examples{
dataMat <- rbind(matrix(rnorm(40), ncol = 2), matrix(rnorm(40) + 4, ncol = 2))
fit <- fcm(dataMat, numClusters = 2, numStart = 3)
table(fit$clusters)
}
