\name{emGMM}
\alias{emGMM}
\title{Gaussian Mixture Model by Expectation Maximization}

\usage{
emGMM(
  dataMat,
  numClusters,
  initParams = NULL,
  numStart = 5,
  maxIter = 200,
  tol = 1e-06,
  regLambda = 1e-06
)
}

\arguments{
\item{dataMat}{A numeric matrix of observations, \eqn{n \times p}.}

\item{numClusters}{The number of mixture components, \eqn{K}.}

\item{initParams}{An optional list with components \code{weights},
\code{means}, and \code{covariances} giving a warm start. When supplied a
single run is performed.}

\item{numStart}{The number of random restarts when \code{initParams} is
\code{NULL}, each initialized from \eqn{k}-means.}

\item{maxIter}{Maximum number of expectation maximization iterations.}

\item{tol}{Convergence tolerance on the log-likelihood.}

\item{regLambda}{Ridge value added to the diagonal of each component
covariance for numerical stability.}
}

\value{
A list with components \code{weights} (the mixing proportions),
\code{means} (the \eqn{K \times p} component means), \code{covariances} (a list of
\eqn{p \times p} covariance matrices), \code{posterior} (the \eqn{n \times K} posterior assignment
matrix), \code{logLik} (the maximized log-likelihood), and \code{clusters}
(the integer vector of hard assignments obtained by maximum posterior).
}

\description{
Fits a full-covariance Gaussian mixture by the expectation maximization
algorithm with ridge-regularized covariances and an optional warm start.
}

\references{
  Dempster, A. P., Laird, N. M. and Rubin, D. B. (1977), Maximum likelihood from incomplete data via the EM
algorithm, \emph{Journal of the Royal Statistical Society, Series B 39}(1), 1–38.
}

\examples{
dataMat <- rbind(matrix(rnorm(60), ncol = 2), matrix(rnorm(60) + 4, ncol = 2))
fit <- emGMM(dataMat, numClusters = 2, numStart = 2)
table(fit$clusters)
}
