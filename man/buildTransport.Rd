\name{buildTransport}
\alias{buildTransport}
\title{Build a Transport Interpolation}

\usage{
buildTransport(
  dataMat,
  groupVec,
  alphaVec,
  maxBaryIter = 30,
  tol = 1e-04,
  baryInit = "pooled",
  verbose = FALSE
)
}

\arguments{
\item{dataMat}{A numeric matrix of observations, \eqn{n \times p}.}

\item{groupVec}{An integer or factor vector of protected-group labels of
length \eqn{n}.}

\item{alphaVec}{A numeric vector of barycenter weights, one per group,
summing to one.}

\item{maxBaryIter}{Maximum number of barycenter fixed-point iterations.}

\item{tol}{Convergence tolerance for the barycenter iteration.}

\item{baryInit}{Initial barycenter support, passed to
\code{wassersteinBarycenter}.}

\item{verbose}{Logical, whether to print barycenter progress.}
}

\value{
A list with components \code{fn} (a function of a scalar or
length-\eqn{G} intensity \code{t} returning the transported \eqn{n \times p} matrix),
\code{barycenter}, \code{targets}, \code{idxByGroup}, \code{groups},
\code{baryConverged}, and \code{baryIter}.
}

\description{
Precomputes the Wasserstein-2 barycenter and the group transport maps for a
data set, and returns a closure that produces the transported data at any
transport intensity by McCann interpolation.
}

\details{
At intensity \code{t} the transported coordinates of an observation
in group \eqn{g} are \code{(1 - t)} times the original coordinates plus \code{t}
times the transported target. A vector \code{t} applies a per-group
intensity.
}

\examples{
dataMat <- rbind(matrix(rnorm(40), ncol = 2), matrix(rnorm(60) + 2, ncol = 2))
groupVec <- rep(1:2, times = c(20, 30))
transport <- buildTransport(dataMat, groupVec, c(0.5, 0.5))
halfway <- transport$fn(0.5)
dim(halfway)
}
