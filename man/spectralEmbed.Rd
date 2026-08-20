\name{spectralEmbed}
\alias{spectralEmbed}
\title{Self-Tuning Spectral Embedding}

\usage{
spectralEmbed(dataMat, numClusters, numNeighbors = 7)
}

\arguments{
\item{dataMat}{A numeric matrix of observations, \eqn{n \times p}.}

\item{numClusters}{The embedding dimension, \eqn{K}.}

\item{numNeighbors}{The neighbor rank used for local scaling.}
}

\value{
A list with components \code{embedding} (the \eqn{n \times K} row-normalized
eigenvector matrix), \code{affinity} (the \eqn{n \times n} affinity matrix),
\code{scale} (the per-observation local scale), and \code{eigenvalues}
(the \eqn{K} smallest eigenvalues used).
}

\description{
Constructs a self-tuning spectral embedding with local scaling, forms the
symmetric normalized Laplacian, and returns the row-normalized top
eigenvectors.
}

\references{
  Zelnik-Manor, L. and Perona, P. (2004), Self-tuning spectral clustering, in \emph{Advances in Neural Information Processing
Systems}, Vol. 17.
}

\examples{
dataMat <- rbind(matrix(rnorm(40), ncol = 2), matrix(rnorm(40) + 5, ncol = 2))
embed <- spectralEmbed(dataMat, numClusters = 2)
dim(embed$embedding)
}

