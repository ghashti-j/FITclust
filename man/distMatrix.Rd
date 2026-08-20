\name{distMatrix}
\alias{distMatrix}
\title{Squared Euclidean Distance Matrix}

\usage{
distMatrix(xMat, yMat)
}

\arguments{
\item{xMat}{A numeric matrix of size \eqn{n \times p}.}

\item{yMat}{A numeric matrix of size \eqn{m \times p}.}
}

\value{
An \eqn{n \times m} numeric matrix whose entry in row \eqn{i} and column \eqn{j} is the
squared Euclidean distance between row \eqn{i} of \code{xMat} and row \eqn{j} of
\code{yMat}.
}

\description{
Computes the matrix of squared Euclidean distances between the rows of two
matrices.
}

\examples{
xMat <- matrix(rnorm(20), ncol = 2)
yMat <- matrix(rnorm(10), ncol = 2)
distMatrix(xMat, yMat)
}
