\name{softViolation}
\alias{softViolation}
\title{Soft Group-Fairness Violation}

\usage{
softViolation(membership, groupVec)
}

\arguments{
\item{membership}{A non-negative numeric membership matrix of size \eqn{n \times K},
whose rows give each observation's soft assignment across the \eqn{K} clusters.}

\item{groupVec}{An integer or factor vector of protected-group labels of
length \eqn{n}.}
}

\value{
A single non-negative numeric value.
}

\description{
Computes the worst-case absolute deviation of any cluster's soft group share
from the population group proportion, over all clusters and groups, for a
soft membership matrix.
}

\seealso{
\code{\link{hardViolation}}
}

\examples{
membership <- matrix(runif(200), ncol = 2)
membership <- membership / rowSums(membership)
groupVec <- rep(1:2, times = 50)
softViolation(membership, groupVec)
}
