\name{hardViolation}
\alias{hardViolation}
\title{Hard Group-Fairness Violation}

\usage{
hardViolation(clusters, groupVec)
}

\arguments{
\item{clusters}{An integer vector of cluster labels, one per observation.}

\item{groupVec}{An integer or factor vector of protected-group labels.}
}

\value{
A single non-negative numeric value. Zero indicates exact
proportional representation in every cluster.
}

\description{
Computes the worst-case absolute deviation of any cluster's group share from
the population group proportion, over all clusters and groups, for a hard
partition.
}

\seealso{
\code{\link{softViolation}}
}

\examples{
clusters <- rep(1:2, each = 50)
groupVec <- rep(1:2, times = 50)
hardViolation(clusters, groupVec)
}
