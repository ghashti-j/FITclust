\name{resolveAlpha}
\alias{resolveAlpha}
\title{Resolve Barycenter Weights}

\usage{
resolveAlpha(alpha, groupVec, groups)
}

\arguments{
\item{alpha}{Either a character string, one of \code{"uniform"},
\code{"proportional"}, or \code{"inverseProportional"}, or a numeric vector
of length \eqn{G} giving custom non-negative weights.}

\item{groupVec}{An integer or factor vector of protected-group labels, one
entry per observation.}

\item{groups}{A vector of the unique group labels, in the order the returned
weights should follow.}
}

\value{
A named numeric vector of length \eqn{G} that sums to one.
}

\description{
Converts a weight specification into a length-\eqn{G} vector of barycenter weights
that sum to one, where \eqn{G} is the number of protected groups.
}

\details{
Proportional weights are the group frequencies. Inverse
proportional weights are proportional to the reciprocals of the group
frequencies and then renormalized. A custom numeric \code{alpha} is checked
for length, non-negativity, and a positive sum, then renormalized.
}

\examples{
groupVec <- rep(1:2, times = c(30, 70))
resolveAlpha("proportional", groupVec, sort(unique(groupVec)))
}
