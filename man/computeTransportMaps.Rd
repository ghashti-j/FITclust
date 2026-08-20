\name{computeTransportMaps}
\alias{computeTransportMaps}
\title{Transport Maps from Groups to the Barycenter}

\usage{
computeTransportMaps(xByGroup, barycenter, plans = NULL)
}

\arguments{
\item{xByGroup}{A list of numeric matrices, one per protected group.}

\item{barycenter}{The \eqn{n \times p} barycenter support matrix.}

\item{plans}{An optional list of transport plans returned by
\code{wassersteinBarycenter}. When \code{NULL} the plans are recomputed.}
}

\value{
A list of numeric matrices, one per group, giving each group's
transported target coordinates on the barycenter support.
}

\description{
Recovers the source-to-barycenter transport maps by barycentric projection.
When the barycenter plans are supplied they are reused by transposition,
since squared-cost optimal transport is symmetric under swapping source and
target.
}

\examples{
xByGroup <- list(matrix(rnorm(40), ncol = 2), matrix(rnorm(60) + 1, ncol = 2))
bary <- wassersteinBarycenter(xByGroup, c(0.5, 0.5), maxIter = 5)
maps <- computeTransportMaps(xByGroup, bary$barycenter, bary$plans)
length(maps)
}
