\name{validateGrid}
\alias{validateGrid}
\title{Validate a Transport-Intensity Grid}

\usage{
validateGrid(tSeq)
}

\arguments{
\item{tSeq}{A numeric vector of transport intensities.}
}

\value{
The validated grid, sorted in increasing order with duplicates
removed.
}

\description{
Checks that a transport-intensity grid is numeric and lies in the unit
interval, then returns it sorted with duplicates removed.
}

\examples{
validateGrid(c(0, 0.5, 0.5, 1))
}
