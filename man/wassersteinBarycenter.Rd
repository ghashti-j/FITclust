\name{wassersteinBarycenter}
\alias{wassersteinBarycenter}
\title{Wasserstein-2 Barycenter on a Fixed Support}

\usage{
wassersteinBarycenter(
  xByGroup,
  alpha,
  init = c("pooled", "weightedMean"),
  maxIter = 30,
  tol = 1e-04,
  verbose = FALSE
)
}

\arguments{
\item{xByGroup}{A list of numeric matrices, one per protected group, each
with \eqn{p} columns.}

\item{alpha}{A numeric vector of barycenter weights of length equal to
\code{length(xByGroup)}, summing to one.}

\item{init}{A character string selecting the initial support, either
\code{"pooled"} (all group rows stacked) or \code{"weightedMean"}.}

\item{maxIter}{Maximum number of fixed-point iterations.}

\item{tol}{Convergence tolerance on the largest change in support between
iterations.}

\item{verbose}{Logical, whether to print per-iteration progress.}
}

\value{
A list with components \code{barycenter} (the \eqn{n \times p} support matrix),
\code{plans} (the list of optimal transport plans from the final
iteration), \code{iter} (the number of iterations run), and
\code{converged} (logical).
}

\description{
Computes the Wasserstein-2 barycenter of a collection of group-conditional
empirical distributions using the fixed-point iteration of Alvarez-Esteban
et al. (2016).
}

\references{
  Alvarez-Esteban, P. C., del Barrio, E., Cuesta-Albertos, J. A. and Matr´an, C. (2016), A fixed-point approach to
barycenters in Wasserstein space, \emph{Journal of Mathematical Analysis and Applications 441}(2), 744–762.
}

\examples{
xByGroup <- list(matrix(rnorm(40), ncol = 2), matrix(rnorm(60) + 1, ncol = 2))
fit <- wassersteinBarycenter(xByGroup, c(0.5, 0.5), maxIter = 5)
dim(fit$barycenter)
}

