#' Squared Euclidean Distance Matrix
#' Computes the matrix of squared Euclidean distances between the rows of two
#' matrices.
#'
#' @param xMat A numeric matrix of size n by p.
#' @param yMat A numeric matrix of size m by p.
#'
#' @return An n by m numeric matrix whose entry in row i and column j is the
#'   squared Euclidean distance between row i of \code{xMat} and row j of
#'   \code{yMat}.
#'
#' @examples
#' xMat <- matrix(rnorm(20), ncol = 2)
#' yMat <- matrix(rnorm(10), ncol = 2)
#' distMatrix(xMat, yMat)
#'
#' @export
distMatrix <- function(xMat, yMat) {
  xMat <- as.matrix(xMat)
  yMat <- as.matrix(yMat)
  distSq <- outer(rowSums(xMat^2), rowSums(yMat^2), "+") - 2 * (xMat %*% t(yMat))
  distSq[distSq < 0] <- 0
  distSq
}

#' Resolve Barycenter Weights
#' Converts a weight specification into a length-G vector of barycenter weights
#' that sum to one, where G is the number of protected groups.
#'
#' @param alpha Either a character string, one of \code{"uniform"},
#'   \code{"proportional"}, or \code{"inverseProportional"}, or a numeric vector
#'   of length G giving custom non-negative weights.
#' @param groupVec An integer or factor vector of protected-group labels, one
#'   entry per observation.
#' @param groups A vector of the unique group labels, in the order the returned
#'   weights should follow.
#'
#' @return A named numeric vector of length G that sums to one.
#'
#' @details Proportional weights are the group frequencies. Inverse
#'   proportional weights are proportional to the reciprocals of the group
#'   frequencies and then renormalized. A custom numeric \code{alpha} is checked
#'   for length, non-negativity, and a positive sum, then renormalized.
#'
#' @examples
#' groupVec <- rep(1:2, times = c(30, 70))
#' resolveAlpha("proportional", groupVec, sort(unique(groupVec)))
#'
#' @export
resolveAlpha <- function(alpha, groupVec, groups) {
  numGroups <- length(groups)
  numObs <- length(groupVec)
  groupProp <- as.numeric(table(groupVec)[as.character(groups)]) / numObs
  if (is.character(alpha)) {
    alphaVec <- switch(alpha,
      "uniform"             = rep(1 / numGroups, numGroups),
      "proportional"        = groupProp,
      "inverseProportional" = (1 / groupProp) / sum(1 / groupProp),
      stop("alpha must be 'uniform', 'proportional', 'inverseProportional', or numeric of length ",
           numGroups))
  } else if (is.numeric(alpha)) {
    if (length(alpha) != numGroups)
      stop(sprintf("custom alpha must have length %d, received %d", numGroups, length(alpha)))
    if (any(alpha < 0)) stop("alpha entries must be non-negative")
    if (sum(alpha) <= 0) stop("alpha must sum to a positive number")
    alphaVec <- alpha / sum(alpha)
  } else {
    stop("alpha must be a character string or a numeric vector")
  }
  names(alphaVec) <- as.character(groups)
  alphaVec
}

#' Wasserstein-2 Barycenter on a Fixed Support
#' Computes the Wasserstein-2 barycenter of a collection of group-conditional
#' empirical distributions using the fixed-point iteration of Alvarez-Esteban
#' et al. (2016).
#'
#' @param xByGroup A list of numeric matrices, one per protected group, each
#'   with p columns.
#' @param alpha A numeric vector of barycenter weights of length equal to
#'   \code{length(xByGroup)}, summing to one.
#' @param init A character string selecting the initial support, either
#'   \code{"pooled"} (all group rows stacked) or \code{"weightedMean"}.
#' @param maxIter Maximum number of fixed-point iterations.
#' @param tol Convergence tolerance on the largest change in support between
#'   iterations.
#' @param verbose Logical, whether to print per-iteration progress.
#'
#' @return A list with components \code{barycenter} (the n by p support matrix),
#'   \code{plans} (the list of optimal transport plans from the final
#'   iteration), \code{iter} (the number of iterations run), and
#'   \code{converged} (logical).
#'
#' @references Alvarez-Esteban, P. C., del Barrio, E., Cuesta-Albertos, J. A.,
#'   and Matran, C. (2016). A fixed-point approach to barycenters in
#'   Wasserstein space.
#'
#' @examples
#' xByGroup <- list(matrix(rnorm(40), ncol = 2), matrix(rnorm(60) + 1, ncol = 2))
#' fit <- wassersteinBarycenter(xByGroup, c(0.5, 0.5), maxIter = 5)
#' dim(fit$barycenter)
#'
#' @importFrom transport transport
#' @importFrom Matrix sparseMatrix
#' @export
wassersteinBarycenter <- function(xByGroup, alpha, init = c("pooled", "weightedMean"),
                                  maxIter = 30, tol = 1e-4, verbose = FALSE) {
  init <- match.arg(init)
  numGroups <- length(xByGroup)
  groupSizes <- vapply(xByGroup, nrow, integer(1))
  numAtoms <- sum(groupSizes)
  numDim <- ncol(xByGroup[[1]])
  if (init == "pooled") {
    barycenter <- do.call(rbind, xByGroup)
  } else {
    groupMeans <- t(vapply(xByGroup, colMeans, numeric(numDim)))
    meanVec <- as.numeric(t(groupMeans) %*% alpha)
    barycenter <- matrix(meanVec, numAtoms, numDim, byrow = TRUE) +
      matrix(rnorm(numAtoms * numDim, sd = 1e-3), numAtoms, numDim)
  }
  lastPlans <- vector("list", numGroups)
  change <- Inf
  iter <- 0L
  for (iter in seq_len(maxIter)) {
    updated <- matrix(0, numAtoms, numDim)
    for (g in seq_len(numGroups)) {
      groupMat <- xByGroup[[g]]
      groupSize <- groupSizes[g]
      plan <- transport(a = rep(groupSize, numAtoms), b = rep(numAtoms, groupSize),
                        costm = distMatrix(barycenter, groupMat), method = "networkflow")
      lastPlans[[g]] <- plan
      planMat <- sparseMatrix(i = plan$from, j = plan$to, x = plan$mass,
                              dims = c(numAtoms, groupSize))
      updated <- updated + alpha[g] * (as.matrix(planMat %*% groupMat) / groupSize)
    }
    change <- max(abs(updated - barycenter))
    barycenter <- updated
    if (verbose) cat(sprintf("  barycenter iter %2d: max change = %.6f\n", iter, change))
    if (change < tol) break
  }
  list(barycenter = barycenter, plans = lastPlans, iter = iter, converged = change < tol)
}

#' Transport Maps from Groups to the Barycenter
#' Recovers the source-to-barycenter transport maps by barycentric projection.
#' When the barycenter plans are supplied they are reused by transposition,
#' since squared-cost optimal transport is symmetric under swapping source and
#' target.
#' @param xByGroup A list of numeric matrices, one per protected group.
#' @param barycenter The n by p barycenter support matrix.
#' @param plans An optional list of transport plans returned by
#'   \code{wassersteinBarycenter}. When \code{NULL} the plans are recomputed.
#'
#' @return A list of numeric matrices, one per group, giving each group's
#'   transported target coordinates on the barycenter support.
#'
#' @examples
#' xByGroup <- list(matrix(rnorm(40), ncol = 2), matrix(rnorm(60) + 1, ncol = 2))
#' bary <- wassersteinBarycenter(xByGroup, c(0.5, 0.5), maxIter = 5)
#' maps <- computeTransportMaps(xByGroup, bary$barycenter, bary$plans)
#' length(maps)
#'
#' @importFrom transport transport
#' @importFrom Matrix sparseMatrix
#' @export
computeTransportMaps <- function(xByGroup, barycenter, plans = NULL) {
  numGroups <- length(xByGroup)
  numAtoms <- nrow(barycenter)
  groupSizes <- vapply(xByGroup, nrow, integer(1))
  targets <- vector("list", numGroups)
  for (g in seq_len(numGroups)) {
    groupMat <- xByGroup[[g]]
    groupSize <- groupSizes[g]
    if (!is.null(plans) && !is.null(plans[[g]])) {
      planG <- plans[[g]]
      plan <- data.frame(from = planG$to, to = planG$from, mass = planG$mass)
    } else {
      plan <- transport(a = rep(numAtoms, groupSize), b = rep(groupSize, numAtoms),
                        costm = distMatrix(groupMat, barycenter), method = "networkflow")
    }
    planMat <- sparseMatrix(i = plan$from, j = plan$to, x = plan$mass,
                            dims = c(groupSize, numAtoms))
    targets[[g]] <- as.matrix(planMat %*% barycenter) / numAtoms
  }
  targets
}

#' Build a Transport Interpolation Closure
#' Precomputes the Wasserstein-2 barycenter and the group transport maps for a
#' data set, and returns a closure that produces the transported data at any
#' transport intensity by McCann interpolation.
#'
#' @param dataMat A numeric matrix of observations, n by p.
#' @param groupVec An integer or factor vector of protected-group labels of
#'   length n.
#' @param alphaVec A numeric vector of barycenter weights, one per group,
#'   summing to one.
#' @param maxBaryIter Maximum number of barycenter fixed-point iterations.
#' @param tol Convergence tolerance for the barycenter iteration.
#' @param baryInit Initial barycenter support, passed to
#'   \code{wassersteinBarycenter}.
#' @param verbose Logical, whether to print barycenter progress.
#'
#' @return A list with components \code{fn} (a function of a scalar or
#'   length-G intensity \code{t} returning the transported n by p matrix),
#'   \code{barycenter}, \code{targets}, \code{idxByGroup}, \code{groups},
#'   \code{baryConverged}, and \code{baryIter}.
#'
#' @details At intensity \code{t} the transported coordinates of an observation
#'   in group g are \code{(1 - t)} times the original coordinates plus \code{t}
#'   times the transported target. A vector \code{t} applies a per-group
#'   intensity.
#'
#' @examples
#' dataMat <- rbind(matrix(rnorm(40), ncol = 2), matrix(rnorm(60) + 2, ncol = 2))
#' groupVec <- rep(1:2, times = c(20, 30))
#' transport <- buildTransport(dataMat, groupVec, c(0.5, 0.5))
#' halfway <- transport$fn(0.5)
#' dim(halfway)
#'
#' @export
buildTransport <- function(dataMat, groupVec, alphaVec, maxBaryIter = 30, tol = 1e-4,
                           baryInit = "pooled", verbose = FALSE) {
  dataMat <- as.matrix(dataMat)
  groups <- sort(unique(groupVec))
  numGroups <- length(groups)
  idxByGroup <- lapply(groups, function(g) which(groupVec == g))
  xByGroup <- lapply(idxByGroup, function(idx) dataMat[idx, , drop = FALSE])
  bary <- wassersteinBarycenter(xByGroup, alphaVec, init = baryInit,
                                maxIter = maxBaryIter, tol = tol, verbose = verbose)
  targets <- computeTransportMaps(xByGroup, bary$barycenter, plans = bary$plans)
  fn <- function(t) {
    if (length(t) == 1) t <- rep(t, numGroups)
    transported <- dataMat
    for (g in seq_len(numGroups)) {
      idx <- idxByGroup[[g]]
      transported[idx, ] <- (1 - t[g]) * dataMat[idx, , drop = FALSE] + t[g] * targets[[g]]
    }
    transported
  }
  list(fn = fn, barycenter = bary$barycenter, targets = targets, idxByGroup = idxByGroup,
       groups = groups, baryConverged = bary$converged, baryIter = bary$iter)
}

#' Hard Group-Fairness Violation
#' Computes the worst-case absolute deviation of any cluster's group share from
#' the population group proportion, over all clusters and groups, for a hard
#' partition.
#'
#' @param clusters An integer vector of cluster labels, one per observation.
#' @param groupVec An integer or factor vector of protected-group labels.
#'
#' @return A single non-negative numeric value. Zero indicates exact
#'   proportional representation in every cluster.
#'
#' @examples
#' clusters <- rep(1:2, each = 50)
#' groupVec <- rep(1:2, times = 50)
#' hardViolation(clusters, groupVec)
#'
#' @export
hardViolation <- function(clusters, groupVec) {
  clusters <- as.integer(clusters)
  groups <- sort(unique(groupVec))
  numGroups <- length(groups)
  groupProp <- as.numeric(table(groupVec)[as.character(groups)]) / length(groupVec)
  maxViol <- 0
  for (k in sort(unique(clusters))) {
    inCluster <- clusters == k
    if (!any(inCluster)) next
    for (g in seq_len(numGroups)) {
      viol <- abs(mean(groupVec[inCluster] == groups[g]) - groupProp[g])
      if (viol > maxViol) maxViol <- viol
    }
  }
  maxViol
}

#' Soft Group-Fairness Violation
#' Computes the worst-case absolute deviation of any cluster's soft group share
#' from the population group proportion, over all clusters and groups, for a
#' soft membership matrix.
#'
#' @param membership A non-negative numeric membership matrix of size n by K,
#'   whose rows give each observation's soft assignment across the K clusters.
#' @param groupVec An integer or factor vector of protected-group labels of
#'   length n.
#'
#' @return A single non-negative numeric value. Columns carrying negligible
#'   total mass are skipped.
#'
#' @examples
#' membership <- matrix(runif(200), ncol = 2)
#' membership <- membership / rowSums(membership)
#' groupVec <- rep(1:2, times = 50)
#' softViolation(membership, groupVec)
#'
#' @export
softViolation <- function(membership, groupVec) {
  membership <- as.matrix(membership)
  numClusters <- ncol(membership)
  groups <- sort(unique(groupVec))
  numGroups <- length(groups)
  groupProp <- as.numeric(table(groupVec)[as.character(groups)]) / length(groupVec)
  maxViol <- 0
  for (k in seq_len(numClusters)) {
    colMass <- sum(membership[, k])
    if (colMass < 1e-12) next
    for (g in seq_len(numGroups)) {
      viol <- abs(sum(membership[groupVec == groups[g], k]) / colMass - groupProp[g])
      if (viol > maxViol) maxViol <- viol
    }
  }
  maxViol
}

#' Validate a Transport-Intensity Grid
#' Checks that a transport-intensity grid is numeric and lies in the unit
#' interval, then returns it sorted with duplicates removed.
#'
#' @param tSeq A numeric vector of transport intensities.
#'
#' @return The validated grid, sorted in increasing order with duplicates
#'   removed.
#'
#' @examples
#' validateGrid(c(0, 0.5, 0.5, 1))
#'
#' @export
validateGrid <- function(tSeq) {
  if (!is.numeric(tSeq) || length(tSeq) < 1) stop("tSeq must be numeric of length at least one")
  if (any(tSeq < 0 | tSeq > 1)) stop("tSeq entries must lie in the interval from zero to one")
  sort(unique(tSeq))
}

#' Alignment of Spectral Embeddings
#' Rotates one spectral embedding to best match a reference embedding in
#' Frobenius norm.
#'
#' @param newEmbed A numeric matrix, the embedding to rotate.
#' @param refEmbed A numeric matrix of the same dimension, the reference
#'   embedding.
#'
#' @return The rotated embedding, a numeric matrix of the same dimension as
#'   \code{newEmbed}.
#'
#' @examples
#' refEmbed <- matrix(rnorm(30), ncol = 3)
#' newEmbed <- refEmbed %*% qr.Q(qr(matrix(rnorm(9), 3)))
#' aligned <- procrustesAlign(newEmbed, refEmbed)
#' dim(aligned)
#'
#' @export
procrustesAlign <- function(newEmbed, refEmbed) {
  decomp <- svd(crossprod(newEmbed, refEmbed))
  newEmbed %*% (decomp$u %*% t(decomp$v))
}
