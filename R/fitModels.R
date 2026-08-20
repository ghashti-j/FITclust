#' Fair Interpolated Transport, Centroid Variant
#'
#' Applies the Fair Interpolated Transport framework with a fuzzy c-means
#' clustering.
#'
#' @param dataMat A numeric matrix of observations, n by p.
#' @param groupVec An integer or factor vector of protected-group labels of
#'   length n.
#' @param numClusters The number of clusters, K.
#' @param deltaFair The soft-fairness tolerance in the interval from zero to one.
#' @param alpha The barycenter weight specification, passed to
#'   \code{resolveAlpha}.
#' @param tSeq A numeric grid of transport intensities in the unit interval.
#' @param fuzzifier The fuzzy c-means fuzziness exponent.
#' @param numStartBaseline The number of random restarts for the baseline fit
#'   at intensity zero.
#' @param warmStart Logical, whether to warm-start each intensity from the
#'   previous solution along the grid.
#' @param verbose Logical, whether to print barycenter progress.
#'
#' @return A list describing the selected solution, with components including
#'   \code{clusters}, \code{centers}, \code{membership}, the baseline
#'   quantities \code{clustersBaseline}, \code{centersBaseline}, and
#'   \code{membershipBaseline}, the selected intensity \code{tOptimal}, the
#'   swept diagnostics in \code{history}, and the transported data
#'   \code{dataTransported}.
#'
#' @details When no grid intensity satisfies the tolerance, the solution at the
#'   intensity minimizing the soft violation is returned with a warning. Warm
#'   starting follows the McCann interpolation path so that adjacent
#'   intensities give similar clusterings.
#'
#' @examples
#' dataMat <- rbind(matrix(rnorm(60), ncol = 2), matrix(rnorm(60) + 4, ncol = 2))
#' groupVec <- rep(1:2, times = 30)
#' fit <- fitSKM(dataMat, groupVec, numClusters = 2, tSeq = seq(0, 1, by = 0.1),
#'               verbose = FALSE)
#' fit$tOptimal
#'
#' @export
fitSKM <- function(dataMat, groupVec, numClusters, deltaFair = 0.05, alpha = "uniform",
                   tSeq = seq(0, 1, by = 0.02), fuzzifier = 2, numStartBaseline = 5,
                   warmStart = TRUE, verbose = TRUE) {
  dataMat <- as.matrix(dataMat)
  tSeq <- validateGrid(tSeq)
  groups <- sort(unique(groupVec))
  alphaVec <- resolveAlpha(alpha, groupVec, groups)
  transport <- buildTransport(dataMat, groupVec, alphaVec, verbose = verbose)
  runFit <- function(transported, init)
    fcm(transported, numClusters, fuzzifier = fuzzifier, initCenters = init,
        numStart = numStartBaseline)
  baseline <- runFit(dataMat, NULL)
  violBaseline <- softViolation(baseline$membership, groupVec)
  history <- data.frame(t = tSeq, violationSoft = NA_real_, violationHard = NA_real_,
                        fair = NA, objective = NA_real_, transportCost = NA_real_)
  prevCenters <- NULL
  tOptimal <- NA
  bestFit <- NULL
  bestTransported <- NULL
  for (i in seq_along(tSeq)) {
    t <- tSeq[i]
    transported <- transport$fn(t)
    initCenters <- if (warmStart && !is.null(prevCenters)) prevCenters else NULL
    fit <- runFit(transported, initCenters)
    prevCenters <- fit$centers
    violSoft <- softViolation(fit$membership, groupVec)
    history$violationSoft[i] <- violSoft
    history$violationHard[i] <- hardViolation(fit$clusters, groupVec)
    history$fair[i] <- violSoft <= deltaFair
    history$objective[i] <- fit$objective
    history$transportCost[i] <- sum((transported - dataMat)^2)
    if (violSoft <= deltaFair && is.na(tOptimal)) {
      tOptimal <- t
      bestFit <- fit
      bestTransported <- transported
    }
  }
  if (is.na(tOptimal)) {
    warning("no feasible intensity at tolerance ", deltaFair,
            "; returning the minimum soft-violation solution")
    j <- which.min(history$violationSoft)
    tOptimal <- tSeq[j]
    bestTransported <- transport$fn(tOptimal)
    bestFit <- runFit(bestTransported, NULL)
  }
  list(dataOriginal = dataMat, dataTransported = bestTransported, clusters = bestFit$clusters,
       centers = bestFit$centers, membership = bestFit$membership,
       clustersBaseline = baseline$clusters, centersBaseline = baseline$centers,
       membershipBaseline = baseline$membership,
       violation = softViolation(bestFit$membership, groupVec), violationBaseline = violBaseline,
       tOptimal = tOptimal, history = history, groupVec = groupVec, groups = groups,
       alpha = alphaVec, barycenter = transport$barycenter, targets = transport$targets,
       method = "fitSKM",
       params = list(numClusters = numClusters, deltaFair = deltaFair, tSeq = tSeq,
                     fuzzifier = fuzzifier, numStartBaseline = numStartBaseline,
                     warmStart = warmStart))
}

#' Fair Interpolated Transport, Graph Variant
#'
#' Applies the Fair Interpolated Transport framework with a soft normalized
#' spectral clustering family. The spectral embedding is recomputed at each
#' intensity and aligned to the previous intensity for basis
#' continuity, and fuzzy c-means is run on the embedding.
#'
#' @param dataMat A numeric matrix of observations, n by p.
#' @param groupVec An integer or factor vector of protected-group labels of
#'   length n.
#' @param numClusters The number of clusters, K.
#' @param deltaFair The soft-fairness tolerance in the interval from zero to one.
#' @param alpha The barycenter weight specification, passed to
#'   \code{resolveAlpha}.
#' @param tSeq A numeric grid of transport intensities in the unit interval.
#' @param numNeighbors The neighbor rank for local scaling in the embedding.
#' @param fuzzifier The fuzzy c-means fuzziness exponent applied on the
#'   embedding.
#' @param numStartBaseline The number of random restarts for the baseline fit.
#' @param warmStart Logical, whether to align embeddings and warm-start
#'   centroids across the grid.
#' @param verbose Logical, whether to print barycenter progress.
#'
#' @return A list describing the selected solution, with components including
#'   \code{clusters}, \code{membership}, the embedding \code{embedding} and
#'   affinity \code{affinity}, the baseline quantities \code{clustersBaseline},
#'   \code{membershipBaseline}, \code{embeddingBaseline}, and
#'   \code{affinityBaseline}, the selected intensity \code{tOptimal}, the swept
#'   diagnostics in \code{history}, and the transported data
#'   \code{dataTransported}.
#'
#' @examples
#' dataMat <- rbind(matrix(rnorm(60), ncol = 2), matrix(rnorm(60) + 5, ncol = 2))
#' groupVec <- rep(1:2, times = 30)
#' fit <- fitSSC(dataMat, groupVec, numClusters = 2, tSeq = seq(0, 1, by = 0.1),
#'               verbose = FALSE)
#' fit$tOptimal
#'
#' @export
fitSSC <- function(dataMat, groupVec, numClusters, deltaFair = 0.05, alpha = "uniform",
                   tSeq = seq(0, 1, by = 0.02), numNeighbors = 7, fuzzifier = 2,
                   numStartBaseline = 5, warmStart = TRUE, verbose = TRUE) {
  dataMat <- as.matrix(dataMat)
  tSeq <- validateGrid(tSeq)
  groups <- sort(unique(groupVec))
  alphaVec <- resolveAlpha(alpha, groupVec, groups)
  transport <- buildTransport(dataMat, groupVec, alphaVec, verbose = verbose)
  runFit <- function(embedding, init)
    fcm(embedding, numClusters, fuzzifier = fuzzifier, initCenters = init,
        numStart = numStartBaseline)
  embedBaseline <- spectralEmbed(dataMat, numClusters, numNeighbors = numNeighbors)
  baseline <- runFit(embedBaseline$embedding, NULL)
  violBaseline <- softViolation(baseline$membership, groupVec)
  history <- data.frame(t = tSeq, violationSoft = NA_real_, violationHard = NA_real_,
                        fair = NA, transportCost = NA_real_)
  prevEmbed <- NULL
  prevCenters <- NULL
  tOptimal <- NA
  bestFit <- NULL
  bestTransported <- NULL
  for (i in seq_along(tSeq)) {
    t <- tSeq[i]
    transported <- transport$fn(t)
    embed <- spectralEmbed(transported, numClusters, numNeighbors = numNeighbors)
    embedding <- embed$embedding
    if (warmStart && !is.null(prevEmbed)) embedding <- procrustesAlign(embedding, prevEmbed)
    initCenters <- if (warmStart && !is.null(prevCenters)) prevCenters else NULL
    fit <- runFit(embedding, initCenters)
    prevEmbed <- embedding
    prevCenters <- fit$centers
    violSoft <- softViolation(fit$membership, groupVec)
    history$violationSoft[i] <- violSoft
    history$violationHard[i] <- hardViolation(fit$clusters, groupVec)
    history$fair[i] <- violSoft <= deltaFair
    history$transportCost[i] <- sum((transported - dataMat)^2)
    if (violSoft <= deltaFair && is.na(tOptimal)) {
      tOptimal <- t
      bestFit <- list(clusters = fit$clusters, membership = fit$membership,
                      embedding = embedding, affinity = embed$affinity, centers = fit$centers)
      bestTransported <- transported
    }
  }
  if (is.na(tOptimal)) {
    warning("no feasible intensity at tolerance ", deltaFair,
            "; returning the minimum soft-violation solution")
    j <- which.min(history$violationSoft)
    tOptimal <- tSeq[j]
    bestTransported <- transport$fn(tOptimal)
    embed <- spectralEmbed(bestTransported, numClusters, numNeighbors = numNeighbors)
    fit <- runFit(embed$embedding, NULL)
    bestFit <- list(clusters = fit$clusters, membership = fit$membership,
                    embedding = embed$embedding, affinity = embed$affinity, centers = fit$centers)
  }
  list(dataOriginal = dataMat, dataTransported = bestTransported, clusters = bestFit$clusters,
       membership = bestFit$membership, embedding = bestFit$embedding, affinity = bestFit$affinity,
       clustersBaseline = baseline$clusters, membershipBaseline = baseline$membership,
       embeddingBaseline = embedBaseline$embedding, affinityBaseline = embedBaseline$affinity,
       violation = softViolation(bestFit$membership, groupVec), violationBaseline = violBaseline,
       tOptimal = tOptimal, history = history, groupVec = groupVec, groups = groups,
       alpha = alphaVec, barycenter = transport$barycenter, targets = transport$targets,
       method = "fitSSC",
       params = list(numClusters = numClusters, deltaFair = deltaFair, tSeq = tSeq,
                     numNeighbors = numNeighbors, fuzzifier = fuzzifier,
                     numStartBaseline = numStartBaseline, warmStart = warmStart))
}

#' Fair Interpolated Transport, Model Variant
#'
#' Applies the Fair Interpolated Transport framework with a Gaussian mixture
#' clustering family. The mixture posteriors are the soft memberships, and
#' the expectation maximization fit is warm-started along the intensity grid.
#'
#' @param dataMat A numeric matrix of observations, n by p.
#' @param groupVec An integer or factor vector of protected-group labels of
#'   length n.
#' @param numClusters The number of mixture components, K.
#' @param deltaFair The soft-fairness tolerance in the interval from zero to one.
#' @param alpha The barycenter weight specification, passed to
#'   \code{resolveAlpha}.
#' @param tSeq A numeric grid of transport intensities in the unit interval.
#' @param numStartBaseline The number of random restarts for the baseline fit.
#' @param warmStart Logical, whether to warm-start the mixture from the previous
#'   intensity along the grid.
#' @param regLambda Ridge value added to component covariances for stability.
#' @param verbose Logical, whether to print barycenter progress.
#'
#' @return A list describing the selected solution, with components including
#'   \code{clusters}, the posterior \code{membership}, the mixture parameters
#'   \code{weights}, \code{means}, and \code{covariances}, the baseline
#'   quantities \code{clustersBaseline} and \code{membershipBaseline}, the
#'   selected intensity \code{tOptimal}, the swept diagnostics in
#'   \code{history}, and the transported data \code{dataTransported}.
#'
#' @examples
#' dataMat <- rbind(matrix(rnorm(80), ncol = 2), matrix(rnorm(80) + 4, ncol = 2))
#' groupVec <- rep(1:2, times = 40)
#' fit <- fitSMM(dataMat, groupVec, numClusters = 2, tSeq = seq(0, 1, by = 0.1),
#'               verbose = FALSE)
#' fit$tOptimal
#'
#' @export
fitSMM <- function(dataMat, groupVec, numClusters, deltaFair = 0.05, alpha = "uniform",
                   tSeq = seq(0, 1, by = 0.02), numStartBaseline = 5, warmStart = TRUE,
                   regLambda = 1e-6, verbose = TRUE) {
  dataMat <- as.matrix(dataMat)
  tSeq <- validateGrid(tSeq)
  groups <- sort(unique(groupVec))
  alphaVec <- resolveAlpha(alpha, groupVec, groups)
  transport <- buildTransport(dataMat, groupVec, alphaVec, verbose = verbose)
  baseline <- emGMM(dataMat, numClusters, numStart = numStartBaseline, regLambda = regLambda)
  violBaseline <- softViolation(baseline$posterior, groupVec)
  history <- data.frame(t = tSeq, violationSoft = NA_real_, violationHard = NA_real_,
                        fair = NA, logLik = NA_real_, transportCost = NA_real_)
  prevParams <- NULL
  tOptimal <- NA
  bestFit <- NULL
  bestTransported <- NULL
  for (i in seq_along(tSeq)) {
    t <- tSeq[i]
    transported <- transport$fn(t)
    init <- if (warmStart && !is.null(prevParams))
      list(weights = prevParams$weights, means = prevParams$means,
           covariances = prevParams$covariances) else NULL
    fit <- emGMM(transported, numClusters, initParams = init, numStart = numStartBaseline,
                 regLambda = regLambda)
    prevParams <- fit
    violSoft <- softViolation(fit$posterior, groupVec)
    history$violationSoft[i] <- violSoft
    history$violationHard[i] <- hardViolation(fit$clusters, groupVec)
    history$fair[i] <- violSoft <= deltaFair
    history$logLik[i] <- fit$logLik
    history$transportCost[i] <- sum((transported - dataMat)^2)
    if (violSoft <= deltaFair && is.na(tOptimal)) {
      tOptimal <- t
      bestFit <- fit
      bestTransported <- transported
    }
  }
  if (is.na(tOptimal)) {
    warning("no feasible intensity at tolerance ", deltaFair,
            "; returning the minimum soft-violation solution")
    j <- which.min(history$violationSoft)
    tOptimal <- tSeq[j]
    bestTransported <- transport$fn(tOptimal)
    bestFit <- emGMM(bestTransported, numClusters, numStart = numStartBaseline,
                     regLambda = regLambda)
  }
  list(dataOriginal = dataMat, dataTransported = bestTransported, clusters = bestFit$clusters,
       membership = bestFit$posterior, weights = bestFit$weights, means = bestFit$means,
       covariances = bestFit$covariances, clustersBaseline = baseline$clusters,
       membershipBaseline = baseline$posterior,
       violation = softViolation(bestFit$posterior, groupVec), violationBaseline = violBaseline,
       tOptimal = tOptimal, history = history, groupVec = groupVec, groups = groups,
       alpha = alphaVec, barycenter = transport$barycenter, targets = transport$targets,
       method = "fitSMM",
       params = list(numClusters = numClusters, deltaFair = deltaFair, tSeq = tSeq,
                     numStartBaseline = numStartBaseline, warmStart = warmStart,
                     regLambda = regLambda))
}
