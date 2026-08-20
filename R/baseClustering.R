#' Fuzzy c-means Clustering
#'
#' Fits fuzzy c-means with an optional warm start from supplied centroids. When
#' initial centroids are given a single run is performed, otherwise the best of
#' several random restarts is returned.
#'
#' @param dataMat A numeric matrix of observations, n by p.
#' @param numClusters The number of clusters, K.
#' @param fuzzifier The fuzziness exponent, greater than one.
#' @param initCenters An optional K by p matrix of initial centroids. When
#'   supplied, \code{numStart} is ignored and one run is performed.
#' @param numStart The number of random restarts when \code{initCenters} is
#'   \code{NULL}.
#' @param maxIter Maximum number of iterations per run.
#' @param tol Convergence tolerance on the largest centroid change.
#'
#' @return A list with components \code{membership} (the n by K soft membership
#'   matrix), \code{centers} (the K by p centroid matrix), \code{objective}
#'   (the fuzzy objective value), and \code{clusters} (the integer vector of
#'   hard assignments obtained by maximum membership).
#'
#' @references James C. Bezdek, Robert Ehrlich, and William Full. (1981).
#' FCM: The fuzzy c-means clustering algorithm.
#'
#' @examples
#' dataMat <- rbind(matrix(rnorm(40), ncol = 2), matrix(rnorm(40) + 4, ncol = 2))
#' fit <- fcm(dataMat, numClusters = 2, numStart = 3)
#' table(fit$clusters)
#'
#' @export
fcm <- function(dataMat, numClusters, fuzzifier = 2, initCenters = NULL,
                numStart = 5, maxIter = 100, tol = 1e-6) {
  dataMat <- as.matrix(dataMat)
  numObs <- nrow(dataMat)
  bestObj <- Inf
  best <- NULL
  numRuns <- if (!is.null(initCenters)) 1L else numStart
  for (run in seq_len(numRuns)) {
    centers <- if (!is.null(initCenters)) initCenters else dataMat[sample(numObs, numClusters), , drop = FALSE]
    membership <- NULL
    for (it in seq_len(maxIter)) {
      distSq <- distMatrix(dataMat, centers)
      distSq[distSq < 1e-10] <- 1e-10
      membership <- (1 / distSq)^(1 / (fuzzifier - 1))
      membership <- membership / rowSums(membership)
      weighted <- membership^fuzzifier
      newCenters <- t(weighted) %*% dataMat / colSums(weighted)
      if (max(abs(newCenters - centers)) < tol) {
        centers <- newCenters
        break
      }
      centers <- newCenters
    }
    objective <- sum(membership^fuzzifier * distMatrix(dataMat, centers))
    if (objective < bestObj) {
      bestObj <- objective
      best <- list(membership = membership, centers = centers, objective = objective)
    }
  }
  best$clusters <- apply(best$membership, 1, which.max)
  best
}

#' Self-Tuning Spectral Embedding
#'
#' Constructs a self-tuning spectral embedding with local scaling, forms the
#' symmetric normalized Laplacian, and returns the row-normalized top
#' eigenvectors.
#'
#' @param dataMat A numeric matrix of observations, n by p.
#' @param numClusters The embedding dimension, K.
#' @param numNeighbors The neighbor rank used for local scaling, following
#'   Zelnik-Manor and Perona (2004).
#'
#' @return A list with components \code{embedding} (the n by K row-normalized
#'   eigenvector matrix), \code{affinity} (the n by n affinity matrix),
#'   \code{scale} (the per-observation local scale), and \code{eigenvalues}
#'   (the K smallest eigenvalues used).
#'
#' @references Zelnik-Manor, L. and Perona, P. (2004). Self-tuning spectral
#'   clustering.
#'
#' @examples
#' dataMat <- rbind(matrix(rnorm(40), ncol = 2), matrix(rnorm(40) + 5, ncol = 2))
#' embed <- spectralEmbed(dataMat, numClusters = 2)
#' dim(embed$embedding)
#'
#' @export
spectralEmbed <- function(dataMat, numClusters, numNeighbors = 7) {
  dataMat <- as.matrix(dataMat)
  numObs <- nrow(dataMat)
  numNeighbors <- min(numNeighbors, numObs - 1)
  distSq <- distMatrix(dataMat, dataMat)
  distEuc <- sqrt(distSq)
  localScale <- apply(distEuc, 1, function(row) sort(row)[numNeighbors + 1L])
  localScale[localScale < 1e-10] <- 1e-10
  affinity <- exp(-distSq / outer(localScale, localScale, "*"))
  diag(affinity) <- 0
  degree <- rowSums(affinity)
  degree[degree < 1e-300] <- 1e-300
  invSqrtDeg <- 1 / sqrt(degree)
  laplacian <- -sweep(sweep(affinity, 1, invSqrtDeg, "*"), 2, invSqrtDeg, "*")
  diag(laplacian) <- 1 + diag(laplacian)
  laplacian <- (laplacian + t(laplacian)) / 2
  decomp <- eigen(laplacian, symmetric = TRUE)
  idx <- order(decomp$values)[seq_len(numClusters)]
  embedding <- decomp$vectors[, idx, drop = FALSE]
  rowNorm <- sqrt(rowSums(embedding^2))
  rowNorm[rowNorm < 1e-300] <- 1e-300
  embedding <- embedding / rowNorm
  list(embedding = embedding, affinity = affinity, scale = localScale,
       eigenvalues = decomp$values[idx])
}

#' Gaussian Mixture Model by Expectation Maximization
#'
#' Fits a full-covariance Gaussian mixture by the expectation maximization
#' algorithm with ridge-regularized covariances and an optional warm start.
#'
#' @param dataMat A numeric matrix of observations, n by p.
#' @param numClusters The number of mixture components, K.
#' @param initParams An optional list with components \code{weights},
#'   \code{means}, and \code{covariances} giving a warm start. When supplied a
#'   single run is performed.
#' @param numStart The number of random restarts when \code{initParams} is
#'   \code{NULL}, each initialized from k-means.
#' @param maxIter Maximum number of expectation maximization iterations.
#' @param tol Convergence tolerance on the log-likelihood.
#' @param regLambda Ridge value added to the diagonal of each component
#'   covariance for numerical stability.
#'
#' @return A list with components \code{weights} (the mixing proportions),
#'   \code{means} (the K by p component means), \code{covariances} (a list of
#'   p by p covariance matrices), \code{posterior} (the n by K responsibility
#'   matrix), \code{logLik} (the maximized log-likelihood), and \code{clusters}
#'   (the integer vector of hard assignments obtained by maximum posterior).
#'
#' @examples
#' dataMat <- rbind(matrix(rnorm(60), ncol = 2), matrix(rnorm(60) + 4, ncol = 2))
#' fit <- emGMM(dataMat, numClusters = 2, numStart = 2)
#' table(fit$clusters)
#'
#' @importFrom mvtnorm dmvnorm
#' @importFrom stats kmeans cov
#' @export
emGMM <- function(dataMat, numClusters, initParams = NULL, numStart = 5,
                  maxIter = 200, tol = 1e-6, regLambda = 1e-6) {
  dataMat <- as.matrix(dataMat)
  numObs <- nrow(dataMat)
  numDim <- ncol(dataMat)
  bestLogLik <- -Inf
  bestParams <- NULL
  numRuns <- if (!is.null(initParams)) 1L else numStart
  for (run in seq_len(numRuns)) {
    if (!is.null(initParams)) {
      weights <- initParams$weights
      means <- initParams$means
      covariances <- initParams$covariances
    } else {
      km <- kmeans(dataMat, centers = numClusters, nstart = 10, iter.max = 50)
      means <- km$centers
      weights <- as.numeric(table(factor(km$cluster, levels = seq_len(numClusters))) / numObs)
      weights[weights < 1e-6] <- 1e-6
      weights <- weights / sum(weights)
      covariances <- lapply(seq_len(numClusters), function(k) {
        clusterMat <- dataMat[km$cluster == k, , drop = FALSE]
        covMat <- if (nrow(clusterMat) > numDim) cov(clusterMat) else cov(dataMat)
        if (any(!is.finite(covMat))) covMat <- cov(dataMat)
        covMat + regLambda * diag(numDim)
      })
    }
    prevLogLik <- -Inf
    logLik <- -Inf
    posterior <- NULL
    for (it in seq_len(maxIter)) {
      logResp <- matrix(0, numObs, numClusters)
      for (k in seq_len(numClusters))
        logResp[, k] <- log(weights[k] + 1e-300) +
          dmvnorm(dataMat, mean = means[k, ], sigma = covariances[[k]], log = TRUE)
      logNorm <- apply(logResp, 1, function(row) {
        rowMax <- max(row)
        rowMax + log(sum(exp(row - rowMax)))
      })
      posterior <- exp(logResp - logNorm)
      logLik <- sum(logNorm)
      if (abs(logLik - prevLogLik) < tol) break
      prevLogLik <- logLik
      compMass <- colSums(posterior)
      weights <- compMass / numObs
      for (k in seq_len(numClusters)) {
        if (compMass[k] < 1e-10) next
        means[k, ] <- colSums(posterior[, k] * dataMat) / compMass[k]
        centered <- sweep(dataMat, 2, means[k, ], "-")
        covariances[[k]] <- t(centered) %*% (posterior[, k] * centered) / compMass[k] +
          regLambda * diag(numDim)
      }
    }
    if (logLik > bestLogLik) {
      bestLogLik <- logLik
      bestParams <- list(weights = weights, means = means, covariances = covariances,
                         posterior = posterior, logLik = logLik)
    }
  }
  bestParams$clusters <- apply(bestParams$posterior, 1, which.max)
  bestParams
}
