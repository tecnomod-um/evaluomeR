######################################################
#function
#   fAnova(clusterResult, k, num.elements)
#     Custom anova computation: F function.

fAnova <- function(clusterResult, k, n) {
  #cat("k: ", k, "\n")
  #cat("clusterResult$betweenss: ", clusterResult$betweenss, "\n")
  #cat("clusterResult$tot.withinss: ", clusterResult$tot.withinss, "\n")
  #cat("(k-1): ", (k-1), "\n")
  #cat("(n-k): ", (n-k), "\n")
  #cat("d1: ", clusterResult$betweenss/(k-1), "\n")
  #cat("d2: ", (clusterResult$tot.withinss)/(n-k), "\n")
  #cat("r: ", (clusterResult$betweenss/(k-1))/(clusterResult$tot.withinss)/(n-k), "\n")
  #("r: ", (clusterResult$betweenss/(k-1))/((clusterResult$tot.withinss)/(n-k)), "\n")

  return ((clusterResult$betweenss/(k-1))/((clusterResult$tot.withinss)/(n-k)))
}
######################################################

######################################################
#function
#   clusterStats(data, partition)
#     Centers, sizes and sums of squares of a partition, named as in a
#     kmeans result. Computed from the data, so they exist for every CBI.

clusterStats <- function(data, partition) {
  x <- as.matrix(data)
  size <- as.vector(table(partition))
  centers <- rowsum(x, partition) / size
  totss <- sum(scale(x, scale = FALSE)^2)
  tot.withinss <- sum((x - centers[as.character(partition), , drop = FALSE])^2)
  list(centers = centers, size = size, totss = totss,
       tot.withinss = tot.withinss, betweenss = totss - tot.withinss)
}
######################################################

######################################################
#function
#   getMeasureValue(km5, measureName)
#     Returns a measure as in km5$measureName

getMeasureValue <- function(km5, measureName) {
  if (startsWith(measureName, "cluster_")) {
    return (toString(unlist(km5$csv[measureName], use.names = FALSE)))
  } else {
    stop("Unknown measure '", measureName, "'. Stopping.")
  }
}
######################################################

######################################################

#' @title Wrapper for clusterboot functionality
#' @name clusterbootWrapper
#' @aliases clusterbootWrapper
#' @description
#' Convenience wrapper around the \code{clusterboot} routine from the
#' \code{fpc} package. Selects the appropriate CBI (cluster boot interface)
#' method based on the \code{cbi} argument and forwards all arguments.
#'
#' @param data A numeric data frame or matrix.
#' @param B Positive integer. Number of bootstrap replicates.
#' @param bootmethod Character. Bootstrap method passed to \code{clusterboot}
#'   (default: \code{"boot"}).
#' @param cbi Character. Clusterboot interface name (one of the values
#'   returned by \code{\link{evaluomeRSupportedCBI}}).
#' @param krange Integer or integer vector. Number of clusters to use.
#' @param gold_standard Numeric vector. Optional gold standard cluster
#'   assignments.
#' @param seed Positive integer. Random seed for reproducibility.
#' @param ... Additional arguments forwarded to the selected CBI method.
#'
#' @return The object returned by \code{clusterboot}.
#'
#' @export
clusterbootWrapper <- function(data, B, bootmethod="boot",
                               cbi, krange, gold_standard, seed, ...) {
  cbiHelperResult = helperGetCBI(cbi, krange, ...)

  #cat("Using: ", cbi, "\n")
  #cat("Type: ", typeof(cbiHelperResult[["method"]]), "\n")
  #print(cbiHelperResult)

  mandatoryArgs = list(
    "data"=data,
    "B"=B,
    "bootmethod"=bootmethod,
    "gold_standard"=gold_standard,
    "seed"=seed,
    "clustermethod"=cbiHelperResult[["method"]]
  )

  methodArgs = append(mandatoryArgs, cbiHelperResult[["args"]])
  # Append parameters that the user might have specified in the ellipsis
  methodArgs = append(methodArgs, list(...))
  return (
            #quiet(
              do.call(
                clusterboot,
                methodArgs
                #  )
            )
          )
}
######################################################

######################################################
#function
#   localSeed(seed)
#     Sets the seed for the calling function and puts the RNG state back as
#     it was when that function exits, so the user's random numbers are not
#     affected. With seed = NULL it only restores.

localSeed <- function(seed, frame = parent.frame()) {
  old <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  restore <- function() {
    if (!is.null(old)) {
      assign(".Random.seed", old, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }
  # after = FALSE: if called more than once, the first saved state is restored last.
  do.call(on.exit, list(as.call(list(restore)), add = TRUE, after = FALSE), envir = frame)
  if (!is.null(seed)) set.seed(seed)
}
######################################################

######################################################
#function
#   clusteringWrapper(data, cbi, krange, seed)
#     Wrapper method for clustering without bootstrap functionality.

clusteringWrapper <- function(data, cbi, krange, seed, ...) {
  cbiHelperResult = helperGetCBI(cbi, krange, ...)

  localSeed(seed)


  #cat ("Using: ", cbi, "\n")

  mandatoryArgs = list(
    "data"=data
  )

  methodArgs = append(mandatoryArgs, cbiHelperResult[["args"]])
  # Append parameters that the user might have specified in the ellipsis
  methodArgs = append(methodArgs, list(...))

  # print(cbiHelperResult[["method"]])
  # print(methodArgs)

  return (
    quiet(
      do.call(
        cbiHelperResult[["method"]],
        methodArgs
      )
    )
  )
}
######################################################
