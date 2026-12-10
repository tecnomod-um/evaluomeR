# Internal: scores every k in k.range on stability and quality and picks the
# optimal k. Shared by ATSC (before and after trimming), annotateClustersByMetric
# and the demo export, so the sequence is written once.
# Returns stab and qual (metrics x k tables), optimalK (the getOptimalKValue
# table) and partitions[[metric]][["<k>"]]: the cluster labels that were scored.
.scoreKRange <- function(data, k.range, bs, cbi="kmeans", all_metrics=FALSE,
                         gold_standard=NULL, seed=NULL) {
  stabRange = stabilityRange(data=data, k.range=k.range, bs=bs, cbi=cbi,
                             all_metrics=all_metrics, gold_standard=gold_standard, seed=seed)
  qualRange = qualityRange(data=data, k.range=k.range, cbi=cbi,
                           all_metrics=all_metrics, seed=seed)
  labels = as.data.frame(assay(stabRange$cluster_partition))
  ks = k.range[1]:k.range[2]
  partitions = lapply(seq_len(nrow(labels)), function(i) {
    lapply(stats::setNames(ks, ks), function(k) {
      as.numeric(strsplit(as.character(labels[i, paste0("Cluster_partition_k_", k)]), ", ")[[1]])
    })
  })
  names(partitions) = labels$Metric
  list(stab = standardizeStabilityData(stabRange, k.range = k.range),
       qual = standardizeQualityData(qualRange, k.range = k.range),
       optimalK = getOptimalKValue(stabRange, qualRange),
       partitions = partitions)
}

#' @title Automated Trimmed & Sparse Clustering
#' @name ATSC
#' @aliases ATSC
#' @description Automated Trimmed & Sparse Clustering.
#' This methods performs an optimal k value analysis with \code{\link{stabilityRange}}, \code{\link{qualityRange}}
#' and \code{\link{getOptimalKValue}} evaluomeR methods.
#' The optimal \code{k} value is used to compute estimate a \code{L1} bound and an \code{alpha} trimming portion automatically
#' in order to perform an automatic trimmed and sparse clustering.
#' This posibily results in the input dataset being trimmed (either by columns, determined by \code{L1} or
#' by rows, determined by \code{alpha}).
#' Another optimal k value analysis is then executed over the trimmed dataset, to conclude with the an optimal partition.
#'
#'
#' @param data A \code{\link{SummarizedExperiment}}.
#' The SummarizedExperiment must contain an assay with the following structure:
#' A valid header with names. The first column of the header is the ID or name
#' of the instance of the dataset (e.g., ontology, pathway, etc.) on which the
#' metrics are measured.
#' The other columns of the header contains the names of the metrics.
#' The rows contains the measurements of the metrics for each instance in the dataset.
#' @param k.range Concatenation of two positive integers.
#' The first value \code{k.range[1]} is considered as the lower bound of the range,
#' whilst the second one, \code{k.range[2]}, as the higher. Both values must be
#' contained in [2,15] range.
#' @param bs Positive integer. Bootstrap value to perform the resampling.
#' @param cbi Clusterboot interface name (default: "clara"):
#' "kmeans", "clara", "clara_pam", "hclust", "pamk", "pamk_pam", "rskc".
#' @param max_alpha Maximum value of alpha, iterating over seq(0, max_alpha, 0.01).
#' @param L1 A single L1 bound on weights (the feature weights), see \code{\link{RSKC}}.
#' If NULL, it is computed automatically.
#' @param alpha Trimming portion for RSKC, see \code{\link{RSKC}}.
#' If NULL, it is computed automatically via \code{max_alpha}.
#' @param gold_standard Numeric vector. A vector of clusters from a gold standard
#' classification. Only used when all metrics are clustered together.
#' @param seed Positive integer. A seed for internal bootstrap.
#' @param numCores Number of cores to be used for the alpha search (>1 will use parallel processing).
#' @param clusteringSparsity Clustering method used to determine the L1 bound (default: "kmeans").
#'
#' @return A list containing:
#' \item{stab}{A data frame containing standardized stability.}
#' \item{qual}{A data frame containing standardized quality.}
#' \item{optimalK}{The optimal k value representing the optimal number of clusters determined from the initial analysis.}
#' \item{stab_ATSC}{A data frame containing standardized stability after applying ATSC.}
#' \item{qual_ATSC}{A data frame containing standardized quality  applying ATSC.}
#' \item{optimalK_ATSC}{The optimal k value representing the optimal number of clusters determined after applying ATSC.}
#' \item{rskcOut}{An object returned by the RSKC function containing clustering results, including weights and trimmed observations.}
#' \item{trimmedRows}{A vector of indices representing the rows that were trimmed from the dataset during the clustering process.}
#' \item{trimmedColumns}{A vector of names representing the columns that were trimmed (i.e., removed) from the dataset due to zero weights.}
#' \item{trimmedDataset}{A data frame containing the final processed dataset after trimming rows and columns.}
#' @export
#'
ATSC <- function(data, k.range=c(2,15), bs=100, cbi="clara",
                 max_alpha = 0.1,
                 L1=NULL, alpha=NULL, gold_standard=NULL,
                 seed=NULL, numCores=1, clusteringSparsity="kmeans") {
  k.range.length = length(k.range)
  if (k.range.length != 2) {
    stop("k.range length must be 2")
  }
  k.min = k.range[1]
  k.max = k.range[2]
  checkKValue(k.min)
  checkKValue(k.max)
  if (k.max < k.min) {
    stop("The first value of k.range cannot be greater than its second value")
  }
  if (is.null(seed)) {
    seed = pkg.env$seed
  }
  all_metrics=TRUE
  message(paste0("Computing optimal k value with '", cbi, "'"))

  data = assayAsDF(data)
  # Stability and quality indexes, and the optimal k from both
  scores = .scoreKRange(data, k.range, bs, cbi, all_metrics, gold_standard, seed)
  optimalK = as.numeric(scores$optimalK$Global_optimal_k)
  message(paste0("Optimal k: ", optimalK))

  # Automated Trimmed & Sparse Clustering
  message("Determining best L1 and alpha parameter automatically, it might take a while...")
  if (is.null(L1)) {
    L1 = evaluomeR::getRSKCL1Boundry(data, k=optimalK, clustering=clusteringSparsity, seed=seed)
  }

  if (is.null(alpha)) {
      best_alphas = evaluomeR::getRSKCAlpha(data, k=optimalK, L1=L1,
                                    max_alpha = max_alpha, seed=seed, numCores=numCores)
      alpha = best_alphas$best_alpha_qual
  }
  #invisible(suppressMessages({}))


  message(paste0("\tUsing L1 '", L1, "' and alpha '", alpha, "'"))

  message("Running Trimmed & Sparse Clustering algorithm")
  set.seed(seed)
  rskcOut = RSKC(data[, !colnames(data) %in% "Description"], L1=L1, alpha=alpha, ncl=optimalK)
  data_trimmed = data
  trimmedRows = c()
  gold_standard_trimmed = c()
  if (alpha > 0 && length(rskcOut$oW) > 1) { # Rows were trimmed, detect which
    trimmedRows  = c(rskcOut$oE,rskcOut$oW)
    trimmedRows = unique(trimmedRows)
    trimmedRows = sort(trimmedRows)
    message(paste0("\tNumber of trimmed cases: ", length(trimmedRows)))
    data_trimmed = data_trimmed[-trimmedRows, ]
    if (!is.null(gold_standard)) { # Remove trimmed cases from gold standard vector
      message("\tTrimming gold standard as well")
      gold_standard = gold_standard[-trimmedRows]
      gold_standard_trimmed = gold_standard
    }

  }
  # Check if L1 removed columns (feature weight == 0)
  trimmedColumns = names(rskcOut$weights)[rskcOut$weights == 0]
  if (length(trimmedColumns) > 0) {
    message(paste0("\tNumber of affected columns: ", length(trimmedColumns)))
    data_trimmed = data_trimmed[, !(names(data_trimmed) %in% trimmedColumns)]
    #message(paste(trimmedColumns, sep = ","))
  }

  message("Computing optimal k value on the dataset processed by a trimmed sparse clustering method.")
  # Repeat optimal k analysis for 'data_trimmed'
  scores_ATSC = .scoreKRange(data_trimmed, k.range, bs, cbi, all_metrics, gold_standard, seed)
  optimalK_ATSC = as.numeric(scores_ATSC$optimalK$Global_optimal_k)
  message(paste0("New optimal k with ATSC: ", optimalK_ATSC))



  return (list(
    # Before ATSC
    stab=scores$stab, qual=scores$qual, optimalK=optimalK,
    # After ATSC
    stab_ATSC=scores_ATSC$stab, qual_ATSC=scores_ATSC$qual, optimalK_ATSC=optimalK_ATSC,
    # Additional parameters of interes
    rskcOut=rskcOut, trimmedRows=trimmedRows, trimmedColumns=trimmedColumns,
    trimmmedDataset=data_trimmed, L1=L1, alpha=alpha,
    gold_standard_trimmed=gold_standard_trimmed
  ))

}
