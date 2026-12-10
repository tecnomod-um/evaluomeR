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
