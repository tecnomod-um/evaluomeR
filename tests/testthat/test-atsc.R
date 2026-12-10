# performPCA's nFactors bootstrap crashes for a few seeds on golub (e.g. 17).
golub_pca <- function() {
  clean <- cleanDataset(golub, correlation_threshold = 1)
  performPCA(clean$dataset, seed = 100)$dataset_ncp
}

test_that("ATSC finds k = 3 on golub and trims the reference rows", {
  pca <- golub_pca()
  set.seed(1); expected_draw <- runif(1)
  set.seed(1)
  r <- ATSC(pca, alpha = 0.1, k.range = c(3, 10), cbi = "kmeans")
  expect_identical(runif(1), expected_draw) # the caller's RNG state is as it was
  expect_equal(r$optimalK, 3)
  expect_equal(r$trimmedRows, c(2, 17, 18, 25, 30, 31, 32, 35, 38, 69))
  expect_equal(nrow(r$trimmmedDataset), 72 - 10)
})

test_that("ATSC trims the gold standard together with the rows", {
  gs <- as.numeric(factor(golub$Class, levels = c("B", "T", "M")))
  r <- ATSC(golub_pca(), alpha = 0.1, k.range = c(3, 10), cbi = "kmeans", gold_standard = gs)
  expect_equal(r$optimalK, 3)
  expect_length(r$gold_standard_trimmed, 62)
})

test_that("getRSKCL1Boundry is reproducible whatever the RNG state", {
  set.seed(1)
  a <- getRSKCL1Boundry(ontMetrics, k = 3, seed = 100)
  set.seed(2)
  b <- getRSKCL1Boundry(ontMetrics, k = 3, seed = 100)
  expect_identical(a, b)
  expect_equal(a, 2)
})

test_that("getMetricsRelevancy weighs only the metrics, reproducibly", {
  m <- getMetricsRelevancy(ontMetrics, k = 3, alpha = 0.1, seed = 100)
  metrics <- setdiff(names(df_of(ontMetrics)), "Description")
  expect_setequal(m$relevancy$metric, metrics)
  expect_equal(m$relevancy$metric[1], "WMCOnto")
  expect_equal(m$relevancy$weight[1], 0.99267148870117661, tolerance = 1e-8)
  expect_equal(m$trimmed_cases, c(2, 3, 5, 13, 21, 41, 59, 67, 71, 73))
  expect_identical(getMetricsRelevancy(ontMetrics, k = 3, alpha = 0.1, seed = 100)$relevancy, m$relevancy)
})

test_that("annotateClustersByMetric gives each sample its cluster at the optimal k", {
  scores <- .scoreKRange(rnaMetrics, k.range = c(2, 4), bs = 10, seed = 100)
  expect_equal(dim(scores$stab), c(2, 3))
  expect_named(scores$partitions$RIN, c("2", "3", "4"))

  a <- annotateClustersByMetric(rnaMetrics, k.range = c(2, 4), bs = 10, seed = 100)
  expect_named(a, c("RIN", "DegFact"))
  k <- scores$optimalK$Global_optimal_k[scores$optimalK$Metric == "RIN"]
  ids <- df_of(rnaMetrics)[[1]] # the first column identifies the samples
  expect_equal(a$RIN$cluster[match(ids, a$RIN[[1]])], scores$partitions$RIN[[k]])
})

test_that("getMetricRangeByCluster gives the reference ranges on rnaMetrics", {
  r <- getMetricRangeByCluster(rnaMetrics, k.range = c(2, 4), bs = 10, seed = 100)
  expect_equal(r$min_value[r$metric == "RIN"], c(4.0, 2.5, 5.5, 7.3))
  expect_equal(r$max_value[r$metric == "RIN"], c(4.7, 2.5, 6.4, 9.0))
  expect_equal(r$min_value[r$metric == "DegFact"], c(22.3, 4.8, 11.6))
  expect_equal(r$max_value[r$metric == "DegFact"], c(30.5, 6.9, 16.6))
})
