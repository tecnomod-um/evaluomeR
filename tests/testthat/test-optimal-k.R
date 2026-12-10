test_that("getOptimalKValue picks the reference k on rnaMetrics", {
  s <- stabilityRange(rnaMetrics, k.range = c(3, 4), bs = 20, seed = 100)
  q <- qualityRange(rnaMetrics, k.range = c(3, 4), seed = 100)
  k <- getOptimalKValue(s, q, k.range = c(3, 4))
  expect_equal(as.numeric(k$Global_optimal_k), c(4, 3))  # returned as character
  expect_equal(k$Stability_max_k_stab, c(0.843392857142857, 0.975), tolerance = 1e-8)
})

test_that("metricsCorrelations returns the reference Pearson matrix", {
  r <- SummarizedExperiment::assay(metricsCorrelations(rnaMetrics, getImages = FALSE), 1)
  expect_equal(unname(diag(as.matrix(r))), c(1, 1))
  expect_equal(as.matrix(r)["RIN", "DegFact"], -0.974468501362178, tolerance = 1e-8)
})

test_that("plotting functions run without error", {
  pdf(NULL)
  on.exit(dev.off())
  expect_no_error(plotMetricsMinMax(rnaMetrics))
  expect_no_error(plotMetricsBoxplot(rnaMetrics))
  expect_no_error(plotMetricsCluster(ontMetrics, scale = TRUE))
  expect_no_error(plotMetricsViolin(rnaMetrics))
  expect_no_error(plotMetricsViolin(ontMetrics, 2))
  expect_no_error(plotMetricsClusterComparison(rnaMetrics, k.vector1 = 3, k.vector2 = c(2, 5)))
  expect_no_error(plotMetricsClusterComparison(rnaMetrics, k.vector1 = 3))
  expect_no_error(plotMetricsClusterComparison(rnaMetrics, k.vector1 = c(5, 5), k.vector2 = c(2, 2)))
})

test_that("the optimal k rule covers every case", {
  # One row per branch of the rule; k_2 always has the highest stability.
  rows <- c("same_k", "both_stable", "none_stable", "stable_wins", "quality_reasonable", "quality_weak")
  stab <- data.frame(k_2 = c(.9, .9, .7, .9, .9, .9), k_3 = c(.5, .8, .6, .6, .6, .6), row.names = rows)
  qual <- data.frame(k_2 = c(.6, .3, .3, .55, .4, .2), k_3 = c(.3, .6, .6, .6, .6, .4), row.names = rows)
  k <- suppressMessages(evaluomeR:::optimalKTable(stab, qual))
  expect_equal(setNames(k$Global_optimal_k, k$Metric),
               c(same_k = "2", both_stable = "3", none_stable = "3", stable_wins = "2",
                 quality_reasonable = "3", quality_weak = "2"))
})

test_that("getImages draws for one k, a range and a set", {
  pdf(NULL)
  on.exit(dev.off())
  expect_no_error(stability(rnaMetrics, k = 2, bs = 5, getImages = TRUE))
  expect_no_error(stabilityRange(rnaMetrics, k.range = c(2, 3), bs = 5, getImages = TRUE))
  expect_no_error(stabilitySet(rnaMetrics, k.set = c(2, 4), bs = 5, getImages = TRUE))
  expect_no_error(quality(rnaMetrics, k = 2, getImages = TRUE))
  expect_no_error(qualityRange(rnaMetrics, k.range = c(2, 3), getImages = TRUE))
  expect_no_error(qualitySet(rnaMetrics, k.set = c(2, 4), getImages = TRUE))
})
