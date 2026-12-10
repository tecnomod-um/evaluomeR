# Reference values come from the package with the seeds given. A change in
# them means the bootstrap or clustering changed, not just a refactor.

test_that("k.range and k.set are validated, with the same messages for stability and quality", {
  expect_error(stabilityRange(rnaMetrics, k.range = c(4, 2)), "cannot be greater than its second value")
  expect_error(qualityRange(rnaMetrics, k.range = c(2, 3, 4)), "k.range length must be 2")
  expect_error(qualityRange(rnaMetrics, k.range = c(1, 3)), "k value (1) is not in range [2,15]", fixed = TRUE)
  expect_error(stabilitySet(rnaMetrics, k.set = 3), "use 'stability' method")
  expect_error(qualitySet(rnaMetrics, k.set = 3), "use 'quality' method")
  # A set is sorted before it is checked: the lowest invalid k is reported, and NA is dropped.
  expect_error(stabilitySet(rnaMetrics, k.set = c(20, 1)), "k value (1) is not in range [2,15]", fixed = TRUE)
  expect_equal(evaluomeR:::kSetValues(c(4, NA, 2), "stability"), c(2, 4))
})

test_that("plot titles name a range as [min,max] and a set as {a, b}", {
  expect_equal(evaluomeR:::kLabel(2:5), "[2,5]")
  expect_equal(evaluomeR:::kLabel(3), "[3,3]")
  expect_equal(evaluomeR:::kLabel(c(2, 4), set = TRUE), "{2, 4}")
})

test_that("stabilityRange matches reference values on rnaMetrics", {
  s <- stabilityRange(rnaMetrics, k.range = c(2, 4), bs = 20, seed = 13606)
  expect_equal(val(s, "RIN", "Mean_stability_k_2"), 0.904672619047619, tolerance = 1e-8)
  expect_equal(val(s, "RIN", "Mean_stability_k_3"), 0.817222222222222, tolerance = 1e-8)
  expect_equal(val(s, "RIN", "Mean_stability_k_4"), 0.818184523809524, tolerance = 1e-8)
  expect_equal(val(s, "DegFact", "Mean_stability_k_2"), 0.782678571428571, tolerance = 1e-8)
  expect_equal(val(s, "DegFact", "Mean_stability_k_3"), 0.975, tolerance = 1e-8)
  expect_equal(val(s, "DegFact", "Mean_stability_k_4"), 0.752291666666667, tolerance = 1e-8)
})

test_that("k-means keeps the best of several starts, and runs = 1 gives one start", {
  x <- as.data.frame(SummarizedExperiment::assay(ontMetrics))[, -1]
  wss <- function(seed, ...) {
    part <- clusteringWrapper(x, cbi = "kmeans", krange = 4, seed = seed, ...)$partition
    sum(apply(x, 2, function(col) tapply(col, part, function(v) sum((v - mean(v))^2))))
  }
  one <- vapply(1:8, wss, numeric(1), runs = 1)
  expect_gt(length(unique(round(one, 6))), 1)   # single starts land in different optima
  expect_lte(wss(13606), min(one) + 1e-8)       # the default is at least as good as the best of them
})

test_that("stability for one k equals the same k inside stabilityRange", {
  s <- stability(rnaMetrics, k = 4, bs = 20, seed = 13606)
  expect_equal(val(s, "RIN", "Mean_stability_k_4"), 0.818184523809524, tolerance = 1e-8)
  expect_equal(val(s, "DegFact", "Mean_stability_k_4"), 0.752291666666667, tolerance = 1e-8)
})

test_that("stabilitySet returns one stability column per k", {
  s <- stabilitySet(rnaMetrics, k.set = c(2, 4), bs = 20, seed = 13606)
  d <- df_of(s)
  expect_setequal(d$Metric, c("RIN", "DegFact"))
  expect_true(all(c("Mean_stability_k_2", "Mean_stability_k_4") %in% names(d)))
})

test_that("all_metrics stability equals clusterbootWrapper on the same data", {
  x <- as.data.frame(SummarizedExperiment::assay(rnaMetrics))
  s <- stability(x, k = 2, bs = 100, seed = 100, all_metrics = TRUE)
  merged <- val(s$stability_mean, "all_metrics", "Mean_stability_k_2")
  boot <- clusterbootWrapper(data = x[c("RIN", "DegFact")], B = 100, bootmethod = "boot",
                             cbi = "kmeans", krange = 2, seed = 100, gold_standard = NULL)
  expect_equal(mean(boot$bootmean), merged, tolerance = 1e-8)
})

test_that("every supported CBI gives its reference stability", {
  expected <- c(kmeans = 0.847738095238095, clara = 0.897261904761905,
                clara_pam = 0.849047619047619, hclust = 0.813630952380952,
                pamk = 0.897261904761905, pamk_pam = 0.849047619047619)
  for (cbi in names(expected)) {
    s <- stability(rnaMetrics, cbi = cbi, k = 2, bs = 10, seed = 13606)
    expect_equal(val(s, "RIN", "Mean_stability_k_2"), expected[[cbi]], tolerance = 1e-8, label = cbi)
  }
  expect_true(all(names(expected) %in% evaluomeRSupportedCBI()))
})

test_that("cluster statistics are filled for every CBI and F is a one-way ANOVA", {
  rin <- as.numeric(df_of(rnaMetrics)$RIN)
  cell <- function(se, col) as.numeric(strsplit(df_of(se)[df_of(se)$Metric == "RIN", col], ", ")[[1]])
  for (cbi in c("kmeans", "clara", "clara_pam", "hclust", "pamk", "pamk_pam")) {
    s <- stability(rnaMetrics, cbi = cbi, k = 3, bs = 5, seed = 13606)
    part <- cell(s$cluster_partition, "Cluster_partition_k_3")
    expect_equal(cell(s$cluster_size, "Cluster_size_k_3"), as.vector(table(part)), label = cbi)
    expect_equal(cell(s$cluster_centers, "Cluster_centers_k_3"), as.vector(tapply(rin, part, mean)),
                 tolerance = 1e-8, label = cbi)
    expect_equal(cell(s$cluster_anova, "Cluster_anova_k_3"), anova(lm(rin ~ factor(part)))$`F value`[1],
                 tolerance = 1e-8, label = cbi)
  }
})

test_that("cluster statistics are right for several metrics at once, for every CBI", {
  x <- as.matrix(df_of(ontMetrics)[, -1])
  cell <- function(se) as.numeric(strsplit(as.character(df_of(se)[1, 2]), ", ")[[1]])
  for (cbi in evaluomeRSupportedCBI()) {
    extra <- if (cbi == "rskc") list(L1 = 2, alpha = 0) else list() # only rskc takes these
    s <- do.call(stability, c(list(ontMetrics, cbi = cbi, k = 3, bs = 2, seed = 13606, all_metrics = TRUE), extra))
    part <- cell(s$cluster_partition)
    expect_length(part, nrow(x))
    expect_equal(cell(s$cluster_size), as.vector(table(part)), label = cbi)
    # one row of means per cluster, stored column by column
    expect_equal(cell(s$cluster_centers), as.vector(apply(x, 2, tapply, part, mean)),
                 tolerance = 1e-8, label = cbi)
    within <- sum(apply(x, 2, function(col) tapply(col, part, function(v) sum((v - mean(v))^2))))
    expect_equal(cell(s$cluster_tot.withinss), within, tolerance = 1e-8, label = cbi)
    expect_equal(cell(s$cluster_totss), sum(apply(x, 2, function(col) sum((col - mean(col))^2))),
                 tolerance = 1e-8, label = cbi)
    expect_equal(cell(s$cluster_betweenss), cell(s$cluster_totss) - within, tolerance = 1e-8, label = cbi)
  }
})

test_that("a gold standard gives ARI per k on golub", {
  gs <- as.numeric(factor(golub$Class, levels = c("B", "T", "M")))
  clean <- cleanDataset(golub, correlation_threshold = 1)$dataset
  s <- stabilityRange(clean, k.range = c(2, 3), bs = 10, all_metrics = TRUE, seed = 100, gold_standard = gs)
  ari <- standardizeStabilityData(s, k.range = c(2, 3))
  expect_equal(unlist(ari["all_metrics", ]), c(k_2 = 0.693041608535879, k_3 = 0.913043422965347),
               tolerance = 1e-8)
})

test_that("a two-class gold standard gives ARI per k on breastCancer", {
  gs <- as.numeric(factor(breastCancer$diagnosis, levels = c("B", "M")))
  s <- stabilityRange(breastCancer[, -2], k.range = c(2, 3), bs = 10, all_metrics = TRUE,
                      seed = 100, gold_standard = gs)
  ari <- standardizeStabilityData(s, k.range = c(2, 3))
  expect_equal(unlist(ari["all_metrics", ]), c(k_2 = 0.491424536224555, k_3 = 0.523576785304142),
               tolerance = 1e-8)
})

test_that("seeded functions leave the caller's RNG state as it was", {
  # The next random number after a call must be the one the caller would have drawn anyway.
  next_draw <- function(call) { set.seed(1); force(call); runif(1) }
  expected <- next_draw(NULL)
  expect_identical(next_draw(stability(rnaMetrics, k = 2, bs = 5)), expected)
  expect_identical(next_draw(quality(rnaMetrics, k = 2)), expected)
  expect_identical(next_draw(getRSKCL1Boundry(ontMetrics, k = 3, seed = 100)), expected)
  expect_identical(next_draw(getMetricsRelevancy(ontMetrics, k = 3, alpha = 0.1, L1 = 2, seed = 100)), expected)
  # PCA = TRUE: with PCA = FALSE globalMetric runs an unseeded random forest, which draws numbers.
  expect_identical(next_draw(globalMetric(rnaMetrics, k.range = c(2, 3), nrep = 2, PCA = TRUE)), expected)
  pdf(NULL)
  on.exit(dev.off())
  expect_identical(next_draw(plotMetricsClusterComparison(rnaMetrics, k.vector1 = 3)), expected)
})

test_that("a session with no RNG state yet is left without one", {
  old <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv()))
  if (!is.null(old)) rm(".Random.seed", envir = globalenv())
  stability(rnaMetrics, k = 2, bs = 5)
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})

test_that("an unseeded bootstrap draws from the caller's stream and leaves it advanced", {
  x <- as.data.frame(SummarizedExperiment::assay(rnaMetrics))[c("RIN", "DegFact")]
  boot <- function() clusterbootWrapper(data = x, B = 20, bootmethod = "boot", cbi = "kmeans",
                                        krange = 4, seed = NULL, gold_standard = NULL)$bootmean
  set.seed(1) # k = 4: with 25 k-means starts, k = 3 scores 1 on every resample of this data
  first <- boot()
  expect_false(identical(boot(), first)) # a second run is a new replicate, not a replay
  set.seed(1)
  expect_identical(boot(), first)        # and the caller's own seed still decides the result
})
