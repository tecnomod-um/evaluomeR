test_that("cleanDataset drops non-numeric columns and returns a correlation matrix", {
  r <- cleanDataset(golub, correlation_threshold = 1)
  expect_equal(dim(r$dataset), c(72, 101))
  expect_false("Class" %in% names(r$dataset))
  expect_equal(nrow(r$R), ncol(r$R))
})

test_that("PCASuitability finds ontMetricsOBO unsuitable for PCA", {
  r <- PCASuitability(cleanDataset(ontMetricsOBO, correlation_threshold = 1)$R, sig_level = 0.05)
  expect_false(r$pca_suitable)
})

test_that("performPCA keeps every sample", {
  clean <- cleanDataset(golub, correlation_threshold = 1)$dataset
  p <- performPCA(clean, seed = 100)
  expect_equal(dim(p$dataset_ncp), c(72, 20))
})

test_that("performPCA gives the same components in every session and leaves the RNG alone", {
  clean <- cleanDataset(golub, correlation_threshold = 1)$dataset
  set.seed(1); a <- performPCA(clean)$dataset_ncp; after <- runif(1)
  set.seed(2); b <- performPCA(clean)$dataset_ncp
  expect_identical(a, b)             # the default seed decides, not the session's state
  set.seed(1); expect_identical(runif(1), after) # and the caller's state is as it was
  expect_identical(performPCA(clean, seed = 100)$dataset_ncp, performPCA(clean, seed = 100)$dataset_ncp)
})
