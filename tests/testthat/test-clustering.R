# Tests of the clustering (R/clustering.R).
#
# fixtures/clustering_*: outputs of the steps of notebook 03_clustering in
# Python, from dev/make_clustering_reference.py.

clustering_fixtures <- function() {
  list(features = utils::read.csv(test_path("fixtures", "clustering_features.csv.gz")),
       ref = utils::read.csv(test_path("fixtures", "clustering_reference.csv.gz")))
}

# Three well-separated Gaussian clusters in 3D
blobs <- function(n = 150, seed = 1) {
  set.seed(seed)
  centers <- rbind(c(0, 0, 0), c(8, 0, 0), c(0, 8, 0))
  truth <- rep(1:3, each = n)
  X <- centers[truth, ] + matrix(stats::rnorm(3 * n * 3), ncol = 3) %*% diag(c(1, 0.5, 1.5))
  list(X = X, truth = truth)
}

test_that("robust_scale, detect_outliers and fit_pca match scikit-learn", {
  fx <- clustering_fixtures()
  R <- robust_scale(fx$features)
  expect_equal(unname(R), unname(as.matrix(fx$ref[, startsWith(names(fx$ref), "robust_")])), tolerance = 1e-12,
               ignore_attr = TRUE)
  expect_identical(unname(attr(R, "scale")["constant"]), 1)
  is_outlier <- detect_outliers(fx$features)
  expect_identical(is_outlier, as.logical(fx$ref$is_outlier))
  expect_identical(which(is_outlier), c(18L, 120L, 121L, 122L, 251L))  # wet-dog shake 121 and its neighbours
  expect_identical(which(detect_outliers(fx$features, wet_dog_shakes = FALSE)), c(18L, 121L, 251L))
  Z <- standardize(fx$features[!is_outlier, ])
  Z <- standardize(fx$features, center = attr(Z, "center"), scale = attr(Z, "scale"))
  pca <- fit_pca(Z, n_components = 5, subset = !is_outlier)
  expect_s3_class(pca, "dissect_pca")
  expect_equal(unname(predict(pca, Z)), unname(as.matrix(fx$ref[, paste0("PC", 1:5)])), tolerance = 1e-10)
  expect_true(all(diff(pca$explained_variance) <= 0))
  expect_error(fit_pca(Z, n_components = 50), "larger than")
})

test_that("detect_outliers ignores non-numeric columns and needs the wet-dog shake columns", {
  fx <- clustering_fixtures()
  f <- cbind(window_id = paste0("w", seq_len(nrow(fx$features))), fx$features)
  expect_identical(detect_outliers(f), detect_outliers(fx$features))
  expect_error(detect_outliers(fx$features[, 1:9]), "Missing columns")
  expect_length(detect_outliers(fx$features[, 1:9], wet_dog_shakes = FALSE), nrow(fx$features))
})

test_that("fit_gmm recovers well-separated clusters, reproducibly", {
  b <- blobs()
  set.seed(99)
  before <- stats::runif(1)
  set.seed(99)
  gmm <- fit_gmm(b$X, K = 3, seed = 1)
  expect_identical(stats::runif(1), before)  # the session's random state is untouched
  expect_s3_class(gmm, "dissect_gmm")
  cl <- cluster_gmm(gmm, b$X)
  expect_true(all(cl %in% 0:2))
  expect_equal(mclust::adjustedRandIndex(cl, b$truth), 1)
  P <- predict_gmm(gmm, b$X)
  expect_identical(colnames(P), c("00", "01", "02"))
  expect_equal(rowSums(P), rep(1, nrow(b$X)))
  expect_identical(fit_gmm(b$X, K = 3, seed = 1)$parameters, gmm$parameters)
})

test_that("gmm_from_probabilities rebuilds a mixture from its probabilities", {
  b <- blobs()
  gmm <- fit_gmm(b$X, K = 3, seed = 1)
  P <- predict_gmm(gmm, b$X)
  rebuilt <- gmm_from_probabilities(b$X, P)
  expect_identical(cluster_gmm(rebuilt, b$X), cluster_gmm(gmm, b$X))
  expect_equal(predict_gmm(rebuilt, b$X), P, tolerance = 1e-4)
  expect_error(gmm_from_probabilities(b$X, P[-1, ]), "one row per row")
})

test_that("cluster_segments runs the pipeline and lays out the summary as the article's", {
  fx <- clustering_fixtures()
  f <- cbind(window_id = paste0("w", seq_len(nrow(fx$features))), fx$features)
  res <- cluster_segments(f, n_components = 3, K = 2, seed = 1, umap = FALSE)
  s <- res$summary
  expect_identical(names(s), c("00", "01", "is_outlier", "cluster", "window_id"))
  expect_identical(s$is_outlier, detect_outliers(fx$features))
  expect_true(all(s$cluster[s$is_outlier] == -1L))
  expect_true(all(s$cluster[!s$is_outlier] %in% 0:1))
  expect_identical(dim(res$scores), c(nrow(f), 3L))
  # with a given mixture
  res2 <- cluster_segments(f, n_components = 3, gmm = res$gmm, umap = FALSE)
  expect_identical(res2$summary, s)
  skip_on_cran()
  res3 <- cluster_segments(fx$features, n_components = 3, K = 2, seed = 1)
  expect_identical(names(res3$summary)[5:6], c("umap1", "umap2"))
  expect_false(anyNA(res3$summary$umap1))
})

test_that("umap_embedding returns a reproducible 2D embedding", {
  skip_on_cran()
  b <- blobs(n = 60)
  u1 <- umap_embedding(b$X, cluster = b$truth - 1)
  expect_identical(dim(u1), c(180L, 2L))
  expect_identical(colnames(u1), c("umap1", "umap2"))
  expect_identical(umap_embedding(b$X, cluster = b$truth - 1), u1)
  expect_identical(dim(umap_embedding(b$X, cluster = c(-1, b$truth[-1] - 1))), c(180L, 2L))
})

test_that("mean_head_angles", {
  a <- mean_head_angles(data.frame(attitude_mux = c(0, 0.5, 0), attitude_muy = c(0, 0, 1),
                                   attitude_muz = c(1, sqrt(0.75), 0)))
  expect_equal(a$mu_pitch, c(0, 30, 0))
  expect_equal(a$mu_roll, c(0, 0, -90))
})
