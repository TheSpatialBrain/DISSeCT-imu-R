# Clustering of the segments ----
#
# Port of notebook 03_clustering of the Python implementation: outlier
# detection with a robust scaler, z-scores, PCA, Gaussian mixture model
# (mclust, started from k-means as scikit-learn's GaussianMixture), and a
# UMAP embedding (uwot). Clusters are numbered from 0, outliers are -1, as
# in the article's summary table.

#' Robust Scaling
#'
#' Centres each column on its median and divides it by its interquartile
#' range (percentiles 25 and 75, as \code{numpy.percentile()}), as
#' scikit-learn's \code{RobustScaler}. Columns with a zero interquartile
#' range are only centred.
#'
#' @param X Numeric matrix or data frame.
#'
#' @return The scaled matrix, with attributes \code{center} and \code{scale}.
#'
#' @examples
#' robust_scale(cbind(a = c(1, 2, 3, 100), b = c(5, 5, 5, 6)))
#'
#' @export
robust_scale <- function(X) {
  X <- .as_feature_matrix(X)
  q <- apply(X, 2, stats::quantile, probs = c(0.25, 0.5, 0.75), names = FALSE, type = 7)
  scale <- q[3, ] - q[1, ]
  scale[scale == 0] <- 1
  out <- sweep(sweep(X, 2, q[2, ]), 2, scale, "/")
  attr(out, "center") <- stats::setNames(q[2, ], colnames(X))
  attr(out, "scale") <- stats::setNames(scale, colnames(X))
  out
}

#' Detect Outlier Segments
#'
#' Flags the segments with at least one feature further than
#' \code{threshold} interquartile ranges from its median (see
#' \code{\link{robust_scale}()}), which may prevent the Gaussian mixture
#' model from converging, as in the article (notebook \code{03_clustering}).
#' Putative wet-dog shakes (outliers with \code{gyr_norm_mean > 600},
#' \code{gyr_energy > 20000} and \code{duration < 1}) also exclude the
#' segments just before and after them.
#'
#' @param features Data frame of features, one row per segment (e.g. from
#'   \code{\link{compute_feature_all}()} and
#'   \code{\link{compute_feature_cwt}()}). Non-numeric columns (such as
#'   \code{window_id}) are ignored.
#' @param threshold Threshold, in interquartile ranges (default 35).
#' @param wet_dog_shakes Logical (default \code{TRUE}): also exclude the
#'   neighbours of putative wet-dog shakes (needs the columns
#'   \code{gyr_norm_mean}, \code{gyr_energy} and \code{duration}).
#'
#' @return A logical vector, \code{TRUE} for outliers.
#'
#' @examples
#' \dontrun{
#' features <- read_example_data("features")
#' table(detect_outliers(features))
#' }
#'
#' @export
detect_outliers <- function(features, threshold = 35, wet_dog_shakes = TRUE) {
  X <- .numeric_features(features)
  is_outlier <- apply(abs(robust_scale(X)) > threshold, 1, any)
  if (wet_dog_shakes) {
    .check_columns(features, c("gyr_norm_mean", "gyr_energy", "duration"))
    wds <- is_outlier & features$gyr_norm_mean > 600 & features$gyr_energy > 20000 & features$duration < 1
    n <- length(wds)
    is_outlier <- is_outlier | c(FALSE, wds[-n]) | c(wds[-1], FALSE)
  }
  unname(is_outlier)
}

# The numeric columns of a feature table, as a matrix
.numeric_features <- function(features) {
  if (is.data.frame(features)) features <- features[, vapply(features, is.numeric, logical(1)), drop = FALSE]
  .as_feature_matrix(features)
}

#' Principal Component Analysis
#'
#' PCA fitted on a subset of rows (e.g. without the outliers) and applied to
#' all of them, as scikit-learn's \code{PCA(n_components).fit(X[subset])}
#' then \code{.transform(X)}: eigenvectors of the covariance matrix, with the
#' sign of each component such that its largest loading (in absolute value)
#' is positive, as scikit-learn.
#'
#' @param X Numeric matrix or data frame (e.g. the z-scored features).
#' @param n_components Number of components (default 30, as in the
#'   article).
#' @param subset Logical or integer vector: rows used to fit the PCA
#'   (default: all).
#' @param object A PCA from \code{fit_pca()}.
#' @param newdata Numeric matrix or data frame to project.
#' @param ... Unused.
#'
#' @return \code{fit_pca()}: an object of class \code{dissect_pca}, a list
#'   with \code{center}, \code{rotation} (one column per component),
#'   \code{explained_variance} and \code{explained_variance_ratio}.
#'   \code{predict()}: the scores, one column per component.
#'
#' @examples
#' pca <- fit_pca(scale(as.matrix(iris[, 1:4])), n_components = 2)
#' head(predict(pca, scale(as.matrix(iris[, 1:4]))))
#'
#' @export
fit_pca <- function(X, n_components = 30, subset = NULL) {
  X <- .as_feature_matrix(X)
  Xs <- if (is.null(subset)) X else X[subset, , drop = FALSE]
  if (n_components > ncol(X)) stop("`n_components` is larger than the number of columns.", call. = FALSE)
  center <- colMeans(Xs)
  e <- eigen(stats::cov(Xs), symmetric = TRUE)
  V <- e$vectors[, seq_len(n_components), drop = FALSE]
  # scikit-learn's svd_flip: the largest loading of each component is positive
  largest <- V[cbind(apply(abs(V), 2, which.max), seq_len(n_components))]
  V <- sweep(V, 2, sign(largest), "*")
  dimnames(V) <- list(colnames(X), paste0("PC", seq_len(n_components)))
  structure(list(center = center, rotation = V,
                 explained_variance = e$values[seq_len(n_components)],
                 explained_variance_ratio = e$values[seq_len(n_components)] / sum(e$values)),
            class = "dissect_pca")
}

#' @rdname fit_pca
#' @export
predict.dissect_pca <- function(object, newdata, ...) {
  X <- .as_feature_matrix(newdata)
  sweep(X, 2, object$center) %*% object$rotation
}

#' Gaussian Mixture Model
#'
#' \code{fit_gmm()} fits a Gaussian mixture with full covariance matrices
#' (\code{mclust} model \code{"VVV"}), started from a k-means partition as
#' scikit-learn's \code{GaussianMixture} (notebook \code{03_clustering}).
#' With 48 components, different starting points give different partitions
#' (two fits agree with an adjusted Rand index of about 0.6, as do the
#' Python implementation and the article): \code{seed} makes a fit
#' reproducible in R, but no fit reproduces the article's clusters. To
#' assign segments to the article's clusters, rebuild its model from its
#' probabilities with \code{gmm_from_probabilities()}.
#'
#' \code{gmm_from_probabilities()} estimates the mixture whose
#' responsibilities are \code{P} (one M-step), e.g. the probabilities of
#' the article's summary table (columns \code{00} to \code{47}).
#'
#' \code{predict_gmm()} gives the probability that each row belongs to each
#' cluster (as \code{GaussianMixture.predict_proba()}), and
#' \code{cluster_gmm()} the most probable cluster, numbered from 0.
#'
#' @param X Numeric matrix (e.g. the PCA scores of the non-outliers).
#' @param K Number of components (default 48, as in the article).
#' @param seed Random seed of the k-means start (default 48). The session's
#'   random state is left untouched.
#' @param max_iter Maximum number of EM iterations (default 100, as
#'   scikit-learn).
#' @param P Matrix of responsibilities: one row per row of \code{X}, one
#'   column per component.
#' @param gmm A mixture from \code{fit_gmm()} or
#'   \code{gmm_from_probabilities()}.
#'
#' @return \code{fit_gmm()} and \code{gmm_from_probabilities()}: an object
#'   of class \code{dissect_gmm}, a list with the mixture \code{parameters}
#'   (as \code{mclust}: \code{pro}, \code{mean}, \code{variance}),
#'   \code{K}, and for \code{fit_gmm()} the \code{loglik}.
#'   \code{predict_gmm()}: a matrix of probabilities with columns \code{00},
#'   \code{01}, ... \code{cluster_gmm()}: an integer vector.
#'
#' @examples
#' X <- as.matrix(iris[, 1:4])
#' gmm <- fit_gmm(X, K = 3, seed = 1)
#' table(cluster_gmm(gmm, X), iris$Species)
#' # the same model, rebuilt from its probabilities
#' gmm2 <- gmm_from_probabilities(X, predict_gmm(gmm, X))
#' all.equal(predict_gmm(gmm2, X), predict_gmm(gmm, X), tolerance = 1e-4)
#'
#' @export
fit_gmm <- function(X, K = 48, seed = 48, max_iter = 100) {
  X <- as.matrix(X)
  km <- .with_seed(seed, stats::kmeans(X, centers = K, iter.max = 300, nstart = 1, algorithm = "Lloyd"))
  fit <- mclust::meVVV(X, z = mclust::unmap(km$cluster),
                    control = mclust::emControl(itmax = c(max_iter, max_iter)), warn = FALSE)
  if (is.null(fit$parameters$variance$sigma) || anyNA(fit$parameters$mean)) {
    stop("The Gaussian mixture did not converge (a component may have too few points).", call. = FALSE)
  }
  structure(list(parameters = fit$parameters, K = K, loglik = fit$loglik,
                 iterations = attr(fit, "info")[["iterations"]]),
            class = "dissect_gmm")
}

#' @rdname fit_gmm
#' @export
gmm_from_probabilities <- function(X, P) {
  X <- as.matrix(X)
  P <- as.matrix(P)
  if (nrow(P) != nrow(X)) stop("`P` must have one row per row of `X`.", call. = FALSE)
  ms <- mclust::mstepVVV(X, z = P, warn = FALSE)
  structure(list(parameters = ms$parameters, K = ncol(P)), class = "dissect_gmm")
}

#' @rdname fit_gmm
#' @export
predict_gmm <- function(gmm, X) {
  P <- mclust::estepVVV(as.matrix(X), parameters = gmm$parameters, warn = FALSE)$z
  colnames(P) <- sprintf("%02d", seq_len(gmm$K) - 1L)
  P
}

#' @rdname fit_gmm
#' @export
cluster_gmm <- function(gmm, X) {
  max.col(predict_gmm(gmm, X), ties.method = "first") - 1L
}

# Evaluate expr with a seed, leaving the session's random state untouched
.with_seed <- function(seed, expr) {
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    old <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(assign(".Random.seed", old, envir = globalenv()))
  } else {
    on.exit(rm(".Random.seed", envir = globalenv()))
  }
  set.seed(seed)
  expr
}

#' Supervised UMAP Embedding
#'
#' Two-dimensional UMAP embedding of the segments (\code{uwot::umap()}),
#' supervised by the clusters with a tiny weight, as in the article
#' (notebook \code{03_clustering}). Outliers (cluster -1) are unlabelled.
#' The layout is random: it differs from the article's and from the Python
#' implementation's, but keeps the same neighbourhoods.
#'
#' @param Z Numeric matrix (e.g. the z-scored features of all the segments).
#' @param cluster Clusters (-1 or \code{NA} for unlabelled rows), or
#'   \code{NULL} for an unsupervised embedding.
#' @param n_neighbors,min_dist,target_weight UMAP parameters (defaults 8,
#'   0.001 and 1e-9, as in the article).
#' @param seed Random seed (default 45). With a seed, uwot runs on one
#'   thread.
#' @param ... Further arguments passed to \code{uwot::umap()}.
#'
#' @return A matrix with columns \code{umap1} and \code{umap2}.
#'
#' @examples
#' \dontrun{
#' u <- umap_embedding(scale(as.matrix(iris[, 1:4])), n_neighbors = 15)
#' plot(u, col = iris$Species)
#' }
#'
#' @export
umap_embedding <- function(Z, cluster = NULL, n_neighbors = 8, min_dist = 1e-3, target_weight = 1e-9,
                           seed = 45, ...) {
  y <- if (is.null(cluster)) NULL else factor(ifelse(is.na(cluster) | cluster < 0, NA, cluster))
  U <- uwot::umap(as.matrix(Z), y = y, n_neighbors = n_neighbors, min_dist = min_dist,
                  target_weight = target_weight, seed = seed, n_threads = 1, verbose = FALSE, ...)
  U <- unname(U)
  colnames(U) <- c("umap1", "umap2")
  U
}

#' Cluster the Segments
#'
#' The clustering pipeline of the article (notebook \code{03_clustering}):
#' outlier detection (\code{\link{detect_outliers}()}), z-scores
#' (\code{\link{standardize}()}) and PCA (\code{\link{fit_pca}()}) fitted on
#' the non-outliers, Gaussian mixture model (\code{\link{fit_gmm}()}) fitted
#' on the non-outliers' scores, and optionally a UMAP embedding
#' (\code{\link{umap_embedding}()}). It takes about 5 minutes for the 44,322
#' segments of the article.
#'
#' @param features Data frame of features, one row per segment. A
#'   \code{window_id} column is kept in the summary.
#' @param n_components Number of PCA components (default 30).
#' @param K Number of clusters (default 48).
#' @param threshold Outlier threshold (default 35), see
#'   \code{\link{detect_outliers}()}.
#' @param seed Random seed of the mixture (default 48).
#' @param umap Logical (default \code{TRUE}): compute the UMAP embedding.
#' @param gmm Optional mixture to use instead of fitting one (e.g. from
#'   \code{\link{gmm_from_probabilities}()}).
#'
#' @return A list with \code{summary}, a data frame with one row per
#'   segment laid out as the article's summary table
#'   (\code{read_example_data("summary_table")}): the probability of each
#'   cluster (\code{00}, \code{01}, ...), \code{is_outlier}, \code{cluster}
#'   (from 0, -1 for outliers), \code{umap1} and \code{umap2}, and
#'   \code{window_id} if given; and the fitted \code{scaling} (centre and
#'   scale of the z-scores), \code{pca}, \code{gmm} and \code{scores} (PCA
#'   scores of all the segments).
#'
#' @examples
#' \dontrun{
#' features <- read_example_data("features")
#' res <- cluster_segments(features)
#' head(res$summary)
#' }
#'
#' @export
cluster_segments <- function(features, n_components = 30, K = 48, threshold = 35, seed = 48,
                             umap = TRUE, gmm = NULL) {
  X <- .numeric_features(features)
  is_outlier <- detect_outliers(features, threshold = threshold)
  Z <- standardize(X[!is_outlier, , drop = FALSE])
  scaling <- list(center = attr(Z, "center"), scale = attr(Z, "scale"))
  Z <- standardize(X, center = scaling$center, scale = scaling$scale)
  pca <- fit_pca(Z, n_components = n_components, subset = !is_outlier)
  scores <- predict(pca, Z)
  if (is.null(gmm)) gmm <- fit_gmm(scores[!is_outlier, , drop = FALSE], K = K, seed = seed)
  P <- predict_gmm(gmm, scores)
  cluster <- max.col(P, ties.method = "first") - 1L
  cluster[is_outlier] <- -1L
  summary <- data.frame(P, check.names = FALSE)
  summary$is_outlier <- is_outlier
  summary$cluster <- cluster
  if (umap) {
    U <- umap_embedding(Z, cluster)
    summary$umap1 <- U[, 1]
    summary$umap2 <- U[, 2]
  }
  if (is.data.frame(features) && "window_id" %in% names(features)) summary$window_id <- features$window_id
  list(summary = summary, scaling = scaling, pca = pca, gmm = gmm, scores = scores)
}

#' Mean Head Roll and Pitch of the Segments
#'
#' Roll and pitch, in degrees, of the mean gravitational acceleration of each
#' segment (features \code{attitude_mux}, \code{attitude_muy},
#' \code{attitude_muz}), as in notebook \code{03_clustering}.
#'
#' @param features Data frame with the columns \code{attitude_mux},
#'   \code{attitude_muy} and \code{attitude_muz}.
#'
#' @return A data frame with columns \code{mu_roll} and \code{mu_pitch}.
#'
#' @examples
#' mean_head_angles(data.frame(attitude_mux = 0.5, attitude_muy = 0, attitude_muz = sqrt(0.75)))
#'
#' @export
mean_head_angles <- function(features) {
  .check_columns(features, c("attitude_mux", "attitude_muy", "attitude_muz"))
  x <- features$attitude_mux
  y <- features$attitude_muy
  z <- features$attitude_muz
  data.frame(mu_roll = -atan2(y, z) * 180 / pi,
             mu_pitch = -atan2(-x, sqrt(y^2 + z^2)) * 180 / pi)
}

#' The Clusters of the Article, for New Segments
#'
#' \code{article_model()} rebuilds the clustering of the article: the
#' z-scores and the PCA fitted on the article's features (without its
#' outliers), and its mixture rebuilt from the probabilities of its summary
#' table (\code{\link{gmm_from_probabilities}()}), as in section 4 of
#' walkthrough 3. With \code{columns}, only these features are used (for
#' instance without the 6 \code{HEADING_FEATURES}, for recordings without
#' quaternions): the z-scores, the PCA and the mixture are then rebuilt in
#' that space. On the article's own segments, the rebuilt mixture gives back
#' 99.2\% of the clusters with the 240 features, 98.3\% without the heading
#' (in the Python implementation).
#'
#' \code{assign_to_article()} puts new segments in these clusters. Outliers
#' are judged against the article's segments: \code{\link{detect_outliers}()}
#' runs on the article's features followed by the new ones. The others are
#' placed with the article's z-scores, PCA and mixture.
#'
#' Same as \code{ArticleModel} and \code{assign_to_article()} of
#' \code{dissect.clustering} in the Python implementation.
#'
#' @param features \code{article_model()}: the article's features
#'   (\code{read_example_data("features")}). \code{assign_to_article()}: the
#'   features of the new segments (with a \code{window_id} column, kept, if
#'   any).
#' @param summary_table The article's summary table
#'   (\code{read_example_data("summary_table")}), in the same order as
#'   \code{features}.
#' @param columns Optional: the features to use (by default, all the numeric
#'   columns of \code{features}).
#' @param n_components Number of PCA components (default 30, as in the
#'   article).
#' @param model A model from \code{article_model()}.
#'
#' @return \code{article_model()}: an object of class
#'   \code{dissect_article_model}, a list with \code{features} (the matrix
#'   of the article's features used), \code{columns}, \code{scaling},
#'   \code{pca} and \code{gmm}. \code{assign_to_article()}: a list with
#'   \code{summary}, laid out as the article's summary table (probabilities
#'   \code{00} to \code{47}, \code{is_outlier}, \code{cluster}, and
#'   \code{window_id} if given), and \code{Z}, the z-scored features (for
#'   \code{\link{umap_embedding}()}).
#'
#' @examples
#' \dontrun{
#' model <- article_model(read_example_data("features"), read_example_data("summary_table"))
#' result <- process_folder("my_recordings", "csv")
#' clusters <- assign_to_article(result$features, model)
#' table(clusters$summary$cluster)
#' }
#'
#' @export
article_model <- function(features, summary_table, columns = NULL, n_components = 30) {
  X <- .numeric_features(features)
  if (!is.null(columns)) X <- X[, colnames(X) %in% columns, drop = FALSE]
  ok <- !summary_table$is_outlier
  Z <- standardize(X[ok, , drop = FALSE])
  scaling <- list(center = attr(Z, "center"), scale = attr(Z, "scale"))
  Z <- standardize(X, center = scaling$center, scale = scaling$scale)
  pca <- fit_pca(Z, n_components = n_components, subset = ok)
  scores <- predict(pca, Z)
  P <- as.matrix(summary_table[ok, grepl("^[0-9]+$", names(summary_table)), drop = FALSE])
  gmm <- gmm_from_probabilities(scores[ok, , drop = FALSE], P)
  structure(list(features = X, columns = colnames(X), scaling = scaling, pca = pca, gmm = gmm),
            class = "dissect_article_model")
}

#' @rdname article_model
#' @export
assign_to_article <- function(features, model) {
  missing <- setdiff(model$columns, names(features))
  if (length(missing)) {
    stop(sprintf("The clusters of the article need %d features: %d missing (%s...).",
                 length(model$columns), length(missing), paste(utils::head(missing, 5), collapse = ", ")),
         call. = FALSE)
  }
  X <- .as_feature_matrix(features[, model$columns, drop = FALSE])
  combined <- as.data.frame(rbind(model$features, X), optional = TRUE)
  is_outlier <- utils::tail(detect_outliers(combined), nrow(X))
  Z <- standardize(X, center = model$scaling$center, scale = model$scaling$scale)
  P <- predict_gmm(model$gmm, predict(model$pca, Z))
  cluster <- max.col(P, ties.method = "first") - 1L
  cluster[is_outlier] <- -1L
  summary <- data.frame(P, check.names = FALSE)
  summary$is_outlier <- is_outlier
  summary$cluster <- cluster
  if ("window_id" %in% names(features)) summary$window_id <- features$window_id
  list(summary = summary, Z = Z)
}
