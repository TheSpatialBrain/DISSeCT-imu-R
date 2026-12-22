# 3. Clustering of the segments

The last step groups the segments into behavioural motifs: a Gaussian mixture model fitted on the principal components of the features, after excluding outliers, and a 2D UMAP embedding to look at the result.

This walkthrough follows the Python notebook `notebooks/03_clustering.ipynb` of [DISSeCT-imu-python](https://github.com/TheSpatialBrain/DISSeCT-imu-python).

---

## 1. Data

The features of the article (see [walkthrough 2](2_features.md)), for 44,322 segments of several recordings. `window_id` identifies each segment: `YYYYMMDD_session-animal-block-iloc_start-iloc_end`, with `iloc_start` and `iloc_end` the start and end of the segment in its recording.

```R
library(dissect)
features <- read_example_data("features")
dim(features)
head(features$window_id, 3)
```

``` console
[1] 44322   241
[1] "20211213_AM-RF010-02-0000000-0000070"
[2] "20211213_AM-RF010-02-0000070-0000139"
[3] "20211213_AM-RF010-02-0000139-0000457"
```

---

## 2. The pipeline, step by step

`cluster_segments()` (section 3) runs all the steps; here they are one by one.

**Outliers.** Segments very far from the others may prevent the Gaussian mixture from converging. `detect_outliers()` flags the segments with at least one feature more than 35 interquartile ranges from its median (`robust_scale()`, as scikit-learn's `RobustScaler`), and the segments just before and after putative wet-dog shakes. The [PyOD package](https://pyod.readthedocs.io/en/latest/) (Python) offers other methods.

```R
is_outlier <- detect_outliers(features, threshold = 35)
sum(is_outlier)
```

``` console
[1] 752
```

**z-scores and PCA.** The features are z-scored, and reduced to 30 principal components, both fitted on the other segments. The dimension was chosen with the `estim_ncp()` function of [FactoMineR](https://cran.r-project.org/package=FactoMineR); the fraction of explained variance is another criterion.

```R
X <- as.matrix(features[names(features) != "window_id"])
Z <- standardize(X[!is_outlier, ])
Z <- standardize(X, center = attr(Z, "center"), scale = attr(Z, "scale"))
pca <- fit_pca(Z, n_components = 30, subset = !is_outlier)
scores <- predict(pca, Z)
round(sum(pca$explained_variance_ratio), 3)  # fraction of the variance kept
```

``` console
[1] 0.834
```

**Gaussian mixture.** `fit_gmm()` fits a mixture of 48 Gaussians with full covariance matrices ([mclust](https://mclust-org.github.io/mclust/)), started from k-means; 48 maximized the BIC in the article. It takes a few minutes.

```R
system.time(gmm <- fit_gmm(scores[!is_outlier, ], K = 48, seed = 48))
cluster <- cluster_gmm(gmm, scores)  # numbered from 0
cluster[is_outlier] <- -1            # outliers
table(cluster)[1:6]
```

``` console
   user  system elapsed 
338.521   0.139 340.384 
cluster
  -1    0    1    2    3    4 
 752 1232  519 1332 1258 1197 
```

**N.B.** With 48 components in 30 dimensions, the mixture has many solutions, and the clusters depend on the starting point: two fits (two seeds, the Python notebook and the article, R and either of them) agree with an adjusted Rand index of about 0.5-0.6. `seed` makes a fit reproducible. Section 4 shows how to use the clusters of the article instead.

```R
summary_table <- read_example_data("summary_table")  # the clusters of the article
mclust::adjustedRandIndex(cluster[!is_outlier], summary_table$cluster[!is_outlier])
```

``` console
[1] 0.5449597
```

**UMAP.** `umap_embedding()` computes a 2D embedding of the z-scored features ([uwot](https://github.com/jlmelville/uwot)), supervised by the clusters with a tiny weight, to look at them. The layout is random: it differs from the article's.

```R
system.time(umap <- umap_embedding(Z, cluster))
head(umap, 3)
```

``` console
   user  system elapsed 
 34.543   0.103  35.735 
         umap1     umap2
[1,] -1.816132 -1.775723
[2,] -4.653139  2.008463
[3,]  2.398532 -3.698027
```

---

## 3. All at once

`cluster_segments()` runs the steps above and returns a summary laid out as the article's summary table: the probability of each cluster (`00` to `47`), `is_outlier`, `cluster`, `umap1` and `umap2`.

```R
res <- cluster_segments(features)  # about 6 minutes
```

```R
dim(res$summary)
res$summary[1:3, c("00", "01", "is_outlier", "cluster", "umap1", "umap2")]
```

``` console
[1] 44322    53
             00            01 is_outlier cluster     umap1     umap2
1  3.647669e-23 2.931883e-107      FALSE      42 -1.816132 -1.775723
2 6.777013e-187  0.000000e+00      FALSE      36 -4.653139  2.008463
3  9.146917e-01  5.170248e-32      FALSE       0  2.398532 -3.698027
```

The UMAP embedding, colored by cluster:

```R
s <- res$summary
set.seed(42)
palette <- c("grey60", sample(hcl.colors(48, "Dynamic")))  # outliers in grey
par(mar = c(4, 4, 2, 1))
plot(s$umap1, s$umap2, col = adjustcolor(palette[s$cluster + 2], 0.6), pch = 16, cex = 0.3,
     xlab = "umap1", ylab = "umap2", main = "Clusters", asp = 1)
```

<p align="center">
  <img src="../pictures/walkthrough3_umap_clusters.png" alt="UMAP embedding of the segments, colored by cluster." width="800" />
</p>

The same embedding, colored by the mean pitch of the head over each segment (`mean_head_angles()`):

```R
angles <- mean_head_angles(features)
pitch <- pmin(pmax(angles$mu_pitch, -80), 80)
colors <- hcl.colors(100, "Blue-Red 2")[cut(pitch, seq(-80, 80, length.out = 101), include.lowest = TRUE)]
par(mar = c(4, 4, 2, 1))
plot(s$umap1, s$umap2, col = adjustcolor(colors, 0.6), pch = 16, cex = 0.3,
     xlab = "umap1", ylab = "umap2", main = "Mean head pitch (-80 to 80 degrees, blue to red)", asp = 1)
```

<p align="center">
  <img src="../pictures/walkthrough3_umap_pitch.png" alt="UMAP embedding of the segments, colored by the mean pitch of the head." width="800" />
</p>

---

## 4. The clusters of the article

The summary table of the article holds the probability that each segment belongs to each of its clusters. `gmm_from_probabilities()` rebuilds the article's mixture from them, in the space of the PCA above, and `cluster_segments(gmm = ...)` assigns the segments to it. It also works for new segments, with their features computed as in walkthrough 2.

```R
ok <- !summary_table$is_outlier
P <- as.matrix(summary_table[ok, sprintf("%02d", 0:47)])
article_gmm <- gmm_from_probabilities(res$scores[ok, ], P)
article <- cluster_segments(features, gmm = article_gmm, umap = FALSE)
mean(article$summary$cluster == summary_table$cluster)  # same cluster as in the article
```

``` console
[1] 0.9919679
```

The remaining differences come from the fit of the article, which stopped before full convergence.
