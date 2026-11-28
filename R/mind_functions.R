# =============================================================================
# MIND (Morphometric INverse Divergence): R implementation of the method of
# Sebenius et al. (2023), following the reference code at
# https://github.com/isebenius/MIND.
#
# Differences from the reference code:
#   1. Exact nearest-neighbour search instead of approximate search (eps = 0.01).
#   2. Medial-wall vertices and vertices with zero thickness, volume or area are
#      removed before the features are z-scored.
#   3. If a divergence cannot be estimated, the pair is set to missing (NA)
#      instead of returning a number.
#
# The estimator was checked against the reference code on synthetic data
# (REPRODUCTION_LOG.md).
# =============================================================================

# k-NN estimate of KL(P || Q) from samples X ~ P (n x d) and Y ~ Q (m x d)
# (Wang, Kulkarni & Verdu, 2009; equation as implemented in the reference
# get_KL()).
knn_kl <- function(X, Y, k = 1) {
  X <- as.matrix(X)
  Y <- as.matrix(Y)
  X <- X[complete.cases(X), , drop = FALSE]
  Y <- Y[complete.cases(Y), , drop = FALSE]
  n <- nrow(X)
  m <- nrow(Y)
  d <- ncol(X)
  if (n <= k + 1 || m <= k) return(NA_real_)

  # rho: distance from each point of X to its k-th nearest OTHER point in X.
  # FNN::get.knn() excludes the query point itself, so the k-th column is
  # the k-th true neighbour. (The Python reference queries k = 2 and takes
  # column 2 because cKDTree returns the point itself first.)
  rho <- FNN::get.knn(X, k = k)$nn.dist[, k]
  # nu: distance from each point of X to its k-th nearest point in Y.
  # get.knnx(data, query): data = Y, query = X.
  nu <- FNN::get.knnx(Y, X, k = k)$nn.dist[, k]

  rs_ratio <- rho / nu
  # Ratios of 0 or Inf arise from exact duplicate vertices; dropped as in
  # the reference code. Note that n (not the number of kept ratios) stays
  # in the denominator, also as in the reference code.
  rs_ratio <- rs_ratio[is.finite(rs_ratio) & rs_ratio != 0]
  if (length(rs_ratio) == 0) return(NA_real_)

  kl_raw <- -sum(log(rs_ratio)) * d / n + log(m / (n - 1))
  max(kl_raw, 0)
}

# Symmetrised divergence KL(P||Q) + KL(Q||P).
sym_kl <- function(X, Y, k = 1) {
  kl_xy <- knn_kl(X, Y, k)
  kl_yx <- knn_kl(Y, X, k)
  if (is.na(kl_xy) || is.na(kl_yx)) return(NA_real_)
  kl_xy + kl_yx
}

# MIND similarity in (0, 1].
divergence_to_similarity <- function(d) 1 / (1 + d)

# Build one scan's region x region MIND matrix from its vertex table.
#
# vertex_df        : one row per vertex; columns region + the feature columns
#                    (medial wall / unknown already removed).
# features         : feature column names.
# k                : nearest-neighbour order.
# expected_regions : authoritative parcel list; vertices with other labels are
#                    dropped. NULL disables the filter.
# min_unique       : minimum fraction of unique feature rows.
#
# Returns the matrix (diagonal 0, as in the reference code) with an attribute
# "qc" holding vertex counts for the methods/QC report.
build_mind_matrix <- function(vertex_df, features, k = 1,
                              expected_regions = NULL, min_unique = 0.8) {

  n_vertices_in <- nrow(vertex_df)

  # 1. Drop biologically impossible vertices (zero thickness, volume or area)
  #    BEFORE standardising, so they do not affect the mean and SD.
  #    (A vertex with a missing value in one of these three is also dropped,
  #    as dplyr::filter() did in the original script.)
  keep <- vertex_df$thickness != 0 & vertex_df$volume != 0 & vertex_df$area != 0
  keep[is.na(keep)] <- FALSE
  df <- as.data.frame(vertex_df[keep, , drop = FALSE])
  n_vertices_nonzero <- nrow(df)

  # 2. z-score every feature across all remaining cortical vertices of both
  #    hemispheres of this scan (sample SD, as pandas .std() in the reference).
  for (f in features) df[[f]] <- as.numeric(scale(df[[f]]))

  # 3. Keep region + features, drop any vertex with a missing value.
  df_clean <- df[, c("region", features)]
  df_clean <- df_clean[complete.cases(df_clean), , drop = FALSE]

  # 4. Restrict to the authoritative parcel list.
  if (!is.null(expected_regions)) {
    df_clean <- df_clean[df_clean$region %in% expected_regions, , drop = FALSE]
  }

  # 5. Reference-code check: the k-NN estimator assumes continuous data.
  pct_unique <- nrow(unique(df_clean[, features])) / nrow(df_clean)
  if (pct_unique < min_unique) {
    stop("Too many repeated feature values (", round(pct_unique, 3),
         " unique) -- MIND's continuous-distribution assumption is violated.")
  }

  regions   <- sort(unique(df_clean$region))
  n_regions <- length(regions)

  # Pre-extract each region's vertex matrix once.
  region_matrices <- lapply(regions, function(reg) {
    as.matrix(df_clean[df_clean$region == reg, features, drop = FALSE])
  })
  names(region_matrices) <- regions

  mind_mat <- matrix(0, n_regions, n_regions, dimnames = list(regions, regions))
  for (i in seq_len(n_regions - 1)) {
    X <- region_matrices[[i]]
    for (j in (i + 1):n_regions) {
      sim <- divergence_to_similarity(sym_kl(X, region_matrices[[j]], k))
      mind_mat[i, j] <- sim
      mind_mat[j, i] <- sim
    }
  }

  attr(mind_mat, "qc") <- data.frame(
    n_vertices_cortex  = n_vertices_in,
    n_vertices_nonzero = n_vertices_nonzero,
    n_vertices_used    = nrow(df_clean),
    pct_unique_rows    = pct_unique,
    n_regions          = n_regions,
    min_vertices_per_region = min(vapply(region_matrices, nrow, integer(1))),
    n_na_pairs         = sum(is.na(mind_mat[upper.tri(mind_mat)]))
  )
  mind_mat
}

# Weighted nodal degree: for each region, the mean MIND similarity to every
# other region. The diagonal (0) is excluded; NA pairs are excluded from both
# the sum and the count.
weighted_nodal_degree <- function(mind_mat) {
  valid_edges <- rowSums(!is.na(mind_mat)) - 1
  degree <- ifelse(valid_edges > 0,
                   rowSums(mind_mat, na.rm = TRUE) / valid_edges,
                   NA_real_)
  names(degree) <- rownames(mind_mat)
  degree
}
