suppressPackageStartupMessages({
  library(data.table)
  library(clue)
})

fourier_design <- function(n_time = 288L, n_basis = 25L, period = 24) {
  stopifnot(n_basis %% 2L == 1L)
  tt <- seq(0, period, length.out = n_time + 1L)[-(n_time + 1L)]
  kmax <- (n_basis - 1L) / 2L
  B <- matrix(1, nrow = n_time, ncol = n_basis)
  nm <- "constant"
  j <- 2L
  for (k in seq_len(kmax)) {
    B[, j] <- sin(2 * pi * k * tt / period)
    B[, j + 1L] <- cos(2 * pi * k * tt / period)
    nm <- c(nm, paste0("sin", k), paste0("cos", k))
    j <- j + 2L
  }
  colnames(B) <- nm
  omega <- 2 * pi * rep(seq_len(kmax), each = 2L) / period
  R <- diag(c(0, period / 2 * omega^4), n_basis)
  q <- qr.Q(qr(B))
  list(time = tt, B = B, R = R, Q = q)
}

smooth_fourier_gcv <- function(Y, design, lambda_grid = 10^seq(-8, 6, length.out = 57L)) {
  B <- design$B; R <- design$R; BtB <- crossprod(B); ntime <- nrow(B)
  total_ss <- sum(Y^2)
  eval_one <- function(lambda) {
    A <- solve(BtB + lambda * R, t(B))
    fitted <- (Y %*% t(A)) %*% t(B)
    rss <- total_ss - 2 * sum(Y * fitted) + sum(fitted^2)
    df <- sum(diag(B %*% A))
    c(lambda = lambda, gcv = rss / (nrow(Y) * (ntime - df)^2), df = df, rmse = sqrt(rss / length(Y)))
  }
  tab <- as.data.table(t(vapply(lambda_grid, eval_one, numeric(4))))
  best <- tab[which.min(gcv)]
  A <- solve(BtB + best$lambda * R, t(B))
  fitted <- (Y %*% t(A)) %*% t(B)
  coords <- fitted %*% design$Q
  list(fitted = fitted, coords = coords, lambda = best$lambda, gcv_table = tab,
       effective_df = best$df, reconstruction_rmse = best$rmse)
}

fit_fpca <- function(coords, Q, weights = NULL, ncomp = 4L) {
  n <- nrow(coords)
  if (is.null(weights)) weights <- rep(1, n)
  stopifnot(length(weights) == n, all(is.finite(weights)), all(weights > 0))
  w <- weights / sum(weights)
  mu <- colSums(coords * w)
  xc <- sweep(coords, 2L, mu, "-")
  z <- xc * sqrt(w)
  # Retain the complete singular-value spectrum so that variance proportions
  # are relative to all variability admitted by the chosen basis.  Truncating
  # the spectrum is harmless for a 9-basis fit but biases flexible-basis
  # sensitivity summaries upward.
  sv <- svd(z, nu = 0L, nv = ncol(coords))
  values <- sv$d^2
  rotation <- sv$v[, seq_len(ncomp), drop = FALSE]
  scores <- xc %*% rotation
  loadings <- Q %*% rotation
  list(mean_coords = mu, mean_curve = as.vector(Q %*% mu), values = values,
       variance = values / sum(values), scores = scores, rotation = rotation,
       loadings = loadings)
}

align_components <- function(reference_loadings, target_loadings, target_scores = NULL) {
  cmat <- cor(reference_loadings, target_loadings)
  assignment <- as.integer(solve_LSAP(abs(cmat), maximum = TRUE))
  signs <- sign(cmat[cbind(seq_len(nrow(cmat)), assignment)])
  signs[signs == 0] <- 1
  aligned_loadings <- sweep(target_loadings[, assignment, drop = FALSE], 2L, signs, "*")
  aligned_scores <- if (is.null(target_scores)) NULL else sweep(target_scores[, assignment, drop = FALSE], 2L, signs, "*")
  diag_cor <- cor(reference_loadings, aligned_loadings)[cbind(seq_len(ncol(reference_loadings)), seq_len(ncol(reference_loadings)))]
  list(assignment = assignment, signs = signs, loadings = aligned_loadings,
       scores = aligned_scores, correlations = diag_cor, correlation_matrix = cmat)
}

subspace_angles <- function(A, B) {
  qa <- qr.Q(qr(A)); qb <- qr.Q(qr(B))
  s <- pmin(1, pmax(0, svd(crossprod(qa, qb), nu = 0, nv = 0)$d))
  acos(s) * 180 / pi
}

weighted_mean_sd <- function(x, w) {
  w <- w / sum(w); m <- colSums(x * w)
  s <- sqrt(colSums(sweep(x, 2L, m, "-")^2 * w))
  list(mean = m, sd = s, z = sweep(sweep(x, 2L, m, "-"), 2L, s, "/"))
}

circular_window_metrics <- function(y, bins_per_hour = 12L) {
  n <- length(y)
  roll <- function(k) vapply(seq_len(n), function(i) mean(y[((i - 1L + 0:(k - 1L)) %% n) + 1L]), numeric(1))
  m10 <- roll(10L * bins_per_hour); l5 <- roll(5L * bins_per_hour)
  i10 <- which.max(m10); i5 <- which.min(l5); peak <- which.max(y)
  ang <- 2 * pi * (0:(n - 1L)) / n
  centroid <- (atan2(sum(y * sin(ang)), sum(y * cos(ang))) %% (2 * pi)) * 24 / (2 * pi)
  c(mean_mims = mean(y), sd_mims = sd(y), max_mims = max(y), peak_time_h = (peak - 1) / bins_per_hour,
    M10_start_h = (i10 - 1) / bins_per_hour, M10_mean = m10[i10],
    L5_start_h = (i5 - 1) / bins_per_hour, L5_mean = l5[i5],
    relative_amplitude = (m10[i10] - l5[i5]) / (m10[i10] + l5[i5] + 1e-12),
    circular_centroid_h = centroid,
    roughness = mean(diff(c(y, y[1]), differences = 1)^2))
}

psu_boot_indices <- function(meta) {
  out <- integer()
  for (s in unique(meta$SDMVSTRA)) {
    idx_s <- which(meta$SDMVSTRA == s)
    psus <- unique(meta$SDMVPSU[idx_s])
    draw <- sample(psus, length(psus), replace = TRUE)
    out <- c(out, unlist(lapply(draw, function(p) idx_s[meta$SDMVPSU[idx_s] == p]), use.names = FALSE))
  }
  out
}

adjusted_rand_index <- function(x, y) mclust::adjustedRandIndex(x, y)

normalized_entropy <- function(z) {
  z <- pmax(z, .Machine$double.eps)
  1 + sum(z * log(z)) / (nrow(z) * log(ncol(z)))
}

sha256_file <- function(path) {
  z <- system2("sha256sum", normalizePath(path), stdout = TRUE)
  strsplit(z, "[[:space:]]+")[[1]][1]
}
