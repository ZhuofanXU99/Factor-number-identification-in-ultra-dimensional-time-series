# Explicit acceleration layer. Frozen upstream files are never rewritten.
# PCA caching preserves the original Eigen product and R eigen result.
# Covariances retain the upstream summation order: even tiny roundoff changes
# can change the DPI stopping iteration (observed cell 19, replication 6).
# Consensus computes each directional loss once, rather than r_breve times.
enable_cached_operators_fast <- function(e) {
  cache <- new.env(parent = emptyenv())
  e$reset_cache <- function(Y) {
    cache$Y <- Y
    cache$matrix <- matrix(Y,nrow=dim(Y)[1])
    cache$mean <- c(apply(Y,seq.int(2L,length(dim(Y))),mean))
    cache$eigen <- NULL
  }
  # Exact data permutation, with no floating-point arithmetic.
  e$Mat.tensor <- function(Y,j) {
    dd <- dim(Y)
    matrix(aperm(Y,c(j,setdiff(seq_along(dd),j))),nrow=dd[j])
  }
  # Avoid the S4 tensor-package dispatcher for ordinary numeric matrices.
  e$t <- base::t
  original_xi <- e$tensor.est.xi
  xi_env <- new.env(parent = e)
  xi_env$Mat.tensor <- function(Y,j) cache$matrix
  xi_env$eigen <- function(x, ...) {
    if (is.null(cache$eigen)) cache$eigen <- base::eigen(x, ...)
    cache$eigen
  }
  # Avoid forming the identical Gram matrix for each random rotation.
  xi_env$MatMult <- function(A, B) {
    if (is.null(cache$eigen)) e$MatMult(A, B) else NULL
  }
  environment(original_xi) <- xi_env
  e$tensor.est.xi <- original_xi
  e$tensor.Autocov_xi_Y <- function(Y,xi,lag.k) {
    if (is.null(cache$Y)) stop("Call reset_cache(Y) before a cached estimate")
    array(e$ordered_covariance(cache$matrix,cache$mean,
      as.numeric(xi)-mean(xi),as.integer(lag.k)),dim(Y)[-1])
  }
  e$RP.xi.sel <- function(Y, r_breve = NULL, eps = .1, lag.k = 10,
                         Randomized.time = 50, A = NULL) {
    gg <- 0; iter <- 1
    while (gg == 0 && iter < 20) {
      if (is.function(e$projection_batch)) {
        batch <- e$projection_batch(Y, r_breve, lag.k, Randomized.time)
        XX <- batch$xi
        AA <- batch$loadings
      } else {
        AA <- XX <- vector("list", Randomized.time)
        for (ss in seq_len(Randomized.time)) {
          XX[[ss]] <- e$tensor.est.xi(Y, random = TRUE)
          AA[[ss]] <- e$HDTTS.CP.est(Y, xi = XX[[ss]], Rank = r_breve,
            K = lag.k, Threshold = FALSE, delta = 0, Ratio.type = "log")$A.hat
        }
      }
      scores <- numeric(Randomized.time)
      for (jj in seq_len(Randomized.time)) for (kk in seq_len(Randomized.time))
        if (jj != kk) scores[kk] <- scores[kk] +
          sum(abs(e$vecpsi.loss.list(AA[[jj]], AA[[kk]])) < eps)
      gg <- max(scores); iter <- iter + 1
    }
    xi <- if (iter == 20) e$tensor.est.xi(Y, d_max = 1) else XX[[which.max(scores)]]
    # H/G are unused upstream diagnostics; retain selection diagnostics instead.
    list(xi.sel = xi, scores = scores, batches = iter - 1L, fallback = iter == 20)
  }
  invisible(e)
}
