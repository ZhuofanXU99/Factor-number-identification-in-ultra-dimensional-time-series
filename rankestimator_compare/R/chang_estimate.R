# Public data-only entry. Y has dimensions c(n, d1, ..., dm).
# The full Table 1 projection retry rule is retained, including classical DPI.
chang_estimate <- function(Y, reference, diagnostics_truth = NULL) {
  stopifnot(is.array(Y), length(dim(Y)) >= 3, all(is.finite(Y)),
            dim(Y)[1] > 10, all(dim(Y)[-1] >= 3))
  e <- reference
  if (exists("reset_cache", envir = e, inherits = FALSE)) e$reset_cache(Y)
  m <- length(dim(Y)) - 1L
  control <- list(lag.k.dpi = 10, threshold = TRUE, delta = NULL,
    delta2 = rep(1, m), ratio.type = "log", random.projection = FALSE,
    iter.max = 20, eps = 1e-5, grid.num = 50, delta.max = .1,
    print.eps = FALSE, iter.lag = 1, all.put = TRUE,
    A = if (is.null(diagnostics_truth)) NULL else diagnostics_truth$A,
    component = if (is.null(diagnostics_truth)) NULL else diagnostics_truth$C)
  iter.num <- 20; attempts <- 0L; trace <- list()
  while (iter.num > 10 && attempts < 50) {
    xi0 <- e$tensor.est.xi(Y)
    initial <- e$HDTTS.CP.est(Y, xi = xi0, K = 10, Ratio.type = "log")
    rp <- e$RP.xi.sel(Y, r_breve = 2 * initial$r.hat, eps = .1,
                     lag.k = 10, Randomized.time = 50)
    fit <- e$CP_TTS(Y = Y, xi = rp$xi.sel, control.DPI = control)
    iter.num <- fit$iter.step; attempts <- attempts + 1L
    trace[[attempts]] <- c(initialRank = initial$r.hat,
                          rankLogER = fit$r, dpiIterations = iter.num)
  }
  control$ratio.type <- "classical"; control$component <- NULL
  er <- e$CP_TTS(Y = Y, xi = rp$xi.sel, control.DPI = control)
  # eigratio_test is deterministic; omitted preceding loading diagnostics
  # and competing fits do not affect its input or consume its random numbers.
  unfolded <- e$eigratio_test(aperm(Y, c(2:length(dim(Y)), 1)), kmax = 5)
  list(rankLogER = fit$r, rankER = er$r, rankUnfoldedER = unfolded,
       xi = rp$xi.sel, outerAttempts = attempts, dpiIterations = iter.num,
       reachedOuterLimit = attempts == 50 && iter.num > 10,
       trace = do.call(rbind, trace), fit = fit)
}

chang_settings <- function() {
  ans <- list(); id <- 0L
  for (rho in c(0, .75)) for (phi in c(.25, .75))
    for (s in c(0, .3, .6)) for (n in c(400L, 800L)) {
      id <- id + 1L
      ans[[id]] <- data.frame(cell = id, rho = rho, phi = phi, s = s, n = n)
    }
  do.call(rbind, ans)
}

chang_data <- function(setting, reference) {
  reference$DGP.TCP(n = setting$n, m = 2, D = c(20, 20), r = 3,
    w = rep(15, 3), ar.coef = as.list(c(.8, .75, .7)),
    factor.loading = "sparse-random-corr1", factor.corr = setting$rho,
    alpha = setting$s, delta = setting$phi, par_E = 1)
}
