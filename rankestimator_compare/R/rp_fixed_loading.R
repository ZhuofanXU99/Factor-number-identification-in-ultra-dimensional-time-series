# Fixed-rank, unthresholded loading returned to the author's random-projection selector.
# Requires enable_small_gram() or its validated replacement for leading_right().
rp_fixed_loading <- function(e,Y,xi,Rank,K=10L) {
    stopifnot(is.function(e$leading_right),length(Rank)==1L,Rank>=1L,Rank==as.integer(Rank),K>=2L)
    modes <- length(dim(Y))-1L
    lags <- vector("list",K)
    for (kk in seq_len(K))
        lags[[kk]] <- e$tensor.Autocov_xi_Y(Y,scale(xi),kk)
    loading <- vector("list",modes)
    for (j in seq_len(modes)) {
        folded <- lapply(lags,e$Mat.tensor,j=j)
        Qj <- e$leading_right(folded,Rank)
        bb1 <- folded[[1L]] %*% Qj
        bb2 <- folded[[2L]] %*% Qj
        K12 <- bb1 %*% MASS::ginv(t(bb2) %*% bb2) %*% t(bb2)
        # A.hat in est.ABr() is A12_hat in both branches. Preserve the dropping
        # behavior of [,1:r] and the frozen imaginary-eigenvalue test.
        evd <- eigen(K12)
        vec <- evd$vectors[,seq_len(Rank)]
        if (sum(abs(Im(evd$values)[seq_len(Rank)])) < 10^-10) {
            Aj <- Re(vec)
        } else {
            Aj <- apply(e$Complex2Real4DPI(vec),2,e$l2s)
        }
        loading[[j]] <- as.matrix(Aj)
    }
    loading
}

# Only the single HDTTS.CP.est() call inside RP is changed. Initial-rank lookup,
# threshold selection and the DPI-conditioned fit retain their own original calls.
enable_rp_fixed_loading <- function(e) {
    rp <- e$RP.xi.sel
    scope <- new.env(parent=environment(rp))
    scope$rp_fixed_candidate <- function(Y,xi,Rank,K,Threshold,delta,Ratio.type) {
        stopifnot(!is.null(Rank),identical(Threshold,FALSE),identical(Ratio.type,"log"),
                  length(delta)==1L,delta==0)
        list(A.hat=rp_fixed_loading(e,Y,xi,Rank,K))
    }
    matches <- 0L
    patch <- function(x) {
        if (!is.call(x)) return(x)
        if (identical(x[[1L]],as.name("HDTTS.CP.est")) || identical(x[[1L]],quote(e$HDTTS.CP.est))) {
            x[[1L]] <- as.name("rp_fixed_candidate")
            matches <<- matches+1L
        }
        for (i in seq_along(x)[-1L]) if (is.call(x[[i]])) x[[i]] <- patch(x[[i]])
        x
    }
    body(rp) <- patch(body(rp))
    stopifnot(matches==1L)
    environment(rp) <- scope
    e$RP.xi.sel <- rp
    invisible(e)
}
