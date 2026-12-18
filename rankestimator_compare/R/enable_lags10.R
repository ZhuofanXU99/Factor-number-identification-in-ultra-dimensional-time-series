enable_lags10 <- function(e,fn) {
    previous <- e$tensor.Autocov_xi_Y
    data_cache <- environment(previous)$cache
    stopifnot(is.environment(data_cache),identical(environment(previous)$e,e))
    last <- NULL; lags <- NULL
    reset <- e$reset_cache
    e$reset_cache <- function(Y) { last <<- NULL; lags <<- NULL; reset(Y) }
    e$tensor.Autocov_xi_Y <- function(Y,xi,lag.k) {
        if (is.null(data_cache$Y) || length(lag.k)!=1L || !(lag.k %in% 1:10) ||
            nrow(data_cache$matrix)<=10L) return(previous(Y,xi,lag.k))
        centered <- as.numeric(xi)-mean(xi)
        if (!identical(last,centered,num.eq=FALSE,single.NA=FALSE)) {
            lags <<- fn(data_cache$matrix,data_cache$mean,centered)
            last <<- centered
        }
        array(lags[[as.integer(lag.k)]],dim(Y)[-1L])
    }
    invisible(e)
}
