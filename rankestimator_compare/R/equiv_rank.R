# Keep the frozen R loop, threshold and ridge logic. Remove unused right Grams.
# Compute leading right vectors of the same stacked matrices via the smaller Gram.
# The left eigensystem, directional eigensystem and DPI stay with the author code.
enable_small_gram <- function(e, threshold=128L) {
  e$leading_right <- function(lags, rank) {
    left_size <- length(lags)*nrow(lags[[1]])
    right_size <- ncol(lags[[1]])
    if (right_size <= threshold || right_size <= left_size) {
      gram <- 0
      for (x in lags) gram <- gram + t(x)%*%x
      return(as.matrix(eigen(gram)$vectors[,seq_len(rank),drop=FALSE]))
    }
    stacked <- do.call(rbind,lags)
    ed <- eigen(tcrossprod(stacked),symmetric=TRUE)
    values <- ed$values[seq_len(rank)]
    stopifnot(all(values > .Machine$double.eps*ed$values[1]*left_size))
    sweep(crossprod(stacked,ed$vectors[,seq_len(rank),drop=FALSE]),2,sqrt(values),"/")
  }
  replace_node <- function(x) {
    if (!is.call(x)) return(x)
    if (length(x)==3L && as.character(x[[1]])[1] %in% c("=","<-")) {
      lhs <- paste(deparse(x[[2]]),collapse="")
      rhs <- paste(deparse(x[[3]]),collapse="")
      if (identical(lhs,"Pj") && grepl("Mjk_list", rhs, fixed=TRUE))
        return(substitute({check_mode(r, dim(Y)[-1L], "loading"); stmt}, list(stmt=x)))
      if (identical(lhs,"MMjk") && grepl("MMjk +",rhs,fixed=TRUE)) return(quote(invisible(NULL)))
      if (identical(lhs,"Qj") && grepl("MMjk_list",rhs,fixed=TRUE))
        return(quote(Qj <- leading_right(Sigma.Y.k_list_tol[[j]],r)))
    }
    for(i in seq_along(x)) {
      if (is.call(x[[i]])) x[[i]] <- replace_node(x[[i]])
    }
    x
  }
  f <- e$HDTTS.CP.est
  body(f) <- replace_node(body(f))
  environment(f) <- e
  e$HDTTS.CP.est <- f
}
# Exact prefix of the frozen function through final (DPI-conditioned) log-ER.
log_result <- function(Y,reference) {
   f <- chang_estimate
   bl <- as.list(body(f)); cut <- which(vapply(bl,function(z) grepl('control\\$ratio.type <- "classical"',paste(deparse(z),collapse=" "),fixed=FALSE),logical(1)))
   stopifnot(length(cut)==1)
   body(f) <- as.call(c(bl[seq_len(cut-1L)],list(quote(list(rankLogER=fit$r,xi=rp$xi.sel,
     outerAttempts=attempts,dpiIterations=iter.num,reachedOuterLimit=attempts==50 && iter.num>10,
     trace=do.call(rbind,trace))))))
   f(Y,reference)
}
