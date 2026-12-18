enable_mode50 <- function(e,fn) {
  rp_env<-environment(e$RP.xi.sel)
  stopifnot(is.function(rp_env$rp_fixed_candidate),is.function(rp_fixed_loading))
  opt<-rp_fixed_loading
  bb<-as.list(body(opt))
  i<-which(vapply(bb,function(x) is.call(x) && identical(x[[1]],as.name("for")) &&
          identical(x[[2]],as.name("j")),logical(1)))
  stopifnot(length(i)==1L)
  block<-as.list(bb[[i]][[4]])
  stopifnot(identical(block[[2]],quote(folded <- lapply(lags,e$Mat.tensor,j=j))),
            identical(block[[3]],quote(Qj <- e$leading_right(folded,Rank))))
  patch<-quote({
    op <- mode_result[[j]]
    if (is.null(op)) {
      folded <- lapply(lags,e$Mat.tensor,j=j)
      Qj <- e$leading_right(folded,Rank)
    } else {
      folded <- lapply(lags[1:2],e$Mat.tensor,j=j)
      ids <- length(op[[2L]])+1L-seq_len(Rank)
      values <- op[[2L]][ids]
      stopifnot(all(values>.Machine$double.eps*values[1]*nrow(op[[1L]])))
      Qj <- sweep(crossprod(op[[1L]],op[[3L]][,ids,drop=FALSE]),2,sqrt(values),"/")
    }
  })
  bb[[i]][[4]]<-as.call(c(block[1L],list(patch),block[-(1:3)]))
  bb<-append(bb,list(quote(mode_result <- fn(lags))),after=i-1L)
  body(opt)<-as.call(bb)
  environment(opt)<-environment()
  cand<-rp_env$rp_fixed_candidate
  local_scope<-new.env(parent=environment(cand))
  local_scope$rp_fixed_loading<-opt
  environment(cand)<-local_scope
  rp_env$rp_fixed_candidate<-cand
  invisible(e)
}
