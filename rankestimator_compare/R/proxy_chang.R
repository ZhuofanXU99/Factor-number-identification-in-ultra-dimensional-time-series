# Observed-coordinate backend for size 2. The calling script sets up e and the RNG.
read_d<-function(path,length){
 con<-file(path,'rb');on.exit(close(con));value<-readBin(con,'double',n=as.double(length),size=8,endian='little')
 stopifnot(base::length(value)==length);value
}
write_d<-function(x,path){con<-file(path,'wb');on.exit(close(con));writeBin(as.double(x),con,size=8,endian='little')}
counter<-0L
rpc<-function(type,a,j=0L,r=0L){
 counter<<-counter+1L
 path<-file.path(work,'args.bin')
 if(is.list(a)){
    con<-file(path,'wb');for(lag in a)writeBin(as.double(lag),con,size=8L,endian='little');close(con)
 }else write_d(a,path)
 writeLines(paste(type,counter,j,r),file.path(work,'request.tmp'))
 stopifnot(file.rename(file.path(work,'request.tmp'),file.path(work,'request')))
 ready<-file.path(work,'response')
 while(!file.exists(ready)){
    if(file.exists(file.path(work,'server_error')))stop(readLines(file.path(work,'server_error'))[1])
    if (!dir.exists(work) || !file.exists(file.path(work, 'gram.bin')))
      stop("MATLAB working directory disappeared")
    Sys.sleep(.01)
 }
 status<-scan(ready,quiet=TRUE);stopifnot(length(status)==1,status==counter)
 unlink(ready)
}
Q<-matrix(read_d(file.path(work,'gram.bin'),n*n),n,n)
stopifnot(all(is.finite(Q)),all(diag(Q)>0))
eg<-eigen(Q);sigma<-sqrt(sum(diag(Q))/(n*prod(dx)))
pc<-min(10L,which(cumsum(eg$values)/sum(eg$values)>.99)[1])
pcBasis<-qr.Q(qr(scale(eg$vectors[,seq_len(pc),drop=FALSE],center=TRUE,scale=FALSE)))
rpc('BASIS',pcBasis,0L,pc)
proxy<-structure(0,class='ObservedTensorProxy',axes=c(n,dx))
dim.ObservedTensorProxy<-function(x)attr(x,'axes')
is.array.ObservedTensorProxy<-function(x)TRUE
e$reset_cache<-function(Y) invisible(NULL)
e$tensor.est.xi<-function(Y,d_max=10,thresh_per=.99,random=FALSE,seed=NULL){
 if(!is.null(seed))set.seed(seed)
 p<-min(d_max,which(cumsum(eg$values)/sum(eg$values)>thresh_per)[1])
 B<-as.matrix(eg$vectors[,seq_len(p),drop=FALSE]);if(random)B<-B%*%e$randortho(p)
 scale(rowMeans(e$make_first_row_positive(B)))
}
e$sigma_proxy<-sigma
replace_sigma<-function(x){
 if(!is.call(x)) return(x)
 if(length(x)==3 && as.character(x[[1]])[1] %in% c('=','<-')){
    lhs<-paste(deparse(x[[2]]),collapse='')
    if(lhs=='sigma0') return(quote(sigma0<-sigma_proxy))
    # Fold one mode at a time instead of retaining three unfolded copies of all lags.
    if(lhs %in% c('Sigma.Y.k_list_tol[[j]]','Sigma.Y.k_list[[kk]]'))return(quote(invisible(NULL)))
 }
 if(identical(x,quote(Sigma.Y.k_list_tol[[j]])))return(quote(lapply(Sigma.tensor.Y.k_list,Mat.tensor,j=j)))
 for(i in seq_along(x))if(is.call(x[[i]]))x[[i]]<-replace_sigma(x[[i]])
 x
}
h<-e$HDTTS.CP.est;body(h)<-replace_sigma(body(h));e$HDTTS.CP.est<-h
S<-NULL
e$tensor.Autocov_xi_Y<-function(Y,xi,lag.k){
 if(lag.k==1L || is.null(S)){
   rpc('LAGS',as.numeric(xi));fn<-file.path(work,'out.bin')
   stopifnot(file.info(fn)$size==80*prod(dx))
   con<-file(fn,'rb');S<<-lapply(seq_len(10),function(k){v<-readBin(con,'double',n=as.double(prod(dx)),size=8L,endian='little');stopifnot(length(v)==prod(dx));array(v,dx)});close(con);unlink(fn)
 }
 out<-S[[lag.k]];if(lag.k==10L)S<<-NULL
 out
}
e$CP.iter.DPI.xi<-function(A.hat,K,Y,n,delta2,sigma0,iter_max,eps,print.eps,iter_lag,all.put,A,Component){
 stopifnot(iter_lag==1L,length(A.hat)==3L)
 r<-NCOL(A.hat[[1]]);current<-A.hat;loss<-numeric()
 for(ll in seq_len(iter_max)){
   old<-current
   for(j in seq_len(3L)){
     other<-rTensor::khatri_rao_list(current[rev(setdiff(seq_len(3),j))])
     aj<-current[[j]];bp<-other%*%MASS::ginv(t(other)%*%other);ap<-aj%*%MASS::ginv(t(aj)%*%aj)
     rpc('DPI',bp,j,r);fn<-file.path(work,'out.bin')
     V<-array(read_d(fn,n*dx[j]*r),c(n,dx[j],r));unlink(fn)
     uj<-matrix(0,n,r)
     for(k in seq_len(r))uj[,k]<-V[,,k]%*%ap[,k]
     for(k in seq_len(r)){
       if(r>1){res<-lm(uj[-n,k]~uj[-1,-k]-1)$residuals;x<-c(scale(res),0)}else x<-as.numeric(scale(uj))
       x<-x-mean(x)
       w<-c(0,x[seq_len(n-1)])/(n-1);w<-w-mean(w)
       raw<-as.matrix(crossprod(V[,,k],w));a<-e$Threshold.Tensor(raw,n,sigma0,delta2[j])
       if(sum(a)<.01)a<-e$Threshold.Tensor(raw,n,sigma0,0)
       current[[j]][,k]<-e$l2s(a)
     }
   }
   loss[ll]<-sum(sqrt(abs(e$rho2.loss.list(current,old))))
   if(loss[ll]<eps)break
 }
 list(iter_step=ll,r=r,wps.tol=loss)
}
