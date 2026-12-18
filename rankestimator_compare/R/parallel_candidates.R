# Form all candidate projections on the parent RNG stream. Only the fixed-rank
# loading calculations fork. Preserve the original score and tie-breaking order.
parallel_candidates <- function(e,Yproxy,work,dx,workers=2L) {
    stopifnot(.Platform$OS.type=='unix', workers %in% 2:4)
    stopifnot(all(Sys.getenv(c('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'))=='1'))
    one<-function(i,x,rank,k,lagfile) {
        before<-.Random.seed
        stopifnot(k==10L)
        con<-file(lagfile,'rb')
        on.exit(if(!is.null(con))try(close(con),silent=TRUE),add=TRUE)
        d<-prod(dx)
        lags<-lapply(seq_len(k),function(ii){
            v<-readBin(con,'double',n=as.double(d),size=8,endian='little')
            stopifnot(length(v)==d);array(v,dx)
        })
        stopifnot(length(readBin(con,'raw',n=1L))==0L)
        close(con);con<-NULL;unlink(lagfile)
        expected<-as.numeric(scale(x))
        e$tensor.Autocov_xi_Y<-function(Y,xi,lag.k) {
            stopifnot(identical(as.numeric(xi),expected,num.eq=FALSE),lag.k>=1L,lag.k<=k)
            lags[[lag.k]]
        }
        assign('rpc',function(...)stop('A candidate unexpectedly requested a parent RPC'),envir=.GlobalEnv)
        ah<-rp_fixed_loading(e,Yproxy,x,rank,k)
        stopifnot(length(ah)==length(dx),identical(.Random.seed,before))
        list(i=i,ah=ah)
    }
    run_batch<-function(Y,rank,k,count) {
        stopifnot(identical(Y,Yproxy))
        X<-lapply(seq_len(count),function(i)e$tensor.est.xi(Y,random=TRUE));after<-.Random.seed
        A<-vector('list',count);jobs<-list();files<-character();next_i<-1L
        on.exit({
            if(length(jobs)) {
                for(j in jobs)try(tools::pskill(j$pid),silent=TRUE)
                try(parallel::mccollect(jobs,wait=TRUE),silent=TRUE)
            }
            unlink(files)
        },add=TRUE)
        while(next_i<=count || length(jobs)) {
            while(next_i<=count && length(jobs)<workers) {
                i<-next_i;next_i<-i+1L
                # Match the scale(xi) evaluated in the frozen HDTTS.CP.est lag call.
                rpc('LAGS',as.numeric(scale(X[[i]])))
                fn<-file.path(work,sprintf('candidate_%03d.bin',i));files<-c(files,fn)
                out<-file.path(work,'out.bin')
                stopifnot(!file.exists(fn),file.size(out)==8*k*prod(dx),file.rename(out,fn))
                job<-parallel::mcparallel(one(i,X[[i]],rank,k,fn),mc.set.seed=FALSE,silent=TRUE)
                jobs[[as.character(job$pid)]]<-job
            }
            if(length(jobs)) {
                returned<-parallel::mccollect(jobs,wait=FALSE,timeout=.1)
                for(pid in names(returned)) {
                    ans<-returned[[pid]];jobs[[pid]]<-NULL
                    if(!is.list(ans) || is.null(ans$ah))stop('Candidate child failed: ',paste(ans,collapse=' '))
                    stopifnot(is.null(A[[ans$i]]));A[[ans$i]]<-ans$ah
                }
            }
        }
        stopifnot(all(lengths(A)==length(dx)),identical(.Random.seed,after))
        list(xi=X,loadings=A)
    }
    e$projection_batch <- run_batch
}
