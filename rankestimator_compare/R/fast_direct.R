# Optional Linux/GNU OpenMP kernels for the 40 x 80 x 120 experiment.
fast_direct <- function(e, root) {
  vars <- c("PKG_CXXFLAGS", "PKG_LIBS")
  old <- Sys.getenv(vars, unset=NA_character_)
  on.exit(for (v in vars) {
    if (is.na(old[[v]])) Sys.unsetenv(v) else do.call(Sys.setenv,setNames(list(old[[v]]),v))
  })
  Sys.setenv(PKG_CXXFLAGS="-fopenmp -fno-fast-math -ffp-contract=off",
             PKG_LIBS="-fopenmp $(LAPACK_LIBS) $(BLAS_LIBS) $(FLIBS)")
  kernels <- new.env(parent=globalenv())
  for (file in c("ordered_lags10.cpp", "mode50_eig.cpp")) {
    Rcpp::sourceCpp(file.path(root,"R",file), env=kernels,
                    cacheDir=file.path(root,".runtime/rcpp-cache"))
  }
  enable_lags10(e,kernels$ordered_lags10)
  enable_mode50(e,kernels$mode50_eig)
}
