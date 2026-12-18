# Frozen native R reference; no substitution for MASS/rTensor/Eigen operators.
load_chang <- function(root, engine = c("native", "cached_fast")) {
  engine <- match.arg(engine)
  root <- normalizePath(root)
  env <- new.env(parent = globalenv())
  core <- file.path(root, "vendor/HDTSA-c2a0acf061a398a94365b93470ca1ce530f27d50")
  if (requireNamespace("HDTSA", quietly = TRUE) &&
      as.character(packageVersion("HDTSA")) == "1.0.6.2") {
    env$MatMult <- get("MatMult", asNamespace("HDTSA"))
  } else {
    Rcpp::sourceCpp(file.path(core, "src/PCAtools.cpp"), env = env,
                    cacheDir = file.path(root, ".runtime/rcpp-cache"))
  }
  stopifnot(requireNamespace("MASS"), requireNamespace("rTensor"))
  sys.source(file.path(core, "R/CP_functions_unified.R"), envir = env)
  sys.source(file.path(root, "vendor/CPTensorTimeSeries-82890dc4bf8802cc7a8dcdac409107b6149eaa08/Simulation/cp_cciso.R"), envir = env)
  if (engine != "native") {
    flags <- Sys.getenv("PKG_CXXFLAGS", unset = NA_character_)
    on.exit(if (is.na(flags)) Sys.unsetenv("PKG_CXXFLAGS") else Sys.setenv(PKG_CXXFLAGS=flags),add=TRUE)
    Sys.setenv(PKG_CXXFLAGS="-ffp-contract=off")
    Rcpp::sourceCpp(file.path(root,"R/ordered_covariance.cpp"),env=env,
                   cacheDir=file.path(root,".runtime/rcpp-cache"))
    sys.source(file.path(root, "R/cached_operators_fast.R"), envir = env)
    env$enable_cached_operators_fast(env)
  }
  env
}
