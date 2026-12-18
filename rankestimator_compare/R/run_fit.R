# MATLAB supplies an empty working directory per paired draw.
args <- commandArgs(TRUE)
root <- normalizePath(args[1])
work <- normalizePath(args[2])
task <- args[3]
stopifnot(task %in% c("high", "direct", "proxy", "check"))
load_file <- function(name) source(file.path(root, "R", paste0(name, ".R")))
load_file("load_chang")
load_file("chang_estimate")
e <- load_chang(root, "cached_fast")
fast <- identical(Sys.getenv("CHANG_FAST"), "1")
if (task != "high") {
  load_file("equiv_rank")
  load_file("rp_fixed_loading")
  enable_small_gram(e)
  enable_rp_fixed_loading(e)
  if (fast && task %in% c("check", "direct")) {
    load_file("enable_lags10")
    load_file("enable_mode50")
    load_file("fast_direct")
    fast_direct(e, root)
  }
}
if (task == "check") {
  print(sessionInfo())
  quit(status = 0L)
}

input <- file.path(work, "observations.bin")
if (task == "high") {
  id <- as.integer(args[4])
  b <- as.integer(args[5])
  stopifnot(id %in% 1:24, b %in% 1:100)
  design <- chang_settings()[id, ]
  # The original design used 2,000 draws per cell. Keep that stride.
  seed <- 123456 + (id - 1) * 2000 + b
  set.seed(seed)
  y <- chang_data(design, e)$Y
  stopifnot(identical(dim(y), c(design$n, 20L, 20L)))
  start <- proc.time()[3]
  fit <- chang_estimate(y, e)
  elapsed <- unname(proc.time()[3] - start)
  writeBin(as.double(aperm(y, c(2,3,1))), input, size=8, endian="little")
  writeLines(unname(tools::md5sum(input)), file.path(work, "fingerprint.txt"))
  write.table(cbind(seed, design, elapsed), file.path(work, "design.csv"),
              sep=",", row.names=FALSE, col.names=FALSE)
} else {
  dx <- as.integer(args[4:6])
  n <- as.integer(args[7])
  seed <- as.integer(args[8])
  # A loading fit requests the first r eigenvectors of every mode.
  # Record only this well-defined domain failure. Propagate all other errors.
  check_mode <- function(rank, dims, stage) {
    if (rank > min(dims)) {
      msg <- sprintf("%s rank %d exceeds smallest mode %d", stage, rank, min(dims))
      stop(errorCondition(msg, class="mode_overflow", rank=rank, stage=stage))
    }
  }
  rp <- e$RP.xi.sel
  e$RP.xi.sel <- function(Y, r_breve, ...) {
    check_mode(r_breve, dim(Y)[-1L], "RP")
    rp(Y, r_breve=r_breve, ...)
  }
  if (task == "direct") {
    con <- file(input, "rb")
    y <- readBin(con, "double", n=n*prod(dx), size=8L, endian="little")
    close(con)
    stopifnot(length(y) == n*prod(dx))
    dim(y) <- c(n, dx)
    unlink(input)
  } else {
    load_file("proxy_chang")
    y <- proxy
    if (fast) {
      load_file("parallel_candidates")
      parallel_candidates(e, y, work, dx)
    }
  }
  set.seed(seed)
  fit <- tryCatch(log_result(y, e), mode_overflow=function(err) {
    writeLines(conditionMessage(err), file.path(work, "failure.txt"))
    NULL
  })
  if (is.null(fit)) quit(status=0L)
}
write.table(fit$trace, file.path(work, "trace.csv"), row.names=FALSE,
            col.names=FALSE, sep=",")
writeLines(paste(fit$rankLogER, fit$outerAttempts, fit$dpiIterations,
                 as.integer(fit$reachedOuterLimit), sep=","), file.path(work, "result.csv"))
