#!/usr/bin/env Rscript
## time of each step of GSVA on the first <ncells> cells of the CSC data read
## from disk (ondisk="yes"), processed in blocks of each of the given <widths>,
## i.e., numbers of columns, or of rows for the row normalization through
## ECDFs, forced on GSVA instead of the ones it derives from the memory budget
## <maxmem>, to find the width below which the fixed cost of each block, such
## as reading it from disk and writing its output, makes the calculations
## slower, and above which larger blocks no longer make them faster, or make
## them slower. it calibrates 'maxblockvalues', the number of values of the
## blocks of input data on disk at which the times of all the steps are close
## to the shortest ones with several numbers of cells, see README.md. the
## widths are forced by wrapping GSVA's internal functions .colgridsize() and
## .rowgridsize() in this R session only, with <maxmem> large enough not to
## warn. each step runs on the same input at every width: the row
## normalization on the data, the ranks on its normalization and the scores on
## its ranks, both calculated once beforehand with the widths of GSVA. the
## steps, widths and repetitions run in a random order, so that slow drifts of
## the machine do not bias any width. it writes a CSV line per step, width and
## repetition, with the number of blocks, the elapsed time and the user and
## system CPU times, in seconds, of the R process and its parallel workers.
## run it from the calibration directory on a machine with at least <workers>
## cores, one run at a time, e.g.:
##   Rscript measure_block_width_time.R 100000 250,500,1000,2500,5000,10000 \
##       3 10 > results/block_width_time_1e5.csv
##   Rscript measure_block_width_time.R 1000000 1000,2500,5000,10000,25000 \
##       2 10 > results/block_width_time_1e6.csv
args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 2 || length(args) > 6)
    stop("usage: Rscript measure_block_width_time.R <ncells> <widths> ",
         "[reps] [workers] [maxmem] [steps]")
ncells <- as.integer(args[1])
widths <- as.integer(strsplit(args[2], ",")[[1]])
reps <- if (length(args) > 2) as.integer(args[3]) else 3L
w <- if (length(args) > 3) as.integer(args[4]) else 10L
maxmem <- if (length(args) > 4) args[5] else "128G"
steps <- if (length(args) > 5) strsplit(args[6], ",")[[1]] else
             c("norm", "ranks", "scores")

suppressPackageStartupMessages({
    library(GSVA)
    library(BiocParallel)
    library(HDF5Array)
    library(SingleCellExperiment)
})
message("GSVA ", packageVersion("GSVA"), " from ", find.package("GSVA"),
        "\nhost ", Sys.info()[["nodename"]], " ncells ", ncells, " workers ",
        w, " maxmem ", maxmem)

dir <- "data/TENxBrainDataMouseE18_processed_csc.sce"
sce <- readRDS(file.path(dir, "se.rds"))
assay(sce, "logcounts", withDimnames=FALSE) <-
    TENxMatrix(file.path(dir, "logcounts.h5"), group="matrix")
sce <- sce[, seq_len(ncells)]
gsets <- readGMT("data/m8.all.v2025.1.Mm.symbols.gmt")
param <- gsvaParam(sce, gsets, assay="logcounts", rowNorm="clr", minSize=5,
                   maxSize=300, ondisk="yes", verbose=FALSE)

## forced width of the blocks, NULL for the one of GSVA, and the number of
## blocks of the last grid, recorded by the wrappers
forced <- new.env()
forced$width <- NULL
forced$nblocks <- NA_integer_

ns <- asNamespace("GSVA")
wrap_grid <- function(orig, whdim) {
    force(orig)
    function(X, ...) {
        g <- orig(X, ...)
        if (!is.null(forced$width)) {
            k <- min(forced$width, dim(X)[whdim])
            g <- if (whdim == 1L) DelayedArray::rowAutoGrid(X, nrow=k)
                 else DelayedArray::colAutoGrid(X, ncol=k)
        }
        forced$nblocks <- length(g)
        g
    }
}
assignInNamespace(".colgridsize", wrap_grid(ns$.colgridsize, 2L), ns=ns)
assignInNamespace(".rowgridsize", wrap_grid(ns$.rowgridsize, 1L), ns=ns)

## the output of each run on disk is written to its own directory, removed
## after the run, so that the runs do not fill the disk, within a directory of
## the temporary directory of the R session, which R removes when it ends
basedir <- tempfile("block_width_time")
dir.create(basedir)
dumpdir <- function(name) {
    d <- file.path(basedir, name)
    dir.create(d, showWarnings=FALSE)
    setHDF5DumpDir(d)
    d
}

bp <- MulticoreParam(workers=w, progressbar=FALSE)
run_step <- function(step, input)
    switch(step,
           norm=gsvaRowNorm(input, verbose=FALSE, maxmem=maxmem, BPPARAM=bp),
           ranks=gsvaColRanks(input, verbose=FALSE, maxmem=maxmem,
                              BPPARAM=bp),
           scores=gsvaColScores(input, verbose=FALSE, maxmem=maxmem,
                                BPPARAM=bp))

## inputs of the steps, with the widths of GSVA
invisible(dumpdir("base"))
norm0 <- run_step("norm", param)
ranks0 <- if (any(c("ranks", "scores") %in% steps))
              run_step("ranks", norm0)
inputs <- list(norm=param, ranks=norm0, scores=ranks0)

## user and system CPU time of this process and its workers, which R adds
## once it has waited for them
cputime <- function() {
    p <- proc.time()
    c(user=sum(p[c("user.self", "user.child")], na.rm=TRUE),
      sys=sum(p[c("sys.self", "sys.child")], na.rm=TRUE))
}

runs <- expand.grid(step=steps, width=widths, rep=seq_len(reps),
                    stringsAsFactors=FALSE)
set.seed(1)
runs <- runs[sample(nrow(runs)), ]

cat("NCELLS,WORKERS,MAXMEM,STEP,WIDTH,NBLOCKS,REP,ELAPSED,USER,SYS\n")
for (i in seq_len(nrow(runs))) {
    r <- runs[i, ]
    d <- dumpdir(sprintf("run%d", i))
    invisible(gc())
    forced$width <- r$width
    forced$nblocks <- NA_integer_
    c0 <- cputime()
    t0 <- Sys.time()
    res <- run_step(r$step, inputs[[r$step]])
    t1 <- Sys.time()
    c1 <- cputime()
    forced$width <- NULL
    cat(sprintf("%d,%d,%s,%s,%d,%d,%d,%.3f,%.3f,%.3f\n", ncells, w, maxmem,
                r$step, r$width, forced$nblocks, r$rep,
                as.numeric(t1 - t0, units="secs"), c1["user"] - c0["user"],
                c1["sys"] - c0["sys"]))
    rm(res)
    unlink(d, recursive=TRUE)
}
