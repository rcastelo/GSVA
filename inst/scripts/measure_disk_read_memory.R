#!/usr/bin/env Rscript
## memory that a single R process takes outside the allocations of R while it
## runs one <step> of GSVA ('norm', 'ranks' or 'scores') on the first <ncells>
## cells of the CSC data read from disk (ondisk="yes"), block by block, as each
## parallel worker of GSVA does with its blocks. it calibrates 'diskreadmem',
## see README.md: the increase of the peak memory of the process above its
## memory before the first block, less the increase of the memory allocated by
## R, which in the steps of GSVA reached its maximum within the first 10
## blocks and kept it afterwards, the largest one in the column ranks, mostly
## while writing the ranks to disk. the input of
## the step is calculated beforehand with [workers] parallel workers and the
## widths of GSVA, and the step runs without them (SerialParam()) on its first
## [nblocks] blocks, with the blocks of GSVA for data on disk under a budget
## [maxmem] large enough not to narrow them. after each block, it writes a CSV
## line with the memory in KiB allocated by R in this process after a garbage
## collection ('R_USED'), and the memory of the process ('PROC_MEM') and at
## most since the step began ('PROC_MAX'), measured on macOS as the physical
## footprint, as benchmemtime does, through a small C function compiled on the
## fly, and on Linux as the anonymous resident memory (RssAnon) and the peak of
## the resident memory (VmHWM), reset when the step begins, from /proc/self.
## 'OUTSIDE_R' is PROC_MEM - R_USED. the line with BLOCK=0 gives the memory
## before the step. on macOS, the peak since the process started cannot be
## reset, so that PROC_MAX includes the peaks before the step, and the
## increase is only measured when the step reaches a higher one. at the end,
## it reports in GB that increase, the largest increase of R_USED above its
## value before the first block, and their difference, which estimates
## 'diskreadmem'. R_USED is measured after a garbage collection, so that it
## gives the memory that R keeps from one block to the next, while the memory
## that R allocates for each block, which the memory model charges separately,
## is part of the peak and remains in the difference, leaving a margin. run it from the calibration directory, one
## step per R process, so that the memory of a step does not carry over to the
## next one, e.g.:
##   for step in norm ranks scores; do
##     Rscript measure_disk_read_memory.R 1000000 $step 40 10 \
##         > results/disk_read_memory_1e6_$step.csv
##   done
args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 2 || length(args) > 5)
    stop("usage: Rscript measure_disk_read_memory.R <ncells> ",
         "<step:norm|ranks|scores> [nblocks] [workers] [maxmem]")
ncells <- as.integer(args[1])
step <- match.arg(args[2], c("norm", "ranks", "scores"))
nblocks <- if (length(args) > 2) as.integer(args[3]) else 40L
w <- if (length(args) > 3) as.integer(args[4]) else 10L
maxmem <- if (length(args) > 4) args[5] else "128G"

suppressPackageStartupMessages({
    library(GSVA)
    library(BiocParallel)
    library(HDF5Array)
    library(SingleCellExperiment)
})
os <- Sys.info()[["sysname"]]
message("GSVA ", packageVersion("GSVA"), " from ", find.package("GSVA"),
        "\nhost ", Sys.info()[["nodename"]], " (", os, ") ncells ", ncells,
        " step ", step, " nblocks ", nblocks, " workers ", w, " maxmem ",
        maxmem)

## memory of this process in KiB, now and at most, see above
if (os == "Darwin") {
    src <- file.path(tempdir(), "procmem.c")
    writeLines(c(
        "#include <R.h>",
        "#include <Rinternals.h>",
        "#include <libproc.h>",
        "#include <unistd.h>",
        "SEXP procmem(void) {",
        "    struct rusage_info_v4 ri;",
        "    SEXP res = PROTECT(allocVector(REALSXP, 2));",
        "    REAL(res)[0] = REAL(res)[1] = NA_REAL;",
        "    if (proc_pid_rusage(getpid(), RUSAGE_INFO_V4,",
        "                        (rusage_info_t *) &ri) == 0) {",
        "        REAL(res)[0] = (double) ri.ri_phys_footprint / 1024;",
        "        REAL(res)[1] = (double) ri.ri_lifetime_max_phys_footprint / 1024;",
        "    }",
        "    UNPROTECT(1);",
        "    return res;",
        "}"), src)
    out <- suppressWarnings(system2(file.path(R.home("bin"), "R"),
                                    c("CMD", "SHLIB", shQuote(src)),
                                    stdout=TRUE, stderr=TRUE))
    if (!is.null(attr(out, "status")))
        stop("could not compile ", src, ":\n", paste(out, collapse="\n"))
    procmem_sym <- getNativeSymbolInfo("procmem",
                                       dyn.load(sub("\\.c$", .Platform$dynlib.ext,
                                                    src)))
    procmem <- function() .Call(procmem_sym)
    reset_procmax <- function() invisible(NULL)
    method <- "footprint"
} else if (file.exists("/proc/self/status")) {
    procmem <- function() {
        st <- readLines("/proc/self/status")
        kib <- function(key)
            as.numeric(sub("^[^:]+:\\s*([0-9]+) kB$", "\\1",
                           grep(paste0("^", key, ":"), st, value=TRUE)))
        c(kib("RssAnon"), kib("VmHWM"))
    }
    ## writing 5 to clear_refs resets VmHWM, since Linux 4.0
    reset_procmax <- function()
        invisible(tryCatch(writeLines("5", "/proc/self/clear_refs"),
                           error=function(e) NULL))
    method <- "rssanon"
} else
    stop("measuring the memory of the process is not supported on ", os)

dir <- "data/TENxBrainDataMouseE18_processed_csc.sce"
sce <- readRDS(file.path(dir, "se.rds"))
assay(sce, "logcounts", withDimnames=FALSE) <-
    TENxMatrix(file.path(dir, "logcounts.h5"), group="matrix")
sce <- sce[, seq_len(ncells)]
gsets <- readGMT("data/m8.all.v2025.1.Mm.symbols.gmt")
param <- gsvaParam(sce, gsets, assay="logcounts", rowNorm="clr", minSize=5,
                   maxSize=300, ondisk="yes", verbose=FALSE)

## the output on disk is written to a directory of the temporary directory of
## the R session, which R removes when it ends
dumpdir <- tempfile("disk_read_memory")
dir.create(dumpdir)
setHDF5DumpDir(dumpdir)

## the input of the step, calculated with parallel workers
bp <- MulticoreParam(workers=w, progressbar=FALSE)
input <- param
if (step %in% c("ranks", "scores"))
    input <- gsvaRowNorm(input, verbose=FALSE, maxmem=maxmem, BPPARAM=bp)
if (step == "scores")
    input <- gsvaColRanks(input, verbose=FALSE, maxmem=maxmem, BPPARAM=bp)

## memory allocated by R in KiB, from the output of gc()
rmem <- function(g) sum(g * c(56, 8)) / 1024

lines <- list()
report <- function(block) {
    used <- rmem(gc()[, "used"])
    pm <- procmem()
    lines[[length(lines) + 1L]] <<- c(block, used, pm[1], pm[2])
    cat(sprintf("%s,%s,%s,%d,%d,%.0f,%.0f,%.0f,%.0f\n", os, method, step,
                ncells, block, used, pm[1], pm[2], pm[1] - used))
}
cat("OS,METHOD,STEP,NCELLS,BLOCK,R_USED,PROC_MEM,PROC_MAX,OUTSIDE_R\n")
invisible(gc())
report(0L)
reset_procmax()

## the function that GSVA applies to each block of the step, traced to report
## the memory after each block, stopping the step after 'nblocks' blocks
blockfun <- switch(step, norm=".rowStats_block", ranks="compute.col.ranks",
                   scores=".compute_gsva_scores")
counter <- new.env()
counter$n <- 0L
invisible(suppressMessages(trace(blockfun, where=asNamespace("GSVA"),
                                 print=FALSE,
                                 exit=quote({
                                     counter$n <- counter$n + 1L
                                     report(counter$n)
                                     if (counter$n >= nblocks)
                                         stop("measure_disk_read_memory: ",
                                              "enough blocks")
                                 }))))
sbp <- SerialParam()
res <- tryCatch(switch(step,
    norm=gsvaRowNorm(input, verbose=FALSE, maxmem=maxmem, BPPARAM=sbp),
    ranks=gsvaColRanks(input, verbose=FALSE, maxmem=maxmem, BPPARAM=sbp),
    scores=gsvaColScores(input, verbose=FALSE, maxmem=maxmem, BPPARAM=sbp)),
    error=function(e) if (!grepl("enough blocks", conditionMessage(e))) stop(e))
unlink(dumpdir, recursive=TRUE)

## increase of the peak memory of the process above its memory before the
## first block, of the memory allocated by R, and their difference, in GB
m <- do.call(rbind, lines)
if (os == "Darwin" && m[nrow(m), 4] <= m[1, 4])
    message("the step did not reach the peak of the process before it, ",
            "of ", sprintf("%.2f", m[1, 4] / 1024^2), " GiB")
gb <- function(kib) kib * 1024 / 1e9
procinc <- gb(m[nrow(m), 4] - m[1, 3])
rinc <- gb(max(m[, 2]) - m[1, 2])
message(sprintf(paste("blocks %d, increase above the memory before the first",
                      "block of the peak memory of the process: %.2f GB, of",
                      "the memory allocated by R: %.2f GB, difference",
                      "(diskreadmem): %.2f GB"),
                nrow(m) - 1L, procinc, rinc, procinc - rinc))
