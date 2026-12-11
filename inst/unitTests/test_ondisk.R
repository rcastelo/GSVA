source(system.file("unitTests", "test_helpers.R", package = "GSVA"))

test_ondisk <- function() {

    message("Running unit tests for ondisk input.")

    suppressPackageStartupMessages({
        library(Matrix)
        library(HDF5Array)
        library(SparseArray)
    })

    p <- 50 ## number of genes
    n <- 100 ## number of samples
    m <- 5 ## number of gene sets

    ## create random gene sets of size between 3 and 10
    set.seed(123)
    gssizes <- sample(3:10, size=m, replace=TRUE)
    gsets <- lapply(gssizes, function(x) sample(paste0("g", 1:p), size=x, replace=FALSE))
    names(gsets) <- paste0("gs", 1:m)

    ## sample data from a normal distribution with mean 0 and st.dev. 1
    ## seeding the random number generator for the purpose of this test
    set.seed(123)
    s <- ceiling(0.15 * p * n)
    sam <- sample(1:(p * n), size=s, replace=FALSE)
    x <- numeric(p * n)
    x[sam] <- runif(s)
    y <- matrix(x, nrow=p, ncol=n,
                dimnames=list(paste("g", 1:p, sep="") , paste("s", 1:n, sep="")))
    M <- Matrix(y, sparse=TRUE)
    H5 <- as(M, "HDF5Matrix")

    ## estimate GSVA enrichment scores with and without HDF5 input and check that they are identical
    es_noh5 <- gsva(gsvaParam(M, gsets, verbose = FALSE), verbose = FALSE, device = "cpu")
    es_h5 <- gsva(gsvaParam(H5, gsets, verbose = FALSE), verbose = FALSE, device = "cpu")
    checkIdentical(es_noh5, es_h5)

    ## estimate GSVA enrichment scores with HDF5 input and output and check that they are identical
    es_h5ondisk <- gsva(gsvaParam(H5, gsets, ondisk = "yes", verbose = FALSE), verbose = FALSE, device = "cpu")
    es_h5ondiskmat <- as.matrix(es_h5ondisk)
    checkEqualsNumeric(es_noh5, es_h5ondiskmat)

    ## CPU vs GPU
    .run_with_gpu({
        es_noh5_gpu <- gsva(gsvaParam(M, gsets, verbose = FALSE), verbose = FALSE, device = "gpu")
        .check_gpu_equiv(es_noh5, es_noh5_gpu)

        es_h5_gpu <- gsva(gsvaParam(H5, gsets, verbose = FALSE), verbose = FALSE, device = "gpu")
        .check_gpu_equiv(es_h5, es_h5_gpu)

        es_h5ondisk_gpu <- gsva(gsvaParam(H5, gsets, ondisk = "yes", verbose = FALSE), verbose = FALSE, device = "gpu")
        .check_gpu_equiv(es_h5ondisk, es_h5ondisk_gpu)
    })

    ## estimate ssGSEA enrichment scores with and without HDF5 input and check that they are identical
    es_noh5 <- gsva(ssgseaParam(M, gsets, verbose=FALSE), verbose=FALSE)
    es_h5 <- gsva(ssgseaParam(H5, gsets, verbose=FALSE), verbose=FALSE)
    checkIdentical(es_noh5, es_h5)

    ## estimate ssGSEA enrichment scores with HDF5 input and output and check that they are identical
    es_h5ondisk <- gsva(ssgseaParam(H5, gsets, ondisk="yes", verbose=FALSE),
                        verbose=FALSE)
    es_h5ondiskmat <- as.matrix(es_h5ondisk)
    checkEqualsNumeric(es_noh5, es_h5ondiskmat)

    ## estimate Z-scores enrichment scores with and without HDF5 input and check that they are identical
    es_noh5 <- gsva(zscoreParam(M, gsets, verbose=FALSE), verbose=TRUE)
    es_h5 <- gsva(zscoreParam(H5, gsets, verbose=FALSE), verbose=FALSE)
    ## not identical also due to the rowSds() vs sd() differences
    checkEqualsNumeric(es_noh5, es_h5)

    ## estimate Z-scores enrichment scores with HDF5 input and output and check that they are identical
    es_h5ondisk <- gsva(zscoreParam(H5, gsets, ondisk="yes", verbose=FALSE),
                        verbose=FALSE)
    es_h5ondiskmat <- as.matrix(es_h5ondisk)
    ## not identical also due to the rowSds() vs sd() differences
    checkEqualsNumeric(es_noh5, es_h5ondiskmat)

    ## estimate average enrichment scores with and without HDF5 input and check that they are identical
    es_noh5 <- gsva(avgParam(M, gsets, verbose=FALSE), verbose=TRUE)
    es_h5 <- gsva(avgParam(H5, gsets, verbose=FALSE), verbose=FALSE)
    checkIdentical(es_noh5, es_h5)

    ## estimate average enrichment scores with HDF5 input and output and check that they are identical
    es_h5ondisk <- gsva(avgParam(H5, gsets, ondisk="yes", verbose=FALSE),
                        verbose=FALSE)
    es_h5ondiskmat <- as.matrix(es_h5ondisk)
    attr(es_noh5, "gsvaParam") <- attr(es_noh5, "assay") <- attr(es_noh5, "geneSets") <- NULL
    attr(es_noh5, "gsvaVersion") <- NULL
    checkIdentical(es_noh5, es_h5ondiskmat)

    ## test the block processing of a small toy HDF5 input and output by
    ## setting a small block size and maximum available memory
    oldautoblocksize <- getAutoBlockSize()
    setAutoBlockSize(1024)
    es_noh5 <- gsva(gsvaParam(M, gsets, verbose=FALSE), verbose=FALSE)
    ## the memory check would warn about such a small maximum memory
    oldcheckmem <- options(GSVA.check_memory=FALSE)
    on.exit(options(oldcheckmem), add=TRUE)
    es_chunks <- gsva(gsvaParam(M, gsets, verbose=FALSE), verbose=TRUE, maxmem="25K")
    options(oldcheckmem)
    ## with such a small maximum memory, steps may be done on disk, giving the
    ## same values
    values <- function(x) {
        x <- as.matrix(x)
        attributes(x) <- attributes(x)[c("dim", "dimnames")]
        x
    }
    checkIdentical(values(es_noh5), values(es_chunks))
    setAutoBlockSize(oldautoblocksize)
}

test_job_memory_limit <- function() {

    message("Running unit tests for the memory limit of the job")

    noslurm <- c(NA, NA, NA)
    root <- tempfile("cgroups")
    on.exit(unlink(root, recursive=TRUE), add=TRUE)
    writefile <- function(path, lines) {
        dir.create(dirname(path), recursive=TRUE, showWarnings=FALSE)
        writeLines(lines, path)
    }
    procfile <- file.path(root, "proc_self_cgroup")
    gb <- 1024^3

    ## no cgroup information and no SLURM job: no limit
    checkIdentical(GSVA:::.job_memory_limit(procfile=file.path(root, "none"),
                                            cgroupdir=root, env=noslurm), Inf)

    ## cgroup version 2, where SLURM sets the limit of a job in an ancestor of
    ## the cgroup of the process, whose own limit is 'max', i.e., no limit
    cgdir <- file.path(root, "v2")
    writefile(procfile, "0::/system.slice/slurmstepd.scope/job_1/step_0/task_0")
    writefile(file.path(cgdir, "system.slice", "slurmstepd.scope", "job_1",
                        "memory.max"), format(10 * gb, scientific=FALSE))
    writefile(file.path(cgdir, "system.slice", "slurmstepd.scope", "job_1",
                        "step_0", "task_0", "memory.max"), "max")
    checkEqualsNumeric(GSVA:::.job_memory_limit(procfile=procfile,
                                                cgroupdir=cgdir,
                                                env=noslurm), 10 * gb)

    ## cgroup version 1, with the memory controller in its own hierarchy
    cgdir <- file.path(root, "v1")
    writefile(procfile, c("12:cpu,cpuacct:/slurm/uid_1/job_2",
                          "11:memory:/slurm/uid_1/job_2/step_batch"))
    writefile(file.path(cgdir, "memory", "slurm", "uid_1", "job_2",
                        "step_batch", "memory.limit_in_bytes"),
              format(4 * gb, scientific=FALSE))
    checkEqualsNumeric(GSVA:::.job_memory_limit(procfile=procfile,
                                                cgroupdir=cgdir,
                                                env=noslurm), 4 * gb)

    ## SLURM environment variables, in megabytes, where the smallest of all
    ## limits is taken, and 0 means no limit
    nocg <- file.path(root, "none")
    checkEqualsNumeric(GSVA:::.job_memory_limit(procfile=nocg, cgroupdir=root,
                                                env=c("2048", NA, NA)),
                       2 * gb)
    checkEqualsNumeric(GSVA:::.job_memory_limit(procfile=nocg, cgroupdir=root,
                                                env=c(NA, "1024", "4")),
                       4 * gb)
    checkIdentical(GSVA:::.job_memory_limit(procfile=nocg, cgroupdir=root,
                                            env=c("0", NA, NA)), Inf)
    checkEqualsNumeric(GSVA:::.job_memory_limit(procfile=procfile,
                                                cgroupdir=cgdir,
                                                env=c("2048", NA, NA)),
                       2 * gb)
}

test_load_sparse_by_blocks <- function() {

    message("Running unit tests for loading sparse on-disk data by blocks")

    suppressPackageStartupMessages({
        library(Matrix)
        library(HDF5Array)
    })

    ## sparse on-disk data, in a budget that fits it but only blocks of a few
    ## columns, is loaded by blocks into the same object as with as()
    set.seed(123)
    m <- rsparsematrix(200, 90, density=0.1)
    dimnames(m) <- list(paste0("g", 1:200), paste0("s", 1:90))
    for (type in c("double", "integer")) {
        if (type == "integer")
            m@x <- round(abs(m@x) * 10) + 1
        x <- as(writeHDF5Array(m, as.sparse=TRUE), "DelayedMatrix")
        if (type == "integer")
            x <- DelayedArray::DelayedArray(x)
        type(x) <- type
        insize <- as.numeric(object.size(as(x, "SVT_SparseMatrix")))
        ## budget for blocks of a few columns
        bytespercol <- 200 * if (type == "integer") 4 else 8
        maxmem <- insize + 2 * 2 * 5 * bytespercol
        res <- GSVA:::.load_sparse_by_blocks(x, maxmem=maxmem, insize=insize)
        checkTrue(is(res, "SVT_SparseMatrix"))
        checkIdentical(type(res), type)
        checkIdentical(res, as(x, "SVT_SparseMatrix"))
        ## without a budget, the default block size of DelayedArray
        checkIdentical(GSVA:::.load_sparse_by_blocks(x),
                       as(x, "SVT_SparseMatrix"))
    }

    ## in the compressed sparse column layout, the number of nonzero values of
    ## each column is known without reading them, also through the delayed
    ## operations that restrict, bind or name columns, and the full columns
    ## bound those of a subset of rows; e.g., with the columns of many nonzero
    ## values stored next to each other
    m <- cbind(rsparsematrix(300, 80, density=0.02),
               rsparsematrix(300, 20, density=0.9))
    dimnames(m) <- list(paste0("g", 1:300), paste0("s", 1:100))
    h5 <- tempfile(fileext=".h5")
    on.exit(unlink(h5), add=TRUE)
    x <- writeTENxMatrix(m, h5, group="m")
    nz <- diff(m@p)
    checkEqualsNumeric(GSVA:::.col_nzcounts(x), nz)
    checkEqualsNumeric(GSVA:::.col_nzcounts(x[, 71:100]), nz[71:100])
    checkEqualsNumeric(GSVA:::.col_nzcounts(cbind(x[, 1:10], x[, 91:100])),
                       nz[c(1:10, 91:100)])
    checkEqualsNumeric(GSVA:::.col_nzcounts(x[1:100, ]), nz)
    checkTrue(is.null(GSVA:::.col_nzcounts(log1p(abs(x)))))
    ## blocks take the columns that fit in the memory available, or a single
    ## column when it does not fit by itself, and give the same object
    bytes <- GSVA:::.memory_model("sparsereadbytes") * pmax(1, nz)
    avail <- 5 * max(bytes)
    grid <- GSVA:::.nzcount_col_grid(x, bytes, avail, maxcols=100L)
    widths <- vapply(seq_along(grid), function(i) ncol(grid[[i]]),
                     integer(1))
    checkIdentical(sum(widths), 100L)
    ends <- cumsum(widths)
    blockbytes <- diff(c(0, cumsum(bytes)[ends]))
    checkTrue(all(blockbytes <= avail | widths == 1L))
    checkTrue(max(widths) > 5 * min(widths)) ## narrower where dense
    grid <- GSVA:::.nzcount_col_grid(x, bytes, avail=0, maxcols=100L)
    checkIdentical(length(grid), 100L)
    insize <- as.numeric(object.size(as(x, "SVT_SparseMatrix")))
    maxmem <- (insize + avail) / GSVA:::.mem_fraction_R()
    checkIdentical(GSVA:::.load_sparse_by_blocks(x, maxmem=maxmem,
                                                 insize=insize),
                   as(x, "SVT_SparseMatrix"))

    ## with a budget smaller than the result, blocks are not narrower than a
    ## chunk, also through a subset of the columns, whose chunkdim() is NULL,
    ## or than the default block without chunks of several columns, as
    ## counted by the calls to read_block()
    imports <- parent.env(asNamespace("GSVA"))
    readblock <- get("read_block", envir=imports)
    nreads <- 0L
    unlockBinding("read_block", imports)
    assign("read_block", function(...) {
               nreads <<- nreads + 1L
               readblock(...)
           }, envir=imports)
    on.exit({
        assign("read_block", readblock, envir=imports)
        lockBinding("read_block", imports)
    }, add=TRUE)
    loads <- function(x) {
        nreads <<- 0L
        insize <- as.numeric(object.size(as(x, "SVT_SparseMatrix")))
        res <- GSVA:::.load_sparse_by_blocks(x, maxmem=insize, insize=insize)
        checkIdentical(res, as(x, "SVT_SparseMatrix"))
        nreads
    }
    h <- writeHDF5Array(as.matrix(m), chunkdim=c(50L, 30L))
    checkTrue(is.null(chunkdim(h[, 1:90])))
    checkIdentical(loads(h[, 1:90]), 3L)
    checkTrue(loads(x) <= 2L)
}

test_load_sparse_by_blocks_bp <- function() {

    message("Running unit tests for loading sparse on-disk data in parallel")

    suppressPackageStartupMessages({
        library(Matrix)
        library(HDF5Array)
        library(BiocParallel)
    })

    ## sparse on-disk data in three blocks of a chunk each, with a default
    ## block of a chunk, loaded by the parallel workers into the same object
    ## as with as(), also through a subset of its columns, with forked and
    ## socket workers, which leave the parallel back-end as it was
    set.seed(123)
    m <- rsparsematrix(200, 90, density=0.1)
    dimnames(m) <- list(paste0("g", 1:200), paste0("s", 1:90))
    h <- writeHDF5Array(as.matrix(m), chunkdim=c(50L, 30L))[, 1:90]
    expected <- as(h, "SVT_SparseMatrix")
    insize <- as.numeric(object.size(expected))
    oldbs <- getAutoBlockSize()
    suppressMessages(setAutoBlockSize(200 * 30 * 8))
    on.exit(suppressMessages(setAutoBlockSize(oldbs)), add=TRUE)
    grid <- colAutoGrid(h)
    checkIdentical(length(grid), 3L)
    ## socket workers, which take a few seconds to start, are tested once
    bp <- SnowParam(workers=2)
    checkIdentical(GSVA:::.load_sparse_by_blocks(h, maxmem=Inf, BPPARAM=bp),
                   expected)
    checkTrue(!bpisup(bp))
    if (.Platform$OS.type != "windows") {
        bp <- MulticoreParam(workers=2)
        checkIdentical(GSVA:::.load_workers(h, length(grid), Inf, NA_real_,
                                            bp), 2L)
        blocks <- GSVA:::.read_sparse_blocks_bp(h, grid, 2L, bp)
        checkIdentical(length(blocks), 3L)
        checkIdentical(unname(do.call(cbind, blocks)), unname(expected))
        checkIdentical(GSVA:::.load_sparse_by_blocks(h, maxmem=Inf,
                                                     BPPARAM=bp), expected)
        checkIdentical(GSVA:::.load_sparse_by_blocks(h, maxmem=2^40,
                                                     insize=insize,
                                                     BPPARAM=bp), expected)
        checkTrue(!bpisup(bp))
    }

    ## the number of workers reading blocks at the same time is the one of
    ## the workers or blocks, when the memory is not known, and otherwise the
    ## one whose blocks fit in the memory left by the result together with
    ## the memory of all the workers, or 1, to read them in this process,
    ## with four workers, which are not started
    bp <- .without_core_limit(SnowParam(workers=4))
    checkIdentical(GSVA:::.load_workers(h, 3L, Inf, NA_real_, NULL), 1L)
    checkIdentical(GSVA:::.load_workers(h, 1L, Inf, NA_real_, bp), 1L)
    checkIdentical(GSVA:::.load_workers(h, 3L, Inf, NA_real_, bp), 3L)
    checkIdentical(GSVA:::.load_workers(h, 10L, Inf, NA_real_, bp), 4L)
    gb <- 1024^3
    oldopt <- options(GSVA.workermem=gb)
    on.exit(options(oldopt), add=TRUE)
    ## between whole numbers of blocks, since the memory of the workers need
    ## not be a whole number of bytes, and rounding could leave one block less
    procs <- 4 * GSVA:::.block_worker_mem(h, 2L)$workermem
    checkIdentical(GSVA:::.load_workers(h, 10L, procs + 2.5 * gb, gb, bp),
                   2L)
    checkIdentical(GSVA:::.load_workers(h, 10L, procs + 9 * gb, gb, bp), 4L)
    checkIdentical(GSVA:::.load_workers(h, 10L, procs + 1.5 * gb, gb, bp),
                   1L)
    ## forked workers take the memory of a forked worker with its input in
    ## main memory and the buffers to read from disk
    if (.Platform$OS.type != "windows") {
        bp <- .without_core_limit(MulticoreParam(workers=4))
        procs <- 4 * (gb + GSVA:::.disk_read_mem())
        checkIdentical(GSVA:::.load_workers(h, 10L, procs + 2.5 * gb, gb,
                                            bp), 2L)
    }
}

test_memory_check <- function() {

    message("Running unit tests for the check of the memory required")

    suppressPackageStartupMessages(library(BiocParallel))

    gb <- 1024^3
    memwarnings <- function(expr) {
        n <- 0L
        withCallingHandlers(expr, warning=function(w) {
            if (grepl("memory estimated", conditionMessage(w)))
                n <<- n + 1L
            invokeRestart("muffleWarning")
        })
        n
    }

    ## a warning only when the estimated memory exceeds the maximum memory,
    ## suggesting fewer parallel workers when there are such workers
    checkTrue(!GSVA:::.check_mem_need(1 * gb, 2 * gb, 0))
    w <- tryCatch(GSVA:::.check_mem_need(3 * gb, 2 * gb, 4),
                  warning=function(w) w)
    checkTrue(is(w, "warning") &&
              grepl("fewer parallel workers", conditionMessage(w)))

    ## parallel workers are counted only when calculations are parallelized
    checkIdentical(GSVA:::.n_par_workers(NULL, c(1000, 1000)), 0L)
    checkIdentical(GSVA:::.n_par_workers(SerialParam(), c(1000, 1000)), 0L)
    bp4 <- .without_core_limit(SnowParam(4))
    checkIdentical(GSVA:::.n_par_workers(bp4, c(50, 1000)), 0L)
    checkIdentical(GSVA:::.n_par_workers(bp4, c(1000, 1000)), 4L)

    ## sparse input data loaded in main memory takes the size of its nonzero
    ## values and their row indices with the GSVA method, and the size of a
    ## dense matrix with the other methods, which load it as such
    suppressPackageStartupMessages(library(Matrix))
    set.seed(123)
    S <- rsparsematrix(200, 150, density=0.1,
                       rand.x=function(n) as.double(rpois(n, 2) + 1))
    dimnames(S) <- list(paste0("g", 1:200), paste0("s", 1:150))
    sgsets <- list(gs1=paste0("g", 1:20), gs2=paste0("g", 21:60))
    od <- GSVA:::.check_ondisk(gsvaParam(S, sgsets, verbose=FALSE), first=NA,
                               last=NA, whdim=2, maxmem=Inf, verbose=FALSE)
    checkEqualsNumeric(attr(od, "insize"), nnzero(S) * (8 + 4))
    od <- GSVA:::.check_ondisk(plageParam(S, sgsets), first=NA, last=NA,
                               whdim=2, maxmem=Inf, verbose=FALSE, dense=TRUE)
    checkEqualsNumeric(attr(od, "insize"), 200 * 150 * 8)

    ## each R process takes the memory given by the option 'GSVA.workermem'
    oldopt <- options(GSVA.workermem=1 * gb)
    on.exit(options(oldopt), add=TRUE)
    checkEqualsNumeric(GSVA:::.worker_mem(), gb)

    ## with a maximum memory smaller than the one of the R process, gsva()
    ## warns once, before running its three steps, each of which warns when
    ## run by itself, while the option 'GSVA.check_memory' disables the check
    set.seed(123)
    y <- matrix(rnorm(200 * 150), nrow=200, ncol=150,
                dimnames=list(paste0("g", 1:200), paste0("s", 1:150)))
    gsets <- list(gs1=paste0("g", 1:20), gs2=paste0("g", 21:60))
    gsvapar <- gsvaParam(y, gsets, verbose=FALSE)
    checkIdentical(memwarnings(gsva(gsvapar, verbose=FALSE, maxmem="100M")),
                   1L)
    checkTrue(GSVA:::gsva_global$check_memory)
    checkIdentical(memwarnings(gsvaRowNorm(gsvapar, verbose=FALSE,
                                           maxmem="100M")), 1L)
    oldcheckmem <- options(GSVA.check_memory=FALSE)
    on.exit(options(oldcheckmem), add=TRUE)
    checkIdentical(memwarnings(gsva(gsvapar, verbose=FALSE, maxmem="100M")),
                   0L)
}

test_scores_ondisk <- function() {

    message("Running unit tests for enrichment scores returned on disk")

    ## when the calculations of a method other than GSVA, including its
    ## enrichment scores, do not fit in the maximum memory, the scores are
    ## returned on disk, with the same values, and a warning about it
    set.seed(123)
    y <- matrix(rnorm(200 * 150), nrow=200, ncol=150,
                dimnames=list(paste0("g", 1:200), paste0("s", 1:150)))
    gsets <- list(gs1=paste0("g", 1:20), gs2=paste0("g", 21:60))
    es <- gsva(avgParam(y, gsets), verbose=FALSE)
    ## the memory check would warn about such a small maximum memory
    oldopt <- options(GSVA.check_memory=FALSE)
    on.exit(options(oldopt), add=TRUE)
    out <- cli::cli_fmt(esdisk <- gsva(avgParam(y, gsets), verbose=FALSE,
                                       maxmem="100K"))
    checkTrue(is(esdisk, "DelayedMatrix"))
    checkTrue(any(grepl("on-disk", out)))
    checkEqualsNumeric(es, as.matrix(esdisk))
    ## the step closes on exit the scope where it measures the memory of R
    checkTrue(is.null(GSVA:::gsva_global$rmemfull))
}

test_h5file_seeds <- function() {

    message("Running unit tests for on-disk input read through H5File objects")

    suppressPackageStartupMessages({
        library(HDF5Array)
        library(BiocParallel)
    })

    set.seed(123)
    m <- matrix(rnorm(200 * 20), nrow=200, ncol=20)
    f <- tempfile(fileext=".h5")
    invisible(writeHDF5Array(m, f, "x"))
    h5file <- function(X) unlist(DelayedArray::seedApply(X, function(s)
                                     is(s@filepath, "H5File")))

    ## a local HDF5 file read through an H5File object is read through its
    ## path instead, which the workers of any parallel back-end can open
    x <- HDF5Array(h5mread::H5File(f), "x") * 2
    checkTrue(h5file(x))
    y <- GSVA:::.h5file_seeds_to_paths(x, SnowParam(2), 2L)
    checkTrue(!h5file(y))
    checkIdentical(as.matrix(y), m * 2)

    ## a remote HDF5 file can only be read through its H5File object, which
    ## cannot be sent to the workers of a back-end that does not fork
    h <- h5mread::H5File(f)
    h@s3 <- TRUE
    x <- HDF5Array(h, "x")
    checkException(GSVA:::.h5file_seeds_to_paths(x, SnowParam(2), 2L),
                   silent=TRUE)
    checkTrue(h5file(GSVA:::.h5file_seeds_to_paths(x, SerialParam(), 1L)))
}

test_h5_csc_append <- function() {

    message("Running unit tests for writing sparse blocks in CSC layout")

    suppressPackageStartupMessages({
        library(Matrix)
        library(HDF5Array)
    })

    ## blocks of columns of different widths, some without nonzero values,
    ## written in chunks shorter and longer than their nonzero values, so that
    ## the values left over from a block complete a chunk with the first ones
    ## of the next block, or not, and the whole chunks of a block are written
    ## after those first values
    set.seed(123)
    for (int in c(FALSE, TRUE)) {
        m <- rsparsematrix(50, 300, density=0.2)
        m[, 101:120] <- 0
        if (int)
            m@x <- round(m@x * 100)
        cuts <- c(0, 1, 30, 100, 120, 121, 250, 300)
        expected <- unname(as.matrix(m))
        if (int)
            storage.mode(expected) <- "integer"
        for (chunk in c(7, 100, 5000)) {
            f <- tempfile(fileext=".h5")
            st <- GSVA:::.h5_csc_create(f, int, chunk=chunk)
            for (k in seq_len(length(cuts) - 1L))
                st <- GSVA:::.h5_csc_append(st, m[, (cuts[k] + 1):cuts[k + 1],
                                                   drop=FALSE])
            GSVA:::.h5_csc_close(st, dim(m))
            checkIdentical(as.matrix(H5SparseMatrix(f, "matrix")), expected)
            unlink(f)
        }
    }
}

test_load_dense_bp <- function() {

    message("Running unit tests for loading on-disk data as dense in parallel")

    suppressPackageStartupMessages({
        library(Matrix)
        library(HDF5Array)
        library(BiocParallel)
    })

    ## on-disk data stored in chunks of several columns, with a tenth of
    ## nonzero values, in three blocks of a chunk each, with a default block
    ## of a chunk
    set.seed(123)
    m <- rsparsematrix(200, 90, density=0.1)
    dimnames(m) <- list(paste0("g", 1:200), paste0("s", 1:90))
    h <- writeHDF5Array(as.matrix(m), chunkdim=c(50L, 30L))[, 1:90]
    expected <- as.matrix(h)
    oldbs <- getAutoBlockSize()
    suppressMessages(setAutoBlockSize(200 * 30 * 8))
    on.exit(suppressMessages(setAutoBlockSize(oldbs)), add=TRUE)

    ## without parallel workers, with data denser than 'maxparloaddensity' in
    ## the memory model, or with data in chunks of one column, they are loaded
    ## in this process
    parload <- function(X, BPPARAM)
        as.vector(GSVA:::.parallel_dense_load(X, BPPARAM))
    checkTrue(!parload(h, NULL))
    checkTrue(!parload(h, SerialParam()))
    bp <- SnowParam(workers=2)
    dense <- writeHDF5Array(matrix(runif(200 * 90), 200), chunkdim=c(50L, 30L))
    checkTrue(!parload(dense, bp))
    bycol <- writeHDF5Array(as.matrix(m), chunkdim=c(200L, 1L))
    checkTrue(!parload(bycol, bp))
    checkIdentical(GSVA:::.load_dense(bycol, BPPARAM=bp), as.matrix(bycol))
    ## data in chunks of one column, as in the CSC layout, are also loaded as
    ## sparse in this process
    checkTrue(is.null(GSVA:::.load_sparse_by_blocks(bycol, BPPARAM=bp,
                                                    parallelonly=TRUE)))
    checkIdentical(GSVA:::.load_sparse_by_blocks(bycol, BPPARAM=bp),
                   as(bycol, "SVT_SparseMatrix"))

    ## otherwise, the parallel workers read them as sparse, and the result is
    ## the same dense matrix as with as.matrix(), also when the memory does
    ## not fit both the sparse result and the dense matrix, when they are
    ## loaded in this process
    if (.Platform$OS.type != "windows")
        bp <- MulticoreParam(workers=2)
    par <- GSVA:::.parallel_dense_load(h, bp)
    checkTrue(as.vector(par))
    checkEqualsNumeric(attr(par, "density"), 0.1, tolerance=0.2)
    checkTrue(!is.null(GSVA:::.load_sparse_by_blocks(h, BPPARAM=bp,
                                                     parallelonly=TRUE)))
    checkTrue(is.null(GSVA:::.load_sparse_by_blocks(h, BPPARAM=NULL,
                                                    parallelonly=TRUE)))
    checkIdentical(GSVA:::.load_dense(h, BPPARAM=bp), expected)
    checkIdentical(GSVA:::.load_dense(h, maxmem=1, BPPARAM=bp), expected)
    checkTrue(!bpisup(bp))
}
