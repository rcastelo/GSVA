#' @title MapReduce parallelization for HPC environments
#'
#' @description The functions `gsvaMap()` and `gsvaReduce()` allow one
#' to run GSVA calculations across multiple compute nodes in a high-performance
#' computing (HPC) environment. The `gsvaMap()` function is used to launch the
#' GSVA calculations on each compute node, while the `gsvaReduce()` function is
#' used to combine the results from all nodes into a single object.
#'
#' The specific HPC backend used for parallelization is determined by the
#' `BTPARAM` argument to the `gsvaMap()` function, which should be an object of
#' class [`BatchtoolsParam`][BiocParallel::BatchtoolsParam-class]. The function
#' `gsvaBatchtoolsSlurmParam()` is provided to create a `BatchtoolsParam` object
#' with some sensible defaults for running GSVA calculations on a Slurm cluster.
#' The calculations across independent compute nodes without shared memory are
#' enabled by using on-disk data structures that store enrichment scores and
#' intermediate results in HDF5 files located in a filesystem path specified in
#' the `dir` argument of `gsvaBatchtoolsSlurmParam()`, which defaults to a
#' directory named "GSVAOUTPUT" in the current working directory from where the
#' R session calling `gsvaMap()` was launched. The user must ensure that this
#' path is reachable by all compute nodes in the HPC environment, and must
#' manually delete its contents after the GSVA calculations are finished.
#' Each job saves its results under a temporary name ending in `.partial`,
#' which it renames once they are complete, so files with that ending left in
#' that path belong to jobs that did not finish, and can be deleted once no job
#' of those calculations is running.
#'
#' @param FUN In `gsvaMap()`, function to map to the data in the `inputData`
#' argument.
#'
#' @param inputData In `gsvaMap()`, input data for performing the calculations
#' in parallel. It should be an object either of class [`gsvaParam`], or one of
#' the classes supported by [`GsvaExprData-class`] as output from
#' [`gsvaRowNorm`] or [`gsvaColRanks`]; for a list of these classes consult
#' `class ? GsvaExprData`. It can also be a list object with the output of
#' `gsvaMap()` itself, to proceed through the three-step pipeline of calculating
#' row-normalized expression values, column ranks, and GSVA scores without
#' having to call to `gsvaReduce()` in between.
#'
#' @param output In `gsvaMap()`, a character string specifying what each
#' worker returns: either the resulting object (`"object"`), or the
#' path to that object after saving it in the working directory of the
#' registry of `BTPARAM` with [`saveHDF5GSVA`] (`"HDF5"`) or with
#' [`saveParquetGSVA`] (`"Parquet"`). In the latter two cases, the output of
#' `gsvaMap()` is a list of paths instead of a list of objects. Note that, by
#' default, the working directory of the registry is the current working
#' directory. Saving in Apache Parquet format requires the package
#' [arrow](https://cran.r-project.org/package=arrow). When this argument is
#' not given, its default value is `"HDF5"` if `BTPARAM` sends the jobs to a
#' workload manager, such as Slurm, and `"object"` otherwise, i.e., when the
#' `cluster` field of `BTPARAM` is `"socket"`, `"multicore"` or
#' `"interactive"`. When `MAPREDO` is given, its default value is the one
#' used to produce `MAPREDO`. The names of the saved files depend only on
#' `FUN`, `inputData`, `output` and the chunk boundaries, and `gsvaMap()`
#' also writes in that directory a manifest file, ending in `_manifest.rds`,
#' which allows the `MAPREDO` argument to find them. For this reason,
#' `gsvaMap()` gives an error when that directory already has results of a
#' previous call with the same `FUN`, `inputData` and `output` arguments,
#' unless `MAPREDO` is given. With `FUN=gsvaRowNorm` and `rowNorm="clr"`,
#' `gsvaMap()` returns an object instead of saving it, see the 'Value'
#' section.
#'
#' @param MAPREDO In `gsvaMap()`, the output of a previous call to `gsvaMap()`
#' with the same `FUN` and `inputData` arguments, in which some of the chunks
#' failed. When this argument is given, only the failed chunks are computed
#' again, using the same chunk boundaries as in the previous call, and the
#' result combines them with the chunks that did not fail. This makes it
#' possible to resubmit the failed chunks with a different `BTPARAM` argument,
#' for instance with more memory or a longer wall time. When the previous call
#' saved its results to disk (see the `output` argument), this argument can
#' also be the path to the directory where they were saved, or to the
#' manifest file that `gsvaMap()` writes there, and the chunks whose results
#' are not found in that directory are computed again and saved in it. This
#' allows one to resubmit chunks whose jobs were killed by the workload
#' manager, or that were running when the R session calling `gsvaMap()`
#' ended. If that directory has results of several calls matching `FUN` and
#' `inputData`, saved in different formats, the `output` argument selects
#' one of them. Note that `inputData` is matched by its dimensions, dimension
#' names and GSVA parameters, but not by its values. Default: `NULL`, which
#' computes all chunks.
#'
#' @param device In `gsvaMap()` with `FUN=gsvaColScores`, the device on which
#' each job calculates the scores, given to the `device` argument of
#' [`gsvaColScores`]: either "cpu" (default) or "gpu". Unlike in
#' [`gsvaColScores`], the device is not selected automatically, because the
#' jobs of a workload manager, such as Slurm, must request a GPU in advance,
#' e.g., with the `gres` argument of `gsvaBatchtoolsSlurmParam()`, and
#' `gsvaMap()` gives a warning when `device="gpu"` and the jobs of Slurm do
#' not request it with that argument, which the template of the job scripts
#' or the partition may still do. A job that cannot use a GPU gives an error,
#' and its chunk can be resubmitted with the `MAPREDO` argument. The GPU
#' calculates the scores without the parallel workers of each job, so that
#' one CPU core per job suffices for this step. The jobs of the `"socket"`
#' cluster of `BTPARAM`, which run on the machine where `gsvaMap()` is
#' called, share its GPU. The jobs of the `"multicore"` cluster of `BTPARAM`,
#' which is the default one on Unix-like systems, are processes forked from
#' the R session, which cannot use the GPU, and `device="gpu"` gives an error
#' with them. This argument is ignored with the other values of `FUN`.
#'
#' @param mapOutput In `gsvaReduce()`, the output of `gsvaMap()`, which can be
#' a list of objects or a list of paths to GSVA output saved with
#' [`saveHDF5GSVA`] or [`saveParquetGSVA`], such as the one returned by
#' `gsvaMap()` with `output="HDF5"` or `output="Parquet"`.
#'
#' @param verbose Gives information about the progress of the calculations.
#' Default: `TRUE`.
#'
#' @param dir In `gsvaBatchtoolsSlurmParam()`, path to a directory where the
#' output of the GSVA calculations will be saved. In this directory,
#' `gsvaBatchtoolsSlurmParam()` also writes a file `gsvainit.R`, which is
#' run at the start of each job, and a configuration file for the package
#' [batchtools](https://cran.r-project.org/package=batchtools),
#' `gsvabatchtools.conf.R`, which makes `gsvaMap()` check the state of the
#' jobs at most every 10 seconds, instead of up to every two minutes, to notice
#' sooner the end of the jobs, including those killed by the workload
#' manager. This file also loads the batchtools configuration file of the
#' user, if any, whose settings, including the interval between checks, take
#' precedence. Default:
#' "GSVAOUTPUT" in the current working directory.
#'
#' @param partition In `gsvaBatchtoolsSlurmParam()`, name of the Slurm partition
#' to use for the GSVA calculations. No default value, the user must provide a
#' valid partition name for the Slurm cluster.
#'
#' @param walltime In `gsvaBatchtoolsSlurmParam()`, either `NULL` or the
#' maximum wall time of each job sent to Slurm, after which Slurm ends it,
#' given as in the `--time` option of the Slurm command `sbatch`: either a
#' number of minutes, or a character string with one of the formats
#' `"minutes"`, `"minutes:seconds"`, `"hours:minutes:seconds"`,
#' `"days-hours"`, `"days-hours:minutes"` and `"days-hours:minutes:seconds"`,
#' e.g., `"90"` or `"1:30:00"` for one hour and a half, or `"2-0"` for two
#' days, which Slurm rounds up to minutes, or `"UNLIMITED"`, for the maximum
#' time limit of the partition. `gsvaMap()` splits the input data into
#' chunks, whose number depends on its size and on the memory of each job,
#' see `mem`, and distributes them among `nodes` jobs, each of which processes
#' its chunks one after another, so that `walltime` should be long enough for
#' about the number of chunks divided by `nodes`; with `arrayjobs=TRUE`, it is
#' instead the maximum wall time of each chunk. The function
#' [`gsvaJobWalltime`] estimates it by running a small part of the
#' calculations, e.g., `walltime=gsvaJobWalltime(param, mem=mem, nodes=nodes,
#' ncpus_per_task=2)`, preferably on a compute node. When `NULL`, no time
#' limit is requested, and the jobs take the default time limit of the partition,
#' which its maximum time limit bounds; e.g., the Slurm command
#' `scontrol show partition` shows both of them in the fields `DefaultTime`
#' and `MaxTime`. Chunks of jobs ended by Slurm can be resubmitted with the
#' `MAPREDO` argument of `gsvaMap()`. Default: `NULL`.
#'
#' @param nodes In `gsvaBatchtoolsSlurmParam()`, number of independent compute
#' nodes to distribute the GSVA calculations (tasks) across, which is the
#' maximum number of jobs running at the same time. Default: 2.
#'
#' @param ncpus_per_task In `gsvaBatchtoolsSlurmParam()`, number of CPU cores
#' to use for each independent task executed within a compute node. Default: 2.
#'
#' @param mem In `gsvaBatchtoolsSlurmParam()`, amount of memory to allocate for
#' each independent task executed within a compute node, which GSVA uses as its
#' maximum main memory, see the `maxmem` argument of [`gsva()`][gsva]. Each
#' task runs one R process and, with more than one CPU core per task, as many
#' parallel workers, and each of these R processes takes about 0.9 GB
#' (1.05 GB on macOS) by itself for loading GSVA and the packages it depends
#' on, so that `mem` should be at least `(1 + ncpus_per_task)` times 0.9 GB,
#' plus the memory needed by the calculations on each chunk of data.
#' `gsvaBatchtoolsSlurmParam()` gives a warning when `mem` is smaller than
#' the former, while `gsvaMap()`,
#' before submitting any job, gives an error in that case, because such jobs
#' would be killed by the workload manager, and a warning when `mem` is smaller
#' than the memory it estimates that the calculations on each chunk of data
#' require. The function [`gsvaJobMemory`] estimates the memory that each job
#' requires from the parameter object of the calculations, e.g.,
#' `mem=gsvaJobMemory(param, ncpus_per_task=2)`. Default: "10G".
#'
#' @param arrayjobs In `gsvaBatchtoolsSlurmParam()`, logical vector of length
#' 1. When `TRUE`, each of the `nodes` jobs is sent to Slurm as an array job,
#' whose tasks process one chunk each, one after another, instead of as a
#' single job processing all its chunks, so that `walltime` applies to each
#' chunk, the scheduler may start the shorter tasks sooner, and a task ended by
#' Slurm, e.g., for exceeding its memory or time limit, does not prevent the
#' next tasks from processing their chunks. At most `nodes` tasks run at the
#' same time. Default: `FALSE`.
#'
#' @param gres In `gsvaBatchtoolsSlurmParam()`, either `NULL` or a character
#' string with the generic resources that each job requests from Slurm, as in
#' the `--gres` option of the Slurm command `sbatch`, e.g., `"gpu:1"` for one
#' GPU, or `"gpu:a100:1"` for one GPU of a given type, for `gsvaMap()` with
#' `FUN=gsvaColScores` and `device="gpu"`, which uses one GPU per job, so
#' that further GPUs of a job would be idle. The jobs of the other steps,
#' which do not use the GPU, should not request it, and `gsvaMap()` says so
#' when they do; e.g., a separate `BatchtoolsParam` object, with this argument
#' and `ncpus_per_task=1`, can be created for the scores. When `NULL`, no
#' generic resources are requested. Default: `NULL`.
#'
#' @param template In `gsvaBatchtoolsSlurmParam()`, path to the template of
#' the Slurm job scripts, see [batchtools::makeClusterFunctionsSlurm()].
#' By default, the template provided by GSVA, which requests `mem` for the
#' whole job (`--mem`), instead of the default template of batchtools for
#' Slurm, which requests that amount for each CPU core (`--mem-per-cpu`),
#' i.e., `ncpus_per_task` times the memory that GSVA uses in each job. A
#' different template, e.g., one that loads modules or sets an account
#' required by the cluster, should also request the memory given in the
#' `memory` element of the resources for the whole job, and to support the
#' arguments `walltime` and `arrayjobs`, the time limit in the `walltime`
#' element only when it is given, which is either a number of seconds, as in
#' the templates of batchtools, or the character string `"UNLIMITED"`, and in
#' array jobs, at most as many tasks at
#' the same time as given in the `array.throttle` element, and to support the
#' argument `gres`, the generic resources in the `gres` element only when it is
#' given, see the template provided by GSVA. Default:
#' `system.file("templates", "slurm-gsva.tmpl", package="GSVA")`.
#'
#' @param BTPARAM In `gsvaMap()`, an object of class
#' [`BatchtoolsParam`][BiocParallel::BatchtoolsParam-class] specifying
#' parameters for parallel execution in an HPC environment. By default, it is
#' set to a `BatchtoolsParam` object with 2 workers and a progress bar enabled,
#' and this will start a multicore execution using CPU cores in the compute node
#' where `gsvaMap()` has been called, i.e., by default it will not deploy an HPC
#' environment. For that purpose, users should either create a `BatchtoolsParam`
#' object themselves with appropriate arguments or, if an SLURM HPC environment
#' is available, they may use the wrapper function `gsvaBatchtoolsSlurmParam()`,
#' which is provided to create a `BatchtoolsParam` object with some sensible
#' defaults for running GSVA calculations on a SLURM cluster. GSVA uses the
#' `memory` element of the resources of `BTPARAM` as the maximum main memory
#' of each job, shared by its R process and its parallel workers, while the
#' template of the job scripts determines how much memory the workload manager
#' allocates to the job; e.g., the default template of batchtools for Slurm
#' allocates that amount for each CPU core, see the `template` argument of
#' `gsvaBatchtoolsSlurmParam()`.
#'
#' @return The `gsvaMap()` function returns either a list of objects with the
#' results of the GSVA calculations for each compute node, or a list of file paths
#' where the results are saved. If the calculations in some of the chunks
#' failed, `gsvaMap()` gives a warning and the corresponding elements of this
#' list are condition objects describing the errors. This partial result can
#' be given to the `MAPREDO` argument of a new call to `gsvaMap()` to compute
#' only the failed chunks, but not to `gsvaReduce()`, which gives an error.
#' When results are saved to disk, chunks of jobs that did not deliver any
#' result, such as jobs killed by the workload manager, are also reported as
#' failed, unless no chunk was completed, in which case `gsvaMap()` gives an
#' error. When the results are chunks of rows of a `SummarizedExperiment`
#' object, as with `FUN=gsvaRowNorm`, only the first chunk stores the column
#' data of the input, which the other chunks share in the result of
#' `gsvaReduce()`. With `FUN=gsvaRowNorm` and a `gsvaParam` object with
#' `rowNorm="clr"`, the jobs only calculate, by chunks of columns, the
#' geometric mean of each row across all columns, and `gsvaMap()` returns a
#' list with a single object, whatever the value of `output`, in which the
#' division of each row by its geometric mean is a delayed operation on the
#' input data, as `gsvaRowNorm()` does on data stored on disk. This object
#' stores no values of its own, and reads them from the input data, which must
#' remain in place, when the next step, e.g., `gsvaMap()` with
#' `FUN=gsvaColRanks`, processes it by chunks of columns. If the calculation
#' of the geometric means fails in some chunk, `gsvaMap()` gives an error,
#' and `MAPREDO` has no effect on its result, which has no failed chunks.
#' The `gsvaReduce()` function returns a single
#' object that combines the results from all compute nodes. The
#' `gsvaBatchtoolsSlurmParam()` function returns a `BatchtoolsParam` object with
#' some sensible defaults for running GSVA calculations on a SLURM cluster.
#'
#' @examples
#'
#' p <- 10 ## number of genes
#' n <- 30 ## number of samples
#' nGrp1 <- 15 ## number of samples in group 1
#' nGrp2 <- n - nGrp1 ## number of samples in group 2
#'
#' ## consider three disjoint gene sets
#' geneSets <- list(gset1=paste0("g", 1:3),
#'                  gset2=paste0("g", 4:6),
#'                  gset3=paste0("g", 7:10))
#'
#' ## sample data from a normal distribution with mean 0 and st.dev. 1
#' y <- matrix(rnorm(n*p), nrow=p, ncol=n,
#'             dimnames=list(paste("g", seq_len(p), sep=""),
#'                           paste("s", seq_len(n), sep="")))
#'
#' ## build GSVA parameter object
#' gsvapar <- gsvaParam(y, geneSets)
#'
#' ## to keep this example short, the calculations below are split in chunks
#' ## that run in this R session, by using a single worker. See further below
#' ## how to distribute them across multiple compute nodes in a
#' ## high-performance computing (HPC) environment
#' library(BiocParallel)
#' btpar <- BatchtoolsParam(workers=1, resources=list(ncpus=1, memory="2G"))
#'
#' ## calculate row-normalized expression values
#' gsvarnorm <- gsvaReduce(gsvaMap(gsvaRowNorm, gsvapar, BTPARAM=btpar))
#'
#' ## calculate column GSVA ranks
#' gsvaranks <- gsvaReduce(gsvaMap(gsvaColRanks, gsvarnorm, BTPARAM=btpar))
#'
#' ## calculate column GSVA scores
#' gsvaes <- gsvaReduce(gsvaMap(gsvaColScores, gsvaranks, BTPARAM=btpar))
#'
#' ## the example below assumes that a SLURM HPC environment is available
#' ## with a partition named 'short' and that the user has write access to a
#' ## filesystem path called 'GSVAOUTPUT' in the current working directory
#' ## where this script is run and where the GSVA calculations will be saved.
#' ## The user must ensure that this path is reachable by all compute nodes in
#' ## the HPC environment, and must manually delete its contents after the GSVA
#' ## calculations are finished.
#' \donttest{
#' gsvabtpar <- gsvaBatchtoolsSlurmParam(partition="short")
#' gsvaes <- gsvaReduce(gsvaMap(gsvaColScores, gsvaranks, BTPARAM=gsvabtpar))
#'
#' ## if some of the chunks fail, gsvaMap() gives a warning and returns a
#' ## partial result, whose failed chunks can be resubmitted, for instance
#' ## with more memory per task, without computing again the other chunks
#' gsvamapes <- gsvaMap(gsvaColScores, gsvaranks, BTPARAM=gsvabtpar)
#' gsvabtpar2 <- gsvaBatchtoolsSlurmParam(partition="short", mem="20G")
#' gsvamapes <- gsvaMap(gsvaColScores, gsvaranks, BTPARAM=gsvabtpar2,
#'                      MAPREDO=gsvamapes)
#' gsvaes <- gsvaReduce(gsvamapes)
#'
#' ## if the R session calling gsvaMap() ended before the jobs finished, the
#' ## chunks without results can be resubmitted from a new R session using
#' ## the directory where gsvaMap() saved its results
#' gsvamapes <- gsvaMap(gsvaColScores, gsvaranks, BTPARAM=gsvabtpar,
#'                      MAPREDO="GSVAOUTPUT")
#' }
#'
#' @importFrom BiocParallel BatchtoolsParam bpnworkers bpprogressbar
#' @importFrom BiocParallel "bpprogressbar<-"
#' @importFrom IRanges IRanges start end
#' @importFrom cli cli_abort cli_alert_info cli_warn
#' @rdname map-reduce
#' @export gsvaMap
gsvaMap <- function(FUN, inputData, output=c("object", "HDF5", "Parquet"),
                    verbose=TRUE,
                    BTPARAM=BatchtoolsParam(workers=2, progressbar=verbose),
                    MAPREDO=NULL, device=c("cpu", "gpu")) {

    FUN <- match.fun(FUN)
    device <- match.arg(device)
    .check_FUN_inputData(FUN, inputData)
    funname <- .map_fun_name(FUN)

    BTPARAM <- .check_batchtools_param(BTPARAM, verbose)
    ## 'BTPARAM' is a reference class object, so this change reaches the
    ## object of the caller, which is restored on exit
    if (bpprogressbar(BTPARAM) != verbose) {
        oldprogressbar <- bpprogressbar(BTPARAM)
        on.exit(bpprogressbar(BTPARAM) <- oldprogressbar, add=TRUE)
        bpprogressbar(BTPARAM) <- verbose
    }

    totalInputDim <- NULL
    if (!is.list(inputData))
        totalInputDim <- dim(get_exprData(inputData))
    else {
        if (is.null(attributes(inputData)$totalInputDim))
            cli_abort(c("x"=paste("If inputData is a list, it must contain",
                                  "the attribute 'totalInputDim'.")))
        totalInputDim <- attributes(inputData)$totalInputDim
    }
    fingerprint <- .map_fingerprint(funname, inputData, totalInputDim)

    mapinfo <- NULL
    if (!is.null(MAPREDO)) {
        if (is.character(MAPREDO)) ## path to a manifest or its directory
            MAPREDO <- .read_map_manifest(MAPREDO, funname, fingerprint,
                                          if (missing(output)) NULL
                                          else match.arg(output))
        mapinfo <- .check_MAPREDO(MAPREDO, funname)
    }

    if (missing(output)) {
        output <- .default_map_output(BTPARAM)
        if (!is.null(mapinfo))
            output <- mapinfo$output
    } else
        output <- match.arg(output)
    ## the CLR divides each row by its geometric mean across all columns,
    ## which jobs calculate by chunks of columns, and the division is a
    ## delayed operation on the input data, which nothing writes, see
    ## .map_rownorm_clr(), so its result is a single object in any case
    clr <- identical(FUN, gsvaRowNorm) && .get_rowNorm(inputData) == "clr"
    if (clr && output != "object") {
        if (verbose || !missing(output))
            cli_alert_info(paste("With rowNorm=\"clr\", {.fn gsvaMap}",
                                 "returns an object whose division of each",
                                 "row by its geometric mean is delayed,",
                                 "instead of saving it with",
                                 "output=\"{output}\"."))
        output <- "object"
    }
    if (!is.null(mapinfo) && output != mapinfo$output)
        cli_abort(c("x"=paste("{.arg MAPREDO} was produced with",
                              "output=\"{mapinfo$output}\", which differs",
                              "from output=\"{output}\".")))
    if (output == "Parquet") ## fail before sending any job to the workers
        .require_arrow()

    nworkers <- bpnworkers(BTPARAM)
    ncpus <- BTPARAM$resources$ncpus
    maxmem <- .memtext2bytes(BTPARAM$resources$memory)

    splitinrangesfun <- .splitColsInRanges

    funargs <- list()
    assay <- NA_character_

    ## each job receives the whole input data, from which the assays not
    ## used by the step are dropped, see .keep_used_assay()
    if (!is.list(inputData))
        inputData <- .keep_used_assay(inputData,
                         if (identical(FUN, gsvaRowNorm)) get_assay(inputData)
                         else if (identical(FUN, gsvaColRanks)) "gsvarnorm"
                         else "gsvaranks")

    if (identical(FUN, gsvaRowNorm)) {

        funargs <- c(funargs, list(param=inputData,
                                   dropExistingAssays=TRUE,
                                   errorOnTooFewRows=FALSE))
        if (!clr)
            splitinrangesfun <- .splitRowsInRanges
        assay <- get_assay(inputData)

    } else if (identical(FUN, gsvaColRanks)) {

        if (!"gsvarnorm" %in% gsvaAssayNames(inputData))
            cli_abort(c("x"=paste("FUN=gsvaColRanks requires inputData with",
                                  "row-normalized expression values.")))

        funargs <- c(funargs, list(rowNormExprData=inputData,
                                   dropExistingAssays=TRUE))
        assay <- "gsvarnorm"

    } else if (identical(FUN, gsvaColScores)) {

        if (!is.list(inputData)) {
            if (!"gsvaranks" %in% gsvaAssayNames(inputData))
                cli_abort(c("x"=paste("FUN=gsvaColScores requires inputData",
                                      "with column rank values.")))

            funargs <- c(funargs, list(rankExprData=inputData))
        } else
            funargs <- c(funargs, list(recompute_nzcount=TRUE))

        assay <- "gsvaranks"
        funargs <- c(funargs, list(device=.map_device(device, BTPARAM)))

    } else
        cli_abort(c("x"="Internal error, invalid FUN argument."))
    .check_map_gres(identical(FUN, gsvaColScores) && device == "gpu",
                    BTPARAM, verbose)

    X <- inputData
    chunks <- density <- Xd <- nrowband <- NULL
    if (!is.list(X)) {
        if (is.null(mapinfo)) {
            Xd <- unwrapData(get_exprData(inputData), assay)
            density <- .map_density(inputData, assay, Xd)
            grid <- .map_grid(funname, inputData, assay, Xd, nworkers, maxmem,
                              clr, density)
            nrowband <- attr(grid, "nrowband")
            X <- splitinrangesfun(grid)
            chunks <- data.frame(first=vapply(X, start, integer(1)),
                                 last=vapply(X, end, integer(1)))
        } else { ## the chunks of the previous run, which may have used a
                 ## different number of workers or maximum memory
            chunks <- mapinfo$chunks
            X <- lapply(seq_len(nrow(chunks)), function(i)
                            IRanges(start=chunks$first[i], end=chunks$last[i]))
        }
    } else {
        chunks <- .list_input_chunks(inputData)
        attributes(X) <- NULL
    }

    if (!is.null(mapinfo) && (fingerprint != mapinfo$fingerprint ||
                              length(MAPREDO) != length(X)))
        cli_abort(c("x"=paste("{.arg MAPREDO} was not produced by",
                              "{.fn gsvaMap} with FUN={funname} on the",
                              "same {.arg inputData}.")))

    ## before submitting any job, or writing its manifest, check the memory
    ## that each job requires, with the matrix and the density used to size
    ## the chunks, if any, which take time to obtain from data stored on disk
    chunkwidth <- if (is.null(chunks)) NA_real_ else
                      max(chunks$last - chunks$first + 1)
    ## jobs taking whole chunks in bands of rows, see above, take the memory
    ## of a band, which holds as many values as the narrower chunks of
    ## columns that fit in the memory of each job
    if (!is.null(nrowband))
        chunkwidth <- ceiling(nrowband * chunkwidth / nrow(Xd))
    ## the CLR has no failed chunks to resubmit, see below, and its result
    ## records a single chunk of all columns, which no job processes
    if (!(clr && !is.null(mapinfo)))
        .check_map_mem(funname, inputData, assay,
                       whdim=if (funname == "gsvaRowNorm" && !clr) 1L else 2L,
                       chunkwidth=chunkwidth, ncpus=ncpus, maxmem=maxmem,
                       density=density, X=Xd)

    ## results saved to disk get file names that depend only on the input
    ## and the chunk boundaries, and a manifest that allows MAPREDO to find
    ## them, even after the R session calling gsvaMap() has ended
    outdir <- files <- paths <- NULL
    if (output != "object") {
        if (is.null(mapinfo)) {
            outdir <- normalizePath(path.expand(BTPARAM$registryargs$work.dir),
                                    winslash="/", mustWork=TRUE)
            files <- .map_file_names(funname, fingerprint, output, chunks,
                                     length(X))
        } else {
            outdir <- mapinfo$dir
            files <- mapinfo$files
        }
        paths <- file.path(outdir, files)
    }
    mapinfo <- list(FUN=funname, output=output, fingerprint=fingerprint,
                    chunks=chunks, files=files, dir=outdir)
    if (output != "object")
        .write_map_manifest(mapinfo, totalInputDim,
                            mustNotExist=is.null(MAPREDO))

    idx <- seq_along(X)
    res <- vector("list", length(X))
    if (!is.null(MAPREDO)) {
        res <- MAPREDO
        if (output == "object")
            idx <- which(.map_failed(MAPREDO))
        else { ## the results on disk tell which chunks are missing
            done <- .valid_map_results(paths)
            res[done] <- as.list(paths[done])
            idx <- which(!done)
        }
        if (length(idx) == 0) {
            if (verbose)
                cli_alert_info(paste("No failed chunks in {.arg MAPREDO},",
                                     "nothing to resubmit."))
            attributes(res) <- list(totalInputDim=totalInputDim,
                                    mapInfo=mapinfo)
            return(res)
        }
        if (verbose)
            cli_alert_info(paste("Resubmitting {length(idx)} failed chunk{?s}",
                                 "out of {length(X)}."))
    }

    if (output != "object") ## each worker gets the name of its output file
        X <- lapply(seq_along(X), function(i)
                        structure(list(chunk=X[[i]], fname=paths[i]),
                                  class="gsvaMapChunk"))

    ## a registry left on disk by a call whose R session ended prevents
    ## starting a new one in the same directory
    if (nworkers > 1) {
        regdir <- .free_registry_dir(BTPARAM, verbose)
        if (!is.null(regdir))
            on.exit(BTPARAM$registryargs$file.dir <- regdir, add=TRUE)
    }

    if (clr) {
        res <- list(.map_rownorm_clr(inputData, X, BTPARAM, ncpus, maxmem,
                                     verbose))
        mapinfo$chunks <- data.frame(first=1L, last=totalInputDim[2])
        attributes(res) <- list(totalInputDim=totalInputDim, mapInfo=mapinfo)
        return(res)
    }

    res[idx] <- .map_chunks(X[idx], BTPARAM,
                            c(list(WRAPPED_FUN=FUN, output=output,
                                   ncpus=ncpus, maxmem=maxmem), funargs),
                            paths[idx], outdir)
    attributes(res) <- list(totalInputDim=totalInputDim, mapInfo=mapinfo)

    failed <- .map_failed(res)
    if (any(failed)) {
        nfailed <- sum(failed)
        ## chunks not run because an earlier chunk of the same job failed,
        ## when 'BTPARAM' has stop.on.error=TRUE; the first error is taken
        ## from a chunk that was run, if any, because batchtools does not
        ## assign consecutive chunks to the same job
        unevaluated <- vapply(res, inherits, logical(1),
                              what="unevaluated_error")
        firsterr <- which(failed & !unevaluated)[1]
        if (is.na(firsterr))
            firsterr <- which(failed)[1]
        firsterr <- conditionMessage(res[[firsterr]])
        nuneval <- sum(unevaluated)
        redo <- "this result"
        if (output != "object")
            redo <- paste("this result, or the directory", outdir)
        msg <- c("!"="{nfailed} out of {length(res)} chunk{?s} failed.",
                 "i"="First error: {firsterr}")
        if (nuneval > 0)
            msg <- c(msg,
                     "i"=paste("{nuneval} of them {?was/were} not run because",
                               "an earlier chunk of the same job failed and",
                               "{.arg BTPARAM} has stop.on.error=TRUE; set",
                               "it to FALSE to run every chunk."))
        msg <- c(msg,
                 "i"=paste("Resubmit only the failed chunks by calling",
                           "{.fn gsvaMap} again with the same {.arg FUN}",
                           "and {.arg inputData}, and {redo} in",
                           "{.arg MAPREDO}."))
        cli_warn(msg)
    }

    return(res)
}

#' @importFrom cli cli_abort
#' @importFrom BiocGenerics rbind cbind
#' @rdname map-reduce
#' @export gsvaReduce
gsvaReduce <- function(mapOutput, verbose=TRUE) {
    if (!is.list(mapOutput))
        cli_abort(c("x"="argument 'mapOutput' must be a list."))

    failed <- .map_failed(mapOutput)
    if (any(failed)) {
        nfailed <- sum(failed)
        cli_abort(c("x"=paste("{nfailed} out of {length(mapOutput)}",
                              "chunk{?s} in {.arg mapOutput} failed."),
                    "i"=paste("Resubmit them by calling {.fn gsvaMap} with",
                              "{.arg MAPREDO} set to {.arg mapOutput}.")))
    }

    ## chunks may store their values in different ways, e.g., some in main
    ## memory and others on disk, depending on the memory available to each
    ## of them, see .harmonize_storage(), but must have the same container
    cls <- unique(lapply(mapOutput, .container_class))
    if (length(cls) > 1)
        cli_abort(c("x"="All inputs must be of the same class."))

    totalInputDim <- attributes(mapOutput)$totalInputDim
    if (is.null(totalInputDim))
        cli_abort(c("x"=paste("The input list argument in 'mapOutput' must",
                              "contain the attribute 'totalInputDim'.")))

    if (is.character(mapOutput[[1]]))
        mapOutput <- lapply(mapOutput, .load_gsva_path, assay="auto",
                            argname="mapOutput", verbose=FALSE)

    param <- .pull_param(mapOutput[[1]])
    nrmdata <- .pull_nonrestrict_metadata(mapOutput[[1]])
    rmdata <- .pull_restrict_metadata_list(mapOutput)
    ord <- .check_and_order_restrict_metadata(rmdata, totalInputDim)
    mapOutput <- .harmonize_storage(.strip_metadata(mapOutput))

    if (is.null(rmdata[[1]]$whdim))
        cli_abort(c("x"=paste("The input list argument in 'mapOutput' must",
                              "contain the 'restrict' metadata with the",
                              "element 'whdim'.")))

    bfun <- "rbind"
    if (rmdata[[1]]$whdim == 2)
        bfun <- .cbind_chunks_fun(mapOutput[[1]])
    else
        mapOutput <- .share_col_data(mapOutput, ord[1])
    res <- do.call(bfun, mapOutput[ord])
    res <- .add_metadata(res, param, nrmdata)

    ## the rows removed by the normalization of rows, 'rem', are those of
    ## each chunk of rows, while chunks of columns, such as the single one of
    ## the CLR, see .map_rownorm_clr(), keep all columns
    whdim <- rmdata[[1]]$whdim
    rem <- vapply(rmdata, function(x) x$rem, numeric(1))
    if (whdim == 2)
        rem <- 0
    if (dim(res)[whdim] + sum(rem) != totalInputDim[whdim])
        cli_abort(c("x"=paste("The combined output object does not match the",
                              "expected dimensions of the input data.")))

    return(res)
}

#' @importFrom BiocParallel BatchtoolsParam batchtoolsRegistryargs
#' @importFrom cli cli_alert_warning cli_abort
#' @rdname map-reduce
#' @export gsvaBatchtoolsSlurmParam
gsvaBatchtoolsSlurmParam <- function(dir="GSVAOUTPUT", partition,
                                     walltime=NULL, nodes=2, ncpus_per_task=2,
                                     mem="10G", arrayjobs=FALSE,
                                     template=system.file("templates",
                                                          "slurm-gsva.tmpl",
                                                          package="GSVA"),
                                     gres=NULL) { # nocov start

    if (dir.exists(dir))
        cli_alert_warning("The directory {dir} already exists.")
    else
        dir.create(dir, recursive=TRUE)

    dir <- normalizePath(dir, winslash="/", mustWork=TRUE)

    if (missing(partition) || is.null(partition) || !is.character(partition))
        cli_abort(c("x"=paste("You must provide a valid partition name",
                              "for the Slurm cluster.")))

    walltime <- .slurm_walltime(walltime)

    if (!is.logical(arrayjobs) || length(arrayjobs) != 1 || is.na(arrayjobs))
        cli_abort(c("x"="'arrayjobs' must be either TRUE or FALSE."))

    if (!.isCharLength1(template) || !file.exists(template))
        cli_abort(c("x"=paste("'template' must be the path to an existing",
                              "template file of Slurm job scripts.")))

    if (!is.null(gres) && !.isCharLength1(gres))
        cli_abort(c("x"=paste("'gres' must be either NULL or a character",
                              "string with the generic resources of each",
                              "job, e.g., \"gpu:1\".")))

    ## e.g., the output of gsvaJobMemory(), of class gsvaJobMemory
    mem <- as.character(mem)
    .check_job_mem(ncpus_per_task, .memtext2bytes(mem))

    ## automatically created HDF5 datasets should be stored in a filesystem
    ## path that is reachable by all compute nodes, instead of the default
    ## tempdir() path, which is local to each compute node. this also means
    ## that, at least by now, the user must manually delete those HDF5 files
    ## after the GSVA calculations are finished. jobs saving their results to
    ## files, with gsvaMap(output="HDF5") or "Parquet", create them instead in
    ## a directory of their own, see MAP_FUN_WRAPPER()
    con <- file(file.path(dir, "gsvainit.R"))
    hdf5_dump_dir <- file.path(dir, "HDF5Array_dump")
    writeLines(c("library(HDF5Array)",
                 sprintf("setHDF5DumpDir(\"%s\")", hdf5_dump_dir)),
               con)
    close(con)

    registryargs <- batchtoolsRegistryargs(file.dir=file.path(dir, "registry"),
                                           work.dir=dir, packages="GSVA",
                                           source="gsvainit.R",
                                           conf.file=.write_batchtools_conf(dir))

    resources <- list(ncpus=ncpus_per_task, partition=partition, memory=mem)
    if (!is.null(walltime))
        resources$walltime <- walltime
    if (!is.null(gres))
        resources$gres <- gres
    ## each of the 'nodes' jobs of BiocParallel is an array job whose tasks
    ## run one at a time, so that at most 'nodes' tasks run at the same time
    if (arrayjobs)
        resources <- c(resources, list(chunks.as.arrayjobs=TRUE,
                                       array.throttle=1L))

    BTPARAM <- BatchtoolsParam(workers=nodes, cluster="slurm",
                               jobname="gsva", resources=resources,
                               registryargs=registryargs, template=template,
                               stop.on.error=FALSE, log=TRUE, logdir=dir)
    return(BTPARAM)
} # nocov end


## private functions

## batchtools checks the state of the jobs at intervals growing up to two
## minutes, and considers that a job without results has ended only after not
## finding it in the queue in more than three consecutive checks, which can
## delay by several minutes noticing the end of jobs killed by the workload
## manager, and by up to the interval the end of the other jobs, i.e., of each
## step of GSVA. write in 'dir' a batchtools configuration file that caps that
## interval to 10 seconds, after loading the batchtools configuration file of
## the user, if any, which batchtools does not load anymore when a registry is
## given a configuration file, and keeping the interval set in it, if any. its
## name differs from 'batchtools.conf.R' because findConfFile() would find it
## when 'dir' is the working directory. returns the path to that file
.write_batchtools_conf <- function(dir) {
    conffile <- file.path(dir, "gsvabatchtools.conf.R")
    writeLines(c("## written by GSVA::gsvaBatchtoolsSlurmParam()",
                 ".userconf <- batchtools::findConfFile()",
                 "if (!is.na(.userconf))",
                 "    sys.source(.userconf, envir=environment(), keep.source=FALSE)",
                 "rm(.userconf)",
                 "if (!exists(\"sleep\", inherits=FALSE))",
                 "    sleep <- function(i) min(5 + 2 * i, 10)"),
               conffile)

    conffile
}

## time limit of the jobs sent to Slurm given in the 'walltime' argument of
## gsvaBatchtoolsSlurmParam(), as in the '--time' option of 'sbatch': NULL,
## for no time limit, a number of minutes, or a character string with one of
## the formats "M", "M:S", "H:M:S", "D-H", "D-H:M" and "D-H:M:S", whose fields
## are not bounded, as in Slurm, or "UNLIMITED" (or "INFINITE"). returns NULL,
## the number of seconds, as given to the templates of batchtools, or
## "UNLIMITED". the number of minutes, rounded up, must fit in an integer,
## because the template of GSVA writes it as such
#' @importFrom cli cli_abort
.slurm_walltime <- function(walltime) {
    if (is.null(walltime))
        return(NULL)

    fmts <- paste("a number of minutes, or a character string with one of",
                  "the formats \"M\", \"M:S\", \"H:M:S\", \"D-H\",",
                  "\"D-H:M\" and \"D-H:M:S\", or \"UNLIMITED\"")
    secs <- NA_real_
    if (is.numeric(walltime) && length(walltime) == 1 &&
        is.finite(walltime) && walltime == round(walltime))
        secs <- walltime * 60
    else if (is.character(walltime) && length(walltime) == 1 &&
             !is.na(walltime)) {
        w <- trimws(walltime)
        if (toupper(w) %in% c("UNLIMITED", "INFINITE"))
            return("UNLIMITED")
        m <- regmatches(w, regexec(paste0("^(?:([0-9]+)-)?([0-9]+)",
                                          "(?::([0-9]+))?(?::([0-9]+))?$"),
                                   w, perl=TRUE))[[1]]
        if (length(m) > 0) {
            f <- as.numeric(m[-1]) ## days, then up to three fields
            f[is.na(f)] <- 0
            nf <- sum(nzchar(m[3:5]))
            if (nzchar(m[2])) ## days-hours[:minutes[:seconds]]
                secs <- sum(f * c(86400, 3600, 60, 1))
            else ## minutes[:seconds] or hours:minutes:seconds
                secs <- sum(f[2:(1 + nf)] *
                            list(60, c(60, 1), c(3600, 60, 1))[[nf]])
        }
    }
    maxmins <- .Machine$integer.max
    if (is.na(secs) || secs < 1 || ceiling(secs / 60) > maxmins)
        cli_abort(c("x"=paste0("'walltime' must be either NULL, ", fmts,
                               ", as in the --time option of sbatch, with ",
                               "a time limit of at least one second and at ",
                               "most {maxmins} minutes.")))

    secs
}

## number of parallel workers of the R process of each job of gsvaMap() using
## 'ncpus' CPU cores, see MAP_FUN_WRAPPER(), on a chunk with dimensions 'dims',
## see .n_par_workers(); when 'dims' is not given, such as with a list input,
## calculations are assumed to be parallelized
.map_job_workers <- function(ncpus, dims=NULL) {
    if (ncpus <= 1 || (!is.null(dims) && (dims[1] <= 100 || dims[2] <= 100)))
        return(0L)

    as.integer(ncpus)
}

## parallel back-end of the R process of each job of gsvaMap() using 'ncpus'
## CPU cores, see MAP_FUN_WRAPPER()
.map_job_backend <- function(ncpus) {
    if (ncpus <= 1)
        return(SerialParam())

    if (.Platform$OS.type == "unix")
        return(MulticoreParam(workers=as.integer(ncpus)))

    SnowParam(workers=as.integer(ncpus))
}

## device of the jobs of gsvaMap() calculating the GSVA scores, from its
## argument 'device' and the cluster of BTPARAM. the jobs of the "multicore"
## cluster are processes forked from this R session, which cannot use the GPU
## once this session has initialized CUDA, see .gsva_cuda_state(), so that
## device="gpu" gives an error before sending any job; the jobs of the other
## clusters are new R processes, or this R session with the "interactive"
## cluster, and a job that cannot use the GPU gives an error, see
## .check_gpu_device()
#' @importFrom cli cli_abort
.map_device <- function(device, BTPARAM) {
    if (device == "gpu" && BTPARAM$cluster == "multicore")
        cli_abort(c("x"=paste("{.arg device}=\"gpu\" cannot be used with",
                              "the \"multicore\" cluster of {.arg BTPARAM},",
                              "whose jobs are processes forked from this R",
                              "session, which cannot use the GPU once this",
                              "session has used it."),
                    "i"=paste("Use a {.cls BatchtoolsParam} object with",
                              "another cluster, such as \"socket\" or",
                              "\"slurm\", or {.arg device}=\"cpu\".")))

    device
}

## the jobs of gsvaMap() using the GPU, those of FUN=gsvaColScores with
## device="gpu" ('usegpu'), should request it from Slurm, through the 'gres'
## element of the resources of BTPARAM, see gsvaBatchtoolsSlurmParam(), which
## gives a warning when it is missing, although the template of the job
## scripts or the partition may still request the GPU; the other jobs should
## not reserve generic resources, such as GPUs, which they do not use
#' @importFrom cli cli_alert_info cli_warn
.check_map_gres <- function(usegpu, BTPARAM, verbose) {
    gres <- BTPARAM$resources$gres
    if (usegpu && BTPARAM$cluster == "slurm" && is.null(gres))
        cli_warn(c("!"=paste("The jobs calculate the scores on the GPU",
                             "with {.arg device}=\"gpu\", but {.arg BTPARAM}",
                             "does not request it from Slurm."),
                   "i"=paste("Unless the template of the job scripts or the",
                             "partition requests it, use the {.arg gres}",
                             "argument of {.fn gsvaBatchtoolsSlurmParam},",
                             "e.g., gres=\"gpu:1\".")))
    else if (!usegpu && !is.null(gres) && verbose)
        cli_alert_info(paste("The jobs request the generic resources",
                             "gres=\"{gres}\", but only those calculating",
                             "the scores with {.arg device}=\"gpu\" use a",
                             "GPU."))
}

## warn, when creating the parameters of jobs with 'ncpus' CPU cores and 'mem'
## bytes of memory each, that the R process of a job and its parallel workers
## may not fit in 'mem', see .worker_mem(), where each R process is a new one,
## unless the option
## 'GSVA.check_memory=FALSE' is set
#' @importFrom cli cli_warn
#' @importFrom memuse mu
.check_job_mem <- function(ncpus, mem) {
    if (!getOption("GSVA.check_memory", TRUE))
        return(invisible(FALSE))

    nworkers <- .map_job_workers(ncpus)
    need <- (1 + nworkers) * .worker_mem(session=FALSE)
    if (need <= mem)
        return(invisible(FALSE))

    needtxt <- as.character(mu(need))
    memtxt <- as.character(mu(mem))
    cli_warn(c("!"=paste("Each job may run GSVA in one R process with",
                         "{nworkers} parallel worker{?s}, which take about",
                         "{needtxt} by themselves, more than the {memtxt} of",
                         "memory of each job."),
               "i"=paste("Consider using fewer CPU cores per job",
                         "({.arg ncpus_per_task}), or more memory per job",
                         "({.arg mem}).")))

    invisible(TRUE)
}

## the input data 'x' of gsvaMap(), a parameter object or a container of
## expression data, keeping only the assay 'assay' used by the step when the
## container is a SummarizedExperiment object, as the steps do in their
## output with 'dropExistingAssays=TRUE', so that the jobs do not receive
## the other assays. this modifies a copy of the container, without changing
## the input data of the caller, and its matrices are shared, not copied. an
## ExpressionSet object, whose assay data may be stored in an environment, is
## kept as is, and the memory of its other assays is counted, see
## .map_container_mem()
#' @importMethodsFrom SummarizedExperiment assays "assays<-" assayNames
.keep_used_assay <- function(x, assay) {
    if (is(x, "GsvaMethodParam")) {
        x@exprData <- .keep_used_assay(x@exprData, assay)
        return(x)
    }
    if (is(x, "SummarizedExperiment") && assay %in% assayNames(x) &&
        length(assayNames(x)) > 1)
        assays(x, withDimnames=FALSE) <- assays(x, withDimnames=FALSE)[assay]

    x
}

## memory in bytes that the input data 'x' of gsvaMap(), a parameter object
## or a container of expression data, takes in main memory in each job, see
## .container_held_mem()
.map_container_mem <- function(x, assay) {
    if (is(x, "GsvaMethodParam"))
        return(.input_held_mem(x))

    .container_held_mem(x, assay)
}

## memory factors of the step 'funname' of gsvaMap() on the input data
## 'inputData', whose matrix 'X' is processed, see .step_mem_factors(), and
## whether the step gives a dense output from a sparse input ('densify'), as
## the classical algorithm of GSVA normalizing rows of sparse data does, see
## gsvaRowNorm(), where the copy of the sparse input by the workers forked in
## each job depends on the input itself, see .step_mem_factors(); the same
## factors size the chunks of the jobs and check their memory, see
## .check_map_mem()
#' @importFrom S4Arrays is_sparse
.map_step_factors <- function(funname, inputData, X) {
    step <- c(gsvaRowNorm="rownorm", gsvaColRanks="colranks",
              gsvaColScores="scores")[[funname]]
    ngs <- 0
    if (funname == "gsvaColScores")
        ngs <- tryCatch(length(get_geneSets(.pull_param(inputData))),
                        error=function(e) 0)
    rownorm <- funname == "gsvaRowNorm" && is(inputData, "gsvaParam")
    clr <- rownorm && .get_rowNorm(inputData) == "clr"
    densify <- rownorm && is_sparse(X) && !.get_sparse(inputData) &&
               .get_rowNorm(inputData) != "none"
    mf <- .step_mem_factors(step, X, ngs=ngs, sparse=is_sparse(X) && !densify,
                            clr=clr, insparse=is_sparse(X))
    if (densify && clr) ## dense CLR, see gsvaRowNorm()
        mf$assembly <- 2

    c(mf, densify=densify)
}

## fraction of nonzero values of the matrix 'X' of the assay 'assay' of the
## input data 'inputData' of gsvaMap(), counted when 'X' is in main memory or
## binds seeds that store it, see .seeds_nzcount(), and otherwise estimated,
## see .estimate_nzcount(), or NA when 'X' is not sparse
#' @importFrom S4Arrays is_sparse
#' @importFrom SparseArray nzcount
.map_density <- function(inputData, assay, X) {
    if (!is_sparse(X))
        return(NA_real_)
    nzc <- if (is(X, "DelayedArray")) .seeds_nzcount(X)
           else as.numeric(nzcount(X))
    ## a parameter object records the number of nonzero values of its assay,
    ## which its constructor may have estimated from a sample of its blocks
    if (is.na(nzc) && is(inputData, "GsvaMethodParam") &&
        identical(assay, get_assay(inputData)))
        nzc <- nzcount(inputData)
    if (is.na(nzc))
        nzc <- .estimate_nzcount(get_exprData(inputData), assay, FALSE)

    min(1, nzc / max(1, prod(as.numeric(dim(X)))))
}

## CLR row normalization of the input data of the parameter object 'param' by
## gsvaMap(), as gsvaRowNorm() does: the jobs of 'BTPARAM' calculate the
## statistics of the rows of the chunks of columns in 'X', a list of IRanges
## objects, see .map_clr_stats(), and the division of each row by its
## geometric mean is a delayed operation on the input data, as gsvaRowNorm()
## does on input stored on disk, see .rownorm_clr(), which is realized when
## the next step, e.g., gsvaMap() with FUN=gsvaColRanks, reads the input data
## by chunks of columns. the result is a single chunk, of all columns, which
## stores no values of its own and needs the input data to remain in place
#' @importFrom DelayedArray DelayedArray
#' @importFrom cli cli_alert_info
.map_rownorm_clr <- function(param, X, BTPARAM, ncpus, maxmem, verbose) {
    clrstats <- .map_clr_stats(param, X, BTPARAM, ncpus, maxmem, verbose)

    exprData <- get_exprData(param)
    dataMatrix <- unwrapData(exprData, get_assay(param))
    if (!is(dataMatrix, "DelayedArray"))
        dataMatrix <- DelayedArray(dataMatrix)
    keep <- clrstats$keep
    if (!all(keep))
        dataMatrix <- dataMatrix[keep, , drop=FALSE]
    if (verbose)
        cli_alert_info("Normalizing rows with a delayed division")
    gsvarnorm <- dataMatrix / clrstats$gmeans

    wrapData(exprData, gsvarnorm, param, "gsvarnorm", first=1,
             last=ncol(gsvarnorm), rem=sum(!keep), whdim=2,
             dropAssays=TRUE)
}

## statistics of the rows of the input data of the parameter object 'param'
## that the CLR row normalization needs, see .map_rownorm_clr(): the rows kept
## by the filtering of rows ('keep'), as gsvaRowNorm() does, and the geometric
## mean of each of them across all columns ('gmeans'). the statistics of the
## rows of each chunk of columns in 'X', a list of IRanges objects, are
## calculated by the jobs of 'BTPARAM', which read their chunk once, and
## accumulated here
#' @importFrom cli cli_abort cli_alert_info cli_alert_warning
.map_clr_stats <- function(param, X, BTPARAM, ncpus, maxmem, verbose) {
    if (verbose)
        cli_alert_info(paste("Calculating the statistics of the rows in",
                             "{length(X)} chunk{?s} of columns"))
    res <- .map_chunks(X, BTPARAM,
                       list(WRAPPED_FUN=.map_rowstats_chunk, output="object",
                            ncpus=ncpus, maxmem=maxmem, param=param))
    failed <- .map_failed(res)
    if (any(failed)) {
        firsterr <- conditionMessage(res[[which(failed)[1]]])
        cli_abort(c("x"=paste("{sum(failed)} out of {length(res)} chunk{?s}",
                              "failed calculating the statistics of the rows",
                              "for the CLR."),
                    "i"="First error: {firsterr}"))
    }
    rowstats <- Reduce(.combine_rowstats, res)

    ncolX <- ncol(unwrapData(get_exprData(param), get_assay(param)))
    keep <- rep(TRUE, nrow(rowstats))
    if (.get_filterRows(param))
        keep <- !.filter_rows_mask(rowstats, ncolX, rowNorm="clr",
                                   verbose=verbose)
    else if (verbose)
        cli_alert_warning(paste("Skipping filtering of constant rows",
                                "(filterRows=FALSE)"))
    gmeans <- .clr_gmeans(rowstats[keep, , drop=FALSE], ncolX,
                          sparse=.get_sparse(param), any_na=anyNA(param),
                          na_use=.get_NAuse(param))

    list(keep=keep, gmeans=gmeans)
}

## statistics of the rows of the columns 'first' to 'last' of the input data
## of the parameter object 'param', for a job of gsvaMap(), see
## .map_clr_stats()
.map_rowstats_chunk <- function(param, first, last, verbose=FALSE,
                                BPPARAM=NULL, maxmem=Inf) {
    X <- unwrapData(get_exprData(param), get_assay(param))
    X <- X[, seq.int(first, last), drop=FALSE]
    BPPARAM <- .check_open_parallelism(X, BPPARAM, minparrows=100,
                                       minparcols=100, verbose)

    .rowStats(X, logsums=TRUE, verbose=verbose, BPPARAM=BPPARAM,
              maxmem=maxmem)
}

## chunks of the matrix 'Xd' of the assay 'assay' of the input data
## 'inputData' that the jobs of gsvaMap() process in the step 'funname',
## as a grid of blocks, with 'nworkers' jobs at the same time and 'maxmem'
## bytes of memory each. each job has its own memory 'maxmem', not shared with
## the other jobs, and its chunk takes the memory of the step, see
## .map_step_factors(), besides the memory of the rest of the input data that
## each job receives, see .check_map_mem(); sparse data read from disk take it
## by their sparse size, from the fraction 'density' of their nonzero values,
## see .ondisk_mem_factors(). the chunks of the row normalization through
## ECDFs are blocks of rows, and otherwise of columns, where the jobs
## calculating the statistics of the rows for the CLR ('clr=TRUE') take whole
## chunks of the input data on disk, instead of narrower chunks of columns,
## which would be read and decompressed by several jobs, and process them in
## bands of rows that fit in their memory, see .rowStats(), whose height the
## grid gives in its attribute "nrowband". the chunks are not limited to the
## number of values of the blocks that makes calculations faster, which
## would only submit more jobs, while each job processes its chunk in blocks
## limited that way, see .units_per_block(). the memory taken by the assays
## of the input data in main memory is 'container', see .map_container_mem()
.map_grid <- function(funname, inputData, assay, Xd, nworkers, maxmem, clr,
                      density=NULL,
                      container=.map_container_mem(inputData, assay)) {
    gridsizefun <- .colgridsize
    if (funname == "gsvaRowNorm")
        gridsizefun <- if (clr) function(...) .colgridsize(..., rowbands=TRUE)
                       else .rowgridsize
    mf <- .ondisk_mem_factors(.map_step_factors(funname, inputData, Xd), Xd,
                              density)

    gridsizefun(Xd, nworkers, maxmem, mf$workfactor, mf$outfactor,
                mf$outextra, workermem=0, dense=mf$densify,
                heldmem=max(0, container - .inmem_size(Xd)), sharedmem=FALSE,
                capvalues=FALSE)
}

## check, before gsvaMap() submits any job, the memory required by the step
## 'funname' in each job, on the input data 'inputData', of which each job
## processes a chunk of at most 'chunkwidth' rows (whdim=1) or columns
## (whdim=2), using 'ncpus' CPU cores and 'maxmem' bytes of memory, see
## .map_job_need(). it gives an error when the R process of each job and its
## parallel workers do not fit in 'maxmem', because such jobs would be killed
## by the workload manager, and otherwise it warns when the memory estimated
## for the step exceeds 'maxmem', see .check_mem_need(). for a list input,
## whose chunks are not loaded to know their size, only the former is checked.
## the fraction of nonzero values of sparse input data is given in 'density',
## or computed when NULL, see .map_density(), and the matrix of the assay
## 'assay' of 'inputData' is given in 'X', or obtained from 'inputData' when
## NULL, since gsvaMap() has already obtained both to size the chunks. it is
## skipped with the option 'GSVA.check_memory=FALSE'
#' @importFrom cli cli_abort
#' @importFrom memuse mu
.check_map_mem <- function(funname, inputData, assay, whdim, chunkwidth, ncpus,
                           maxmem, density=NULL, X=NULL) {
    if (!getOption("GSVA.check_memory", TRUE) || !is.finite(maxmem))
        return(invisible(FALSE))

    hint <- paste("Consider using fewer CPU cores per job, or more memory per",
                  "job, e.g., with the arguments {.arg ncpus_per_task} and",
                  "{.arg mem} of {.fn gsvaBatchtoolsSlurmParam}, see also",
                  "{.fn gsvaJobMemory}.")
    need <- .map_job_need(funname, inputData, assay, whdim, chunkwidth, ncpus,
                          maxmem, density, X)
    nworkers <- attr(need, "nworkers")
    baseline <- attr(need, "baseline")
    if (baseline > maxmem) {
        bltxt <- as.character(mu(baseline))
        mmtxt <- as.character(mu(maxmem))
        cli_abort(c("x"=paste("Each job would run GSVA in one R process with",
                              "{nworkers} parallel worker{?s}, which take",
                              "about {bltxt} by themselves, more than the",
                              "{mmtxt} of memory of each job."),
                    "i"=hint))
    }
    if (is.na(need))
        return(invisible(FALSE))

    .check_mem_need(need, maxmem, nworkers, hint=hint,
                    permem=attr(need, "permem"), forked=attr(need, "forked"),
                    forkedmem=attr(need, "workermem"))
}

## memory in bytes required by the step 'funname' of gsvaMap() in each job, on
## the input data 'inputData', of which each job processes a chunk of at most
## 'chunkwidth' rows (whdim=1) or columns (whdim=2), using 'ncpus' CPU cores
## and 'maxmem' bytes of memory, which decide whether the job holds its chunk
## in main memory, see .step_mem_need(); NA for a list input, whose chunks are
## not loaded to know their size. its attributes give the number of parallel
## workers of each job ("nworkers"), the memory of its R process and of each of
## its workers by themselves ("permem", "workermem"), whether they are forked
## from it ("forked"), and the memory that they take together ("baseline").
## the fraction of nonzero values of sparse input data is given in 'density',
## or computed when NULL, see .map_density(), the matrix of the assay 'assay'
## of 'inputData' in 'X', or obtained from 'inputData' when NULL, and the
## memory that the assays of the input data take in main memory in each job in
## 'container', see .map_container_mem()
#' @importFrom BiocGenerics type
#' @importFrom S4Arrays is_sparse
.map_job_need <- function(funname, inputData, assay, whdim, chunkwidth, ncpus,
                          maxmem, density=NULL, X=NULL, container=NULL) {
    dims <- NULL
    if (is.list(inputData))
        X <- NULL
    else {
        if (is.null(X))
            X <- unwrapData(get_exprData(inputData), assay)
        dims <- dim(X)
        dims[whdim] <- chunkwidth
    }
    nworkers <- .map_job_workers(ncpus, dims)
    ## the R process of each job is a new one, which does not take the memory
    ## of this one, see .worker_mem()
    permem <- .worker_mem(session=FALSE)
    ## the workers of each job are forked from its R process on Unix-like
    ## systems, see .map_job_backend()
    forked <- .Platform$OS.type == "unix"
    need <- structure(NA_real_, nworkers=nworkers, permem=permem,
                      workermem=permem, forked=forked,
                      baseline=(1 + nworkers) * permem)
    if (is.null(X))
        return(need)

    ## memory of the step on the largest chunk, of size 'insize' in memory
    sparse <- is_sparse(X)
    eltbytes <- if (type(X) == "integer") 4 else 8
    insize <- prod(as.numeric(dims)) * eltbytes
    if (sparse) {
        if (is.null(density))
            density <- .map_density(inputData, assay, X)
        insize <- density * prod(as.numeric(dims)) * (eltbytes + 4)
    }
    mf <- .map_step_factors(funname, inputData, X)
    ## each job receives the whole input data, whose assays in main memory
    ## remain allocated while it processes its chunk, see .step_held_input()
    if (is.null(container))
        container <- .map_container_mem(inputData, assay)
    held <- .step_held_input(X, dims, whdim, FALSE, container)
    inmemory <- .step_data_mem(dims, whdim, insize, eltbytes, sparse, TRUE,
                               mf, held, densify=mf$densify) <=
                .mem_fraction_R() * maxmem
    held <- .step_held_input(X, dims, whdim, !inmemory, container)
    stepneed <- .step_mem_need(dims, insize, whdim, eltbytes, sparse,
                               inmemory, mf, nworkers, held,
                               densify=mf$densify, permem=permem,
                               forked=forked)

    structure(as.vector(stepneed), nworkers=nworkers, permem=permem,
              workermem=attr(stepneed, "workermem"), forked=forked,
              baseline=(1 + nworkers) * permem)
}

#' @importFrom BiocParallel SerialParam MulticoreParam SnowParam
#' @importFrom IRanges IRanges start end
#' @importFrom HDF5Array getHDF5DumpDir setHDF5DumpDir
MAP_FUN_WRAPPER <- function(X, WRAPPED_FUN, output, ncpus, maxmem, ...) {
    fname <- NULL
    if (is(X, "gsvaMapChunk")) { ## output is saved to the file 'fname'
        fname <- X$fname
        X <- X$chunk
        ## completed by another job, such as one left running by a call to
        ## gsvaMap() whose R session ended; a file that is not a result is
        ## replaced by the one of this job
        if (.valid_map_result(fname, output))
            return(fname)
    }
    if (output != "object") {
        ## the HDF5 datasets created by this job, such as those of its
        ## result, are only read by this job, which saves a copy of its result
        ## to the file 'fname', see below, so they are created in a directory
        ## of its own, under tempdir(), usually local to the compute node,
        ## instead of the one shared by the jobs, see
        ## gsvaBatchtoolsSlurmParam(), and removed when the job ends
        olddumpdir <- getHDF5DumpDir()
        jobdumpdir <- tempfile("HDF5Array_dump")
        setHDF5DumpDir(jobdumpdir)
        on.exit({
            setHDF5DumpDir(olddumpdir)
            unlink(jobdumpdir, recursive=TRUE)
        }, add=TRUE)
    }
    rng <- X
    res <- whdim <- NULL
    parallelbackend <- .map_job_backend(ncpus)

    if (is(X, "IRanges")) { ## input is splitted in chunks
        args <- list(...)
        ## the row-normalized values and the ranks given by gsvaReduce(), in
        ## files saved by the jobs of the previous step, of which the chunk
        ## of columns of this job only reads a few, see .drop_unread_seeds()
        if (identical(WRAPPED_FUN, gsvaColRanks) ||
            identical(WRAPPED_FUN, gsvaColScores))
            for (a in intersect(names(args),
                                c("rowNormExprData", "rankExprData")))
                args[[a]] <- .drop_unread_seeds(args[[a]], start(rng),
                                                end(rng))
        res <- do.call(WRAPPED_FUN, c(args, list(first=start(rng),
                                                 last=end(rng),
                                                 verbose=FALSE,
                                                 BPPARAM=parallelbackend,
                                                 maxmem=maxmem)))
    } else {                ## input was already splitted in chunks
        rem <- 0
        if (is(X, "SummarizedExperiment")) {
            if (is.null(metadata(X)$restrict))
                cli_abort(c("x"=paste("Input object must contain 'restrict'",
                                      "metadata with chunk boundaries.")))
            rng <- IRanges(start=metadata(X)$restrict$first,
                           end=metadata(X)$restrict$last)
            rem <- metadata(X)$restrict$rem
            whdim <- metadata(X)$restrict$whdim
        } else if (is(X, "GsvaExprData")) {
            if (is.null(attributes(X)$restrict))
                cli_abort(c("x"=paste("Input object must contain 'restrict'",
                                      "metadata with chunk boundaries.")))
            rng <- IRanges(start=attributes(X)$restrict$first,
                           end=attributes(X)$restrict$last)
            rem <- attributes(X)$restrict$rem
            whdim <- attributes(X)$restrict$whdim
        } ## if X is path WRAPPED_FUN loads object and metadata from disk

        res <- WRAPPED_FUN(X, ..., verbose=FALSE,
                           BPPARAM=parallelbackend,
                           maxmem=maxmem)

        if (is(X, "SummarizedExperiment")) {
            metadata(res)$restrict <- list(first=start(rng),
                                           last=end(rng),
                                           rem=rem,
                                           whdim=whdim)
        } else if (is(X, "GsvaExprData")) {
            attr(res, "restrict") <- list(first=start(rng),
                                          last=end(rng),
                                          rem=rem,
                                          whdim=whdim)
        } ## if X is a path, restrict metadata is in the loaded object
    }
    res <- .drop_chunk_col_data(res)
    if (output != "object") {
        ## save to a temporary name and rename it when complete, so that a
        ## job killed while saving does not leave a result that looks complete.
        ## the temporary name is unique to this job, because a job left
        ## running by a call to gsvaMap() whose R session ended may be saving
        ## the same chunk, whose file, if already saved, is replaced by the
        ## identical one of this job. when it cannot be replaced, e.g., on
        ## Windows while it is open, it is kept only if it is a result
        tmpname <- .unique_tmpname(fname)
        if (output == "HDF5")
            saveHDF5GSVA(res, tmpname)
        else
            saveParquetGSVA(res, tmpname)
        if (!.replace_file(tmpname, fname)) {
            unlink(tmpname)
            if (!.valid_map_result(fname, output))
                cli_abort(c("x"="cannot save results to {.file {fname}}."))
        }
        res <- fname
    }
    return(res)
}

## the input data 'x' of a job of gsvaMap() processing its columns from
## 'first' to 'last', a container of expression data or a matrix, whose
## matrices given by delayed operations binding several seeds by columns,
## such as the output of gsvaReduce() binding the files saved by the jobs of
## the previous step, keep only the seeds of those columns, see
## .drop_unread_seed(). reading any part of such a matrix, even of a few
## columns or of none, which DelayedArray does to find out the type of its
## values, reads each of its seeds, opening its file, which takes much
## longer on the file systems shared by the jobs on a cluster, e.g., about
## 650 times by the scores of a chunk of 20,000 columns of the ranks of
## 200,000 columns in 40 seeds of 5,000 columns, which took twice as long as
## with only its 4 seeds, as measured on a BeeGFS file system
.drop_unread_seeds <- function(x, first, last) {
    if (is(x, "SummarizedExperiment")) {
        for (i in seq_along(assays(x, withDimnames=FALSE)))
            assay(x, i, withDimnames=FALSE) <-
                .drop_unread_seeds(assay(x, i, withDimnames=FALSE), first,
                                   last)
        return(x)
    }
    if (!is(x, "DelayedArray") || length(dim(x)) != 2L)
        return(x)
    x@seed <- .drop_unread_seed(x@seed, first, last)

    x
}

## the seed or delayed operation 'x', whose seeds bound by columns that do
## not hold any of its columns from 'first' to 'last' are replaced by
## seeds without values, see GsvaUnreadSeed, keeping the dimensions, the
## dimnames, the type and the sparsity of 'x', through the delayed operations
## that keep its geometry, such as setting the dimnames or operating on each
## value, and the subsets of consecutive columns
#' @importClassesFrom DelayedArray DelayedAbind DelayedSubset DelayedUnaryIsoOp
.drop_unread_seed <- function(x, first, last) {
    ## the delayed operations on each value keep the geometry of their seed,
    ## including DelayedSetDimnames, a subclass of DelayedUnaryIsoOp, which
    ## wraps the binding of the files of the chunks given by gsvaReduce()
    if (is(x, "DelayedUnaryIsoOp")) {
        x@seed <- .drop_unread_seed(x@seed, first, last)
        return(x)
    }
    if (is(x, "DelayedSubset")) {
        idx <- x@index[[2L]]
        if (is.null(idx))
            x@seed <- .drop_unread_seed(x@seed, first, last)
        else if (all(diff(idx[seq(first, last, by=1)]) == 1L))
            x@seed <- .drop_unread_seed(x@seed, idx[first], idx[last])
        return(x)
    }
    if (!is(x, "DelayedAbind"))
        return(x)
    if (x@along == 1L) { ## each seed holds all the columns
        x@seeds <- lapply(x@seeds, .drop_unread_seed, first, last)
        return(x)
    }
    widths <- vapply(x@seeds, function(s) dim(s)[2L], integer(1))
    ends <- cumsum(widths)
    starts <- ends - widths + 1L
    for (i in seq_along(x@seeds)) {
        if (ends[i] < first || starts[i] > last)
            x@seeds[[i]] <- .GsvaUnreadSeed(x@seeds[[i]])
        else
            x@seeds[[i]] <- .drop_unread_seed(x@seeds[[i]],
                                              max(first, starts[i]) -
                                                  starts[i] + 1L,
                                              min(last, ends[i]) -
                                                  starts[i] + 1L)
    }

    x
}

#' `GsvaUnreadSeed` class
#'
#' Internal class of `DelayedArray` seeds used by the jobs of [`gsvaMap`] in
#' place of the seeds of their input that hold none of the columns that they
#' process. It is not intended to be used directly.
#'
#' @return `dim()` and `dimnames()` return the dimensions and the dimnames of
#' the seed that it replaces; `type()` its type; `is_sparse()` whether it is
#' sparse; and `extract_array()` and `extract_sparse_array()` an empty
#' array, when some dimension of the part to read is zero, and give an error
#' otherwise.
#'
#' @aliases GsvaUnreadSeed-class
#' @aliases dim,GsvaUnreadSeed-method
#' @aliases dimnames,GsvaUnreadSeed-method
#' @aliases type,GsvaUnreadSeed-method
#' @aliases is_sparse,GsvaUnreadSeed-method
#' @aliases extract_array,GsvaUnreadSeed-method
#' @aliases extract_sparse_array,GsvaUnreadSeed-method
#' @name GsvaUnreadSeed-class
#' @rdname GsvaUnreadSeed-class
#' @keywords internal
#'
#' @importClassesFrom S4Arrays Array
setClass("GsvaUnreadSeed",
         contains="Array",
         slots=c(dim="integer", dimnames="list", type="character",
                 sparse="logical"))

## a seed without values in place of the seed 'x', see GsvaUnreadSeed
#' @importFrom S4Arrays is_sparse
.GsvaUnreadSeed <- function(x) {
    dn <- dimnames(x)
    if (is.null(dn))
        dn <- vector("list", length(dim(x)))
    new("GsvaUnreadSeed", dim=dim(x), dimnames=dn, type=.seed_type(x),
        sparse=is_sparse(x))
}

## type of the values of the seed or delayed operation 'x', from the types of
## its seeds under the delayed operations that set the dimnames or bind
## seeds, for which type() reads each seed, see .drop_unread_seeds()
#' @importFrom BiocGenerics type
#' @importClassesFrom DelayedArray DelayedAbind DelayedSetDimnames
.seed_type <- function(x) {
    if (is(x, "DelayedSetDimnames"))
        return(.seed_type(x@seed))
    if (is(x, "DelayedAbind"))
        return(typeof(unlist(lapply(x@seeds, function(s)
                                        vector(.seed_type(s), 0L)))))
    type(x)
}

setMethod("dim", "GsvaUnreadSeed", function(x) x@dim)

setMethod("dimnames", "GsvaUnreadSeed", function(x) x@dimnames)

setMethod("type", "GsvaUnreadSeed", function(x) x@type)

setMethod("is_sparse", "GsvaUnreadSeed", function(x) x@sparse)

## the empty array of the part of 'x' selected by 'index', which has to be
## empty, since 'x' holds none of the values of the input data
#' @importFrom cli cli_abort
.extract_unread_seed <- function(x, index) {
    lens <- ifelse(vapply(index, is.null, logical(1)), x@dim,
                   lengths(index))
    if (all(lens > 0L))
        cli_abort(c("x"=paste("Internal error, reading values of the input",
                              "data out of the chunk of this job.")))
    array(vector(x@type, 0L), dim=lens)
}

#' @importFrom S4Arrays extract_array
setMethod("extract_array", "GsvaUnreadSeed", .extract_unread_seed)

#' @importFrom SparseArray extract_sparse_array
setMethod("extract_sparse_array", "GsvaUnreadSeed", function(x, index)
    as(.extract_unread_seed(x, index), "SVT_SparseArray"))

## whether the file 'fname' is a result of gsvaMap() saved in the format
## 'output', "HDF5" or "Parquet", given by default by the extension of its
## name, see .map_file_names(), which only checks the format of the file,
## because results are only written to their final name once complete
.valid_map_result <- function(fname,
                              output=if (grepl("\\.parquet$", fname))
                                         "Parquet" else "HDF5") {
    if (!file.exists(fname) || dir.exists(fname))
        return(FALSE)
    if (output == "HDF5")
        return(.is_gsva_h5_file(fname))

    .is_parquet_file(fname)
}

## whether each of the files in 'paths' is a result of gsvaMap(), see
## .valid_map_result()
.valid_map_results <- function(paths) {
    vapply(paths, .valid_map_result, logical(1), USE.NAMES=FALSE)
}

#' @importFrom S4Vectors metadata
.pull_nonrestrict_metadata <- function(x) {
    if (is(x, "SummarizedExperiment")) {
        nrmdata <- metadata(x)
        nrmdata$restrict <- NULL
    } else {
        nrmdata <- list()
        if (!is.null(attributes(x)$assay))
            nrmdata$assay <- attributes(x)$assay
        if (!is.null(attributes(x)$geneSets))
            nrmdata$geneSets <- attributes(x)$geneSets
        if (!is.null(attributes(x)$gsvaVersion))
            nrmdata$gsvaVersion <- attributes(x)$gsvaVersion
        if (!is.null(attributes(x)$ranksNrow))
            nrmdata$ranksNrow <- attributes(x)$ranksNrow
    }

    nrmdata
}

## the attributes of matrices are set with attr(), which, unlike
## attributes(), also sets them in S4 objects that are not vectors, such as
## SVT_SparseMatrix objects, e.g., from the CLR on sparse data, see
## .rownorm_clr()
#' @importFrom S4Vectors "metadata<-"
.add_metadata <- function(x, param, mdata) {
    if (is(x, "SummarizedExperiment")) {
        metadata(x) <- mdata
        metadata(x)$gsvaParam <- .gsvaParam_as_list(param)
    } else {
        for (nm in names(mdata))
            attr(x, nm) <- mdata[[nm]]
        attr(x, "gsvaParam") <- .gsvaParam_as_list(param)
    }

    return(x)
}

.pull_restrict_metadata <- function(x) {
    rmdt <- NULL
    if (is(x, "SummarizedExperiment")) {
        rmdt <- metadata(x)$restrict
    } else {
        rmdt <- attributes(x)$restrict
    }

    return(rmdt)
}

#' @importFrom cli cli_abort
.pull_restrict_metadata_list <- function(args) {
    rmdt <- NULL
    if (is(args[[1]], "SummarizedExperiment")) {
        rmdt <- lapply(args, function(x) {
        metadata(x)$restrict
        })
    } else {
	    rmdt <- lapply(args, function(x) {
            attributes(x)$restrict
        })
    }
    if (any(vapply(rmdt, is.null, logical(1))))
        cli_abort(c("x"=paste("Missing 'restrict' metadata in at least",
                              "one of the inputs.")))

    return(rmdt)
}

## class of the container of a chunk of the output of gsvaMap(), where all
## matrices, in main memory or on disk, dense or sparse, are matrix-like
.container_class <- function(x) {
    if (is.matrix(x) || is(x, "DelayedMatrix") || is(x, "SparseMatrix") ||
        is(x, "dgCMatrix"))
        return("matrix-like")
    class(x)
}

## make the chunks of the output of gsvaMap() in the list 'xs' store their
## values in the same class of matrix, so that they can be bound: when they
## store them in different classes, e.g., because the memory available to
## some chunks led to storing their output on disk, those not stored in a
## DelayedArray object are wrapped in one. for SummarizedExperiment objects,
## this is done for each of their assays
#' @importFrom DelayedArray DelayedArray
#' @importFrom SummarizedExperiment assayNames assay "assay<-"
.harmonize_storage <- function(xs) {
    harmonize <- function(ms) {
        if (length(unique(lapply(ms, class))) <= 1L)
            return(ms)
        lapply(ms, function(m) if (is(m, "DelayedArray")) m else
                                   DelayedArray(m))
    }
    if (!is(xs[[1L]], "SummarizedExperiment"))
        return(harmonize(xs))

    for (a in assayNames(xs[[1L]])) {
        ms <- harmonize(lapply(xs, assay, a, withDimnames=FALSE))
        for (i in seq_along(xs))
            assay(xs[[i]], a, withDimnames=FALSE) <- ms[[i]]
    }
    xs
}

## the chunks of rows of a SummarizedExperiment object output by a job of
## gsvaMap(), 'x', share the column data of its input data, including the
## names of the columns, e.g., of a million cells, which each chunk would
## otherwise store, and gsvaReduce() read back, in its file or in the
## registry of batchtools. the first chunk keeps them, and the others leave
## them out, see .share_col_data(), as far as the class of 'x' allows it,
## e.g., the column "sample_id" of a SpatialExperiment object is kept
#' @importFrom S4Vectors metadata make_zero_col_DFrame
#' @importFrom SummarizedExperiment "colData<-"
.drop_chunk_col_data <- function(x) {
    if (!is(x, "SummarizedExperiment"))
        return(x)
    rmdt <- metadata(x)$restrict
    if (is.null(rmdt) || !isTRUE(rmdt$whdim == 1) || isTRUE(rmdt$first == 1))
        return(x)
    colData(x) <- make_zero_col_DFrame(ncol(x))
    x
}

## give the chunks of rows in the list 'xs' of SummarizedExperiment objects
## the column data of the chunk 'i', the first one, which the others may have
## left out, see .drop_chunk_col_data(), so that they can be bound
#' @importFrom SummarizedExperiment colData "colData<-"
.share_col_data <- function(xs, i) {
    if (!is(xs[[i]], "SummarizedExperiment"))
        return(xs)
    cd <- colData(xs[[i]])
    for (j in seq_along(xs)[-i])
        colData(xs[[j]]) <- cd
    xs
}

## function binding the chunks of columns of the output of gsvaMap(), of the
## class of 'x': cbind(), except for SpatialExperiment objects, whose cbind()
## method takes their inputs for different samples, and when they share a
## 'sample_id', as the chunks of the same sample do, it changes it in each of
## them and repeats their image data. the method of SingleCellExperiment
## objects binds instead their columns, including the spatial coordinates,
## and keeps the 'sample_id' and image data of the input
#' @importFrom methods selectMethod
.cbind_chunks_fun <- function(x) {
    if (is(x, "SpatialExperiment"))
        return(selectMethod("cbind", "SingleCellExperiment"))
    "cbind"
}

.strip_metadata <- function(inputargs) {
    outputargs <- NULL
    if (is(inputargs[[1]], "SummarizedExperiment")) {
        outputargs <- lapply(inputargs, function(x) {
            metadata(x) <- list()
	    x
        })
    } else {
        ## see .add_metadata() about setting attributes with attr()
        outputargs <- lapply(inputargs, function(x) {
            for (nm in c("assay", "geneSets", "gsvaParam", "restrict",
                         "gsvaVersion", "ranksNrow"))
                attr(x, nm) <- NULL
            x
        })
    }

    outputargs
}

## check that the input restrict metadata in the input list contains chunk
## boundaries in the elements 'first' and 'last' referring to the same dimension
## stored in 'whdim', which are contiguous, non-overlapping and complete, and
## return a permutation that orders the input restrict metadata in ascending
## order of chunk boundaries defined by 'first' and 'last'.

#' @importFrom cli cli_abort
.check_and_order_restrict_metadata <- function(rmdata, totalInputDim) {
    stopifnot(is.list(rmdata))

    first <- vapply(rmdata, function(x) x$first, numeric(1))
    last <- vapply(rmdata, function(x) x$last, numeric(1))
    whdim <- vapply(rmdata, function(x) x$whdim, numeric(1))
    if (length(unique(whdim)) > 1)
        cli_abort(c("x"=paste("All input restrict metadata must refer to the",
			      "same dimension.")))

    if (whdim[1] != 1 && whdim[1] != 2)
        cli_abort(c("x"=paste("Input restrict metadata must refer to either",
                              "rows (whdim=1) or columns (whdim=2).")))

    if (!is.numeric(first) || !is.numeric(last))
        cli_abort(c("x"=paste("Input restrict metadata must contain numeric",
                              "elements 'first' and 'last'.")))
    if (any(first > last))
        cli_abort(c("x"=paste("Input restrict metadata must contain elements",
                              "'first' and 'last' such that first <= last.")))

    ord <- order(first)
    first <- first[ord]
    last <- last[ord]
    if (first[1] != 1 || last[length(last)] != totalInputDim[whdim[1]] ||
        any(first[-1] != (last+1)[-length(last)]) ||
        sum(last - first + 1) != totalInputDim[whdim[1]]) {
        tot <- totalInputDim[whdim[1]]
        cli_abort(c("x"=paste("Input restrict metadata must contain elements",
                              "'first' and 'last' starting at 1, ending at",
                              "{tot}, contiguous and non-overlapping.")))
    }

    return(ord)
}

#' @importFrom cli cli_abort cli_alert_warning
.check_batchtools_param <- function(BTPARAM, verbose) {
    if (!is(BTPARAM, "BatchtoolsParam")) {
        msg <- c("{.arg BTPARAM} must be a {.cls BatchtoolsParam} object.",
                 "x"=paste("You provided an object of class {.cls",
                           "{class(BTPARAM)}}."))
        cli_abort(msg)
    }

    if (bpnworkers(BTPARAM) < 1L) {
        msg <- c("{.arg BTPARAM} must have workers assigned.",
                 "x"=paste("The {.cls BatchtoolsParam} object you provided",
			   "has no workers assigned."))
        cli_abort(msg)
    }

    if (is.null(BTPARAM$resources))
        cli_abort(c("x"="{.arg BTPARAM} must have a resources element."))

    if (is.null(BTPARAM$resources$ncpus)) {
        cli_alert_warning(c("x"=paste("{.arg BTPARAM} has no ncpus element in",
                            "its resources. Assuming ncpus=1")))
        BTPARAM$resources$ncpus <- 1
    } else if (!is.numeric(BTPARAM$resources$ncpus) ||
             BTPARAM$resources$ncpus < 1)
        cli_abort(c("x"=paste("{.arg BTPARAM} must have a positive integer",
                    "ncpus element in its resources.")))

    if (is.null(BTPARAM$resources$memory)) {
        cli_alert_warning(c("x"=paste("{.arg BTPARAM} has no memory element",
                            "in its resources. Using all available memory")))
        BTPARAM$resources$memory <- Inf
    }

    if (is.null(BTPARAM$registryargs))
        cli_abort(c("x"="{.arg BTPARAM} must have a registryargs element."))
    else {
        if (is.null(BTPARAM$registryargs$work.dir))
            cli_abort(c("x"="{.arg BTPARAM} must have a work.dir element in",
                        "its registryargs element."))
        BTPARAM$registryargs$work.dir <- eval(BTPARAM$registryargs$work.dir)
        if (!dir.exists(BTPARAM$registryargs$work.dir))
            cli_abort(c("x"=paste("{.arg BTPARAM} must have a work.dir element",
                                  "in its registryargs element that points to",
                                  "an existing directory.")))
    }

    return(BTPARAM)
}

.check_FUN_inputData <- function(FUN, inputData) {

    if (!identical(FUN, gsvaRowNorm) && !identical(FUN, gsvaColRanks) &&
        !identical(FUN, gsvaColScores)) {
        msg <- paste("'FUN' must be one of 'gsvaRowNorm',",
                     "'gsvaColRanks' or 'gsvaColScores'.")
        cli_abort(c("x"=msg))
    }

    if (identical(FUN, gsvaRowNorm) && !is(inputData, "gsvaParam"))
        cli_abort(c("x"=paste("FUN=gsvaRowNorm requires inputData of",
                              "class 'gsvaParam'.")))

    if (identical(FUN, gsvaColRanks) && !is(inputData, "GsvaExprData"))
        cli_abort(c("x"=paste("FUN=gsvaColRanks requires inputData of",
                              "class 'GsvaExprData'.")))

    if (identical(FUN, gsvaColScores) && (!is(inputData, "GsvaExprData") &&
                                          !is.list(inputData)))
        cli_abort(c("x"=paste("FUN=gsvaColScores requires inputData of",
                              "class either 'GsvaExprData' or a 'list'",
                              "output from gsvaMap(gsvaColRanks, ...)")))

    if (is.list(inputData) && any(.map_failed(inputData)))
        cli_abort(c("x"=paste("Some chunks in {.arg inputData} failed."),
                    "i"=paste("Resubmit them by calling {.fn gsvaMap} with",
                              "{.arg MAPREDO} set to {.arg inputData}.")))
}

.map_fun_name <- function(FUN) {
    for (funname in c("gsvaRowNorm", "gsvaColRanks", "gsvaColScores"))
        if (identical(FUN, get(funname)))
            return(funname)
    cli_abort(c("x"="Internal error, invalid FUN argument."))
}

## which chunks of a gsvaMap() output failed: those whose element is a
## condition, either a 'bperror' object from bplapply(), or an error caught by
## .map_chunks() when running in this R process
.map_failed <- function(x) {
    vapply(x, function(el) inherits(el, "condition"), logical(1))
}

## map the chunks in 'X' with MAP_FUN_WRAPPER() and the arguments in 'args',
## returning failed chunks as condition objects instead of aborting. When
## results are saved to the files in 'paths', the chunks of jobs that did not
## deliver a result, such as jobs killed by the workload manager, are
## recovered from those files
#' @importFrom BiocParallel bplapply bpnworkers bptry bpisup bpstart bpstop
.map_chunks <- function(X, BTPARAM, args, paths=NULL, outdir=NULL) {
    if (bpnworkers(BTPARAM) > 1) {
        ## the back-end is started here, instead of by bplapply(), which
        ## would remove its registry when stopping it after an error, so that
        ## the errors of the jobs can be read from the registry
        if (!bpisup(BTPARAM)) {
            BTPARAM <- bpstart(BTPARAM)
            on.exit(bpstop(BTPARAM), add=TRUE)
            ## BiocParallel waits by default five seconds before removing the
            ## registry when stopping the back-end, which only gives time to
            ## interrupt it, so that, unless set by the user, it does not wait
            ## at the end of each call, i.e., of each step. the option is
            ## restored after stopping the back-end, which uses it
            waitopt <- "BIOCPARALLEL_BATCHTOOLS_REMOVE_REGISTRY_WAIT"
            if (is.null(getOption(waitopt))) {
                oldopt <- options(structure(list(0), names=waitopt))
                on.exit(options(oldopt), add=TRUE)
            }
        }
        res <- tryCatch(bptry(do.call("bplapply",
                                      args=c(list(X=X, FUN=MAP_FUN_WRAPPER,
                                                  BPPARAM=BTPARAM), args))),
                        error=identity)
        ## bptry() returns, instead of a list of results, a 'bperror' raised
        ## for reasons other than failed chunks, such as a timeout, or jobs
        ## that ended without a result, such as those whose R process could
        ## not start or was killed
        if (inherits(res, "condition"))
            res <- .map_recover_from_disk(res, paths, outdir,
                                          .map_job_errors(BTPARAM))
    } else ## mainly to be able to unit test this
        res <- lapply(X, function(x)
                          tryCatch(do.call("MAP_FUN_WRAPPER",
                                           args=c(list(X=x), args)),
                                   error=identity))

    res
}

## first error reported by the jobs run by the back-end 'BTPARAM', a
## BatchtoolsParam object, taken from its registry: the first error message
## of a job, or otherwise the last lines of the log of a job that did not
## finish, e.g., because its R process could not start or was killed, which
## end without an error message. NULL when no error can be found
.map_job_errors <- function(BTPARAM) {
    reg <- tryCatch(BTPARAM$registry, error=function(e) NULL)
    if (is.null(reg) || !requireNamespace("batchtools", quietly=TRUE))
        return(NULL)
    clean <- function(x) substr(gsub("\\s+", " ", trimws(x)), 1L, 500L)

    tryCatch({
        msgs <- batchtools::getErrorMessages(reg=reg)
        wh <- which(!is.na(msgs$message) & nzchar(msgs$message))
        if (length(wh) > 0L)
            return(sprintf("job %d: %s", msgs$job.id[wh[1L]],
                           clean(msgs$message[wh[1L]])))
        for (id in batchtools::findNotDone(reg=reg)$job.id) {
            lines <- tryCatch(batchtools::getLog(id, reg=reg),
                              error=function(e) character(0))
            lines <- trimws(lines)
            lines <- lines[nzchar(lines) & !grepl("^### \\[bt\\]", lines)]
            if (length(lines) > 0L)
                return(sprintf("log of job %d: %s", id,
                               clean(paste(tail(lines, 3L),
                                           collapse=" | "))))
        }
        NULL
    }, error=function(e) NULL)
}

## after the error 'err' raised by bplapply(), build the result of the chunks
## whose output is saved in the files in 'paths', from those files. 'joberr'
## is the first error reported by the jobs, see .map_job_errors()
#' @importFrom cli cli_abort
.map_recover_from_disk <- function(err, paths, outdir, joberr=NULL) {
    jobinfo <- NULL
    if (!is.null(joberr))
        jobinfo <- c("i"="The first error reported by the jobs was in the {joberr}")
    if (is.null(paths)) {
        if (is.null(joberr))
            stop(err)
        errmsg <- conditionMessage(err)
        cli_abort(c("x"="{errmsg}", jobinfo), parent=err)
    }
    done <- .valid_map_results(paths)
    if (!any(done)) {
        errmsg <- conditionMessage(err)
        cli_abort(c("x"="No chunk was completed: {errmsg}", jobinfo,
                    "i"=paste("Once the problem is fixed, resubmit the",
                              "calculations by calling {.fn gsvaMap} again",
                              "with the same {.arg FUN} and {.arg inputData},",
                              "and MAPREDO=\"{outdir}\".")),
                  parent=err)
    }
    errmsg <- paste("The job of this chunk did not save any result, which",
                    "happens, for instance, when the workload manager kills",
                    "it. The error reported was:", conditionMessage(err))
    if (!is.null(joberr))
        errmsg <- paste0(errmsg, ". The first error reported by the jobs was ",
                         "in the ", joberr)
    res <- lapply(seq_along(paths), function(i) {
        if (done[i])
            paths[i]
        else
            simpleError(errmsg)
    })

    res
}

## chunk boundaries of the elements of a list output from a previous call to
## gsvaMap(), taken from their 'restrict' metadata or, when they are paths,
## from the output of gsvaMap(); NULL when they cannot be known without
## loading the elements from disk
.list_input_chunks <- function(inputData) {
    if (any(vapply(inputData, is.character, logical(1)))) {
        chunks <- attributes(inputData)$mapInfo$chunks
        if (!is.null(chunks) && nrow(chunks) != length(inputData))
            chunks <- NULL
        return(chunks)
    }
    rmdata <- lapply(inputData, .pull_restrict_metadata)
    if (any(vapply(rmdata, is.null, logical(1))))
        return(NULL)

    data.frame(first=as.integer(vapply(rmdata, function(x) x$first,
                                       numeric(1))),
               last=as.integer(vapply(rmdata, function(x) x$last, numeric(1))))
}

## identifier of the results of gsvaMap() saved to disk, given by its input
## and its output format
.map_runid <- function(funname, fingerprint, output) {
    step <- c(gsvaRowNorm="rnorm", gsvaColRanks="ranks",
              gsvaColScores="es")[funname]
    paste(substr(.md5_object(list(fingerprint, output)), 1L, 12L), step,
          sep="_")
}

## names of the files with the results of each chunk, given by the identifier
## of the run and the chunk boundaries or, when these are unknown, the chunk
## number
.map_file_names <- function(funname, fingerprint, output, chunks, nchunks) {
    runid <- .map_runid(funname, fingerprint, output)
    if (!is.null(chunks))
        files <- sprintf("%s_%d_%d", runid, chunks$first, chunks$last)
    else
        files <- sprintf("%s_chunk%d", runid, seq_len(nchunks))
    files <- paste0(files, if (output == "Parquet") ".parquet" else ".h5")

    files
}

.map_manifest_path <- function(mapinfo) {
    file.path(mapinfo$dir,
              paste0(.map_runid(mapinfo$FUN, mapinfo$fingerprint,
                                mapinfo$output), "_manifest.rds"))
}

## write the manifest of the results of gsvaMap() saved to disk, which allows
## MAPREDO to find them; the directory is not stored, to allow moving it. It
## gives an error when the manifest cannot be written, before submitting any
## job, because their results could not be found afterwards. 'rename' allows
## one to simulate failures, internally used only for testing
#' @importFrom cli cli_abort
#' @importFrom utils packageVersion
.write_map_manifest <- function(mapinfo, totalInputDim, mustNotExist,
                                rename=file.rename) {
    rename <- match.fun(rename)
    fname <- .map_manifest_path(mapinfo)
    if (file.exists(fname)) {
        if (mustNotExist) {
            dir <- mapinfo$dir
            runid <- sub("_manifest\\.rds$", "", basename(fname))
            cli_abort(c("x"=paste("The directory {.file {dir}} has results of",
                                  "a previous call to {.fn gsvaMap} with the",
                                  "same {.arg FUN} and {.arg inputData}."),
                        "i"=paste("Set MAPREDO=\"{dir}\" to resubmit only",
                                  "the chunks without results, or delete the",
                                  "files starting with {.val {runid}} to",
                                  "compute them all again.")))
        }
        return(invisible(fname))
    }

    manifest <- mapinfo
    manifest$dir <- NULL
    manifest <- c(list(manifestVersion=1L), manifest,
                  list(totalInputDim=totalInputDim,
                       gsvaVersion=as.character(packageVersion("GSVA"))))
    tmpname <- .unique_tmpname(fname)
    on.exit(unlink(tmpname)) ## nothing to remove after renaming it
    saveRDS(manifest, tmpname)
    if (!isTRUE(rename(tmpname, fname)))
        cli_abort(c("x"="Cannot write the manifest {.file {fname}}."))

    invisible(fname)
}

## temporary name in the directory of 'fname', unique to this R process
## across compute nodes, because the name given by tempfile() only includes
## the process id and a random part that is the same in forked processes
.unique_tmpname <- function(fname) {
    tempfile(pattern=paste0(basename(fname), ".", Sys.info()[["nodename"]],
                            "."),
             tmpdir=dirname(fname), fileext=".partial")
}

## read the manifest in 'path', or the one in the directory 'path' that
## matches the given FUN, input fingerprint and, if not NULL, output, and
## build from it and the results saved to disk the output of gsvaMap()
#' @importFrom cli cli_abort
.read_map_manifest <- function(path, funname, fingerprint, output) {
    if (length(path) != 1L || is.na(path))
        cli_abort(c("x"=paste("{.arg MAPREDO} must be either the output of",
                              "a previous call to {.fn gsvaMap}, or a single",
                              "path to a directory or a manifest file with",
                              "results saved by {.fn gsvaMap}.")))
    if (dir.exists(path))
        fnames <- list.files(path, pattern="_manifest\\.rds$",
                             full.names=TRUE)
    else if (file.exists(path))
        fnames <- path
    else
        cli_abort(c("x"="{.arg MAPREDO} {.file {path}} cannot be found."))

    manifests <- lapply(fnames, function(f) tryCatch(readRDS(f),
                                                     error=function(e) NULL))
    match <- vapply(manifests, function(m) {
        is.list(m) && !is.null(m$manifestVersion) &&
            identical(m$FUN, funname) &&
            identical(m$fingerprint, fingerprint) &&
            (is.null(output) || identical(m$output, output))
    }, logical(1))
    if (!any(match))
        cli_abort(c("x"=paste("No manifest of {.fn gsvaMap} results in",
                              "{.file {path}} matches FUN={funname} and",
                              "the given {.arg inputData}",
                              if (!is.null(output)) "and {.arg output}",
                              "")))
    if (sum(match) > 1)
        cli_abort(c("x"=paste("Several manifests of {.fn gsvaMap} results",
                              "in {.file {path}} match FUN={funname} and",
                              "the given {.arg inputData}."),
                    "i"=paste("Set the {.arg output} argument or give the",
                              "path to one of these manifests:",
                              "{.file {basename(fnames[match])}}.")))

    m <- manifests[[which(match)]]
    dir <- dirname(normalizePath(fnames[match], winslash="/"))
    paths <- file.path(dir, m$files)
    res <- lapply(paths, function(p) {
        if (file.exists(p))
            p
        else
            simpleError(sprintf("No result was saved in %s", p))
    })
    attributes(res) <- list(totalInputDim=m$totalInputDim,
                            mapInfo=list(FUN=m$FUN, output=m$output,
                                         fingerprint=m$fingerprint,
                                         chunks=m$chunks, files=m$files,
                                         dir=dir))

    res
}

## when the registry directory of 'BTPARAM' exists, which happens when the R
## session of a previous call to gsvaMap() ended before removing it, set it
## to a new directory, returning the previous one to restore it afterwards
#' @importFrom BiocParallel bpisup
#' @importFrom cli cli_alert_warning
.free_registry_dir <- function(BTPARAM, verbose) {
    regdir <- BTPARAM$registryargs$file.dir
    if (is.null(regdir) || is.na(regdir) || !dir.exists(regdir) ||
        bpisup(BTPARAM) || isTRUE(BTPARAM$saveregistry))
        return(NULL)

    k <- 1L
    while (dir.exists(newdir <- paste0(regdir, "-", k)))
        k <- k + 1L
    ## 'BatchtoolsParam' is a reference class, so this change reaches the
    ## object of the caller, which must restore it afterwards
    BTPARAM$registryargs$file.dir <- newdir
    if (verbose)
        cli_alert_warning(paste("The registry directory {.file {regdir}}",
                                "already exists, probably left by a previous",
                                "call to {.fn gsvaMap} whose R session ended.",
                                "Using {.file {newdir}} instead. Delete",
                                "{.file {regdir}} once its jobs are not",
                                "running anymore."))

    regdir
}

## default value of the 'output' argument of gsvaMap(), which saves results
## to disk when jobs are sent to a workload manager, enabling MAPREDO to
## recover them
.default_map_output <- function(BTPARAM) {
    output <- "object"
    if (!BTPARAM$cluster %in% c("socket", "multicore", "interactive"))
        output <- "HDF5"

    output
}

#' @importFrom cli cli_abort
.check_MAPREDO <- function(MAPREDO, funname) {
    mapinfo <- attributes(MAPREDO)$mapInfo
    if (!is.list(MAPREDO) || is.null(mapinfo))
        cli_abort(c("x"=paste("{.arg MAPREDO} must be the output of a",
                              "previous call to {.fn gsvaMap}.")))
    if (mapinfo$FUN != funname)
        cli_abort(c("x"=paste("{.arg MAPREDO} was produced with",
                              "FUN={mapinfo$FUN}, which differs from",
                              "FUN={funname}.")))

    mapinfo
}

## fingerprint identifying the input of a gsvaMap() call, built from the
## dimensions, dimension names and GSVA parameters of the input data, without
## its values, which can be too large to read, or from the chunk boundaries or
## paths of a list output from a previous call to gsvaMap()
.map_fingerprint <- function(funname, inputData, totalInputDim) {
    if (is.list(inputData)) {
        elems <- lapply(inputData, function(x) {
            if (is.character(x)) ## allow moving the directory with the files
                basename(x)
            else
                .pull_restrict_metadata(x)[c("first", "last", "whdim")]
        })
        fp <- list(funname, totalInputDim, elems)
    } else {
        param <- inputData
        if (!is(inputData, "GsvaMethodParam"))
            param <- .pull_param(inputData)
        exprData <- get_exprData(param)
        paramlist <- .gsvaParam_as_list(param)
        paramlist$geneSets <- .map_fingerprint_geneSets(paramlist$geneSets)
        fp <- list(funname, class(inputData), dim(exprData),
                   dimnames(exprData), paramlist)
    }

    .md5_object(fp)
}

## content of the gene sets that identifies them in the fingerprint of the
## input of gsvaMap(), which excludes the identifier and creation date that
## GSEABase gives to every 'GeneSet' object, because they change every time
## the gene sets are created, e.g., by reading them again with readGMT() in a
## new R session
#' @importFrom GSEABase geneIds geneIdType
#' @importFrom BiocGenerics annotation
.map_fingerprint_geneSets <- function(geneSets) {
    if (is(geneSets, "GeneSetCollection"))
        geneSets <- list(geneIds=geneIds(geneSets),
                         geneIdType=lapply(geneSets, function(gs) {
                             idtype <- geneIdType(gs)
                             list(class(idtype), annotation(idtype))
                         }))

    geneSets
}

## MD5 hash of an R object, serialized without its header, which stores the
## version of R that serialized it, and with serialization format version 2,
## which writes ALTREP vectors in the same way as regular ones
#' @importFrom tools md5sum
.md5_object <- function(x) {
    bytes <- serialize(x, connection=NULL, version=2L)
    fname <- tempfile()
    on.exit(unlink(fname))
    writeBin(bytes[-seq_len(14L)], fname)
    unname(md5sum(fname))
}
