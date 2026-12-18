## This file contains the internal functions that are used to process the rows
## or the columns of a matrix in blocks, stored in main memory or in an on-disk
## data structure such as an HDF5Matrix object, opening parallelism through a
## BiocParallelParam object when different from NULL, and reporting progress
## using the 'cli' package when possible. The block size is automatically
## determined based on the number of workers and the maximum available memory,
## if specified. The functions in this file are not exported and are not
## intended to be used directly by the users of the package. They are only used
## internally by the functions that need to process the rows or the columns of
## a matrix in blocks.

## memory factors of a step of GSVA, see the 'stepfactors' of
## .memory_model_defaults: the memory taken by processing each row or column
## of the input data 'X', relative to its size in 'X' ('workfactor'), and by
## the output of each row or column, relative to that size ('outfactor') plus
## a number of bytes ('outextra'), with 'ngs' gene sets in the steps giving
## enrichment scores, which are dense, and of double precision. the output of
## normalizing rows is double, and of ranking columns integer. instead of
## 'X', whether its values are sparse or integer can be given directly. the
## optional factor 'assembly' gives the memory taken by the output in main
## memory, relative to its size, while it is produced, see .fixed_mem(), and
## the optional factor 'forkcopy' the fraction of the memory of the main R
## process that each worker forked from it copies, see .fork_copied_mem(),
## which with the row normalization through ECDFs is given only when its input
## is sparse ('insparse'), even when its blocks are processed as dense
## matrices, and other than a dgCMatrix object ('dgc'). with 'clr=TRUE', the
## factors are the ones of the row normalization with CLR
#' @importFrom BiocGenerics type
#' @importFrom S4Arrays is_sparse
.step_mem_factors <- function(step=c("rownorm", "rowstats", "colranks",
                                     "scores", "average", "plage", "zscore",
                                     "ssgsea", "ssgseascores",
                                     "zscorescores", "plagegram",
                                     "plagescores"), X=NULL, ngs=0,
                              sparse=is_sparse(X),
                              int=(type(X) == "integer"), clr=FALSE,
                              dgc=is(X, "dgCMatrix"), insparse=sparse) {
    step <- match.arg(step)
    sf <- .memory_model("stepfactors")
    bysparse <- function(f) unname(f[[if (sparse) "sparse" else "dense"]])
    bytype <- function(f) unname(f[[if (!int) "double" else if (sparse)
                                        "intsparse" else "intdense"]])
    if (step == "rownorm" && clr) {
        f <- sf$rownormclr
        return(list(workfactor=bysparse(f$workfactor),
                    outfactor=bytype(f$outfactor), outextra=0,
                    assembly=unname(f$assembly[[if (dgc) "dgc" else
                                                    "other"]])))
    }
    switch(step,
           rownorm=list(workfactor=bysparse(sf$rownorm$workfactor),
                        outfactor=bytype(sf$rownorm$outfactor),
                        outextra=0,
                        forkcopy=if (insparse && !dgc)
                                     unname(sf$rownorm$forkcopy)),
           rowstats=list(workfactor=bysparse(sf$rowstats$workfactor),
                         outfactor=sf$rowstats$outfactor, outextra=0),
           colranks=list(workfactor=unname(sf$colranks$workfactor[[
                             if (sparse && dgc) "sparsedgc"
                             else if (sparse) "sparse" else "dense"]]),
                         outfactor=unname(sf$colranks$outfactor[[
                             if (int || (sparse && dgc)) "intordgc"
                             else if (sparse) "sparse" else "dense"]]),
                         outextra=0,
                         assembly=if (sparse && dgc)
                                      unname(sf$colranks$assembly[[
                                          "sparsedgc"]]),
                         sparsedisk=sf$colranks$sparsedisk,
                         forkcopy=sf$colranks$forkcopy),
           scores=list(workfactor=sf$scores$workfactor,
                       outfactor=sf$scores$outfactor, outextra=8 * ngs,
                       sparsedisk=sf$scores$sparsedisk),
           average=, zscorescores=,
           plagescores=list(workfactor=sf$setscores$workfactor,
                            outfactor=sf$setscores$outfactor,
                            outextra=8 * ngs),
           plagegram=list(workfactor=sf$plagegram$workfactor,
                          outfactor=sf$plagegram$outfactor, outextra=0),
           plage=, zscore=list(workfactor=sf$rowscaling$workfactor,
                               outfactor=sf$rowscaling$outfactor,
                               outextra=8 * ngs),
           ssgsea=list(workfactor=sf$ssgsea$workfactor,
                       outfactor=sf$ssgsea$outfactor, outextra=8 * ngs),
           ssgseascores=list(workfactor=sf$ssgseascores$workfactor,
                             outfactor=sf$ssgseascores$outfactor,
                             outextra=8 * ngs))
}

## memory factors 'mf' of a step, see .step_mem_factors(), for processing the
## matrix 'X' in blocks: when 'X' is sparse and stored on disk, the size of
## its blocks is the one of their dense form, see .units_per_block(), which
## overestimates the memory that sparse blocks take by the inverse of the
## ratio of their sparse size to their dense size, e.g., about 3.75 times with
## 17.6% of nonzero values, where each nonzero value takes its own size and
## the 4 bytes of its row index. the factors of the step relative to the sparse
## size of the blocks ('sparsedisk'), when given, are then scaled by that
## ratio, from the fraction 'density' of nonzero values of 'X', e.g., the one
## of the input data of the parameter object, see .input_density()
#' @importFrom BiocGenerics type
#' @importFrom S4Arrays is_sparse
.ondisk_mem_factors <- function(mf, X, density=NA) {
    if (!is(X, "DelayedArray") || !is_sparse(X) || is.null(density))
        return(mf)

    eltbytes <- if (type(X) == "integer") 4 else 8
    .sparse_disk_factors(mf, density * (eltbytes + 4) / eltbytes)
}

## memory factors 'mf' of a step relative to the size of the dense form of the
## blocks of sparse data read from disk, from its factors relative to their
## sparse size ('sparsedisk'), when given, and the ratio 'ratio' of the sparse
## size to the dense size, see .ondisk_mem_factors(). when that ratio is not
## known, the factor 'nodensity' of 'sparsedisk', when given, replaces the
## working memory factor of the step, relative to the dense size
.sparse_disk_factors <- function(mf, ratio) {
    if (is.null(mf$sparsedisk) || is.null(ratio))
        return(mf)
    if (is.na(ratio)) {
        if (!is.null(mf$sparsedisk$nodensity))
            mf$workfactor <- mf$sparsedisk$nodensity
        return(mf)
    }

    mf$workfactor <- mf$sparsedisk$workfactor * ratio
    mf$outfactor <- mf$sparsedisk$outfactor * ratio

    mf
}

## memory that remains allocated while a matrix with 'nunits' rows (whdim=1)
## or columns (whdim=2) of 'unitbytes' bytes each, sparse or not, is processed
## in blocks: the matrix itself, when it is in main memory, and the output,
## see .step_mem_factors(). when the matrix is stored on disk, the output
## proportional to it is written to disk block by block. otherwise, the output
## is assembled from the blocks at the end, which takes twice its size, except
## when binding blocks of columns of sparse data, which reuses the memory of
## the blocks, or as given by 'assembly'. the output proportional to the
## matrix takes 'outunitbytes' per row or column, when its size differs from
## the one of the input, such as dense output from sparse input. the output
## given by 'outextra' is assembled in memory, unless it is written to disk
## block by block ('sinkout=TRUE')
.fixed_mem <- function(nunits, unitbytes, whdim, sparse, inmemory, outfactor,
                       outextra, assembly=NULL, outunitbytes=unitbytes,
                       sinkout=FALSE) {
    fixed <- if (sinkout) 0 else 2 * outextra * nunits
    if (inmemory) {
        if (is.null(assembly))
            assembly <- if (whdim == 2L && sparse) 1 else 2
        fixed <- fixed + nunits * unitbytes +
                 assembly * outfactor * outunitbytes * nunits
    }

    fixed
}

## number of rows (whdim=1) or columns (whdim=2) of the blocks in which the
## matrix 'X' can be processed by 'nworkers' workers within the maximum main
## memory 'maxmem', where 'workfactor', 'outfactor' and 'outextra' are given
## by .step_mem_factors(). the memory available to the blocks of the workers
## is what is left by the memory that remains allocated, see .fixed_mem(),
## from the fraction .mem_fraction_R(), available to the allocations of R, of
## the memory that the R processes, the main one of 'workermem' bytes and each
## of more than one worker, of 'parworkermem' bytes, by default 'workermem',
## leave from 'maxmem'. by default, 'workermem' is the memory of this process besides the
## data of the calculations that it holds, see .worker_mem(), measured with a
## full collection of garbage when 'X' is large, see .large_data(), together
## with its buffers to read 'X' from disk, see .disk_read_mem(), and each forked
## worker takes besides a copy of a part of the memory of this process
## ('copiedmem'), see .block_worker_mem(), while
## workers not forked from this process ('forked=FALSE') take the memory of a
## new R process, see .block_worker_mem(); 'workermem=0' and 'sharedmem=FALSE'
## when the workers do not share 'maxmem' but have each their own, such as the
## jobs of gsvaMap(), whose blocks can then take each the whole of 'maxmem'.
## the size of a row or column of 'X' stored on disk is the one of its
## dense form, which overestimates the size of sparse data. with 'dense=TRUE',
## the calculations convert each block of a sparse 'X' in main memory into a
## dense matrix, whose rows or columns take their working memory and output
## by the size of their dense form, while 'X' itself takes its sparse size.
## 'heldmem' bytes remain allocated by other objects, such as the input of
## previous steps still in main memory, see .held_mem(). with 'sinkout=TRUE',
## the output is written to disk block by block, see .fixed_mem(). the blocks of
## all workers together are not smaller than the automatic block size of the
## DelayedArray package, see getAutoBlockSize(), because the overhead of
## processing many smaller blocks makes calculations too slow, so that a smaller
## 'maxmem' is not honored, and they have at most as many rows or columns as
## needed to give one block to each worker, and as the DelayedArray package
## supports, and, for 'X' stored on disk, than make the calculations faster,
## see .max_block_units(), unless 'capvalues=FALSE', as for the chunks of the
## jobs of gsvaMap(), which are not blocks of one process but the input of
## each job, processed in its own blocks. with 'sendblocks=TRUE', this process takes a copy of the block of
## each worker from 'X' in main memory to send it to that worker, see
## .sends_blocks(), so that each row or column of a block takes, besides its
## working memory and output, its size in 'X'
#' @importFrom BiocGenerics type
#' @importFrom utils object.size
#' @importFrom DelayedArray getAutoBlockLength
#' @importFrom S4Arrays is_sparse
.units_per_block <- function(X, whdim, nworkers, maxmem, workfactor=2,
                             outfactor=1, outextra=0,
                             workermem=NULL, dense=FALSE,
                             heldmem=.held_mem(), sinkout=FALSE,
                             sharedmem=TRUE, sendblocks=FALSE, copiedmem=0,
                             parworkermem=workermem, forked=TRUE,
                             capvalues=TRUE) {
    nunits <- dim(X)[whdim]
    inmemory <- !is(X, "DelayedArray")
    ## type() of a DelayedArray object binding HDF5 files opens each of them
    xtype <- type(X)
    eltbytes <- if (xtype == "integer") 4 else 8
    denseunitbytes <- as.numeric(dim(X)[-whdim]) * eltbytes
    if (inmemory)
        inunitbytes <- as.numeric(object.size(X)) / max(1, nunits)
    else
        inunitbytes <- denseunitbytes
    sparse <- is_sparse(X) && !dense
    unitbytes <- if (dense) denseunitbytes else inunitbytes
    ## binding blocks of columns of a dgCMatrix object takes more memory than
    ## the result, unlike binding SVT_SparseMatrix objects, see 'dgcassembly'
    ## in .memory_model_defaults
    assembly <- if (whdim == 2L && sparse && is(X, "dgCMatrix"))
                    .memory_model("dgcassembly")
    fixed <- .fixed_mem(nunits, inunitbytes, whdim, sparse, inmemory,
                        outfactor, outextra, assembly,
                        outunitbytes=unitbytes, sinkout=sinkout) + heldmem
    ## the main R process and, with more than one worker, their R processes
    ## take memory from 'maxmem', also when they leave no memory for the
    ## blocks, which then take the smallest size below, so that a smaller
    ## 'maxmem' never gives larger blocks: taking the whole 'maxmem' for the
    ## blocks in that case gave, e.g., blocks of 2500 columns with a 'maxmem'
    ## of 19 GB, and of 2000 columns with one of 32 GB, ranking 100,000 cells
    ## read from disk by 10 workers, and broke the searches of the smallest
    ## memory giving blocks of a given width, see .chunk_maxmem() and
    ## .smallest_mem()
    if (is.null(workermem)) {
        pm <- .block_worker_mem(X, whdim, heldmem, forked)
        workermem <- pm$workermem
        parworkermem <- pm$parworkermem
        copiedmem <- pm$copiedmem
    }
    procmem <- workermem
    if (nworkers > 1)
        procmem <- procmem + nworkers * (parworkermem + copiedmem)
    maxmem <- maxmem - procmem
    ## workers with their own memory each, such as the jobs of gsvaMap(),
    ## take each a block within the whole of it
    nsharing <- if (sharedmem) nworkers else 1
    avail <- (.mem_fraction_R() * maxmem - fixed) / nsharing
    sendbytes <- if (sendblocks && inmemory) inunitbytes else 0
    nperblock <- floor(avail / ((workfactor + outfactor) * unitbytes +
                                outextra + sendbytes))
    otherdim <- max(1, as.numeric(dim(X)[-whdim]))
    nperblock <- max(nperblock, floor(getAutoBlockLength(xtype) / nsharing /
                                      otherdim))
    ## the DelayedArray package does not support blocks with more than
    ## .Machine$integer.max values
    nperblock <- min(ceiling(nunits / nworkers),
                     floor(.Machine$integer.max / otherdim), nperblock)
    if (capvalues)
        nperblock <- min(nperblock, .max_block_units(X, whdim))

    as.integer(max(1, nperblock))
}

## maximum number of rows (whdim=1) or columns (whdim=2) of the blocks of 'X'
## stored on disk, which take at most 'maxblockvalues' values, see
## .memory_model_defaults, because larger blocks make the calculations slower
## when they do not reduce the reading of the data from disk, as measured on
## single-cell data. blocks still take whole chunks of the data on disk, see
## .ondisk_chunkdim(), which narrower blocks would read more than once, and,
## when its chunks are not known, they are limited only along the columns,
## because blocks of rows of single-cell data stored by columns, e.g., in
## several files of the CSC layout bound by columns, read the whole of it
## each. it gives Inf for 'X' in main memory
.max_block_units <- function(X, whdim) {
    if (!is(X, "DelayedArray"))
        return(Inf)
    cd <- .ondisk_chunkdim(X)
    if (is.null(cd) || is.na(cd[whdim])) {
        if (whdim == 1L)
            return(Inf)
        cd <- c(1, 1)
    }
    otherdim <- max(1, as.numeric(dim(X)[-whdim]))

    max(cd[whdim], floor(.memory_model("maxblockvalues") / otherdim))
}

## memory of the main R process and of each worker besides the blocks of
## the rows (whdim=1) or columns (whdim=2) of 'X', see .units_per_block(): the
## memory of this process besides the data of the calculations that it holds,
## see .worker_mem(), measured with a full collection of garbage when 'X' is
## large, see .large_data(), together with its buffers to read 'X' from disk,
## see .disk_read_mem() ('workermem'), the memory of each parallel worker
## ('parworkermem') and the copy of a part of those data that each worker
## takes besides ('copiedmem'). forked workers ('forked=TRUE'), such as those
## of a MulticoreParam object, take the memory of .forked_worker_mem(), which
## is the one of this process when 'X' is stored on disk, with its buffers to
## read 'X' from disk, and a copy of the fraction 'forkcopy'
## of the memory of this process, including those data, see
## .fork_copied_mem(), where the data held besides 'X' are shared with them,
## except for the part of those of .held_mem() other than matrices of assays,
## see .held_shared_mem(). workers not forked from this process, such as
## those of a SnowParam object, take the memory of a new R process loading
## GSVA, see .worker_mem(), together with its buffers to read 'X' from disk,
## and no copy of the data of this process
#' @importFrom BiocGenerics type
#' @importFrom utils object.size
#' @importFrom S4Arrays is_sparse
.block_worker_mem <- function(X, whdim, heldmem=.held_mem(), forked=TRUE,
                              forkcopy=NULL) {
    inmemory <- !is(X, "DelayedArray")
    eltbytes <- if (type(X) == "integer") 4 else 8
    datamem <- (if (inmemory) as.numeric(object.size(X)) else 0) + heldmem -
               max(0, .held_mem() - .held_shared_mem())
    readmem <- if (inmemory) 0 else .disk_read_mem()
    workermem <- .worker_mem(datamem, full=.large_data(dim(X), eltbytes)) +
                 readmem
    parworkermem <- .forked_worker_mem(inmemory, workermem - readmem) +
                    readmem
    copiedmem <- .fork_copied_mem(max(0, workermem - readmem -
                                         .proc_extra_mem()) + datamem,
                                  forkcopy, inmemory)
    if (!forked) {
        parworkermem <- .worker_mem(session=FALSE) + readmem
        copiedmem <- 0
    }

    list(workermem=workermem, parworkermem=parworkermem, copiedmem=copiedmem)
}

## adapted from .define_multiworker_grid() in beachmat/R/colBlockApply.R; with a
## finite maximum main memory 'maxmem', blocks have as many rows as fit in it,
## see .units_per_block(), and otherwise the default block length of the
## DelayedArray package, when there are several workers or 'X' is stored on
## disk, or form a single block. blocks narrower than the chunks of 'X' on disk
## give a warning naming the calculations in 'step', see .check_chunk_blocks().
## with 'capvalues=FALSE', the blocks of 'X' on disk are not limited to the
## number of values that makes calculations faster, see .units_per_block()
#' @importFrom BiocGenerics type
#' @importFrom DelayedArray rowAutoGrid colAutoGrid getAutoBlockLength
.rowgridsize <- function(X, nworkers=1, maxmem=Inf, workfactor=2, outfactor=1,
                         outextra=0, workermem=NULL, dense=FALSE,
                         heldmem=.held_mem(), sinkout=FALSE, sharedmem=TRUE,
                         sendblocks=FALSE, step=NULL, forked=TRUE,
                         forkcopy=NULL, capvalues=TRUE) {
  grid <- DummyArrayGrid(dim(X))
  if (is.finite(maxmem)) {
      ## the memory of the processes is measured once, for the width of
      ## the blocks with 'nworkers' workers within 'maxmem' and with other
      ## numbers of workers or maximum memory, see .check_chunk_blocks()
      copiedmem <- 0
      parworkermem <- workermem
      if (is.null(workermem)) {
          pm <- .block_worker_mem(X, 1L, heldmem, forked, forkcopy)
          workermem <- pm$workermem
          parworkermem <- pm$parworkermem
          copiedmem <- pm$copiedmem
      }
      upb <- function(nw, mm=maxmem)
          .units_per_block(X, 1L, nw, mm, workfactor, outfactor,
                           outextra, workermem, dense=dense, heldmem=heldmem,
                           sinkout=sinkout, sharedmem=sharedmem,
                           sendblocks=sendblocks, copiedmem=copiedmem,
                           parworkermem=parworkermem, capvalues=capvalues)
      nrowblock <- .balance_blocks(.align_to_chunks(upb(nworkers), X, 1L),
                                X, 1L, nworkers)
      grid <- rowAutoGrid(X, nrow=nrowblock)
      if (sharedmem)
          .check_chunk_blocks(X, 1L, nrowblock, nworkers, maxmem, upb, step)
  } else if (nworkers > 1 || is(X, "DelayedMatrix")) {
      ## assuming all workers share memory, the maximum block length has to reduce
      ## by the number of workers and, in any case, it cannot exceed
      ## .Machine$integer.max
      max.block.length <- min(.Machine$integer.max,
                              getAutoBlockLength(type(X)) / nworkers)
      expected.block.length <- max(1, ceiling(nrow(X) / nworkers) * as.numeric(ncol(X)))
      block.length <- min(max.block.length, expected.block.length)
      ## number of rows per block, as calculated by rowAutoGrid()
      nrowblock <- min(max(1, floor(block.length / max(1, ncol(X)))), nrow(X))
      grid <- rowAutoGrid(X, nrow=.balance_blocks(.align_to_chunks(nrowblock,
                                                                   X, 1L),
                                                  X, 1L, nworkers))
  }
  grid
}

## adapted from .define_multiworker_grid() in beachmat/R/colBlockApply.R; with a
## finite maximum main memory 'maxmem', blocks have as many columns as fit in
## it, see .units_per_block(), and otherwise the default block length of the
## DelayedArray package, when there are several workers or 'X' is stored on
## disk, or form a single block. blocks narrower than the chunks of 'X' on disk
## give a warning naming the calculations in 'step', see .check_chunk_blocks().
## with 'rowbands=TRUE', for calculations that process each block of columns
## in bands of rows, such blocks take instead whole chunks, processed in bands
## of rows that fit in the memory of the narrower blocks, see .rowband_height(),
## whose height the grid gives in its attribute "nrowband". with
## 'capvalues=FALSE', the blocks of 'X' on disk are not limited to the number
## of values that makes calculations faster, see .units_per_block()
#' @importFrom BiocGenerics type
#' @importFrom DelayedArray rowAutoGrid colAutoGrid getAutoBlockLength
.colgridsize <- function(X, nworkers=1, maxmem=Inf, workfactor=2, outfactor=1,
                         outextra=0, workermem=NULL, dense=FALSE,
                         heldmem=.held_mem(), sinkout=FALSE, sharedmem=TRUE,
                         sendblocks=FALSE, step=NULL, forked=TRUE,
                         rowbands=FALSE, forkcopy=NULL, capvalues=TRUE) {
  nrowband <- NULL
  grid <- DummyArrayGrid(dim(X))
  if (is.finite(maxmem)) {
      ## the memory of the processes is measured once, for the width of
      ## the blocks with 'nworkers' workers within 'maxmem' and with other
      ## numbers of workers or maximum memory, see .check_chunk_blocks()
      copiedmem <- 0
      parworkermem <- workermem
      if (is.null(workermem)) {
          pm <- .block_worker_mem(X, 2L, heldmem, forked, forkcopy)
          workermem <- pm$workermem
          parworkermem <- pm$parworkermem
          copiedmem <- pm$copiedmem
      }
      upb <- function(nw, mm=maxmem)
          .units_per_block(X, 2L, nw, mm, workfactor, outfactor,
                           outextra, workermem, dense=dense, heldmem=heldmem,
                           sinkout=sinkout, sharedmem=sharedmem,
                           sendblocks=sendblocks, copiedmem=copiedmem,
                           parworkermem=parworkermem, capvalues=capvalues)
      ncolblock <- upb(nworkers)
      if (rowbands)
          nrowband <- .rowband_height(X, ncolblock)
      if (!is.null(nrowband))
          ncolblock <- .ondisk_chunkdim(X)[2L]
      ncolblock <- .balance_blocks(.align_to_chunks(ncolblock, X, 2L),
                                   X, 2L, nworkers)
      grid <- colAutoGrid(X, ncol=ncolblock)
      if (sharedmem && is.null(nrowband))
          .check_chunk_blocks(X, 2L, ncolblock, nworkers, maxmem, upb, step)
  } else if (nworkers > 1 || is(X, "DelayedMatrix")) {
      ## assuming all workers share memory, the maximum block length has to reduce
      ## by the number of workers and, in any case, it cannot exceed
      ## .Machine$integer.max
      max.block.length <- min(.Machine$integer.max,
                              getAutoBlockLength(type(X)) / nworkers)
      expected.block.length <- max(1, ceiling(ncol(X) / nworkers) * as.numeric(nrow(X)))
      block.length <- min(max.block.length, expected.block.length)
      ## number of columns per block, as calculated by colAutoGrid()
      ncolblock <- min(max(1, floor(block.length / max(1, nrow(X)))), ncol(X))
      if (rowbands)
          nrowband <- .rowband_height(X, ncolblock)
      if (!is.null(nrowband))
          ncolblock <- .ondisk_chunkdim(X)[2L]
      grid <- colAutoGrid(X, ncol=.balance_blocks(.align_to_chunks(ncolblock,
                                                                   X, 2L),
                                                  X, 2L, nworkers))
  }
  if (!is.null(nrowband))
      attr(grid, "nrowband") <- nrowband
  grid
}

## height of the bands of rows in which blocks of columns of 'X' that take
## whole chunks of its data on disk can be processed within the memory of
## blocks of 'n' columns, narrower than those chunks, which would otherwise be
## read and decompressed once for each block that they overlap, see
## .check_chunk_blocks(). the bands take as many values as the blocks of 'n'
## columns, and their height is rounded down to a multiple of the height of
## the chunks, so that each chunk is read once. it gives NULL when 'X' is not
## stored in chunks, when the boundaries of its chunks along the columns are
## not the ones of 'X', see .ondisk_chunkdim(), or when blocks of 'n' columns
## already take whole chunks
.rowband_height <- function(X, n) {
    cd <- .ondisk_chunkdim(X, aligned=TRUE)
    if (is.null(cd) || is.na(cd[2L]) || n >= cd[2L])
        return(NULL)
    ## the chunks along the rows are also read once by bands of rows whose
    ## boundaries are not the ones of 'X', e.g., of a subset of its rows,
    ## except those of the rows at the boundary of two bands
    cdrows <- .ondisk_chunkdim(X)[1L]
    h <- floor(as.numeric(n) * nrow(X) / cd[2L])
    if (h >= cdrows)
        h <- (h %/% cdrows) * cdrows
    as.integer(max(1, min(h, nrow(X))))
}

## when the data in 'X' is stored in chunks, such as in HDF5 or Parquet files,
## round down the block width 'n' along the dimension 'whdim' to a multiple of
## the chunk width, so that blocks do not split chunks, which would then be
## read more than once; when a block is narrower than a chunk, its width is
## kept, to avoid exceeding the memory bound behind the block width. the
## chunks are the ones of the on-disk data of 'X', also when 'X' is a delayed
## operation on them, such as a subset, along the dimensions where their
## boundaries are the ones of 'X', see .ondisk_chunkdim()
.align_to_chunks <- function(n, X, whdim) {
    cd <- .ondisk_chunkdim(X, aligned=TRUE)
    if (!is.null(cd) && !is.na(cd[whdim]) && cd[whdim] > 0 &&
        n >= cd[whdim])
        n <- (n %/% cd[whdim]) * cd[whdim]
    as.integer(n)
}

## warn when the blocks of width 'n' along the dimension 'whdim' of 'X', stored
## on disk in chunks, are narrower than half a chunk, so that each chunk is
## read and decompressed once for each of the at least three blocks that it
## overlaps, which makes the calculations much slower, e.g., ten times slower
## with blocks of 700 columns of chunks of 10000 columns, as measured on
## single-cell data. such blocks are kept, see .align_to_chunks(), because
## wider ones do not fit in the maximum memory 'maxmem', and the warning
## suggests the smallest maximum memory whose blocks with the same number of
## workers 'nworkers' would take whole chunks, see .chunk_maxmem(), where
## 'upb' gives the width of the blocks with a given number of workers and
## maximum memory, see .units_per_block(). fewer workers also give wider
## blocks, but they are not suggested because they make the calculations
## faster only when reading and decompressing the data takes most of their
## time and, even when ranking the columns of single-cell data stored in
## dense chunks, where it does, one worker instead of two made each job only
## about 4% faster, as measured. 'step' names the step of the calculations in
## the warning, e.g., "Ranking columns". the chunks are the ones of the
## on-disk data of 'X', also
## when 'X' is a delayed operation on them, see .ondisk_chunkdim(), even when
## their boundaries are not the ones of 'X', because blocks narrower than
## chunks read them more than once anyway. the warning is given at the end of
## gsva(), together with the ones of its other steps, see .start_chunk_blocks(),
## and it is skipped with the option 'GSVA.check_memory=FALSE'
.check_chunk_blocks <- function(X, whdim, n, nworkers, maxmem, upb,
                                step=NULL) {
    cd <- .ondisk_chunkdim(X)
    if (!getOption("GSVA.check_memory", TRUE) || is.null(cd) ||
        cd[whdim] <= 2 * n || n >= dim(X)[whdim])
        return(invisible(FALSE))

    rec <- list(step=step, what=if (whdim == 1L) "rows" else "columns", n=n,
                cd=cd[whdim], nreads=ceiling(cd[whdim] / n),
                nworkers=nworkers,
                needmem=.chunk_maxmem(cd[whdim], nworkers, maxmem, upb))
    if (is.null(gsva_global$chunkblocks))
        .warn_chunk_blocks(list(rec))
    else
        gsva_global$chunkblocks <- c(gsva_global$chunkblocks, list(rec))

    invisible(TRUE)
}

## smallest maximum memory, above 'maxmem' and rounded up to whole GiB, or to
## whole MiB below 1 GiB, so that it can be given as 'maxmem', see
## .maxmem_text(), whose
## blocks with 'nworkers' workers have at least the width 'cd' of the chunks,
## where 'upb' gives the width of the blocks, see .check_chunk_blocks(), found
## by doubling 'maxmem' and then bisecting, to 1% of it. it gives NA when no
## maximum memory up to 2^20 times 'maxmem' gives such blocks, e.g., when
## 'nworkers' blocks cover 'X' with narrower ones
.chunk_maxmem <- function(cd, nworkers, maxmem, upb) {
    lo <- hi <- maxmem
    i <- 0L
    while (upb(nworkers, hi) < cd) {
        if (i == 20L)
            return(NA_real_)
        lo <- hi
        hi <- 2 * hi
        i <- i + 1L
    }
    while (hi - lo > 0.01 * maxmem) {
        mid <- (lo + hi) / 2
        if (upb(nworkers, mid) < cd)
            lo <- mid
        else
            hi <- mid
    }

    unit <- if (hi < 1024^3) 1024^2 else 1024^3
    ceiling(hi / unit) * unit
}

## text of the memory 'x' in bytes, in whole MiB or GiB, as given by
## .chunk_maxmem(), with the suffix M or G that 'maxmem' takes, e.g., "64G"
.maxmem_text <- function(x) {
    if (x < 1024^3)
        sprintf("%.0fM", ceiling(x / 1024^2))
    else
        sprintf("%.0fG", ceiling(x / 1024^3))
}

## begin collecting the warnings of blocks narrower than chunks, see
## .check_chunk_blocks(), giving the collection in progress, if any, which
## .end_chunk_blocks() takes to give them, or to add them to it, so that
## gsva() gives one warning for all of its steps, at its end
.start_chunk_blocks <- function() {
    old <- gsva_global$chunkblocks
    gsva_global$chunkblocks <- list()

    old
}

## end the collection begun by .start_chunk_blocks(), whose result is 'old',
## giving the warnings collected, or adding them to the collection 'old'
## in progress
.end_chunk_blocks <- function(old) {
    recs <- gsva_global$chunkblocks
    gsva_global$chunkblocks <- old
    if (is.null(old))
        .warn_chunk_blocks(recs)
    else
        gsva_global$chunkblocks <- c(old, recs)

    invisible(NULL)
}

## evaluate 'expr', giving at its end one warning for all of its blocks
## narrower than chunks, see .start_chunk_blocks()
.with_chunk_blocks <- function(expr) {
    old <- .start_chunk_blocks()
    on.exit(gsva_global$chunkblocks <- old)
    res <- expr
    on.exit()
    .end_chunk_blocks(old)

    res
}

## warning for the blocks narrower than chunks in 'recs', each one of a step
## of the calculations, see .check_chunk_blocks(), suggesting the largest of
## their smallest maximum memory whose blocks take whole chunks
#' @importFrom cli cli_warn
.warn_chunk_blocks <- function(recs) {
    if (length(recs) == 0L)
        return(invisible(FALSE))

    nworkers <- max(vapply(recs, function(r) r$nworkers, numeric(1)))
    needmem <- max(vapply(recs, function(r) r$needmem, numeric(1)))
    if (length(recs) == 1L) {
        r <- recs[[1L]]
        step <- if (is.null(r$step)) "The calculations" else r$step
        verb <- if (is.null(r$step)) "process" else "processes"
        msg <- c("!"=paste("{step} {verb} the input data on disk in blocks",
                           "of {r$n} {r$what}, narrower than its chunks of",
                           "{r$cd} {r$what}, which are then read and",
                           "decompressed at least {r$nreads} times each,",
                           "making the calculations much slower."))
        blocks <- "the blocks"
    } else {
        msg <- c("!"=paste("Some steps process the input data on disk in",
                           "blocks narrower than its chunks, which are then",
                           "read and decompressed several times each, making",
                           "the calculations much slower:"))
        for (r in recs) {
            step <- if (is.null(r$step)) "Another step" else r$step
            msg <- c(msg, " "=sprintf(paste("%s: blocks of %d %s, chunks of",
                                            "%d %s, read at least %d times",
                                            "each."),
                                      step, as.integer(r$n), r$what,
                                      as.integer(r$cd), r$what,
                                      as.integer(r$nreads)))
        }
        blocks <- "the blocks of all of them"
    }
    if (is.na(needmem))
        msg <- c(msg, "i"=paste("Consider using a larger {.arg maxmem}, for",
                                "the blocks to take whole chunks."))
    else {
        needmemtxt <- .maxmem_text(needmem)
        msg <- c(msg, "i"=paste("With {.code maxmem=\"{needmemtxt}\"} or",
                                "more, {blocks} would take whole chunks with",
                                "the {nworkers} parallel worker{?s} in",
                                "{.arg BPPARAM}."))
    }
    if (nworkers > 1)
        msg <- c(msg, "i"=paste("Fewer parallel workers would also give wider",
                                "blocks, but they make the calculations faster",
                                "only when reading the input data takes most",
                                "of their time."))
    cli_warn(msg)

    invisible(TRUE)
}

## dimensions of the chunks in which the data of 'X' are stored on disk, such
## as in an HDF5 file, also when 'X' is a delayed operation on them, which
## chunkdim() does not give for some of them, such as the subset of the
## cells of a SingleCellExperiment object stored in an HDF5 file. with
## 'aligned=TRUE', they are NA along the dimensions where the boundaries of
## the chunks are not the ones of 'X', because a subset along them takes
## rows or columns that are not consecutive, or that do not start at the
## start of a chunk, see .chunks_of_seed(). the chunks are at most as large
## as 'X'. it gives NULL when the data of 'X' are not stored in chunks, or
## when their chunks are not known, e.g., with several seeds
.ondisk_chunkdim <- function(X, aligned=FALSE) {
    if (!is(X, "DelayedArray"))
        return(NULL)
    ch <- .chunks_of_seed(X@seed)
    if (is.null(ch) || length(ch$cd) != length(dim(X)))
        return(NULL)
    cd <- pmin(ch$cd, dim(X))
    if (aligned)
        cd[!ch$aligned] <- NA

    cd
}

## dimensions 'cd' of the chunks of the seed or delayed operation 'x', see
## .ondisk_chunkdim(), from those of the seeds under delayed operations that
## keep the geometry of their input, such as setting the dimnames or
## operating on each value, transposing it, or taking a subset of it, where
## 'aligned' tells, along each dimension, whether the boundaries of the chunks
## are the ones of 'x': along the dimensions of a subset, when it takes
## consecutive rows or columns starting at the start of a chunk
#' @importFrom DelayedArray chunkdim
#' @importClassesFrom DelayedArray DelayedSubset DelayedAperm DelayedUnaryIsoOp
.chunks_of_seed <- function(x) {
    if (is(x, "DelayedSubset")) {
        ch <- .chunks_of_seed(x@seed)
        if (is.null(ch))
            return(NULL)
        for (i in seq_along(x@index)) {
            idx <- x@index[[i]]
            if (!is.null(idx))
                ch$aligned[i] <- ch$aligned[i] && length(idx) > 0 &&
                                 all(diff(idx) == 1L) &&
                                 (idx[1L] - 1L) %% ch$cd[i] == 0
        }
        return(ch)
    }
    if (is(x, "DelayedAperm")) {
        ch <- .chunks_of_seed(x@seed)
        if (is.null(ch) || length(x@perm) != length(ch$cd))
            return(NULL)
        return(list(cd=ch$cd[x@perm], aligned=ch$aligned[x@perm]))
    }
    if (is(x, "DelayedUnaryIsoOp"))
        return(.chunks_of_seed(x@seed))
    cd <- tryCatch(chunkdim(x), error=function(e) NULL)
    if (is.null(cd))
        return(NULL)

    list(cd=cd, aligned=rep(TRUE, length(cd)))
}

## with more than one worker, narrow the blocks of width 'n' along the
## dimension 'whdim' of 'X' so that their number is a multiple of 'nworkers',
## spreading the rows or columns of 'X' evenly among them. the workers process
## the blocks in rounds of 'nworkers' blocks, so that a last round with fewer
## blocks leaves the other workers idle while it lasts as long as the previous
## ones, e.g., 11 blocks take two rounds of 10 workers, as long as 20 blocks of
## about half their width. the blocks keep the number of rounds of blocks of
## width 'n' and only become narrower, so that they still fit in the memory
## behind 'n'; their number may be slightly smaller than that multiple when
## the rows or columns do not split evenly into blocks of the same width.
## when 'n' is a multiple of the width of the chunks of 'X', see
## .align_to_chunks(), blocks keep taking whole chunks, which may leave their
## number unchanged, e.g., 30 chunks in blocks of 2 chunks, 15 blocks, take
## two rounds of 10 workers, and blocks of whole chunks cannot be narrower in
## two rounds. blocks of whole chunks can then be narrower in more rounds,
## when these take less time, which is about the number of rounds times the
## width of the blocks, e.g., 30 blocks of 1 chunk take three rounds of 10
## workers, which take three quarters of the time of the two rounds of blocks
## of 2 chunks. because each round adds the time of starting it and of
## gathering its results, more rounds are taken only when they save at least
## a tenth of that time, taking the fewest rounds of those taking the least
## time. with a single block, 'X' is not split, as without parallelism
.balance_blocks <- function(n, X, whdim, nworkers) {
    nunits <- dim(X)[whdim]
    if (nworkers < 2L || n < 1L || n >= nunits)
        return(as.integer(n))

    ## widths in multiples of the width 'u' of the chunks or of one row or
    ## column, of which 'X' has 'm'
    u <- 1
    cd <- .ondisk_chunkdim(X, aligned=TRUE)
    if (!is.null(cd) && !is.na(cd[whdim]) && cd[whdim] > 0 &&
        n >= cd[whdim] && n %% cd[whdim] == 0)
        u <- cd[whdim]
    m <- ceiling(nunits / u)
    rounds <- ceiling(ceiling(m / (n %/% u)) / nworkers)
    if (u > 1) {
        r <- seq(rounds, max(rounds, ceiling(m / nworkers)))
        cost <- r * ceiling(m / (r * nworkers))
        better <- cost <= 0.9 * cost[1L]
        if (any(better))
            rounds <- r[better][which.min(cost[better])]
    }
    as.integer(ceiling(m / (rounds * nworkers)) * u)
}

#' @importClassesFrom IRanges IRanges
#' @importFrom IRanges ranges
.splitRowsInRanges <- function(grid) {
    rir <- lapply(grid, function(r) ranges(r)[1])
    rir
}

## which elements of the result of bplapply() did not fail
#' @importFrom BiocParallel bpok
.bp_ok <- function(res) bpok(res)

## error of the first element of the result of bplapply() that failed
.bp_first_error <- function(res) res[[which(!bpok(res))[1L]]]

#' @importFrom cli cli_alert_warning
.report_parallel_errors <- function(res) {
    bpokmask <- .bp_ok(res)
    msg <- paste("{sum(!bpokmask)} execution thread{?s} gave an error,",
                 "reporting the first one.")
    cli_alert_warning(msg)
    msg <- attr(.bp_first_error(res), "traceback")
    msg <- gsub("\\}", "]", gsub("\\{", "[", msg))
    out <- lapply(msg, cli_alert_warning)
}

## evaluate 'expr', a call to bplapply(), replacing the
## uninformative error that BiocParallel gives when a forked worker process
## ends without returning its result, such as "wrong args for environment
## subassignment", by an error that tells what happened. that error of
## BiocParallel follows the warning of parallel::mccollect() that a parallel
## job did not deliver its result, whose message is matched in English only, so
## that in other languages the error of BiocParallel is given as it is. errors
## of the workers, which BiocParallel gives as 'bperror' objects, are not
## replaced
#' @importFrom cli cli_abort
.with_dead_worker_check <- function(expr) {
    nodelivery <- FALSE
    withCallingHandlers(expr,
        warning=function(w) {
            if (grepl("parallel jobs? did not deliver", conditionMessage(w)))
                nodelivery <<- TRUE
        },
        error=function(e) {
            if (nodelivery && !inherits(e, "bperror"))
                cli_abort(c("x"=paste("A parallel worker process ended",
                                      "without returning its result."),
                            "i"=paste("This happens, for instance, when the",
                                      "process crashes, e.g., with a",
                                      "segmentation fault, or when the",
                                      "operating system or the workload",
                                      "manager kills it, e.g., for exceeding",
                                      "a memory limit."),
                            "i"=paste("The error output of the process,",
                                      "such as the log of a batch job, may",
                                      "show the cause. Running the same",
                                      "calculations with",
                                      "{.code BPPARAM=SerialParam()} may also",
                                      "show it, but a crash would then end",
                                      "the R session.")),
                          parent=e)
        })
}

## bplapply() with the arguments in '...', see .with_dead_worker_check()
#' @importFrom BiocParallel bplapply
.gsva_bplapply <- function(...) .with_dead_worker_check(bplapply(...))

## apply 'WRAPPED_FUN' to a block of rows or columns of a matrix sent to a
## worker; defined outside the functions processing matrices by blocks, so
## that sending it to a worker does not send their whole matrix
BLOCK_FUN_WRAPPER <- function(block, WRAPPED_FUN, ...) {
    WRAPPED_FUN(block, ..., verbose=FALSE)
}

## read into main memory the rows (whdim=1) or columns (whdim=2) in the range
## 'rng' of the on-disk matrix 'X', directly through a viewport, because
## subsetting 'X' first, e.g., with X[, rng], takes about a second when 'X'
## binds hundreds of HDF5 datasets, as the output of processing a matrix by
## blocks on disk, see .ondisk_blocks()
#' @importFrom S4Arrays ArrayViewport read_block
#' @importFrom IRanges IRanges start end
.read_block_range <- function(X, whdim, rng) {
    vpstart <- c(1L, 1L)
    vpend <- dim(X)
    vpstart[whdim] <- start(rng)
    vpend[whdim] <- end(rng)
    read_block(X, ArrayViewport(dim(X), IRanges(vpstart, vpend)))
}

## path to a new HDF5 file in the directory 'dumpdir', whose name starts with
## 'prefix' and is unique to the process creating it, see tempfile()
.h5_part_fname <- function(dumpdir, prefix) {
    tempfile(pattern=paste0(prefix, ".", Sys.info()[["nodename"]], ".",
                            Sys.getpid(), "."),
             tmpdir=dumpdir, fileext=".h5")
}

## create in the HDF5 file 'fname', creating it if it does not exist, the
## dataset 'name' of dimensions 'dims', integer or double, and chunks
## 'chunkdim', or no chunks when it has no values. the file is written with
## the rhdf5 package, because the functions of the HDF5Array package that
## create HDF5 datasets lock files shared by all R processes in a way that is
## not safe with concurrent processes
#' @importFrom HDF5Array getHDF5DumpCompressionLevel
#' @importFrom rhdf5 h5createFile h5createDataset
.h5_part_create <- function(fname, dims, int, chunkdim, name="x") {
    if (!file.exists(fname))
        h5createFile(fname)
    empty <- any(dims == 0)
    h5createDataset(fname, name, dims,
                    storage.mode=if (int) "integer" else "double",
                    chunk=if (empty) NULL else pmax(1, pmin(dims, chunkdim)),
                    level=if (empty) 0 else getHDF5DumpCompressionLevel())
}

## number of values of the chunks of the resizable datasets of the CSC layout,
## see .h5_csc_create(). reading a block of columns reads and decompresses
## every chunk holding any of its nonzero values, so that chunks much larger
## than the nonzero values of a block of columns, as in files with a block of
## rows, e.g., the row normalization saved by the jobs of gsvaMap(), make
## reading them by blocks of columns read many times their size, which on
## the shared file systems of computer clusters makes reading the bottleneck
.h5_csc_chunk <- 2^16

## create in the HDF5 file 'fname', creating it if it does not exist, the
## group 'group' holding a sparse
## matrix in compressed sparse column (CSC) layout, as in the HDF5 files of
## 10x Genomics, which the HDF5Array package reads with H5SparseMatrix(): its
## nonzero values "data", integer or double, and their 0-based row indices
## "indices" are resizable datasets, to which the nonzero values of blocks of
## columns are appended, see .h5_csc_append(), while the 0-based positions in
## them of the first nonzero value of each column "indptr" and the dimensions
## "shape" are written at the end, see .h5_csc_close(). it returns the state
## of the appending, see .h5_csc_append()
#' @importFrom HDF5Array getHDF5DumpCompressionLevel
#' @importFrom rhdf5 h5createFile h5createGroup h5createDataset H5Sunlimited
.h5_csc_create <- function(fname, int, group="matrix", chunk=.h5_csc_chunk) {
    if (!file.exists(fname))
        h5createFile(fname)
    h5createGroup(fname, group)
    h5createDataset(fname, paste0(group, "/data"), 0, maxdims=H5Sunlimited(),
                    storage.mode=if (int) "integer" else "double",
                    chunk=chunk, level=getHDF5DumpCompressionLevel())
    h5createDataset(fname, paste0(group, "/indices"), 0,
                    maxdims=H5Sunlimited(), storage.mode="integer",
                    chunk=chunk, level=getHDF5DumpCompressionLevel())
    list(fname=fname, group=group, int=int, written=0, nnz=0, indptr=0,
         chunk=chunk, x=if (int) integer(0) else double(0), i=integer(0))
}

## write the 'n' values of the vector 'v' that follow its first 'from' ones
## at the end of the resizable dataset 'name' of the HDF5 file 'fname', which
## holds 'at' values, extending it. the values are selected in 'v' through a
## hyperslab of its dataspace, so that HDF5 reads them from the memory of 'v'
## itself, while h5write() would need a copy of them in a vector of their own
#' @importFrom rhdf5 H5Fopen H5Fclose H5Dopen H5Dclose H5Dset_extent
#' @importFrom rhdf5 H5Dget_space H5Screate_simple H5Sselect_hyperslab
#' @importFrom rhdf5 H5Sclose H5Dwrite
.h5_csc_write <- function(fname, name, v, from, n, at) {
    fid <- H5Fopen(fname, flags="H5F_ACC_RDWR")
    on.exit(H5Fclose(fid))
    did <- H5Dopen(fid, name)
    on.exit(H5Dclose(did), add=TRUE, after=FALSE)
    H5Dset_extent(did, at + n)
    fsid <- H5Dget_space(did)
    on.exit(H5Sclose(fsid), add=TRUE, after=FALSE)
    H5Sselect_hyperslab(fsid, start=at + 1, count=n)
    msid <- H5Screate_simple(length(v))
    on.exit(H5Sclose(msid), add=TRUE, after=FALSE)
    H5Sselect_hyperslab(msid, start=from + 1, count=n)
    H5Dwrite(did, v, h5spaceMem=msid, h5spaceFile=fsid)
}

## write in the CSC layout the 'n' nonzero values and row indices of the
## vectors 'x' and 'i' that follow their first 'from' ones, given the state of
## the appending 'st', see .h5_csc_append(), returning it updated
.h5_csc_flush <- function(st, x, i, from, n) {
    if (n > 0) {
        .h5_csc_write(st$fname, paste0(st$group, "/data"), x, from, n,
                      st$written)
        .h5_csc_write(st$fname, paste0(st$group, "/indices"), i, from, n,
                      st$written)
        st$written <- st$written + n
    }
    st
}

## append to the CSC layout the nonzero values of the sparse block of columns
## 'res', given the state of the appending 'st', see .h5_csc_create(),
## returning it updated. the nonzero values are written in whole chunks,
## because the HDF5 library does not reuse the space of compressed chunks
## written again, which makes files grow several times their size, and the
## ones left over, fewer than a chunk, are kept in 'st' until the next block
## completes their chunk. the whole chunks of the block are written directly
## from its vectors, see .h5_csc_write(), so that only the values left over
## are copied: copying all the values of each block into a buffer made each
## process take about 0.5 GB more on macOS, besides the memory allocated by R,
## while ranking blocks of 2,500 columns of one million cells, memory that the
## allocator of the C library kept for reuse, see 'diskreadmem' in
## .memory_model_defaults
.h5_csc_append <- function(st, res) {
    res <- as(res, "CsparseMatrix") ## nonzero values sorted by column
    x <- if (st$int) as.integer(res@x) else as.double(res@x)
    i <- res@i
    st$indptr <- c(st$indptr, res@p[-1L] + st$nnz)
    st$nnz <- st$nnz + length(i)
    from <- 0
    if (length(st$x) > 0) { ## the values left over and the first ones of
                            ## the block complete a chunk
        k <- min(st$chunk - length(st$x), length(x))
        st$x <- c(st$x, x[seq_len(k)])
        st$i <- c(st$i, i[seq_len(k)])
        from <- k
        if (length(st$x) < st$chunk)
            return(st)
        st <- .h5_csc_flush(st, st$x, st$i, 0, st$chunk)
    }
    n <- floor((length(x) - from) / st$chunk) * st$chunk
    st <- .h5_csc_flush(st, x, i, from, n)
    rest <- seq.int(from + n + 1, length.out=length(x) - from - n)
    st$x <- x[rest]
    st$i <- i[rest]
    st
}

## write the nonzero values left over, the column pointers and the
## dimensions 'dims' of the CSC layout, given the state of the appending 'st',
## see .h5_csc_append()
#' @importFrom rhdf5 h5createDataset h5write
#' @importFrom HDF5Array getHDF5DumpCompressionLevel
.h5_csc_close <- function(st, dims) {
    st <- .h5_csc_flush(st, st$x, st$i, 0, length(st$x))
    indptr <- st$indptr
    if (max(indptr) <= .Machine$integer.max)
        indptr <- as.integer(indptr)
    ## created in chunks, as the other datasets, because rhdf5 creates it
    ## otherwise as a single chunk, and warns about it with many columns
    h5createDataset(st$fname, paste0(st$group, "/indptr"), length(indptr),
                    storage.mode=storage.mode(indptr),
                    chunk=min(length(indptr), st$chunk),
                    level=getHDF5DumpCompressionLevel())
    h5write(indptr, st$fname, paste0(st$group, "/indptr"))
    h5write(as.integer(dims), st$fname, paste0(st$group, "/shape"))
}

## apply 'BLOCK_FUN' to a block of rows or columns of a matrix, read into main
## memory when it is stored on disk, so that 'BLOCK_FUN' gives its output in
## main memory; defined outside the functions processing matrices by blocks,
## for the same reason as BLOCK_FUN_WRAPPER()
#' @importFrom S4Arrays DummyArrayGrid read_block
IN_MEMORY_BLOCK_FUN <- function(block, BLOCK_FUN, ..., verbose=FALSE) {
    if (is(block, "DelayedArray"))
        block <- read_block(block, DummyArrayGrid(dim(block))[[1L]])
    BLOCK_FUN(block, ..., verbose=verbose)
}

## apply 'BLOCK_FUN' to a block of rows or columns of a matrix and write its
## output into a new HDF5 file in the directory 'dumpdir', see
## IN_MEMORY_BLOCK_FUN() and .h5_part_fname(), returning the path to that
## file, whether the output is sparse and, if present, its attributes "min"
## and "max". its HDF5 chunks are the default ones of the HDF5Array package
## or, when 'chunkcols' is given, span the rows of the output, with
## 'chunkcols' columns. defined outside the functions processing matrices by
## blocks, for the same reason as BLOCK_FUN_WRAPPER()
#' @importFrom S4Arrays is_sparse
#' @importFrom BiocGenerics type
#' @importFrom HDF5Array getHDF5DumpChunkDim
#' @importFrom rhdf5 h5write
ONDISK_BLOCK_FUN <- function(block, BLOCK_FUN, dumpdir, prefix,
                             chunkcols=NULL, ..., verbose=FALSE) {
    res <- IN_MEMORY_BLOCK_FUN(block, BLOCK_FUN, ..., verbose=verbose)
    rm(block)

    fname <- .h5_part_fname(dumpdir, prefix)
    sparse <- is_sparse(res)
    int <- type(res) == "integer"
    rmin <- attr(res, "min")
    rmax <- attr(res, "max")
    res <- as.matrix(res) ## HDF5 datasets are dense
    attributes(res) <- list(dim=dim(res))
    chunkdim <- getHDF5DumpChunkDim(dim(res))
    if (!is.null(chunkcols))
        chunkdim <- c(nrow(res), chunkcols)
    .h5_part_create(fname, dim(res), int, chunkdim)
    h5write(res, fname, "x")

    list(fname=fname, sparse=sparse, min=rmin, max=rmax)
}

## apply 'BLOCK_FUN' to each of the consecutive blocks of rows (whdim=1) or
## columns (whdim=2) of a matrix with the ranges in 'grp', taken from the
## matrix and processed in main memory by 'FUN_WRAPPER', see .bp_blocks()
## and IN_MEMORY_BLOCK_FUN(), and write their outputs into a single new HDF5
## file in the directory 'dumpdir', see .h5_part_fname(), returning the path
## to that file, whether the output is sparse and stored in CSC layout and, if
## present, the minimum and maximum of its attributes "min" and "max". sparse
## output of blocks of columns, such as sparse ranks, is stored in CSC layout,
## see .h5_csc_create(), which takes less space and is read faster by blocks
## of columns than a dense HDF5 dataset, as measured on single-cell data.
## otherwise, the output is stored in a dense HDF5 dataset whose chunks span
## the blocks, so that each block fills whole chunks: when the blocks are of
## rows, chunks span their rows, with 'chunkcols' columns, and when they are
## of columns, chunks span their columns, with as many rows as the default
## chunk length of the HDF5Array package takes. 'verbose' and 'idpbe' are given to
## 'FUN_WRAPPER' to report progress. defined outside the functions processing
## matrices by blocks, for the same reason as BLOCK_FUN_WRAPPER()
#' @importFrom S4Arrays is_sparse
#' @importFrom BiocGenerics type
#' @importFrom HDF5Array getHDF5DumpChunkLength
#' @importFrom rhdf5 h5write
#' @importFrom IRanges width
ONDISK_GROUP_FUN <- function(grp, FUN_WRAPPER, BLOCK_FUN, whdim, dumpdir,
                             prefix, chunkcols=NULL, ..., verbose=FALSE,
                             idpbe=NULL) {
    fname <- .h5_part_fname(dumpdir, prefix)
    total <- sum(vapply(grp, width, integer(1)))
    offset <- 0L
    sparse <- csc <- NULL
    mines <- maxes <- NULL
    for (rng in grp) {
        ## the memory of the previous block, its copy taken from the input
        ## and its output, is released before processing the next one,
        ## because otherwise R collects it only after the memory allocated
        ## reaches a threshold, which grows with the memory used by the
        ## input when it is in main memory, piling up several blocks
        res <- NULL
        invisible(gc(full=FALSE))
        res <- FUN_WRAPPER(rng, verbose=verbose, idpbe=idpbe,
                           WRAPPED_FUN=IN_MEMORY_BLOCK_FUN, BLOCK_FUN=BLOCK_FUN,
                           ...)
        if (!is.null(attr(res, "min"))) {
            mines <- min(mines, attr(res, "min"))
            maxes <- max(maxes, attr(res, "max"))
        }
        if (is.null(sparse)) { ## the file is created with the first block
            sparse <- is_sparse(res)
            csc <- sparse && whdim == 2L
            int <- type(res) == "integer"
            dims <- dim(res)
            dims[whdim] <- total
            if (csc)
                st <- .h5_csc_create(fname, int)
            else {
                if (whdim == 1L)
                    chunkdim <- c(nrow(res), chunkcols)
                else
                    chunkdim <- c(floor(getHDF5DumpChunkLength() / ncol(res)),
                                  ncol(res))
                .h5_part_create(fname, dims, int, chunkdim)
            }
        }
        if (csc) {
            st <- .h5_csc_append(st, res)
            next
        }
        res <- as.matrix(res) ## HDF5 datasets are dense
        attributes(res) <- list(dim=dim(res))
        start <- c(1L, 1L)
        start[whdim] <- offset + 1L
        h5write(res, fname, "x", start=start, count=dim(res))
        offset <- offset + dim(res)[whdim]
    }
    if (csc)
        .h5_csc_close(st, dims)

    list(fname=fname, sparse=sparse, csc=csc, min=mines, max=maxes)
}

## split the list of consecutive ranges 'rngs' into at most 'ngroups' groups
## of consecutive ranges with about the same number of ranges
## result of 'WRAPPED_FUN' on the blocks with the ranges in the group 'grp',
## see .group_ranges(), taken from the matrix by 'FUN_WRAPPER', and reduced
## with 'combine' as they are calculated, so that a worker holds at most the
## reduction and the result of one block, see .processMatrixCols(). the names
## of the arguments in '...' must not match partially these arguments
COMBINE_GROUP_FUN <- function(grp, FUN_WRAPPER, WRAPPED_FUN, combine, ...) {
    acc <- NULL
    for (rng in grp) {
        res <- FUN_WRAPPER(rng, verbose=FALSE, idpbe=NULL,
                           WRAPPED_FUN=WRAPPED_FUN, ...)
        acc <- if (is.null(acc)) res else combine(acc, res)
        res <- NULL
    }

    acc
}

.group_ranges <- function(rngs, ngroups) {
    ngroups <- max(1L, min(length(rngs), ngroups))
    unname(split(rngs, ceiling(seq_along(rngs) * ngroups / length(rngs))))
}

## process in blocks of rows (whdim=1) or columns (whdim=2), with the ranges
## 'rngs', the matrix 'X' with 'FUN', giving its output in an on-disk data
## structure, see .processMatrixRows() and .processMatrixCols(). the blocks
## are split into one group of consecutive blocks per worker, whose outputs
## are written into one HDF5 file per group, see ONDISK_GROUP_FUN(), and the
## output is formed by binding the HDF5 data of those files, because reading
## blocks out of many small files is slower, as measured on single-cell data,
## where more groups per worker were not faster; serially, there is a single
## group and a single file. workers
## not forked from this process processing a matrix in main memory receive
## its blocks one at a time, see .bp_blocks(), so that the output of each
## block is written into a separate HDF5 file, see ONDISK_BLOCK_FUN(). when
## the blocks are of rows, the chunks of those files are as wide as the
## default blocks of columns of the output, because it is later read by
## blocks of columns, e.g., to rank its columns, and wider chunks would be
## read and decompressed many times. 'FUN_WRAPPER' takes the blocks from 'X'
## in the workers. the minimum and maximum enrichment scores of ssGSEA,
## stored in the attributes "min" and "max" of the output of each block, are
## kept in the output
#' @importFrom cli cli_abort cli_alert_warning cli_progress_bar
#' @importFrom cli cli_progress_done
#' @importFrom BiocParallel bptry "bpprogressbar<-" bpprogressbar
#' @importFrom BiocParallel bpstopOnError "bpstopOnError<-" MulticoreParam
#' @importFrom HDF5Array HDF5Array H5SparseMatrix getHDF5DumpDir
#' @importFrom DelayedArray getAutoBlockLength
.ondisk_blocks <- function(X, whdim, rngs, FUN, FUN_WRAPPER, ..., nworkers,
                           verbose, progressmsg, BPPARAM) {
    dumpdir <- getHDF5DumpDir()
    if (!dir.exists(dumpdir))
        dir.create(dumpdir, recursive=TRUE)
    prefix <- basename(tempfile("GSVA")) ## unique to this call
    chunkcols <- NULL
    if (whdim == 1L) ## the output is double, as the one of normalizing rows
        chunkcols <- max(1, floor(getAutoBlockLength("double") /
                                  max(1, nrow(X))))

    if (nworkers <= 1L) {
        env <- NULL
        if (verbose) {
            env <- new.env(parent=globalenv())
            assign("idpb", cli_progress_bar(progressmsg, total=dim(X)[whdim]),
                   envir=env)
        }
        res <- list(ONDISK_GROUP_FUN(rngs, FUN_WRAPPER, FUN, whdim, dumpdir,
                                     prefix, chunkcols, ..., verbose=verbose,
                                     idpbe=env))
        if (verbose)
            cli_progress_done(get("idpb", envir=env))
    } else {
        ## 'BPPARAM' is a reference class object, so the following changes
        ## reach the object of the caller, which is restored on exit
        oldprogressbar <- bpprogressbar(BPPARAM)
        oldstoponerror <- bpstopOnError(BPPARAM)
        on.exit({
            bpprogressbar(BPPARAM) <- oldprogressbar
            bpstopOnError(BPPARAM) <- oldstoponerror
        }, add=TRUE)
        if (verbose)
            bpprogressbar(BPPARAM) <- TRUE    ## reporting progress wo/ cli
        bpstopOnError(BPPARAM) <- FALSE
        grouped <- is(X, "DelayedArray") || is(BPPARAM, "MulticoreParam")
        run <- function(BPREDO=list()) {
            if (grouped)
                .gsva_bplapply(.group_ranges(rngs, nworkers),
                               FUN=ONDISK_GROUP_FUN, FUN_WRAPPER=FUN_WRAPPER,
                               BLOCK_FUN=FUN, whdim=whdim, dumpdir=dumpdir,
                               prefix=prefix, chunkcols=chunkcols, ...,
                               BPREDO=BPREDO, BPPARAM=BPPARAM)
            else
                .bp_blocks(X, whdim, rngs, ONDISK_BLOCK_FUN, FUN_WRAPPER,
                           BLOCK_FUN=FUN, dumpdir=dumpdir, prefix=prefix,
                           chunkcols=chunkcols, ..., BPREDO=BPREDO,
                           BPPARAM=BPPARAM)
        }
        res <- bptry(run())
        if (any(!.bp_ok(res))) {
            .report_parallel_errors(res)
            cli_alert_warning("Trying to execute again the failing thread(s)")
            res <- bptry(run(BPREDO=res))
            if (any(!.bp_ok(res))) {
                .report_parallel_errors(res)
                cli_abort(c("x"="Cancelling execution"))
            }
        }
    }

    pieces <- lapply(res, function(r)
        if (isTRUE(r$csc)) H5SparseMatrix(r$fname, "matrix") else
        HDF5Array(r$fname, "x", as.sparse=r$sparse))
    out <- if (length(pieces) == 1L) pieces[[1L]] else
           do.call(if (whdim == 1L) "rbind" else "cbind", pieces)

    mines <- unlist(lapply(res, "[[", "min"))
    if (!is.null(mines)) { ## min and max enrichment scores stored by ssGSEA
        attr(out, "min") <- min(mines)
        attr(out, "max") <- max(unlist(lapply(res, "[[", "max")))
    }

    out
}

## whether the 'nworkers' workers of 'BPPARAM' receive the blocks of the
## matrix 'X' from this process, which then takes a copy of one block per
## worker, see .bp_blocks(); 'X' can also be given by whether it is in main
## memory
.sends_blocks <- function(X, BPPARAM, nworkers) {
    inmemory <- if (is.logical(X)) X else !is(X, "DelayedArray")
    nworkers > 1L && inmemory && !is(BPPARAM, "MulticoreParam")
}

## blocks of rows (whdim=1) or columns (whdim=2) of the matrix 'X' in main
## memory, with the ranges 'rngs', processed by the workers of 'BPPARAM'. workers
## not forked from this process, such as socket workers, receive the blocks
## in rounds of as many blocks as workers, taken from 'X' in this process
## right before each round, so that this process holds at most one block per
## worker, while forked workers, and workers processing a matrix stored on
## disk, take their blocks from 'X' themselves with 'FUN_WRAPPER', which would
## send the whole 'X' to workers not forked from this process. the rounds are
## run by bplapply(), instead of sending the blocks as workers become free with
## bpiterate(), because bpiterate() is not supported by all the back-ends, such
## as DoparParam, which, in addition, queues all the elements of a call to
## bplapply() before sending them to the workers. 'BPREDO' gives the result of
## a previous call to recompute only its failed elements, whose attribute
## "rounds" holds the result of bplapply() in each round, which keeps what
## bplapply() needs to recompute the failed elements of that round
#' @importFrom BiocParallel MulticoreParam bpnworkers bptry bpok bpisup
#' @importFrom BiocParallel bpstart bpstop bpprogressbar "bpprogressbar<-"
#' @importFrom cli cli_progress_bar cli_progress_update
#' @importFrom IRanges start end width
.bp_blocks <- function(X, whdim, rngs, FUN, FUN_WRAPPER, ..., BPREDO=list(),
                       BPPARAM) {
    if (!.sends_blocks(X, BPPARAM, 2L))
        return(.gsva_bplapply(rngs, FUN=FUN_WRAPPER, verbose=FALSE,
                              idpbe=NULL, WRAPPED_FUN=FUN, ..., BPREDO=BPREDO,
                              BPPARAM=BPPARAM))

    ## the workers run all the rounds, instead of being started anew for
    ## each of them
    if (!bpisup(BPPARAM)) {
        bpstart(BPPARAM)
        on.exit(bpstop(BPPARAM), add=TRUE)
    }
    ## progress is reported over all the rounds, instead of by bplapply() in
    ## each of them; 'BPPARAM' is a reference class object, so this change
    ## reaches the object of the caller, which is restored on exit
    idpb <- NULL
    if (bpprogressbar(BPPARAM)) {
        bpprogressbar(BPPARAM) <- FALSE
        on.exit(bpprogressbar(BPPARAM) <- TRUE, add=TRUE)
        idpb <- cli_progress_bar(total=sum(vapply(rngs, width, integer(1))))
    }
    rounds <- split(seq_along(rngs),
                    ceiling(seq_along(rngs) / max(1L, bpnworkers(BPPARAM))))
    prev <- attr(BPREDO, "rounds")
    res <- vector("list", length(rounds))
    for (k in seq_along(rounds)) {
        redo <- if (is.null(prev)) list() else prev[[k]]
        if (!is.null(prev) && all(bpok(redo))) { ## nothing to recompute
            res[[k]] <- redo
            next
        }
        blocks <- lapply(rngs[rounds[[k]]], function(r) {
            rng <- start(r):end(r)
            if (whdim == 1L) X[rng, , drop=FALSE] else X[, rng, drop=FALSE]
        })
        res[[k]] <- bptry(.gsva_bplapply(blocks, FUN=BLOCK_FUN_WRAPPER,
                                         WRAPPED_FUN=FUN, ..., BPREDO=redo,
                                         BPPARAM=BPPARAM))
        ## the blocks of this round are released before taking the ones of
        ## the next round, because otherwise R collects them only after the
        ## memory allocated reaches a threshold, which grows with the memory
        ## used by 'X', piling up the blocks of several rounds
        blocks <- NULL
        invisible(gc(full=FALSE))
        if (!is.null(idpb))
            cli_progress_update(id=idpb,
                inc=sum(vapply(rngs[rounds[[k]]], width, integer(1))))
    }

    out <- unlist(lapply(res, function(r) { attributes(r) <- NULL; r }),
                  recursive=FALSE)
    attr(out, "rounds") <- res
    out
}

## replace in the seeds of the on-disk matrix 'X' the H5File objects of the
## h5mread package, which hold an open connection to an HDF5 file, by the
## path to that file, when the file is local. the connection of an H5File
## object is lost when it is serialized, e.g., to send it to the workers of a
## SnowParam back-end, and it is not reliable in the workers of a
## MulticoreParam back-end, as the documentation of H5File explains, while a
## file path is opened by each process reading from it. a remote file, such
## as one read from Amazon S3, can only be read through its H5File object, so
## that processing it with 'nworkers' workers of a back-end that does not
## fork this process, such as SnowParam, gives an error before starting
#' @importFrom DelayedArray modify_seeds seedApply
#' @importFrom cli cli_abort
.h5file_seeds_to_paths <- function(X, BPPARAM, nworkers) {
    if (!is(X, "DelayedArray"))
        return(X)
    h5file <- function(s) .hasSlot(s, "filepath") && is(s@filepath, "H5File")
    if (!any(unlist(seedApply(X, h5file))))
        return(X)

    X <- modify_seeds(X, function(s) {
        if (h5file(s) && !isTRUE(s@filepath@s3))
            s@filepath <- s@filepath@filepath
        s
    })
    if (nworkers > 1L && !is(BPPARAM, "MulticoreParam") &&
        any(unlist(seedApply(X, h5file)))) {
        bpclass <- class(BPPARAM)[1]
        cli_abort(c("x"=paste("The input data is read from a remote HDF5",
                              "file through an {.cls H5File} object, which",
                              "cannot be sent to the parallel workers of a",
                              "{.cls {bpclass}} back-end, see",
                              "{.help h5mread::H5File}."),
                    "i"=paste("Use {.code BPPARAM=SerialParam()}, or a",
                              "local copy of the HDF5 file.")))
    }

    X
}

## process the rows of a matrix with a given function FUN, opening parallelism
## through a BiocParallelParam object BPPARAM, when different from NULL, and
## reporting progress using the 'cli' package when possible. the arguments
## 'workfactor', 'outfactor' and 'outextra' give the memory that FUN takes to
## process the rows of 'X' within the maximum main memory 'maxmem', see
## .units_per_block(), as do 'dense', when FUN converts blocks of sparse 'X'
## into dense matrices, and 'heldmem', the memory held by other objects.
## 'step' names the calculations in the warning of blocks narrower than the
## chunks of 'X' on disk, see .check_chunk_blocks(), and is by default
## 'progressmsg', when given.
## with 'sinkout=TRUE', FUN processes each block in main memory and the
## output is written into on-disk data structures, see .ondisk_blocks()

#' @importFrom BiocGenerics type
#' @importFrom cli cli_abort cli_progress_bar cli_alert_warning
#' @importFrom BiocParallel bplapply bpnworkers "bpprogressbar<-" bptry
#' @importFrom BiocParallel bpok bpstopOnError "bpstopOnError<-"
#' @importFrom memuse howbig
#' @importClassesFrom IRanges IRanges
#' @importFrom IRanges start end width
.processMatrixRows <- function(X, FUN, ..., verbose=TRUE,
                               minparrows=100, minparcols=100,
                               progressmsg="Progress", BPPARAM=NULL,
                               maxmem=Inf, workfactor=2, outfactor=1,
                               outextra=0, dense=FALSE,
                               heldmem=.held_mem(), sinkout=FALSE,
                               step=NULL, forkcopy=NULL) {
    stopifnot(length(dim(X)) == 2) ## QC
    FUN <- match.fun(FUN)
    nworkers <- 1L
    if (!is.null(BPPARAM) && nrow(X) > minparrows && ncol(X) > minparcols) {
        stopifnot(is(BPPARAM, "BiocParallelParam"))
        nworkers <- bpnworkers(BPPARAM)
    }
    X <- .h5file_seeds_to_paths(X, BPPARAM, nworkers)
    if (is.null(step) && progressmsg != "Progress")
        step <- progressmsg

    grid <- .rowgridsize(X, nworkers, maxmem, workfactor, outfactor, outextra,
                         dense=dense, heldmem=heldmem, sinkout=sinkout,
                         sendblocks=.sends_blocks(X, BPPARAM, nworkers),
                         step=step, forked=.forked_workers(BPPARAM),
                         forkcopy=forkcopy)
    rir <- .splitRowsInRanges(grid)
    if (length(rir) > 1 && verbose) {
        sze <- howbig(as.numeric(width(rir[[1]])), as.numeric(ncol(X)),
                      representation="dense", type=type(X))
        msg <- sprintf("Splitting calculations in %d chunks of [%d, %d] and %s",
                       length(rir), width(rir[[1]]), ncol(X), as.character(sze))
        cli_alert_info(msg)
    } else if (length(rir) == 1 && !sinkout) ## serial execution in one call
        return(FUN(X, ..., verbose=verbose))

    FUN_WRAPPER <- function(rowsrng, verbose, idpbe, WRAPPED_FUN, ...) {
        rng <- rowsrng
        if (!is(X, "DelayedMatrix"))
            rng <- start(rowsrng):end(rowsrng)
        block <- if (sinkout && is(X, "DelayedMatrix"))
                     .read_block_range(X, 1L, rowsrng)
                 else
                     X[rng, , drop=FALSE]
        res <- WRAPPED_FUN(block, ..., verbose=FALSE)
        if (verbose && is(idpbe, "environment"))
            cli_progress_update(id=get("idpb", envir=idpbe), width(rowsrng))
        return(res)
    }

    if (sinkout)
        return(.ondisk_blocks(X, 1L, rir, FUN, FUN_WRAPPER, ...,
                              nworkers=nworkers, verbose=verbose,
                              progressmsg=progressmsg, BPPARAM=BPPARAM))
        
    totalnrows <- nrow(X)
    res <- NULL
    if (is.null(BPPARAM) || nworkers <= 1L) { ## serial execution in chunks
        env <- NULL
        if (verbose) {
            env <- new.env(parent=globalenv())
            assign("idpb", cli_progress_bar(progressmsg, total=totalnrows),
                   envir=env)
        }
        res <- lapply(rir, FUN=FUN_WRAPPER, verbose=verbose,
                      idpbe=env, WRAPPED_FUN=FUN, ...)
        if (verbose)
            cli_progress_done(get("idpb", envir=env))
    } else {                                  ## parallel execution in chunks
        ## 'BPPARAM' is a reference class object, so the following changes
        ## reach the object of the caller, which is restored on exit
        oldprogressbar <- bpprogressbar(BPPARAM)
        oldstoponerror <- bpstopOnError(BPPARAM)
        on.exit({
            bpprogressbar(BPPARAM) <- oldprogressbar
            bpstopOnError(BPPARAM) <- oldstoponerror
        }, add=TRUE)
        if (verbose)
            bpprogressbar(BPPARAM) <- TRUE    ## reporting progress wo/ cli
        bpstopOnError(BPPARAM) <- FALSE
        res <- bptry(.bp_blocks(X, 1L, rir, FUN, FUN_WRAPPER, ...,
                                BPPARAM=BPPARAM))
        bpokmask <- .bp_ok(res)
        if (any(!bpokmask)) {
            .report_parallel_errors(res)
            cli_alert_warning("Trying to execute again the failing thread(s)")
            res <- bptry(.bp_blocks(X, 1L, rir, FUN, FUN_WRAPPER, ...,
                                    BPREDO=res, BPPARAM=BPPARAM))
            bpokmask <- .bp_ok(res)
            if (any(!bpokmask)) {
                .report_parallel_errors(res)
                cli_abort(c("x"="Cancelling execution"))
            }
        }
    }
    res <- do.call("rbind", res)

    return(res)
}

#' @importClassesFrom IRanges IRanges
#' @importFrom IRanges ranges
.splitColsInRanges <- function(grid) {
    cir <- lapply(grid, function(r) ranges(r)[2])
    cir
}

## bind the blocks of columns in the list 'blocks'. dgCMatrix blocks are bound
## by concatenating their slots, which allocates only the result, while
## binding them with cbind() allocates intermediate matrices that take, as
## measured, from two to four times the size of the result as the number of
## blocks grows from 4 to 40
.cbind_blocks <- function(blocks) {
    if (length(blocks) < 2L ||
        !all(vapply(blocks, is, logical(1), "dgCMatrix")))
        return(do.call("cbind", blocks))

    nzpercol <- unlist(lapply(blocks, function(b) diff(b@p)), use.names=FALSE)
    colnms <- unlist(lapply(blocks, colnames), use.names=FALSE)
    new("dgCMatrix",
        Dim=c(nrow(blocks[[1L]]), length(nzpercol)),
        Dimnames=list(rownames(blocks[[1L]]), colnms),
        i=unlist(lapply(blocks, slot, "i"), use.names=FALSE),
        x=unlist(lapply(blocks, slot, "x"), use.names=FALSE),
        p=c(0L, cumsum(nzpercol)))
}

## process the columns of a matrix with a given function FUN, opening parallelism
## through a BiocParallelParam object BPPARAM, when different from NULL, and
## reporting progress using the 'cli' package when possible. the arguments
## 'workfactor', 'outfactor' and 'outextra' give the memory that FUN takes to
## process the columns of 'X' within the maximum main memory 'maxmem', see
## .units_per_block(), as do 'dense', when FUN converts blocks of sparse 'X'
## into dense matrices, and 'heldmem', the memory held by other objects.
## 'step' names the calculations in the warning of blocks narrower than the
## chunks of 'X' on disk, see .check_chunk_blocks(), and is by default
## 'progressmsg', when given.
## the results of FUN on each block of columns are bound by columns or,
## when 'combine' is a function of two results, reduced with it as they
## arrive, instead of holding the results of all the blocks: after each block
## in serial execution and, with parallel workers, by each worker over a group
## of consecutive blocks, see COMBINE_GROUP_FUN(), in a single call to the
## parallel back-end, or, when socket workers receive each block from this
## process, see .bp_blocks(), after each round of as many blocks as workers.
## main memory then holds at most two results per worker, the reduction and
## the result of the block in process
## with 'sinkout=TRUE', FUN processes each block in main memory and the
## output is written into on-disk data structures, see .ondisk_blocks()
## with 'rowbands=TRUE', FUN takes an argument 'nrowband' with which it
## processes each block in bands of that many rows, given when blocks take
## whole chunks of 'X' on disk instead of narrower blocks, see .colgridsize()
#' @importFrom BiocGenerics type
#' @importFrom cli cli_abort cli_progress_bar cli_progress_update
#' @importFrom cli cli_progress_done
#' @importFrom BiocParallel bplapply bpnworkers "bpprogressbar<-" bptry
#' @importFrom BiocParallel bpok bpstopOnError "bpstopOnError<-"
#' @importFrom BiocParallel bpisup bpstart bpstop
#' @importClassesFrom IRanges IRanges
#' @importFrom IRanges start end width
.processMatrixCols <- function(X, FUN, ..., verbose=TRUE,
                               minparrows=100, minparcols=100,
                               progressmsg="Progress", BPPARAM=NULL,
                               maxmem=Inf, workfactor=2, outfactor=1,
                               outextra=0, dense=FALSE,
                               heldmem=.held_mem(), combine=NULL,
                               sinkout=FALSE, step=NULL, rowbands=FALSE,
                               forkcopy=NULL) {
    stopifnot(length(dim(X)) == 2) ## QC
    FUN <- match.fun(FUN)
    nworkers <- 1L
    if (!is.null(BPPARAM) && nrow(X) > minparrows && ncol(X) > minparcols) {
        stopifnot(is(BPPARAM, "BiocParallelParam"))
        nworkers <- bpnworkers(BPPARAM)
    }
    X <- .h5file_seeds_to_paths(X, BPPARAM, nworkers)
    if (is.null(step) && progressmsg != "Progress")
        step <- progressmsg

    grid <- .colgridsize(X, nworkers, maxmem, workfactor, outfactor, outextra,
                         dense=dense, heldmem=heldmem, sinkout=sinkout,
                         sendblocks=.sends_blocks(X, BPPARAM, nworkers),
                         step=step, forked=.forked_workers(BPPARAM),
                         rowbands=rowbands, forkcopy=forkcopy)
    cir <- .splitColsInRanges(grid)
    nrowband <- attr(grid, "nrowband")
    if (!is.null(nrowband)) {
        FUN0 <- FUN
        FUN <- function(...) FUN0(..., nrowband=nrowband)
    }

    if (length(cir) > 1 && verbose) {
        sze <- howbig(as.numeric(nrow(X)), as.numeric(width(cir[[1]])),
                      representation="dense", type=type(X))
        cli_alert_info(sprintf("Splitting calculations in %d chunks of [%d, %d] and %s",
                               length(cir), nrow(X), width(cir[[1]]), as.character(sze)))
        if (!is.null(nrowband))
            cli_alert_info(sprintf("Processing each chunk in bands of %d rows",
                                   nrowband))
    } else if (length(cir) == 1 && !sinkout) ## serial execution in one call
        return(FUN(X, ..., verbose=verbose))

    FUN_WRAPPER <- function(colsrng, verbose, idpbe, WRAPPED_FUN, ...) {
        rng <- colsrng
        if (!is(X, "DelayedMatrix"))
            rng <- start(colsrng):end(colsrng)
        block <- if (sinkout && is(X, "DelayedMatrix"))
                     .read_block_range(X, 2L, colsrng)
                 else
                     X[, rng, drop=FALSE]
        res <- WRAPPED_FUN(block, ..., verbose=FALSE)
        if (verbose && is(idpbe, "environment"))
            cli_progress_update(id=get("idpb", envir=idpbe), width(colsrng))
        return(res)
    }

    if (sinkout)
        return(.ondisk_blocks(X, 2L, cir, FUN, FUN_WRAPPER, ...,
                              nworkers=nworkers, verbose=verbose,
                              progressmsg=progressmsg, BPPARAM=BPPARAM))
        
    totalncols <- ncol(X)
    serial <- is.null(BPPARAM) || nworkers <= 1L
    if (!serial) {
        ## 'BPPARAM' is a reference class object, so the following changes
        ## reach the object of the caller, which is restored on exit
        oldprogressbar <- bpprogressbar(BPPARAM)
        oldstoponerror <- bpstopOnError(BPPARAM)
        on.exit({
            bpprogressbar(BPPARAM) <- oldprogressbar
            bpstopOnError(BPPARAM) <- oldstoponerror
        }, add=TRUE)
        ## reporting progress wo/ cli, except when reducing by rounds
        bpprogressbar(BPPARAM) <- verbose && !is.function(combine)
        bpstopOnError(BPPARAM) <- FALSE
    }

    ## parallel execution of 'run', given the result of a previous execution
    ## whose failed elements are executed again, which it executes again once
    ## when some of them fail
    run_retrying <- function(run) {
        res <- bptry(run(list()))
        bpokmask <- .bp_ok(res)
        if (any(!bpokmask)) {
            .report_parallel_errors(res)
            cli_alert_warning("Trying to execute again the failing thread(s)")
            res <- bptry(run(res))
            bpokmask <- .bp_ok(res)
            if (any(!bpokmask)) {
                .report_parallel_errors(res)
                cli_abort(c("x"="Cancelling execution"))
            }
        }
        res
    }
    run_blocks <- function(rngs)
        run_retrying(function(BPREDO)
                         .bp_blocks(X, 2L, rngs, FUN, FUN_WRAPPER, ...,
                                    BPREDO=BPREDO, BPPARAM=BPPARAM))

    if (is.function(combine)) { ## reduced as they arrive, see above
        env <- new.env(parent=globalenv())
        assign("idpb", cli_progress_bar(progressmsg, total=totalncols),
               envir=env)
        widths <- function(rngs) sum(vapply(rngs, width, integer(1)))
        acc <- NULL
        add <- function(res)
            for (r in res)
                acc <<- if (is.null(acc)) r else combine(acc, r)
        if (serial) {
            for (rng in cir)
                add(list(FUN_WRAPPER(rng, verbose=verbose, idpbe=env,
                                     WRAPPED_FUN=FUN, ...)))
        } else if (is(X, "DelayedArray") || is(BPPARAM, "MulticoreParam")) {
            grps <- .group_ranges(cir, nworkers)
            add(run_retrying(function(BPREDO)
                    .gsva_bplapply(grps, FUN=COMBINE_GROUP_FUN,
                                   FUN_WRAPPER=FUN_WRAPPER, WRAPPED_FUN=FUN,
                                   combine=combine, ..., BPREDO=BPREDO,
                                   BPPARAM=BPPARAM)))
            if (verbose)
                cli_progress_update(id=get("idpb", envir=env),
                                    inc=widths(cir))
        } else {
            ## the socket workers run all the rounds, instead of being
            ## started anew for each of them
            if (!bpisup(BPPARAM)) {
                bpstart(BPPARAM)
                on.exit(bpstop(BPPARAM), add=TRUE)
            }
            rounds <- split(seq_along(cir), ceiling(seq_along(cir) / nworkers))
            for (ids in rounds) {
                add(run_blocks(cir[ids]))
                if (verbose)
                    cli_progress_update(id=get("idpb", envir=env),
                                        inc=widths(cir[ids]))
            }
        }
        cli_progress_done(get("idpb", envir=env))

        return(acc)
    }

    res <- NULL
    if (serial) { ## serial execution in chunks
        env <- new.env(parent=globalenv())
        assign("idpb", cli_progress_bar(progressmsg, total=totalncols), envir=env)
        res <- lapply(cir, FUN=FUN_WRAPPER, verbose=verbose,
                      idpbe=env, WRAPPED_FUN=FUN, ...)
        cli_progress_done(get("idpb", envir=env))
    } else ## parallel execution in chunks
        res <- run_blocks(cir)

    mines <- maxes <- NULL
    if (!is.null(attr(res[[1]], "min"))) { ## min and max enrichment scores stored by ssGSEA
        mines <- min(vapply(X=res, FUN=function(x) attr(x, "min"), FUN.VALUE=numeric(1)))
        maxes <- max(vapply(X=res, FUN=function(x) attr(x, "max"), FUN.VALUE=numeric(1)))
    }

    res <- .cbind_blocks(res)

    if (!is.null(mines)) { ## min and max enrichment scores stored by ssGSEA
        attr(res, "min") <- mines
        attr(res, "max") <- maxes
    }

    return(res)
}
