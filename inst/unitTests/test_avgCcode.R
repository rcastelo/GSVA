test_avgCcode <- function() {
    ## here we use the acronym AVG to refer to the average method for
    ## calculating enrichment scores
    message("Running unit tests for AVG C code without missing data")

    ## geneids: gene identifiers
    ## k: number of genesets
    ## m: size of gene sets
    sampleGeneSets <- function(geneids, k, m) {
        stopifnot(m < length(geneids)) ## QC

        gsets <- replicate(k, sample(geneids, m, replace=FALSE), simplify=FALSE)
        names(gsets) <- paste0("gs", seq_len(k))

        gsets
    }

    p <- 10 ## number of genes
    n <- 30 ## number of samples
    k <- 5  ## number of gene sets
    m <- 3  ## size of every gene set

    ## sample k-1 gene sets at random using a seed for reproducibility
    set.seed(123)
    gsets <- sampleGeneSets(paste0("g", 1:p), k=k-1, m=m)
    ## a fifth gene set is planted to check for nonNA propagation below
    gsets$gs5 <- paste0("g", 1:3)

    ## sample data from a standard normal distribution
    ## seeding the random number generator for reproducibility
    set.seed(123)
    x <- rnorm(p*n)
    y <- matrix(x, nrow=p, ncol=n,
                dimnames=list(paste0("g", 1:p), paste0("s", 1:n)))

    ## build AVG parameter object
    avgpar <- avgParam(y, gsets)

    famGaGS <- GSVA:::.filterAndMapGenesAndGeneSets(avgpar)

    filtDataMatrix <- famGaGS[["filteredDataMatrix"]]
    filtMappedGeneSets <- famGaGS[["filteredMappedGeneSets"]]

    wna_env <- new.env()
    assign("w", FALSE, envir=wna_env)

    ## calculate AVG scores using the R implementation
    sco_R <- GSVA:::.compute_average_scores_R(filtDataMatrix,
                                              filtMappedGeneSets,
                                              "mean", FALSE, "everything",
                                              1, wna_env, FALSE)

    ## calculate AVG scores using the C implementation
    sco_C <- GSVA:::.compute_average_scores_block(filtDataMatrix,
                                              filtMappedGeneSets,
                                              "mean", FALSE, "everything",
                                              1, wna_env, FALSE)
    dimnames(sco_C) <- dimnames(sco_R)

    ## both approaches to calculate AVG scores must give the same result
    checkEqualsNumeric(sco_R, sco_C)

    ##
    ## with missing data
    ##
    message("Running unit tests for AVG C code with missing data")

    set.seed(123)
    x[sample(1:(n*p), size=floor(0.05*n*p), replace=FALSE)] <- NA ## 5% missing data
    y <- matrix(x, nrow=p, ncol=n,
                dimnames=list(paste0("g", 1:p), paste0("s", 1:n)))
    ## remove some NAs to check for correct nonNA value propagation
    y[1, is.na(y[1, ])] <- rnorm(sum(is.na(y[1, ])))
    y[2, is.na(y[2, ])] <- rnorm(sum(is.na(y[2, ])))
    y[3, is.na(y[3, ])] <- rnorm(sum(is.na(y[3, ])))

    ## build GSVA parameter object discarding NA values
    avgpar <- avgParam(y, gsets, use="na.rm")

    famGaGS <- GSVA:::.filterAndMapGenesAndGeneSets(avgpar)

    filtDataMatrix <- famGaGS[["filteredDataMatrix"]]
    filtMappedGeneSets <- famGaGS[["filteredMappedGeneSets"]]

    wna_env <- new.env()
    assign("w", FALSE, envir=wna_env)

    ## calculate AVG scores using the R implementation
    sco_R <- GSVA:::.compute_average_scores_R(filtDataMatrix,
                                              filtMappedGeneSets,
                                              "mean", TRUE, "na.rm",
                                              1, wna_env, FALSE)

    ## calculate AVG scores using the C implementation
    sco_C <- GSVA:::.compute_average_scores_block(filtDataMatrix,
                                              filtMappedGeneSets,
                                              "mean", TRUE, "na.rm",
                                              1, wna_env, FALSE)
    dimnames(sco_C) <- dimnames(sco_R)

    ## both approaches to calculate AVG scores must give the same result
    checkEqualsNumeric(sco_R, sco_C)

    ## build AVG parameter object propagating NA values
    avgpar <- avgParam(y, gsets, use="everything")

    ## calculate AVG scores using the R implementation
    sco_R <- GSVA:::.compute_average_scores_R(filtDataMatrix,
                                              filtMappedGeneSets,
                                              "mean", FALSE, "everything",
                                              1, wna_env, FALSE)

    ## calculate AVG scores using the C implementation
    sco_C <- GSVA:::.compute_average_scores_block(filtDataMatrix,
                                              filtMappedGeneSets,
                                              "mean", FALSE, "everything",
                                              1, wna_env, FALSE)
    dimnames(sco_C) <- dimnames(sco_R)

    ## both approaches to calculate AVG scores must give the same result
    checkEqualsNumeric(sco_R, sco_C)

    message("Running unit tests for GSVA C code with sparse data")

    ## check now the C code on sparse input data
    library(Matrix)
    library(SparseArray)

    p <- 100 ## number of genes
    n <- 50  ## number of samples
    k <- 15  ## number of gene sets
    m <- 5   ## size of gene sets

    ## sample k gene sets at random using a seed for reproducibility
    set.seed(123)
    gsets <- sampleGeneSets(paste0("g", 1:p), k=k, m=m)

    ## build a random sparse matrix with 85% sparsity
    set.seed(123)
    x <- numeric(p*n)
    idx <- sample(length(x), size=round(length(x)*0.15)) ## 85% sparsity
    x[idx] <- rnorm(length(idx))
    y <- matrix(x, nrow=p, ncol=n,
                dimnames=list(paste0("g", 1:p) , paste0("s", 1:n)))
    y <- Matrix(y, sparse=TRUE)

    ## build AVG parameter object
    avgpar <- avgParam(y, gsets)

    famGaGS <- GSVA:::.filterAndMapGenesAndGeneSets(avgpar)

    filtDataMatrix <- famGaGS[["filteredDataMatrix"]]
    filtMappedGeneSets <- famGaGS[["filteredMappedGeneSets"]]

    wna_env <- new.env()
    assign("w", FALSE, envir=wna_env)

    ## calculate AVG scores using the R implementation
    sco_R <- GSVA:::.compute_average_scores_R(filtDataMatrix,
                                              filtMappedGeneSets,
                                              "mean", FALSE, "everything",
                                              1, wna_env, FALSE)

    ## calculate AVG scores using the C implementation
    sco_C <- GSVA:::.compute_average_scores_block(filtDataMatrix,
                                              filtMappedGeneSets,
                                              "mean", FALSE, "everything",
                                              1, wna_env, FALSE)
    dimnames(sco_C) <- dimnames(sco_R)

    ## both approaches to calculate AVG scores must give the same result
    checkEqualsNumeric(sco_R, sco_C)

    ## check it now with an SVT_SparseMatrix object
    y <- SparseArray(y)

    ## build AVG parameter object
    avgpar <- avgParam(y, gsets)

    famGaGS <- GSVA:::.filterAndMapGenesAndGeneSets(avgpar)

    filtDataMatrix <- famGaGS[["filteredDataMatrix"]]
    filtMappedGeneSets <- famGaGS[["filteredMappedGeneSets"]]

    wna_env <- new.env()
    assign("w", FALSE, envir=wna_env)

    ## calculate AVG scores using the R implementation
    sco_R <- GSVA:::.compute_average_scores_R(filtDataMatrix,
                                              filtMappedGeneSets,
                                              "mean", FALSE, "everything",
                                              1, wna_env, FALSE)

    ## calculate AVG scores using the C implementation
    sco_C <- GSVA:::.compute_average_scores_block(filtDataMatrix,
                                              filtMappedGeneSets,
                                              "mean", FALSE, "everything",
                                              1, wna_env, FALSE)
    dimnames(sco_C) <- dimnames(sco_R)

    ## both approaches to calculate AVG scores must give the same result
    checkEqualsNumeric(sco_R, sco_C)
}

test_avgInputTypes <- function() {

    message("Running unit tests for AVG with integer and sparse input data")

    suppressPackageStartupMessages({
        library(Matrix)
        library(SparseArray)
        library(HDF5Array)
    })

    set.seed(123)
    m <- matrix(rpois(200 * 150, 1), nrow=200, ncol=150,
                dimnames=list(paste0("g", 1:200), paste0("s", 1:150)))
    gsets <- list(gs1=paste0("g", 1:20), gs2=paste0("g", 21:60))
    ref <- rbind(colMeans(m[1:20, ]), colMeans(m[21:60, ]))
    h5 <- writeHDF5Array(as(m, "SVT_SparseMatrix"), as.sparse=TRUE)

    ## integer and double values, in dense and sparse matrices, in main memory
    ## and on disk, give the same average scores, without warning that sparse
    ## data is converted into a dense matrix
    inputs <- list(m * 1.0, m, as(m * 1.0, "dgCMatrix"),
                   as(m, "SVT_SparseMatrix"), as(m * 1.0, "SVT_SparseMatrix"),
                   h5)
    ## SparseArray warns about omp_pause_resource() on every call to its C
    ## code under the LLVM OpenMP runtime (e.g., Windows arm64), which is
    ## unrelated to GSVA and therefore ignored here
    for (x in inputs) {
        es <- withCallingHandlers(gsva(avgParam(x, gsets), verbose=FALSE),
                  warning=function(w) {
                      if (grepl("omp_pause_resource", conditionMessage(w)))
                          invokeRestart("muffleWarning")
                      stop(conditionMessage(w))
                  },
                  message=function(m) {
                      if (grepl("dense matrix", conditionMessage(m)))
                          stop(conditionMessage(m))
                  })
        checkEqualsNumeric(ref, as.matrix(es))
    }

    ## sparse data on disk is loaded in main memory as sparse
    checkTrue(is(GSVA:::.check_sparse_load_input_expr(h5, "average", NA, NA, 2,
                                                      FALSE, FALSE),
                 "SVT_SparseMatrix"))
}

test_avgLacunarSVT <- function() {
    message("Running unit tests for AVG C code with lacunar SVT_SparseMatrix")

    suppressPackageStartupMessages(library(SparseArray))

    m <- matrix(0, nrow=10, ncol=6,
                dimnames=list(paste0("g", 1:10), paste0("s", 1:6)))
    ## columns 1, 2, and 6 contain only 0s and 1s, producing lacunar leaves
    ## in SVT_SparseMatrix; column 5 has different nonzero rows than column 6
    ## to verify offsets are copied rather than reused across columns
    m[c(2, 5, 8), 1] <- 1
    m[c(3, 6, 9), 2] <- 1
    m[c(1, 4, 7), 3] <- 2
    m[c(2, 5, 8, 10), 4] <- 3
    m[c(1, 2, 3, 6, 9), 5] <- 4
    m[c(4, 7, 10), 6] <- 1

    gsets <- list(gs1=c("g1", "g2", "g3"),
                  gs2=c("g4", "g5", "g6"),
                  gs3=c("g7", "g8", "g9"))

    ref <- as.matrix(gsva(avgParam(as(m, "dgCMatrix"), gsets, verbose=FALSE),
                          verbose=FALSE))

    svt_dbl <- as(m, "SVT_SparseMatrix")
    checkTrue(is.null(svt_dbl@SVT[[1]][[1]]))
    checkTrue(is.null(svt_dbl@SVT[[6]][[1]]))
    es_dbl <- as.matrix(gsva(avgParam(svt_dbl, gsets, verbose=FALSE),
                             verbose=FALSE))
    checkEqualsNumeric(ref, es_dbl)

    mi <- m
    storage.mode(mi) <- "integer"
    svt_int <- as(mi, "SVT_SparseMatrix")
    checkTrue(is.null(svt_int@SVT[[1]][[1]]))
    checkTrue(is.null(svt_int@SVT[[6]][[1]]))
    es_int <- as.matrix(gsva(avgParam(svt_int, gsets, verbose=FALSE),
                             verbose=FALSE))
    checkEqualsNumeric(ref, es_int)
}
