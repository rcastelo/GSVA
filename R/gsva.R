#' @title Gene Set Variation Analysis
#' 
#' @description Estimates GSVA enrichment scores.
#' 
#' @param param A parameter object of one of the following classes:
#' * A [`gsvaParam`] object built using the constructor function
#' [`gsvaParam`].
#'   This object will trigger `gsva()` to use the GSVA algorithm by
#'   Hänzelmann et al. (2013).
#' * A [`plageParam`] object built using the constructor function
#' [`plageParam`].
#'   This object will trigger `gsva()` to use the PLAGE algorithm by
#'   Tomfohr et al. (2005).
#' * A [`zscoreParam`] object built using the constructor function
#' [`zscoreParam`].
#'   This object will trigger `gsva()` to use the combined z-score algorithm by
#'   Lee et al. (2008).
#' * A [`ssgseaParam`] object built using the constructor function
#' [`ssgseaParam`].
#'   This object will trigger `gsva()` to use the ssGSEA algorithm by
#'   Barbie et al. (2009).
#'
#' @param verbose Gives information about each calculation step. Default: `TRUE`.
#' 
#' @param BPPARAM An object of class `BiocParallelParam` specifying parameters
#'   related to the parallel execution of some of the tasks and calculations
#'   within this function.
#' 
#' @param maxmem A vector of length 1 either specifying a number in bytes, or
#' a character string with either the word `auto` (default), or a number
#' followed by a suffix indicating kilobytes (K), megabytes (M), gigabytes (G)
#' or terabytes (T), which GSVA will use to attempt bounding the maximum amount
#' of main memory used across all threads of execution to that given quantity.
#' By default `maxmem="auto"`, indicating that the maximum memory will be the
#' 90% of the total main memory, as calculated by
#' [`Sys.meminfo()`][memuse::Sys.meminfo] or, when it is smaller, of the
#' memory limit of the job or container where R runs, such as a job of the
#' SLURM workload manager. To avoid setting any bound on the maximum memory,
#' use `maxmem=Inf`. Note that the amount of main memory used in an R session
#' or script may depend on other commands and packages used in that same
#' session or script. In particular, each R process running GSVA, the main one
#' and each of its parallel workers in `BPPARAM`, takes by itself the memory
#' allocated by R in the session where GSVA runs, besides the expression data
#' given to it, and about 0.3 GB more (0.45 GB on macOS); loading GSVA and the
#' packages it depends on takes about 0.6 GB in a new R session. This includes
#' forked workers, such
#' as those of a [`MulticoreParam`][BiocParallel::MulticoreParam-class]
#' object, which end up taking most of that memory as their own while they
#' run, together with about one third of sparse expression data held in main
#' memory, except when stored in a `dgCMatrix` object. Parallel workers not
#' forked from the main R process, such as those of a
#' [`SnowParam`][BiocParallel::SnowParam-class] object, are new R processes,
#' which take about 0.9 GB each (1.05 GB on macOS) for loading GSVA and the
#' packages it depends on. The memory that GSVA
#' estimates includes the expression data given to it, with all the assays of
#' a `SummarizedExperiment` object held in main memory, and the other objects
#' of the R session, once for the main R process and each forked worker, which
#' overestimates the memory
#' of forked workers when these objects are large matrices, because forked
#' workers share their memory with the main R process; when such objects are
#' present, consider removing them before running GSVA. Before starting its
#' calculations, GSVA gives a warning when the
#' memory it estimates they require exceeds `maxmem`, suggesting to use fewer
#' parallel workers or a larger `maxmem`. The memory taken by each R process
#' can be set with the option `GSVA.workermem`, in bytes, and this check can be
#' disabled with `options(GSVA.check_memory=FALSE)`.
#'
#' @param device The computational device to use. Options are "auto" (default),
#' "cpu", or "gpu". When set to "auto", the function attempts to use the GPU,
#' falling back to the CPU if no GPU is detected. The GPU calculates the
#' enrichment scores in single precision. The scores of the two devices then
#' differ in about the seventh significant digit. Gene sets whose weights would
#' not survive single precision are calculated on the CPU, as well as all gene
#' sets when the data have missing values, and "auto" then selects the CPU.
#' The GPU calculates the scores in the main R process, without the parallel
#' workers of `BPPARAM`, which are used by the other calculations; a process
#' forked from an R session that has already used the GPU, such as a worker of
#' a [`MulticoreParam`][BiocParallel::MulticoreParam-class] object, cannot use
#' it, and "auto" then selects the CPU.
#'
#' @return A gene-set by sample matrix of GSVA enrichment scores stored in a
#' container object of the same type as the input expression data container,
#' except for the fact that enrichment scores are always dense, irrespective of
#' whether the input is sparse, such as in single-cell data. If the input was a
#' base matrix, a [`dgCMatrix`][Matrix::dgCMatrix-class], a
#' [`SVT_SparseMatrix`][SparseArray::SVT_SparseMatrix-class], or a 
#' [`DelayedMatrix`][DelayedArray::DelayedMatrix-class] object, then the output
#' will be either a base matrix object or a
#' [`DelayedMatrix`][DelayedArray::DelayedMatrix-class], with the gene sets
#' employed in the calculations stored in an attribute called `geneSets` of that
#' object. If the input was an `ExpressionSet` object, then the output will be
#' also an `ExpressionSet` object with the gene sets employed in the
#' calculations stored in an attribute called `geneSets`. If the input was an
#' object of either class
#' [`SummarizedExperiment`][SummarizedExperiment::SummarizedExperiment-class],
#' [`SingleCellExperiment`][SingleCellExperiment::SingleCellExperiment-class],
#' or [`SpatialExperiment`][SpatialExperiment::SpatialExperiment-class],
#' then the output will be of the same class, where enrichment scores will be
#' stored in an assay called `es` and the gene sets employed in the
#' calculations will be stored in the `rowData` slot of the object under the
#' column name `gs`.
#' 
#' @seealso [`gsvaParam`], [`plageParam`], [`zscoreParam`], [`ssgseaParam`],
#' [`BiocParallelParam`][BiocParallel::BiocParallelParam-class],
#' [`gsvaRowNorm`], [`gsvaColRanks`], [`gsvaColScores`]
#'
#' @aliases gsva
#' @name gsva
#' @rdname gsva
#' 
#' @references Barbie, D.A. et al. Systematic RNA interference reveals that
#' oncogenic KRAS-driven cancers require TBK1.
#' *Nature*, 462(5):108-112, 2009.
#' \doi{10.1038/nature08460}
#'
#' @references Hänzelmann, S., Castelo, R. and Guinney, J. GSVA: Gene set
#' variation analysis for microarray and RNA-Seq data.
#' *BMC Bioinformatics*, 14:7, 2013.
#' \doi{10.1186/1471-2105-14-7}
#'
#' @references Lee, E. et al. Inferring pathway activity toward precise
#' disease classification.
#' *PLoS Comp Biol*, 4(11):e1000217, 2008.
#' \doi{10.1371/journal.pcbi.1000217}
#'
#' @references Tomfohr, J. et al. Pathway level analysis of gene expression
#' using singular value decomposition.
#' *BMC Bioinformatics*, 6:225, 2005.
#' \doi{10.1186/1471-2105-6-225}
#'
#' @examples
#' library(GSVA)
#' library(limma)
#' 
#' p <- 10 ## number of genes
#' n <- 30 ## number of samples
#' nGrp1 <- 15 ## number of samples in group 1
#' nGrp2 <- n - nGrp1 ## number of samples in group 2
#' 
#' ## consider three disjoint gene sets
#' geneSets <- list(set1=paste("g", 1:3, sep=""),
#'                  set2=paste("g", 4:6, sep=""),
#'                  set3=paste("g", 7:10, sep=""))
#'
#' ## sample data from a normal distribution with mean 0 and st.dev. 1
#' y <- matrix(rnorm(n*p), nrow=p, ncol=n,
#'             dimnames=list(paste("g", seq_len(p), sep=""),
#'                           paste("s", seq_len(n), sep="")))
#'
#' ## genes in set1 are expressed at higher levels in the last 'nGrp1+1' to 'n' samples
#' y[geneSets$set1, (nGrp1+1):n] <- y[geneSets$set1, (nGrp1+1):n] + 2
#' 
#' ## build design matrix
#' design <- cbind(sampleGroup1=1, sampleGroup2vs1=c(rep(0, nGrp1), rep(1, nGrp2)))
#' 
#' ## fit linear model
#' fit <- lmFit(y, design)
#' 
#' ## estimate moderated t-statistics
#' fit <- eBayes(fit)
#' 
#' ## genes in set1 are differentially expressed
#' topTable(fit, coef="sampleGroup2vs1")
#' 
#' ## build GSVA parameter object
#' gsvapar <- gsvaParam(y, geneSets)
#' 
#' ## estimate GSVA enrichment scores for the three sets
#' gsva_es <- gsva(gsvapar)
#' 
#' ## fit the same linear model now to the GSVA enrichment scores
#' fit <- lmFit(gsva_es, design)
#' 
#' ## estimate moderated t-statistics
#' fit <- eBayes(fit)
#' 
#' ## set1 is differentially expressed
#' topTable(fit, coef="sampleGroup2vs1")
NULL

#' @aliases gsva,gsvaParam-method
#' @importFrom cli cli_alert_info cli_alert_success
#' @importFrom utils packageDescription
#' @rdname gsva
#' @exportMethod gsva
setMethod("gsva", signature(param="gsvaParam"),
          function(param,
                   verbose=TRUE,
                   BPPARAM=SerialParam(progressbar=verbose),
                   maxmem="auto",
                   device=c("auto", "cpu", "gpu")) {

              if (verbose) {
                  pkgversion <- packageDescription("GSVA")[["Version"]]
                  cli_alert_info("GSVA version {pkgversion}")
                  ## the steps do not show their own start and end messages,
                  ## which are shown again after gsva() ends, also on errors
                  gsva_global$show_start_and_end_messages <- FALSE
                  on.exit(gsva_global$show_start_and_end_messages <- TRUE,
                          add=TRUE)
              }

              .check_bpparam(BPPARAM)
              ## the steps do not check the CPU cores again
              oldcores <- gsva_global$check_cores
              gsva_global$check_cores <- FALSE
              on.exit(gsva_global$check_cores <- oldcores, add=TRUE)

              device <- .resolve_device(match.arg(device), anyNA(param))

              ## the memory required by the three steps is checked before
              ## running them, and not again by each of them
              .check_gsva_mem(param, BPPARAM,
                              .check_maxmem(param, maxmem=maxmem,
                                            verbose=FALSE))
              gsva_global$check_memory <- FALSE
              on.exit(gsva_global$check_memory <- TRUE, add=TRUE)

              ## the steps whose blocks are narrower than the chunks of the
              ## input data on disk give one warning for all of them at the
              ## end, see .check_chunk_blocks()
              oldcb <- .start_chunk_blocks()
              cbdone <- FALSE
              on.exit(if (!cbdone) gsva_global$chunkblocks <- oldcb,
                      add=TRUE)

              gsvarnorm <- gsvaRowNorm(param=param, verbose=verbose,
                                       dropExistingAssays=TRUE,
                                       errorOnTooFewRows=TRUE,
                                       BPPARAM=BPPARAM, maxmem=maxmem)

              ## the input data in main memory remains allocated while the
              ## next steps run, which their blocks cannot take
              gsva_global$heldmem <- .input_held_mem(param)
              gsva_global$heldshared <- .input_shared_mem(param)
              on.exit({
                  gsva_global$heldmem <- 0
                  gsva_global$heldshared <- 0
              }, add=TRUE)

              gsvaranks <- gsvaColRanks(rowNormExprData=gsvarnorm,
                                        verbose=verbose,
                                        dropExistingAssays=TRUE,
                                        BPPARAM=BPPARAM,
                                        maxmem=maxmem)
              ## the row normalization is not needed by the calculation of
              ## the scores, and its memory is released before it starts, on
              ## big data, where the time of a full collection of garbage is
              ## small compared to the one of the calculations
              wasbig <- ncol(gsvarnorm) > 10000
              rm(gsvarnorm)
              if (wasbig)
                  invisible(gc())

              es <- gsvaColScores(rankExprData=gsvaranks, verbose=verbose,
                                  BPPARAM=BPPARAM, maxmem=maxmem,
                                  device=device)
              .end_chunk_blocks(oldcb)
              cbdone <- TRUE

              if (verbose)
                  cli_alert_success("Calculations finished")
              
              return(es)
          })


#' @title The `gsvaParam` class
#'
#' @description Objects of class `gsvaParam` contain the parameters for running
#' the `GSVA` method.
#'
#' @details In addition to a number of parameters shared with all methods
#' implemented by package GSVA, `GSVA` takes six method-specific parameters.
#' All of these parameters are described in detail below.
#'
#' @param exprData The expression data set.  Must be one of the classes
#' supported by [`GsvaExprData-class`].  For a list of these classes, see its
#' help page using `help(GsvaExprData)`.
#'
#' @param geneSets The gene sets.  Must be one of the classes supported by
#' [`GsvaGeneSets-class`].  For a list of these classes, see its help page using
#' `help(GsvaGeneSets)`.
#' 
#' @param assay Character vector of length 1.  The name of the assay to use in
#' case `exprData` is a multi-assay container, otherwise ignored.  By default,
#' an assay called 'logcounts' will be used if present, otherwise the first
#' assay is used.
#' 
#' @param annotation An object of class `GeneIdentifierType` from
#' package `GSEABase` describing the gene identifiers used as the row names of
#' the expression data set.  See `GeneIdentifierType` for help on available
#' gene identifier types and how to construct them.  This
#' information can be used to map gene identifiers occurring in the gene sets.
#' 
#' If the default value `NULL` is provided, an attempt will be made to extract
#' the gene identifier type from the expression data set provided as `exprData`
#' (by calling [`gsvaAnnotation`] on it).  If still not successful, the
#' `NullIdentifier()` will be used as the gene identifier type, gene identifier
#' mapping will be disabled and gene identifiers used in expression data set
#' and gene sets can only be matched directly.
#' 
#' @param minSize Numeric vector of length 1.  Minimum size of the resulting
#' gene sets after gene identifier mapping. By default, the minimum size is 1.
#' 
#' @param maxSize Numeric vector of length 1.  Maximum size of the resulting
#' gene sets after gene identifier mapping. By default, the maximum size is
#' `Inf`.
#' 
#' @param rowNorm Character vector of length 1 denoting the method to use for
#' row normalization of the input expression data. The value `rowNorm="ecdf"`
#' will perform a row normalization of the input expression data by
#' transforming the expression values of each row using an empirical
#' cumulative distribution function (ECDF) built from the same gene expression
#' profile. The value `rowNorm="clr"` will perform a centered log-ratio (CLR)
#' transformation of each row, dividing its values by their geometric mean,
#' which requires positive values and, on sparse input data processed with
#' `sparse=TRUE`, uses only the nonzero values, leaving zeros intact. The
#' default value `rowNorm="auto"` will select `"clr"` when the input
#' expression data is sparse, is processed with `sparse=TRUE`, and its nonzero
#' values are positive, which is the case of normalized single-cell and
#' spatial transcriptomics data, and `"ecdf"` otherwise; the nonzero values of
#' sparse data stored on disk, whose number is known without reading them, or
#' estimated from a sample of the data, are checked on a sample of them, and
#' when they include nonpositive values that the sample missed, the CLR
#' transformation gives an error suggesting `rowNorm="ecdf"`. The value
#' `rowNorm="none"` will skip the row normalization step.
#'
#' @param kcdf Character vector of length 1 denoting the kernel to use during
#' the non-parametric estimation of the empirical cumulative distribution
#' function (ECDF) of expression levels across samples. The value `kcdf="auto"`
#' will allow GSVA to automatically choose one of the possible values. The
#' value `kcdf="Gaussian"` is suitable when input expression values are
#' continuous, such as microarray fluorescent units in logarithmic scale,
#' RNA-seq log-CPMs, log-RPKMs, or log-TPMs. When input expression values are
#' integer counts, such as those derived from RNA-seq experiments, then this
#' argument should be set to `kcdf="Poisson"`. When we do not want to use a
#' kernel approach for the estimation of the ECDF, then we should set
#' `kcdf="none"`.
#'
#' @param kcdfNoneMinSampleSize Integer vector of length 1. When `kcdf="auto"`,
#' this parameter decides at what minimum sample size `kcdf="none"`, i.e., the
#' estimation of the empirical cumulative distribution function (ECDF) of
#' expression levels across samples is performed directly without using a
#' kernel. By default, this value is set to 200; see the `kcdf` slot.
#'
#' @param tau Numeric vector of length 1.  The exponent defining the weight of
#' the tail in the random walk performed by the `GSVA` (Hänzelmann et al.,
#' 2013) method.  The default value is 1 as described in the paper.
#'
#' @param maxDiff Logical vector of length 1 which offers two approaches to
#' calculate the enrichment statistic (ES) from the KS random walk statistic.
#' * `FALSE`: ES is calculated as the maximum distance of the random walk
#' from 0. This approach produces a distribution of enrichment scores that is
#' bimodal, but it can give large enrichment scores to gene sets whose genes
#' are not concordantly activated in one direction only.
#' * `TRUE` (the default): ES is calculated as the magnitude difference between
#' the largest positive and negative random walk deviations. This default value
#' gives larger enrichment scores to gene sets whose genes are concordantly
#' activated in one direction only.
#'
#' @param absRanking Logical vector of length 1 used only when `maxDiff=TRUE`.
#' When `absRanking=FALSE` (default) a modified Kuiper statistic is used to
#' calculate enrichment scores, taking the magnitude difference between the
#' largest positive and negative random walk deviations. When
#' `absRanking=TRUE` the original Kuiper statistic that sums the largest
#' positive and negative random walk deviations is used.
#' 
#' @param sparse Logical vector of length 1 used only when the input expression
#' data in `exprData` is stored in a sparse matrix (e.g., a `dgCMatrix` or a
#' `SingleCellExperiment` object storing the expression data in a `dgCMatrix`).
#' In such a case, when `sparse=TRUE` (default), a sparse version of the GSVA
#' algorithm will be applied. Otherwise, when `sparse=FALSE`, the classical
#' version of the GSVA algorithm will be used.
#'
#' @param checkNA Character vector of length 1 specifying whether the input
#' expression data should be checked for the presence of missing values (`NA`
#' or `NaN`). This must be one of the strings `"auto"` (default), `"yes"`, or
#' `"no"`. The default value `"auto"` means that the software will perform that
#' check only when the input expression data is provided as a base `matrix`, an
#' `ExpressionSet` or a `SummarizedExperiment` object, while every other type
#' of input expression data container (e.g., `SingleCellExperiment`, etc.) will
#' not be checked. If `checkNA="yes"`, then the input expression data will be
#' checked for missing values irrespective of the object class of the data
#' container, and if `checkNA="no"`, then that check will not be performed.
#'
#' @param use Character vector of length 1 specifying a policy for dealing with
#' missing values (`NA` or `NaN`) in the input expression data argument
#' `exprData`. It only applies when either `checkNA="yes"`, or `checkNA="auto"`
#' (see the `checkNA` parameter. The argument value must be one of the strings
#' `"everything"` (default), `"all.obs"`, or `"na.rm"`. The policy of the
#' default value `"everything"` consists of propagating missing values so that
#' the resulting enrichment score will be `NA`, whenever one or more of its
#' contributing values is missing, giving a warning when that happens. When
#' `use="all.obs"`, the presence of `NA`s in the input expression data will
#' produce an error. Finally, when `use="na.rm"`, missing values in the input
#' expression data will be removed from calculations, giving a warning when that
#' happens, and giving an error if no values are left after removing the missing
#' values.
#'
#' @param filterRows Logical vector of length 1, indicating whether the rows in,
#' the input expression data, typically corresponding to transcripts, genes or
#' proteins, should be filtered for constant expression across columns,
#' typically corresponding to samples or cells, with respect to all available
#' (nonmissing) values and to the non-zero values. By default, this slot is set
#' to `TRUE` and the user may set it to `FALSE` when there is absolute certainty
#' that no such rows exist in the input expression data, since this may save
#' running time, especially with data sets with hundreds of thousands or
#' millions of columns.
#'
#' @param ondisk Character vector of length 1 denoting whether an on-disk backend
#' should be used to reduce the memory footprint. The default value
#' `ondisk="auto"` will attempt to load all the data in main memory when the
#' input nonzero values fit in main memory, otherwise it will attempt working
#' with an on-disk data structure that reduces de memory footprint. When
#' `ondisk="yes"` it will attempt to work with an on-disk data structure, while
#' when `ondisk="no"` it will attempt to load all the data in main memory.
#'
#' @param verbose Logical vector of length 1. It gives information about some
#' decisions made by the software during parameter object construction when
#' `verbose=TRUE` (default) and remains silent otherwise.
#'
#' @return A new [`gsvaParam-class`] object.
#'
#' @seealso [`GeneIdentifierType`][GSEABase::GeneIdentifierType-class],
#' [`matrix`],
#' \code{\link[Biobase]{ExpressionSet}},
### we are using the plain Rd above because
###  #' [`ExpressionSet`][Biobase::ExpressionSet-class],
### results in the following R CMD check NOTE:
### Non-topic package-anchored link(s) in Rd file 'gsvaParam-class.Rd':
###  ‘[Biobase:class.ExpressionSet]{ExpressionSet}’
#' [`SummarizedExperiment`][SummarizedExperiment::SummarizedExperiment-class],
#' [`SingleCellExperiment`][SingleCellExperiment::SingleCellExperiment-class],
#' [`SpatialExperiment`][SpatialExperiment::SpatialExperiment-class]
#'
#' @references Hänzelmann, S., Castelo, R. and Guinney, J. GSVA: Gene set
#' variation analysis for microarray and RNA-Seq data.
#' *BMC Bioinformatics*, 14:7, 2013.
#' \doi{10.1186/1471-2105-14-7}
#'
#' @examples
#' suppressPackageStartupMessages({
#' library(GSEABase)
#' library(GSVA)
#' library(GSVAdata)
#' })
#'
#' data(geneprotExpCostaEtAl2021)
#' data(c2BroadSets)
#' 
#' ## for simplicity, use only a subset of the sample data
#' se <- geneExpCostaEtAl2021[1:1000, ]
#' gsc <- c2BroadSets[1:100]
#' gp1 <- gsvaParam(se, gsc)
#' gp1
#'
#'
#' @importFrom methods new
#' @importFrom cli cli_abort cli_alert_warning
#' @importFrom utils capture.output
#' @rdname gsvaParam-class
#' 
#' @export
gsvaParam <- function(exprData, geneSets,
                      assay=NA_character_, annotation=NULL,
                      minSize=1, maxSize=Inf,
                      rowNorm=c("auto", "ecdf", "clr", "none"),
                      kcdf=c("auto", "Gaussian", "Poisson", "none"),
                      kcdfNoneMinSampleSize=200, tau=1, maxDiff=TRUE,
                      absRanking=FALSE, sparse=TRUE,
                      checkNA=c("auto", "yes", "no"),
                      use=c("everything", "all.obs", "na.rm"),
                      filterRows=TRUE,
                      ondisk=c("auto", "yes", "no"),
                      verbose=TRUE) {

    .check_input_expr_gene_sets(exprData, geneSets)
    geneSets <- .remove_duplicated_genes(geneSets)

    rowNorm <- match.arg(rowNorm)
    kcdf <- match.arg(kcdf)
    kcdfNoneMinSampleSize <- as.integer(kcdfNoneMinSampleSize)
    checkNA <- match.arg(checkNA)
    use <- match.arg(use)
    ondisk <- match.arg(ondisk)

    ## check assay parameter and assay names
    assay <- .check_assayNames(assay, exprData, verbose)

    ## check for presence of valid row/feature names
    exprData <- .check_rowNames(expr=exprData, useDummyNames=TRUE,
                                verbose=verbose)

    xa <- gsvaAnnotation(exprData)
    if(is.null(xa)) {
        if(is.null(annotation)) {
            annotation <- NullIdentifier()
        }
    } else {
        if(is.null(annotation)) {
            annotation <- xa
        } else {
            msg <- sprintf(paste0("using argument annotation='%s' and ",
                                  "ignoring exprData annotation ('%s')"),
                           capture.output(annotation), capture.output(xa))
            cli_alert_info(msg)
        }
    }

    naparam <- .check_for_na_values(exprData=exprData, assay=assay,
                                    checkNA=checkNA, use=use)

    if (!is_sparse(unwrapData(exprData, assay))) ## use sparse regime only
        sparse <- FALSE                          ## when input is sparse
    ## the smallest nonzero value, which rowNorm="auto" needs, is found while
    ## counting or estimating the nonzero values
    nzc <- .estimate_nzcount(exprData, assay, verbose,
                             nzmin=(rowNorm == "auto" && sparse))
    if (rowNorm == "auto")
        rowNorm <- .auto_rownorm(sparse, attr(nzc, "nzmin"),
                                 attr(nzc, "nzminexact"), verbose)
    nzc <- as.numeric(nzc)

    if (!filterRows) {
        cli_alert_warning("filterRows=FALSE and rows with constant values will not be filtered out")
        cli_alert_warning("Use it only if you are sure that such rows are not present in the input data")
    }

    param <- new("gsvaParam",
                 exprData=exprData, geneSets=geneSets,
                 assay=assay, annotation=annotation,
                 minSize=minSize, maxSize=maxSize,
                 rowNorm=rowNorm, kcdf=kcdf,
                 kcdfNoneMinSampleSize=kcdfNoneMinSampleSize,
                 tau=as.double(tau), maxDiff=maxDiff, absRanking=absRanking,
                 sparse=sparse, checkNA=checkNA, didCheckNA=naparam$didCheckNA,
                 anyNA=naparam$any_na, use=use, filterRows=filterRows,
                 nzcount=nzc, ondisk=ondisk)

    maxmem <- .check_maxmem(param, maxmem="auto", verbose=verbose)
    .check_ondisk(param, first=NA, last=NA, whdim=1, recompute_nzcount=FALSE,
                  maxmem=maxmem, verbose=verbose)

    return(param)
}

## ----- setters for gsvaParam -----

#' @param object For the replacement method, an object of class
#' [`gsvaParam-class`].
#'
#' @param value For the replacement method, an object of the classes supported
#' by [`GsvaGeneSets-class`].
#'
#' @aliases geneSets<-
#' @aliases geneSets<-,gsvaParam,GsvaGeneSets-method
#' @rdname gsvaParam-class
#' @exportMethod geneSets
setReplaceMethod("geneSets", signature=signature(object="gsvaParam",
                                                 value="GsvaGeneSets"),
                 function(object, value) {
                   object@geneSets <- .remove_duplicated_genes(value)
                   object
                 })

## ----- validator -----

setValidity("gsvaParam", function(object) {
    inv <- NULL
    xd <- object@exprData
    dd <- dim(xd)
    ## an <- gsvaAssayNames(xd) ## incompabitle w/ dropExistingAssays=TRUE
    oa <- object@assay
    
    if(dd[1] == 0) {
        inv <- c(inv, "@exprData has 0 rows")
    }
    if(dd[2] == 0) {
        inv <- c(inv, "@exprData has 0 columns")
    }
    if(length(object@geneSets) == 0) {
        inv <- c(inv, "@geneSets has length 0")
    }
    if(length(oa) != 1) {
        inv <- c(inv, "@assay must be of length 1")
    }
    ## this is incompatible with using dropExistingAssays=TRUE
    ## if(.isCharLength1(oa) && .isCharNonEmpty(an) && (!(oa %in% an))) {
    ##     inv <- c(inv, "@assay must be one of assayNames(@exprData)")
    ## }
    if(length(object@annotation) != 1) {
        inv <- c(inv, "@annotation must be of length 1")
    }
    if(!inherits(object@annotation, "GeneIdentifierType")) {
        inv <- c(inv, "@annotation must be a subclass of 'GeneIdentifierType'")
    }
    if(length(object@minSize) != 1) {
        inv <- c(inv, "@minSize must be of length 1")
    }
    if(object@minSize < 1) {
        inv <- c(inv, "@minSize must be at least 1 or greater")
    }
    if(length(object@maxSize) != 1) {
        inv <- c(inv, "@maxSize must be of length 1")
    }
    if(object@maxSize < object@minSize) {
        inv <- c(inv, "@maxSize must be at least @minSize or greater")
    }
    if(!.isCharLength1(object@rowNorm)) {
        inv <- c(inv, "@rowNorm must be a single character string")
    }
    if(!.isCharLength1(object@kcdf)) {
        inv <- c(inv, "@kcdf must be a single character string")
    }
    if(length(object@kcdfNoneMinSampleSize) != 1) {
        inv <- c(inv, "@kcdfNoneMinSampleSize must be of length 1")
    }
    if(object@kcdfNoneMinSampleSize < 0) {
        inv <- c(inv, "@kcdfNoneMinSampleSize must be a non-negative integer")
    }
    if(is.na(object@kcdfNoneMinSampleSize)) {
        inv <- c(inv, "@kcdfNoneMinSampleSize must not be NA")
    }
    if(length(object@tau) != 1) {
        inv <- c(inv, "@tau must be of length 1")
    } else if(!is.finite(object@tau) || object@tau < 0) {
        inv <- c(inv, "@tau must be a finite non-negative number")
    }
    if(length(object@maxDiff) != 1) {
        inv <- c(inv, "@maxDiff must be of length 1")
    }
    if(is.na(object@maxDiff)) {
        inv <- c(inv, "@maxDiff must not be NA")
    }
    if(length(object@absRanking) != 1) {
        inv <- c(inv, "@absRanking must be of length 1")
    }
    if(is.na(object@absRanking)) {
        inv <- c(inv, "@absRanking must not be NA")
    }
    if(length(object@sparse) != 1) {
        inv <- c(inv, "@sparse must be of length 1")
    }
    if(is.na(object@sparse)) {
        inv <- c(inv, "@sparse must not be NA")
    }
    if(!.isCharLength1(object@checkNA)) {
        inv <- c(inv, "@use must be a single character string")
    }
    if(length(object@didCheckNA) != 1) {
        inv <- c(inv, "@didCheckNA must be of length 1")
    }
    if(is.na(object@didCheckNA)) {
        inv <- c(inv, "@didCheckNA must not be NA")
    }
    if(length(object@anyNA) != 1) {
        inv <- c(inv, "@anyNA must be of length 1")
    }
    if(is.na(object@anyNA)) {
        inv <- c(inv, "@anyNA must not be NA")
    }
    if(!.isCharLength1(object@use)) {
        inv <- c(inv, "@use must be a single character string")
    }
    if(length(object@filterRows) != 1) {
        inv <- c(inv, "@filterRows must be of length 1")
    }
    if(is.na(object@filterRows)) {
        inv <- c(inv, "@filterRows must not be NA")
    }
    if(length(object@nzcount) != 1) {
        inv <- c(inv, "@nzcount must be of length 1")
    }
    if(is.na(object@nzcount)) {
        inv <- c(inv, "@nzcount must not be NA")
    }
    if(!.isCharLength1(object@ondisk)) {
        inv <- c(inv, "@use must be a single character string")
    }
    return(if(length(inv) == 0) TRUE else inv)
})


## ----- getters -----

#' @noRd
.get_rowNorm <- function(object) {
  stopifnot(inherits(object, "gsvaParam") || inherits(object, "gsvaRanksParam"))
  return(object@rowNorm)
}

#' @noRd
.get_kcdf <- function(object) {
  stopifnot(inherits(object, "gsvaParam"))
  return(object@kcdf)
}

#' @noRd
.get_kcdfNoneMinSampleSize <- function(object) {
  stopifnot(inherits(object, "gsvaParam"))
  return(object@kcdfNoneMinSampleSize)
}

#' @noRd
.get_tau <- function(object) {
  stopifnot(inherits(object, "gsvaParam"))
  return(object@tau)
}

#' @noRd
.get_maxDiff <- function(object) {
  stopifnot(inherits(object, "gsvaParam"))
  return(object@maxDiff)
}

#' @noRd
.get_absRanking <- function(object) {
  stopifnot(inherits(object, "gsvaParam"))
  return(object@absRanking)
}

#' @noRd
.get_sparse <- function(object) {
  stopifnot(inherits(object, "gsvaParam"))
  return(object@sparse)
}

#' @noRd
.get_filterRows <- function(object) {
  stopifnot(inherits(object, "gsvaParam"))
  return(object@filterRows)
}

## getters for 'checkNA', 'didCheckNA', 'use' and 'ondisk' are
## in utils.R as they are shared with ssGSEA

#' @param x An object of class [`gsvaParam-class`].
#'
#' @param recursive Not used with `x` being an object of
#' class [`gsvaParam-class`].
#'
#' @aliases anyNA,gsvaParam-method
#' @rdname gsvaParam-class
setMethod("anyNA", signature=c("gsvaParam"),
          function(x, recursive=FALSE)
            return(x@anyNA))


## ----- details method -----

#' @importFrom methods callNextMethod
#' @importFrom GSEABase details
#' @aliases details,gsvaParam-method
#' @rdname GsvaMethodParam-class
#' @exportMethod details
setMethod("details",
          signature=signature(object="gsvaParam"),
          function(object) {
              callNextMethod(object)
              cat("rowNorm: ", .get_rowNorm(object), "\n", sep="")
              if (.get_rowNorm(object) == "ecdf") {
                  cat("kcdf: ", .get_kcdf(object), "\n",
                      "kcdfNoneMinSampleSize: ",
                      .get_kcdfNoneMinSampleSize(object), "\n",
                      "tau: ", .get_tau(object), "\n",
                      "maxDiff: ", .get_maxDiff(object), "\n",
                      "absRanking: ", .get_absRanking(object), "\n",
                      sep="")
              }
              cat("sparse: ", .get_sparse(object), "\n")
              cat("checkNA: ", .get_checkNA(object), "\n", sep="")
              if (.get_didCheckNA(object)) {
                  if (anyNA(object)) {
                      cat("missing data: yes\n",
                          "na_use: ", .get_NAuse(object), "\n", sep="")
                  } else
                      cat("missing data: no\n")
              } else
                  cat("missing data: didn't check\n")
              cat("filterRows: ", .get_filterRows(object), "\n")
          })

.gsvaParam_as_list <- function(x) {
    lst <- list(originalClassWasSE=is(get_exprData(x),
                                      "SummarizedExperiment"),
                geneSets=get_geneSets(x),
                assay=get_assay(x),
                annotation=get_annotation(x),
                minSize=get_minSize(x),
                maxSize=get_maxSize(x),
                nzcount=nzcount(x),
                ondisk=.get_ondisk(x))

    if (is(x, "ssgseaParam"))
        lst <- c(lst,
                 alpha=.get_alpha(x),
                 normalize=.get_normalize(x))

    if (is(x, "ssgseaParam") || is(x, "gsvaParam"))
        lst <- c(lst,
                 checkNA=.get_checkNA(x),
                 didCheckNA=.get_didCheckNA(x),
                 anyNA=anyNA(x),
                 use=.get_NAuse(x))

    if (is(x, "gsvaParam"))
        lst <- c(lst,
                 rowNorm=.get_rowNorm(x),
                 kcdf=.get_kcdf(x),
                 kcdfNoneMinSampleSize=.get_kcdfNoneMinSampleSize(x),
                 tau=.get_tau(x),
                 maxDiff=.get_maxDiff(x),
                 absRanking=.get_absRanking(x),
                 sparse=.get_sparse(x),
                 filterRows=.get_filterRows(x))
    return(lst)
}

## Internal helper used by gsva*() methods and serialization helpers; not intended
## to support arbitrary external container types beyond those handled below
#' @importFrom S4Vectors metadata
.pull_param <- function(exprData) {

    p <- NULL
    if (is(exprData, "SummarizedExperiment")) {
        if (is.null(metadata(exprData)$gsvaParam))
            cli_abort(c("x"="Missing metadata in the input expression data"))
        p <- metadata(exprData)$gsvaParam
        if (!any(assayNames(exprData) %in% c("gsvarnorm", "gsvaranks", "es"))) 
            cli_abort(c("x"="Wrong metadata in the input expression data."))
        metadata(exprData)$geneSets <- NULL
        metadata(exprData)$assay <- NULL
        metadata(exprData)$gsvaParam <- NULL
        metadata(exprData)$restrict <- NULL
        metadata(exprData)$gsvaVersion <- NULL
        metadata(exprData)$ranksNrow <- NULL
    } else {
        mask <- is.null(attr(exprData, "gsvaParam")) ||
                is.null(attr(exprData, "assay"))
        if (any(mask))
            cli_abort(c("x"="Missing metadata in the input expression data."))
        p <- attr(exprData, "gsvaParam")
        a <- attr(exprData, "assay")
        if (!a %in% c("gsvarnorm", "gsvaranks", "es"))
            cli_abort(c("x"="Wrong metadata in the input expression data."))
        attr(exprData, "geneSets") <- NULL
        attr(exprData, "assay") <- NULL
        attr(exprData, "gsvaParam") <- NULL
        attr(exprData, "restrict") <- NULL
        attr(exprData, "gsvaVersion") <- NULL
        attr(exprData, "ranksNrow") <- NULL
    }

    param <- new("gsvaParam",
                 exprData=exprData, geneSets=p$geneSets,
                 assay=p$assay, annotation=p$annotation,
                 minSize=p$minSize, maxSize=p$maxSize,
                 rowNorm=p$rowNorm, kcdf=p$kcdf,
                 kcdfNoneMinSampleSize=p$kcdfNoneMinSampleSize,
                 tau=p$tau, maxDiff=p$maxDiff, absRanking=p$absRanking,
                 sparse=p$sparse, checkNA=p$checkNA, didCheckNA=p$didCheckNA,
                 anyNA=p$anyNA, use=p$use, filterRows=p$filterRows,
                 nzcount=p$nzcount, ondisk=p$ondisk)

    return(param)
}

## column ranks are only valid for the rows on which they were calculated,
## because GSVA scores are calculated from the ranking of all those rows, and
## the ranks of a subset of them may be larger than the number of rows, which
## the calculation of GSVA scores cannot handle. Objects produced by versions
## of GSVA that did not record the number of rows of the ranks are not checked
#' @importFrom S4Vectors metadata
#' @importFrom cli cli_abort
.check_ranks_nrow <- function(rankExprData) {
    if (is(rankExprData, "SummarizedExperiment"))
        ranksnrow <- metadata(rankExprData)$ranksNrow
    else
        ranksnrow <- attr(rankExprData, "ranksNrow", exact=TRUE)

    nr <- nrow(rankExprData)
    if (!is.null(ranksnrow) && ranksnrow != nr)
        cli_abort(c("x"=paste("The ranks were calculated on {ranksnrow} rows,",
                              "but the input data has {nr} rows."),
                    "i"=paste("Rows cannot be removed after calculating the",
                              "ranks with 'gsvaColRanks()'; remove them",
                              "before calling 'gsvaRowNorm()' instead.")))

    invisible(TRUE)
}


#' @title GSVA ranks and scores
#'
#' @description Calculate GSVA scores in three steps: (1) normalize values of
#' expression by row; (2) calculate GSVA ranks by column from the previous
#' row-normalized values; and (3) calculate GSVA scores by column from the
#' previously calculated column ranks.
#'
#' @param param A [`gsvaParam-class`] object built using the constructor
#' function [`gsvaParam`].
#'
#' @param verbose Gives information about each calculation step. Default:
#' `TRUE`.
#'
#' @param dropExistingAssays Logical vector of length 1. It only applies when
#' the input expression data is stored using a
#' [`SummarizedExperiment`][SummarizedExperiment::SummarizedExperiment]
#' derivative, which allows one to store more than one matrix of expression
#' values in different assay slots. By default `dropExistingAssays=FALSE` and
#' the new assay with the row-normalized expression values or the column ranks
#' will be stored as a new assay in the same input object. When
#' `dropExistingAssays=TRUE`, any existing assay will be dropped before adding
#' the new assay with the row-normalized expression values or the column ranks.
#'
#' @param errorOnTooFewRows Logical vector of length 1. When `TRUE` (default),
#' an error will be thrown if the number of rows in the input expression data
#' is less then 2 after filtering out rows with constant values across columns.
#' When `FALSE`, a warning will be given instead, and the returned object will
#' either have one or no rows.
#'
#' @param first Numeric vector of length 1. First row, in the case of
#' `gsvaRowNorm()`, or first column, in the case of `gsvaColRanks()` and
#' `gsvaColScores()`, to which calculations should be restricted. By default,
#' `first=NA_real_`, which implies that calculations start at the first row or
#' column of the input expression data.
#'
#' @param last Numeric vector of length 1. Last row, in the case of
#' `gsvaRowNorm()`, or last column, in the case of `gsvaColRanks()` and
#' `gsvaColScores()`, to which calculations should be restricted. By default,
#' `last=NA_real_`, which implies that calculations end at the last row or
#' column of the input expression data.
#'
#' @param BPPARAM An object of class `BiocParallelParam` specifying parameters
#' related to the parallel execution of some of the tasks and calculations
#' within this function.
#'
#' @param maxmem A vector of length 1 either specifying a number in bytes, or
#' a character string with either the word `auto` (default), or a number
#' followed by a suffix indicating kilobytes (K), megabytes (M), gigabytes (G)
#' or terabytes (T), which GSVA will use to attempt bounding the maximum amount
#' of main memory used across all threads of execution to that given quantity.
#' By default `maxmem="auto"`, indicating that the maximum memory will be the
#' 90% of the total main memory, as calculated by
#' [`Sys.meminfo()`][memuse::Sys.meminfo] or, when it is smaller, of the
#' memory limit of the job or container where R runs, such as a job of the
#' SLURM workload manager. To avoid setting any bound on the maximum memory,
#' use `maxmem=Inf`. Note that the amount of main memory used in an R session
#' or script may depend on other commands and packages used in that same
#' session or script. In particular, each R process running GSVA, the main one
#' and each of its parallel workers in `BPPARAM`, takes by itself the memory
#' allocated by R in the session where GSVA runs, besides the expression data
#' given to it, and about 0.3 GB more (0.45 GB on macOS); loading GSVA and the
#' packages it depends on takes about 0.6 GB in a new R session. This includes
#' forked workers, such
#' as those of a [`MulticoreParam`][BiocParallel::MulticoreParam-class]
#' object, which end up taking most of that memory as their own while they
#' run, together with about one third of sparse expression data held in main
#' memory, except when stored in a `dgCMatrix` object. Parallel workers not
#' forked from the main R process, such as those of a
#' [`SnowParam`][BiocParallel::SnowParam-class] object, are new R processes,
#' which take about 0.9 GB each (1.05 GB on macOS) for loading GSVA and the
#' packages it depends on. The memory that GSVA
#' estimates includes the expression data given to it, with all the assays of
#' a `SummarizedExperiment` object held in main memory, and the other objects
#' of the R session, once for the main R process and each forked worker, which
#' overestimates the memory
#' of forked workers when these objects are large matrices, because forked
#' workers share their memory with the main R process; when such objects are
#' present, consider removing them before running GSVA. Before starting its
#' calculations, GSVA gives a warning when the
#' memory it estimates they require exceeds `maxmem`, suggesting to use fewer
#' parallel workers or a larger `maxmem`. The memory taken by each R process
#' can be set with the option `GSVA.workermem`, in bytes, and this check can be
#' disabled with `options(GSVA.check_memory=FALSE)`.
#'
#' @seealso [`gsvaParam-class`], [`gsva`], [`gsvaEnrichment`],
#' [`BiocParallelParam`][BiocParallel::BiocParallelParam-class],
#'
#' @references Hänzelmann, S., Castelo, R. and Guinney, J. GSVA: Gene set
#' variation analysis for microarray and RNA-Seq data.
#' *BMC Bioinformatics*, 14:7, 2013.
#' \doi{10.1186/1471-2105-14-7}
#'
#' @examples
#' library(GSVA)
#'
#' p <- 10 ## number of genes
#' n <- 30 ## number of samples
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
#' ## calculate row-normalized expression values
#' gsvarownormexpr <- gsvaRowNorm(gsvapar)
#'
#' ## calculate GSVA column ranks
#' gsvacolranks <- gsvaColRanks(gsvarownormexpr)
#'
#' ## calculate GSVA scores
#' gsva_es <- gsvaColScores(gsvacolranks)
#'
#' ## calculate now GSVA scores in a single step
#' gsva_es1 <- gsva(gsvapar)
#'
#' ## both approaches give the same result with the same input gene sets
#' all.equal(gsva_es1, gsva_es)
#'
#' ## however, results will be (obviously) different with different gene sets
#' geneSets2 <- list(gset1=paste0("g", 3:6),
#'                   gset2=paste0("g", c(1, 2, 7, 8)))
#'
#' ## note that there is no need to calculate the GSVA ranks again
#' ## geneSets(gsvarankspar) <- geneSets2
#' ## gsvaScores(gsvarankspar)
#'
#' @return In the case of 'gsvaRowNorm()', an object of the same class as the
#' input expresssion data given in the argument `exprData` of the `gsvaParam`
#' object, containing the row-normalized expression values. The resulting
#' object will have metadata with a copy of the input `gsvaParam` object,
#' except for the `exprData` slot, and with the version of GSVA that produced
#' it, and in the case of being a derivative of a
#' [`SummarizedExperiment`][SummarizedExperiment::SummarizedExperiment] object,
#' an additional assay called "gsvarnorm" storing the row-normalized expression
#' values.
#'
#' @rdname gsvaRanks
#'
#' @importFrom cli cli_alert_info cli_alert_success
#' @export gsvaRowNorm
gsvaRowNorm <- function(param,
                        verbose=TRUE,
                        dropExistingAssays=FALSE,
                        errorOnTooFewRows=TRUE,
                        first=NA_real_, last=NA_real_,
                        BPPARAM=SerialParam(progressbar=verbose),
                        maxmem="auto") {

    if (!is(param, "gsvaParam"))
        cli_abort(c("x"=paste("'param' must be an object of class 'gsvaParam';",
                              "see class ? gsvaParam.")))

    if (verbose && gsva_global$show_start_and_end_messages) {
        pkgversion <- packageDescription("GSVA")[["Version"]]
        cli_alert_info("GSVA version {pkgversion}")
    }

    .check_bpparam(BPPARAM)
    memscope <- .open_mem_scope()
    on.exit(.close_mem_scope(memscope), add=TRUE)

    exprData <- get_exprData(param)
    dataMatrix <- unwrapData(exprData, get_assay(param))

    rmdt <- .pull_restrict_metadata(exprData)
    checkedfl <- .check_first_last_values(dataMatrix, nrow, "rows",
                                          first, last, rmdt)
    first <- checkedfl$first
    last <- checkedfl$last

    maxmem <- .check_maxmem(param, maxmem=maxmem, verbose=verbose)
    ## the classical algorithm on sparse input gives a dense output
    densify <- is_sparse(dataMatrix) && !.get_sparse(param) &&
               .get_rowNorm(param) != "none"
    mf <- .step_mem_factors("rownorm", dataMatrix,
                            sparse=is_sparse(dataMatrix) && !densify,
                            insparse=is_sparse(dataMatrix),
                            clr=(.get_rowNorm(param) == "clr"))
    ## CLR converts the whole sparse input into a dense matrix and divides it,
    ## which takes twice the size of the dense output, see .clr_scale()
    if (densify && .get_rowNorm(param) == "clr")
        mf$assembly <- 2
    ondisk <- .check_ondisk(param, first=first, last=last, whdim=1,
                            recompute_nzcount=FALSE, maxmem=maxmem,
                            verbose=verbose, mf=mf, densify=densify,
                            BPPARAM=BPPARAM)
    container <- .input_held_mem(param)
    shared <- .input_shared_mem(param)
    .check_step_mem(dataMatrix, 1L, first, last, ondisk, mf, BPPARAM, maxmem,
                    densify=densify, container=container, shared=shared)
    .hold_input_mem(dataMatrix, 1L, first, last, container, shared=shared)

    dataMatrix <- .check_sparse_load_input_expr(dataMatrix, "GSVA",
                                                first, last, whdim=1,
                                                ondisk, verbose,
                                                BPPARAM=BPPARAM)

    filtDataMatrix <- dataMatrix
    BPPARAM <- .check_open_parallelism(filtDataMatrix, BPPARAM,
                                       minparrows=100, minparcols=100,
                                       verbose)

    rem <- 0
    rowstats <- NULL
    if (.get_filterRows(param)) { ## check on positive values for CLR?
        ## the CLR row normalization uses the sums of logarithms calculated
        ## while filtering rows, in the same pass through the input
        clr <- .get_rowNorm(param) == "clr"
        filtDataMatrix <- .filterGenes(dataMatrix, anyNA(param),
                                 rowNorm=.get_rowNorm(param),
                                 removeConstant=TRUE,
                                 removeNzConstant=TRUE,
                                 errorOnTooFewRows=errorOnTooFewRows,
                                 verbose=verbose,
                                 BPPARAM=BPPARAM, maxmem=maxmem,
                                 logsums=clr)
        if (clr) {
            rowstats <- filtDataMatrix$rowstats
            filtDataMatrix <- filtDataMatrix$expr
        }
        rem <- nrow(dataMatrix) - nrow(filtDataMatrix)
        ## release the input data not filtered, which may be in main memory,
        ## to leave that memory available to the normalization of the rows
        rm(dataMatrix)
    } else if (verbose)
        cli_alert_warning(paste("Skipping filtering of constant rows",
                                "(filterRows=FALSE)"))
    
    gsvarnorm <- filtDataMatrix
    if (.get_rowNorm(param) != "none") {
        if (verbose)
            cli_alert_info(sprintf("Normalizing rows"))

        kcdfminssize <- .get_kcdfNoneMinSampleSize(param)
        gsvarnorm <- .compute_row_norm(expr=filtDataMatrix,
                                       rowNorm=.get_rowNorm(param),
                                       kcdf=.get_kcdf(param),
                                       kcdf.min.ssize=kcdfminssize,
                                       sparse=.get_sparse(param),
                                       any_na=anyNA(param),
                                       na_use=.get_NAuse(param),
                                       verbose=verbose,
                                       BPPARAM=BPPARAM,
                                       maxmem=maxmem,
                                       rowstats=rowstats,
                                       ondisk=ondisk)
    } else if (verbose)
        cli_alert_warning("Skipping row normalization (rowNorm='none')")

    rownames(gsvarnorm) <- rownames(filtDataMatrix)
    colnames(gsvarnorm) <- colnames(filtDataMatrix)

    rval <- wrapData(get_exprData(param), gsvarnorm, param,
                     "gsvarnorm", first, last, rem, whdim=1,
                     dropExistingAssays)

    if (verbose && gsva_global$show_start_and_end_messages)
        cli_alert_success("Calculations finished")

    return(rval)
}



#' @param rowNormExprData A row-normalized expression data set obtained with
#' [`gsvaRowNorm`]. It can be either a single character string with the path
#' to a file containing the row-normalized data stored with [`saveHDF5GSVA`] or
#' [`saveParquetGSVA`], an `s3://` or `gs://` URI, or an `http://` or
#' `https://` URL to a file stored with [`saveParquetGSVA`], or an
#' object of one of the classes supported by [`GsvaExprData-class`].
#' For a list of these classes, see `class ? GsvaExprData`.
#'
#' @return In the case of 'gsvaColRanks()', an object of the same class as the
#' input expresssion data given in the argument `exprData` of the `gsvaParam`
#' object, containing the column rank values. The resulting object will have
#' metadata with a copy of the input `gsvaParam` object, except for the
#' `exprData` slot, with the version of GSVA that produced it, and with the
#' number of rows on which the ranks were calculated, and in the case of being
#' a derivative of a
#' [`SummarizedExperiment`][SummarizedExperiment::SummarizedExperiment] object,
#' an additional assay called "gsvaranks" storing the column rank values.
#'
#' @details Column ranks are only valid for the rows on which they were
#' calculated, because GSVA scores are calculated from the ranking of all
#' those rows. For this reason, rows cannot be removed from the output of
#' 'gsvaColRanks()', and 'gsvaColScores()' gives an error when the number of
#' rows of its input differs from the number of rows on which the ranks were
#' calculated. Rows should be removed before calling 'gsvaRowNorm()' instead.
#' Removing columns does not affect the validity of the ranks.
#'
#' @rdname gsvaRanks
#'
#' @importFrom cli cli_alert_info cli_alert_success
#' @export gsvaColRanks
gsvaColRanks <- function(rowNormExprData,
                         verbose=TRUE,
                         dropExistingAssays=FALSE,
                         first=NA_real_, last=NA_real_,
                         BPPARAM=SerialParam(progressbar=verbose),
                         maxmem="auto") {

    if (!is(rowNormExprData, "GsvaExprData") &&
        !is.character(rowNormExprData))
        cli_abort(c("x"=paste("'rowNormExprData' must be either a character",
                              "string or an object of one of the classes",
                              "supported by 'GsvaExprData'; See class ?",
                              "GsvaExprData.")))
    else if (is.character(rowNormExprData))
        rowNormExprData <- .load_gsva_path(rowNormExprData, "gsvarnorm",
                                           "rowNormExprData", verbose)

    param <- .pull_param(rowNormExprData)

    if (verbose && gsva_global$show_start_and_end_messages) {
        pkgversion <- packageDescription("GSVA")[["Version"]]
        cli_alert_info("GSVA version {pkgversion}")
    }

    .check_bpparam(BPPARAM)
    memscope <- .open_mem_scope()
    on.exit(.close_mem_scope(memscope), add=TRUE)

    dataMatrix <- unwrapData(rowNormExprData, "gsvarnorm")

    rmdt <- .pull_restrict_metadata(rowNormExprData)
    checkedfl <- .check_first_last_values(dataMatrix, ncol, "columns",
                                          first, last, rmdt)
    first <- checkedfl$first
    last <- checkedfl$last

    maxmem <- .check_maxmem(param, assay="gsvarnorm", maxmem=maxmem,
                            verbose=verbose)
    mf <- .step_mem_factors("colranks", dataMatrix)
    ## sparse input held in main memory as an SVT_SparseMatrix object is
    ## ranked in this R process, without the parallel workers of BPPARAM,
    ## which still load it from disk, see .ranks_bpparam()
    ondisk <- .check_ondisk(param, assay="gsvarnorm",
                            first=first, last=last, whdim=2,
                            recompute_nzcount=FALSE, maxmem=maxmem,
                            verbose=verbose, mf=mf,
                            BPPARAM=.ranks_bpparam(dataMatrix, BPPARAM))
    rnkBPPARAM <- .ranks_bpparam(dataMatrix, BPPARAM,
                                 inmemory=!is(dataMatrix, "DelayedArray") ||
                                          !ondisk)
    container <- .input_held_mem(param)
    shared <- .input_shared_mem(param)
    .check_step_mem(dataMatrix, 2L, first, last, ondisk, mf, rnkBPPARAM,
                    maxmem, container=container, shared=shared)
    .hold_input_mem(dataMatrix, 2L, first, last, container, shared=shared)

    dataMatrix <- .check_sparse_load_input_expr(dataMatrix, "GSVA",
                                                first, last, whdim=2,
                                                ondisk, verbose,
                                                BPPARAM=BPPARAM)
    sparse <- .get_sparse(param)
    if (sparse && !is_sparse(dataMatrix))
        sparse <- FALSE

    gsvarnks <- .compute_gsva_ranks(Z=dataMatrix, sparse=sparse,
                                    verbose=verbose, BPPARAM=rnkBPPARAM,
                                    maxmem=maxmem, ondisk=ondisk,
                                    density=.input_density(param,
                                                           "gsvarnorm"),
                                    nthreads=.ranks_nthreads(BPPARAM,
                                                             rnkBPPARAM))

    rownames(gsvarnks) <- rownames(dataMatrix)
    colnames(gsvarnks) <- colnames(dataMatrix)

    rval <- wrapData(get_exprData(param), gsvarnks, param,
                     "gsvaranks", first, last, rem=0, whdim=2,
                     dropExistingAssays)

    if (verbose && gsva_global$show_start_and_end_messages)
        cli_alert_success("Calculations finished")

    return(rval)
}



#' @param rankExprData A column-rank expression data set obtained with
#' [`gsvaColRanks`]. It can be either a single character string with the path
#' to a file containing the column-rank data stored with [`saveHDF5GSVA`] or
#' [`saveParquetGSVA`], an `s3://` or `gs://` URI, or an `http://` or
#' `https://` URL to a file stored with [`saveParquetGSVA`], or an
#' object of one of the classes supported by [`GsvaExprData-class`].
#' For a list of these classes, see `class ? GsvaExprData`.
#'
#' @param geneSets An object of the classes supported by [`GsvaGeneSets-class`].
#' Currently, either a [`GeneSetCollection`][GSEABase::GeneSetCollection-class]
#' object or a `list` object.
#'
#' @param recompute_nzcount Logical vector of length 1. When `TRUE`, the number
#' of non-zero rows in the input expression data will be recomputed, internally
#' used only.
#'
#' @details When the column ranks given to 'gsvaColScores()' are stored in
#' Apache Parquet format, they are processed from disk by blocks of columns,
#' even if they would fit in main memory, unless `ondisk="no"` was set in the
#' original [`gsvaParam`] object.
#'
#' @param device The computational device to use. Options are "auto" (default),
#' "cpu", or "gpu". When set to "auto", the function attempts to use the GPU,
#' falling back to the CPU if no GPU is detected. The GPU calculates the
#' enrichment scores in single precision. The scores of the two devices then
#' differ in about the seventh significant digit. Gene sets whose weights would
#' not survive single precision are calculated on the CPU, as well as all gene
#' sets when the data have missing values, and "auto" then selects the CPU.
#' The GPU calculates the scores in the main R process, without the parallel
#' workers of `BPPARAM`, which are used by the other calculations; a process
#' forked from an R session that has already used the GPU, such as a worker of
#' a [`MulticoreParam`][BiocParallel::MulticoreParam-class] object, cannot use
#' it, and "auto" then selects the CPU.
#'
#' @return In the case of 'gsvaColScores()', an object of the same class as the
#' input expression data given in the argument `exprData` of the `gsvaParam`
#' object, containing the enrichment scores for the given gene sets. Note that
#' while it will have the same columns as the input expression data, the rows
#' will correspond to the gene sets for which the enrichment scores were
#' calculated.
#'
#' @rdname gsvaRanks
#'
#' @importFrom S4Arrays is_sparse
#' @importFrom cli cli_alert_info cli_alert_success
#' @export gsvaColScores
gsvaColScores <- function(rankExprData, geneSets, verbose=TRUE,
                          first=NA_real_, last=NA_real_, recompute_nzcount=FALSE,
                          BPPARAM=SerialParam(progressbar=verbose),
                          maxmem="auto",
                          device=c("auto", "cpu", "gpu")) {

    if (!is(rankExprData, "GsvaExprData") &&
        !is.character(rankExprData))
        cli_abort(c("x"=paste("'rankExprData' must be either a character",
                              "string or an object of one of the classes",
                              "supported by 'GsvaExprData'; See class ?",
                              "GsvaExprData.")))
    else if (is.character(rankExprData))
        rankExprData <- .load_gsva_path(rankExprData, "gsvaranks",
                                        "rankExprData", verbose)

    param <- .pull_param(rankExprData)
    .check_ranks_nrow(rankExprData)

    if (!missing(geneSets)) {
        if (!is(geneSets, "GsvaGeneSets"))
            cli_abort(c("x"=paste("'geneSets' must be a",
                                  "'GsvaGeneSets' object. See",
                                  "class ? GsvaGeneSets.")))
        geneSets(param) <- geneSets
    }

    if (verbose && gsva_global$show_start_and_end_messages) {
        pkgversion <- packageDescription("GSVA")[["Version"]]
        cli_alert_info("GSVA version {pkgversion}")
    }

    .check_bpparam(BPPARAM)
    memscope <- .open_mem_scope()
    on.exit(.close_mem_scope(memscope), add=TRUE)

    device <- .resolve_device(match.arg(device), anyNA(param))
    ## with missing values, all gene sets are scored on the CPU, see
    ## .gsva_score_genesets(), with the parallel workers of BPPARAM
    nagpu <- device == "gpu" && anyNA(param)
    if (nagpu)
        device <- "cpu"

    ## the GPU scores the gene sets in this R process, without the parallel
    ## workers of BPPARAM, because processes forked from it, such as those of
    ## a MulticoreParam, cannot use CUDA once this one has initialized it
    nworkers <- 1L
    if (device == "gpu" && !is(BPPARAM, "SerialParam")) {
        nworkers <- bpnworkers(BPPARAM)
        BPPARAM <- SerialParam(progressbar=bpprogressbar(BPPARAM))
    }

    ## assuming rows in the rank data have been already filtered
    filtDataMatrix <- unwrapData(rankExprData, "gsvaranks")

    rmdt <- .pull_restrict_metadata(rankExprData)
    checkedfl <- .check_first_last_values(filtDataMatrix, ncol,
                                          "columns", first, last,
                                          rmdt)
    first <- checkedfl$first
    last <- checkedfl$last

    filtMappedGeneSets <- .filterAndMapGeneSets(param=param,
                                 filteredDataMatrix=filtDataMatrix,
                                 verbose=verbose)

    sparse <- .get_sparse(param)
    if (sparse && !is_sparse(filtDataMatrix))
        sparse <- FALSE

    if (verbose) {
      if (sparse)
          cli_alert_info("GSVA sparse algorithm")
        else
          cli_alert_info("GSVA dense (classical) algorithm")
    }

    maxmem <- .check_maxmem(param, assay="gsvaranks", maxmem=maxmem,
                            verbose=verbose)
    mf <- .step_mem_factors("scores", filtDataMatrix,
                            ngs=length(filtMappedGeneSets))
    ## ranks stored in Parquet format are processed from disk by blocks of
    ## columns, even if they fit in main memory, unless 'ondisk="no"'
    if (.get_ondisk(param) == "auto" && .is_parquet_backed(filtDataMatrix)) {
        if (verbose)
            cli_alert_info(paste("Processing ranks stored in Parquet format",
                                 "from disk"))
        ondisk <- TRUE
    } else
        ondisk <- .check_ondisk(param, assay="gsvaranks",
                                first=first, last=last, whdim=2,
                                recompute_nzcount=recompute_nzcount,
                                maxmem=maxmem, verbose=verbose, mf=mf,
                                BPPARAM=BPPARAM)
    container <- .input_held_mem(param)
    shared <- .input_shared_mem(param)
    ## the scores are written to disk block by block when the ranks are
    ## processed from disk
    .check_step_mem(filtDataMatrix, 2L, first, last, ondisk, mf, BPPARAM,
                    maxmem, container=container, shared=shared,
                    ondisksink=TRUE)
    .hold_input_mem(filtDataMatrix, 2L, first, last, container, shared=shared)

    filtDataMatrix <- .check_sparse_load_input_expr(filtDataMatrix, "GSVA",
                                                    first, last, whdim=2,
                                                    ondisk, verbose,
                                                    BPPARAM=BPPARAM)

    BPPARAM <- .check_open_parallelism(filtDataMatrix, BPPARAM,
                                       minparrows=100, minparcols=100,
                                       verbose)

    if (verbose) {
        n <- length(filtMappedGeneSets)
        if (device == "gpu") {
            msg <- "Calculating GSVA scores for {n} gene sets on the GPU"
            if (nworkers > 1L)
                msg <- paste(msg, "in this R process, without the",
                             "{nworkers} workers of BPPARAM")
            cli_alert_info(msg)
        } else if (nagpu)
            cli_alert_info(paste("Calculating GSVA scores on the CPU, which",
                                 "handles the missing values of the data,",
                                 "instead of the GPU"))
    }

    ## blocks of sparse ranks read from disk take their memory by their
    ## sparse size, see .ondisk_mem_factors()
    mf <- .ondisk_mem_factors(mf, filtDataMatrix,
                              .input_density(param, "gsvaranks",
                                             recompute_nzcount))
    gsva_es <- .processMatrixCols(filtDataMatrix,
                                  FUN=.compute_gsva_scores,
                                  geneSetsIdx=filtMappedGeneSets,
                                  tau=.get_tau(param),
                                  maxDiff=.get_maxDiff(param),
                                  absRanking=.get_absRanking(param),
                                  sparse=sparse, any_na=anyNA(param),
                                  na_use=.get_NAuse(param),
                                  minSize=get_minSize(param),
                                  device=device,
                                  verbose=verbose,
                                  minparrows=100, minparcols=100,
                                  BPPARAM=BPPARAM, maxmem=maxmem,
                                  workfactor=mf$workfactor,
                                  outfactor=mf$outfactor,
                                  outextra=mf$outextra,
                                  sinkout=(ondisk ||
                                           is(filtDataMatrix, "DelayedMatrix")),
                                  step="Calculating GSVA scores")

    rownames(gsva_es) <- names(filtMappedGeneSets)
    colnames(gsva_es) <- colnames(filtDataMatrix)

    gs <- .geneSetsIndices2Names(indices=filtMappedGeneSets,
                                 names=rownames(filtDataMatrix))

    ## dropAssays=TRUE for consistency but doesn't apply here
    rval <- wrapData(get_exprData(param), gsva_es, param, "es",
                     first, last, rem=0, whdim=2, dropAssays=TRUE,
                     gs)

    if (!is.null(rmdt)) {
        if (is(rval, "SummarizedExperiment"))
            metadata(rval)$restrict <- rmdt
        else
            attr(rval, "restrict") <- rmdt
    }

    if (verbose && gsva_global$show_start_and_end_messages)
        cli_alert_success("Calculations finished")

    return(rval)
}

#' @title GSVA enrichment data and visualization
#'
#' @description Extract and plot enrichment data from GSVA scores.
#'
#' @param rankExprData A column-rank expression data set obtained with
#' [`gsvaColRanks`]. Must be one of the classes
#' supported by [`GsvaExprData-class`].  For a list of these classes, see its
#' help page using `help(GsvaExprData)`.
#'
#'
#' @param column The column for which we want to retrieve the enrichment data.
#' This parameter is only available in the `gsvaEnrichment()` method.
#'
#' @param geneSet Either a single positive integer number between 1 and the
#' number of available gene sets in parameter object stored in `rankExprData`,
#' or a single character string with the name of one of the gene sets available
#' in that object, or a vector of integers or character strings with the index
#' values or names of rows in `rankExprData` that should be considered as the
#' gene set for which the enrichment data should be retrieved.
#'
#' @param plot A character string indicating whether an enrichment plot should
#' be produced using either base R graphics (`plot="base"`) or the ggplot2 package
#' (`plot="ggplot"`), or not (`plot="no"`). In the latter case, the enrichment
#' data will be returned. By default `plot="auto"`, which implies that if this
#' method is called from an interactive session, a plot using base R graphics
#' will be produced and, otherwise, the enrichment data is returned.
#'
#' @param ... Further arguments passed to the `plot()` function when the
#' previous parameter `plot="base"`.
#'
#' @return When `plot="no"`, this method returns the enrichment data. When
#' `plot="ggplot"`, this method returns a `ggplot` object. When `plot="base"`
#' no value is returned.
#'
#' @seealso [`gsvaColRanks`], [`GsvaExprData-class`]
#'
#' @rdname gsvaEnrichment
#'
#' @references Hänzelmann, S., Castelo, R. and Guinney, J. GSVA: Gene set
#' variation analysis for microarray and RNA-Seq data.
#' *BMC Bioinformatics*, 14:7, 2013.
#' \doi{10.1186/1471-2105-14-7}
#'
#' @examples
#' library(GSVA)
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
#' ## calculate GSVA ranks
#' gsvarownorm <- gsvaRowNorm(gsvapar)
#' gsvaranks <- gsvaColRanks(gsvarownorm)
#'
#' ## by default the enrichment data for the first column and the first
#' ## gene set in the input parameter object, are retrieved
#' gsvaEnrichment(gsvaranks)
#'
#' ## we can calculate the enrichment data for any of the gene sets given
#' ## in the input parameter object
#' gsvaEnrichment(gsvaranks, geneSet="gset2")
#'
#' ## we can calculate the enrichment data for a new gene set that did not
#' ## form part of the input parameter object
#' gsvaEnrichment(gsvaranks, geneSet=c("g1", "g4", "g7"))
#'
#' @importFrom cli cli_alert_info cli_abort cli_alert_danger
#' @importFrom utils installed.packages
#' @export gsvaEnrichment
gsvaEnrichment <- function(rankExprData, column=1, geneSet=1,
                           plot=c("auto", "base", "ggplot", "no"), ...) {

    if (!is(rankExprData, "GsvaExprData"))
        cli_abort(c("x"=paste("'rankExprData' must be an object of one of the",
                              "classes supported by 'GsvaExprData';",
                              "see class ? GsvaExprData.")))

    if (length(column) != 1)
        cli_abort(c("x"="'column' should be of length 1."))

    if (is.numeric(column) && !is.na(column)) {
        if (column != as.integer(column) ||
            column < 1 || column > ncol(rankExprData))
            cli_abort(c("x"=paste("'column' should be a positive integer",
                                  "between 1 and the number of columns in the",
                                  "input data.")))
    } else
        cli_abort(c("x"="'column' should be a positive integer."))
          
    param <- .pull_param(rankExprData)
    .check_ranks_nrow(rankExprData)

    plot <- match.arg(plot)

    geneSets <- get_geneSets(param)
    if (is.character(geneSet) && length(geneSet) == 1) {
        if (!geneSet %in% names(geneSets))
            cli_abort(c("x"=paste("Gene set {geneSet} is missing from the",
                                  "input parameter object.")))
    } else if (is.numeric(geneSet) && length(geneSet) == 1 && !is.na(geneSet)) {
        if (geneSet < 1 || geneSet > length(geneSets))
             cli_abort(c("x"=paste("When 'geneSet' is a single number, it",
                                   "should be a number between 1 and the",
                                   "number of gene sets ({length(geneSets)}).")))
    } else if (!is.character(geneSet) && !is.numeric(geneSet))
        cli_abort(c("x"=paste("input argument 'geneSet' should be either",
                              "numeric or character.")))

    if (is.numeric(geneSet) && length(geneSet) > 1) {
        if (any(geneSet != as.integer(geneSet)) || any(geneSet < 1) ||
            any(geneSet > nrow(rankExprData)))
             cli_abort(c("x"=paste("When 'geneSet' is a numeric vector, it",
                                   "should contain positive integers between 1",
                                   "and the number of rows in the input data.")))
        geneSets(param) <- list(geneSet)
        geneSet <- 1
    }

    if (is.character(geneSet) && length(geneSet) > 1) {
        if (!all(geneSet %in% rownames(rankExprData)))
            cli_abort(c("x"=paste("When 'geneSet' is a character vector, all",
                                  "its values should be present in the row",
                                  "names of the input data.")))
        geneSets(param) <- list(geneSet)
        geneSet <- 1
    }

    tau <- .get_tau(param)
    maxDiff <- .get_maxDiff(param)
    absRanking <- .get_absRanking(param)
    sparse <- .get_sparse(param)
    any_na <- anyNA(param)
    na_use <- .get_NAuse(param)
    minsize <- get_minSize(param)

    exprData <- get_exprData(param)
    filtDataMatrix <- unwrapData(rankExprData, "gsvaranks")

    ## no need for verbosity when mapping a single gene set
    filtMappedGeneSets <- .filterAndMapGeneSets(param,
                                 wgset=geneSet, ## use that gene set
                                 filteredDataMatrix=filtDataMatrix,
                                 verbose=FALSE)

    geneSetIdx <- filtMappedGeneSets[[1]]
    edata <- .gsva_enrichment_data(R=filtDataMatrix,
                                   column=column,
                                   geneSetIdx=geneSetIdx,
                                   maxDiff=maxDiff,
                                   absRanking=absRanking,
                                   tau=tau,
                                   sparse=sparse,
                                   any_na=any_na,
                                   na_use=na_use,
                                   minSize=minsize)

    if (plot == "no" || (plot == "auto" && !interactive()))
        return(edata)

    if (plot == "auto" || plot == "base")
        .plot_enrichment_base(edata, ...) 
    else { ## plot == "ggplot"
        instpkgs <- installed.packages(noCache=TRUE)[, "Package"]
        if (!"ggplot2" %in% instpkgs)
            cli_alert_danger("Please install the ggplot2 package")
        else
            .plot_enrichment_ggplot(edata)
    }
}

## gene expression profiles are usually not biologically comparable across genes
## because, e.g., one gene might have high expression and huge cell-to-cell
## variance due to amplification/capture efficiency or intrinsic biological
## variability, while another gene might be lowly expressed and have low
## variance because is tighly regulated. to make gene expression profiles
## comparable across genes, we may normalize per-row/gene expression values by
## either building an ECDF function for each row and using it to calculate the
## cumulative distribution value at the same values used ot build the function,
## or using the less computationally intensive centered log ratio (CLR)
## transformation.

## function .rownorm_clr() calculates CLR values for each row of the input
## expression data, which is assumed to be columnwise within-sample and
## between-sample normalized into positive values x_{ij} in logarithmic scale.
## because the input values are already log-normalized quantities, then the
## resulting row-centered values x_{ij}' are multiple of the genes
## log-normalized values, i.e., they are a kind of a CLR transformation of a
## CLR-like quantity already, with the aim of attempting to make expression
## profiles more comparable across rows/genes. on dense input, it uses all
## values in its calculations, while on sparse input, and 'sparse=TRUE', it
## uses only the nonzero values, i.e., zeros remain intact. because
## x_{ij}' = exp(log(x_{ij}) - mean_j(log(x_{ij}))) = x_{ij} / g_i, where g_i
## is the geometric mean of the i-th row, the CLR values are obtained by
## scaling each row with the sums of logarithms in 'rowstats', calculated
## through blocks of columns by .rowStats(). on input stored on disk, this
## scaling is a delayed operation, which needs no access to the rows of the
## input, and which is realized when the values are read by blocks of columns

#' @importFrom S4Arrays is_sparse
#' @importFrom SparseArray SparseArray
#' @importFrom cli cli_abort
.rownorm_clr <- function(expr, rowstats, sparse=FALSE, any_na=FALSE,
                         na_use=c("everything", "all.obs", "na.rm"),
                         ondisk=FALSE, verbose=FALSE, BPPARAM=NULL,
                         maxmem=Inf) {
    na_use <- match.arg(na_use)
    g <- .clr_gmeans(rowstats, ncol(expr), sparse=sparse, any_na=any_na,
                     na_use=na_use)

    if (is(expr, "DelayedMatrix")) ## delayed and sparse when 'expr' is sparse
        return(expr / g)           ## and 'sparse=TRUE'

    ## input in main memory whose output does not fit in it is scaled by
    ## blocks of columns, whose output is written on disk
    if (ondisk) {
        ## the classical algorithm on sparse input gives dense blocks
        densify <- is_sparse(expr) && !sparse
        mf <- .step_mem_factors("rownorm", expr,
                                sparse=is_sparse(expr) && sparse, clr=TRUE)
        return(.processMatrixCols(expr, .clr_scale, gmeans=g, sparse=sparse,
                                  verbose=verbose, BPPARAM=BPPARAM,
                                  maxmem=maxmem, workfactor=mf$workfactor,
                                  outfactor=mf$outfactor,
                                  outextra=mf$outextra, dense=densify,
                                  sinkout=TRUE, step="Normalizing rows"))
    }

    .clr_scale(expr, g, sparse)
}

## geometric mean of each row of a matrix with 'ncolX' columns, from the
## statistics of its rows in 'rowstats', see .rowStats(), by which the CLR
## row normalization divides each row, see .rownorm_clr(); the statistics can
## also be accumulated across chunks of columns processed by different jobs,
## see .map_clr_stats()
#' @importFrom cli cli_abort
.clr_gmeans <- function(rowstats, ncolX, sparse=FALSE, any_na=FALSE,
                        na_use=c("everything", "all.obs", "na.rm")) {
    na_use <- match.arg(na_use)

    if (any_na && na_use == "all.obs") {
        msg <- paste("missing values present in the input expression data and",
                     "'use=\"all.obs\".")
        cli_abort(c("x"=msg))
    }

    sparseinput <- colnames(rowstats)[1] == "nzmin"
    sparseclr <- sparseinput && sparse
    lsum <- rowstats[, "lsum"]
    n <- rowstats[, "n"]
    nna <- rowstats[, "nna"]
    if (sparseinput && !sparse) { ## zeros enter the calculations, log(0)=-Inf
        zeros <- ncolX - n - nna
        lsum[zeros > 0] <- -Inf + lsum[zeros > 0]
        n <- n + zeros
    }
    m <- lsum / n
    ## missing values are ignored in sparse input, as zeros are
    if (!sparseclr && !(any_na && na_use == "na.rm"))
        m[nna > 0] <- NA
    g <- exp(m) ## geometric mean of each row

    if (sparseclr) {
        g[n == 0] <- 1 ## rows without nonzero values remain zero
        if (anyNA(g)) {
            msg <- paste("Cannot apply row normalization method 'clr' to",
                         "expression data with nonzero nonpositive values")
            cli_abort(c("x"=msg,
                        "i"="Use {.code rowNorm=\"ecdf\"} for such data."))
        }
    }

    g
}

## divide each row of 'expr', or of a block of its columns, in main memory, by
## its geometric mean in 'gmeans', see .rownorm_clr(), keeping it sparse when
## it is sparse and 'sparse=TRUE'. the name of the argument 'gmeans' is not
## the start of the name of any argument of the functions processing blocks,
## which pass it through '...', where R would partially match it otherwise
#' @importFrom SparseArray SparseArray
#' @importFrom cli cli_abort
.clr_scale <- function(expr, gmeans, sparse=FALSE, verbose=FALSE) {
    if (is(expr, "dgCMatrix") || is(expr, "SVT_SparseMatrix")) {
        if (!sparse)             ## sparse to dense conversion, which may
            return(as.matrix(expr) / gmeans) ## explode memory consumption
        if (is(expr, "dgCMatrix"))
            expr <- SparseArray(expr)
        return(expr / gmeans)    ## the result is an SVT_SparseMatrix object
    }

    if (!is.matrix(expr)) {
        msg <- "Input container class {class(expr)} cannot be handled yet."
        cli_abort(c("x"=msg))
    }

    expr / gmeans
}

## row ECDF values of 'expr' in main memory; when the row normalization is
## stored on disk, 'expr' is a block of rows and the output is written on
## disk by .processMatrixRows(), see .ondisk_blocks()
#' @importFrom cli cli_abort
compute.gene.cdf <- function(expr, Gaussk=TRUE, kernel=TRUE,
                             sparse=FALSE, any_na=FALSE,
                             na_use=c("everything", "all.obs", "na.rm"),
                             verbose=TRUE, BPPARAM=NULL) {

    na_use <- match.arg(na_use)
    n.test.samples <- ncol(expr)
    n.genes <- nrow(expr)
    n.density.samples <- ncol(expr)

    if (any_na && na_use == "all.obs") {
        msg <- paste("missing values present in the input expression data and",
                     "'use=\"all.obs\".")
        cli_abort(c("x"=msg))
    }
    
    gene.cdf <- NA
    if (kernel) { ## kernel ECDF estimation
        if (is(expr, "dgCMatrix")) {
            if (sparse)
                gene.cdf <- .kcdfvals_sparse_to_sparse(expr, Gaussk, verbose)
            else
                gene.cdf <- .kcdfvals_sparse_to_dense(expr, Gaussk, verbose)
        } else if (is(expr, "SVT_SparseMatrix")) {
            if (sparse)
                gene.cdf <- .kcdfvals_svt_to_svt(expr, Gaussk, verbose)
            else
                gene.cdf <- .kcdfvals_svt_to_dense(expr, Gaussk, verbose)
        } else if (is.matrix(expr)) {
            A <- .Call("matrix_density_R",
                       as.double(t(expr)),
                       as.double(t(expr)),
                       n.density.samples,
                       n.test.samples,
                       n.genes,
                       as.integer(Gaussk),
                       any_na,
                       as.integer(factor(na_use,
                                         levels=c("everything", "all.obs",
                                                  "na.rm"))),
                       verbose)
            gene.cdf <- t(matrix(A, n.test.samples, n.genes))
        } else {
            msg <- "Matrix class {class(expr)} cannot be handled yet."
            cli_abort(c("x"=msg))
        }
    } else { ## direct ECDF estimation
        if (is(expr, "dgCMatrix")) {
            if (sparse)
                gene.cdf <- .ecdfvals_sparse_to_sparse(expr, verbose)
            else
                gene.cdf <- .ecdfvals_sparse_to_dense(expr, verbose)
        } else if (is(expr, "SVT_SparseMatrix")) {
            if (sparse)
                gene.cdf <- .ecdfvals_svt_to_svt(expr, verbose)
            else
                gene.cdf <- .ecdfvals_svt_to_dense(expr, verbose)
        } else if (is.matrix(expr)) {
            if (any_na)
                gene.cdf <- .ecdfvals_dense_to_dense_nas(expr, verbose)
            else
                gene.cdf <- .ecdfvals_dense_to_dense(expr, verbose)
        } else {
            msg <- "Input container class {class(expr)} cannot be handled yet."
            cli_abort(c("x"=msg))
        }
    }

    .release_block_mem(ncol(expr)) ## allocated by the ECDF calculations

    return(gene.cdf)	
}

#' @importFrom Matrix nnzero
.sufficient_ssize <- function(expr, kcdf.min.ssize) {

    if (nrow(expr) == 0) ## this should not happen but just in case,
        return(TRUE) ## bypass later checking if values are integer or not

    ## in the sparse case stored in a 'dgCMatrix' or a 'SVT_SparseMatrix',
    ## by now, use the average nonzero values per row
    if (is_sparse(expr)) {
      nnz <- nnzero(expr)
      if (is.na(nnz)) {
          msg <- "The input sparse expression matrix contains NA values."
          cli_abort(c("x"=msg))
      }
      return((nnz / nrow(expr)) >= kcdf.min.ssize)
    }

    ## in every other case, including the dense case, by now,
    ## just look at the number of columns
    return(ncol(expr) >= kcdf.min.ssize)
}

## row normalization selected by rowNorm="auto" in gsvaParam(): CLR when the
## input is sparse and processed in the sparse regime ('sparse=TRUE'), where
## zeros remain intact, and its smallest nonzero value 'nzmin' is positive,
## found among all of them or, with 'exact=FALSE', among those of a sample of
## the data, see .estimate_nzcount(), and ECDF otherwise; dense input and
## sparse input processed as dense, where zeros enter the calculations, are
## not positive for CLR, see .clr_gmeans()
#' @importFrom cli cli_alert_info
.auto_rownorm <- function(sparse, nzmin=NULL, exact=TRUE, verbose=TRUE) {
    clr <- sparse && !is.null(nzmin) && !is.na(nzmin) && nzmin > 0
    if (verbose) {
        why <- if (clr) paste("sparse input with positive nonzero values",
                              if (!isTRUE(exact)) "in a sample of them")
               else if (!sparse) "the input is not processed as sparse"
               else "sparse input with nonpositive nonzero values"
        cli_alert_info(paste0("rowNorm='auto' selects '",
                              if (clr) "clr" else "ecdf", "' (", why, ")"))
    }

    if (clr) "clr" else "ecdf"
}

#' @importFrom S4Arrays is_sparse
.parse_rownorm_param <- function(expr, rowNorm, kcdf, kcdf.min.ssize, sparse,
                                 verbose) {
    kernel <- FALSE
    Gaussk <- TRUE  ## default (TRUE) is a Gaussian kernel, Poisson otherwise (FALSE)
    if (kcdf == "auto" && rowNorm == "ecdf") {
        if (verbose)
            cli_alert_info("kcdf='auto' (default)")
        if (!.sufficient_ssize(expr, kcdf.min.ssize)) {
            kernel <- TRUE
            if (is(expr, "dgCMatrix")) { ## dgCMatrix does not store integers
                                         ## so we check them with x == floor(x)
                sam <- sample(expr@x, size=min(1000, length(expr@x)),
                              replace=FALSE)
                Gaussk <- any((sam < 0) | (sam != floor(sam)))
            } else if (type(expr) == "integer")
                Gaussk <- FALSE
        }
    } else if (rowNorm == "ecdf") {
        if (kcdf == "Gaussian") {
            kernel <- TRUE
            Gaussk <- TRUE
        } else if (kcdf == "Poisson") {
            kernel <- TRUE
            Gaussk <- FALSE
        } else
            kernel <- FALSE
        if (verbose) {
            if (kernel) {
                if (Gaussk)
                    cli_alert_info("Row-wise ECDF estimation with Gaussian kernels")
                else
                    cli_alert_info("Row-wise ECDF estimation with Poisson kernels")
            } else
                cli_alert_info("Direct row-wise ECDFs estimation")
        }
    } else if (kcdf != "auto")
        cli_alert_warning(c("x"=paste("'kcdf' is ignored when 'rowNorm'",
                                      "is not 'ecdf'.")))
    else if (rowNorm != "clr" && rowNorm != "none")
        cli_abort(c("x"=paste("'rowNorm' should be one of 'ecdf', 'clr',",
                              "or 'none'.")))
    if (verbose) {
        is_sparse_matrix <- is(expr, "dgCMatrix") ||
                            is(expr, "SVT_SparseMatrix") ||
                            (is(expr, "DelayedMatrix") && is_sparse(expr))
        if (is_sparse_matrix && sparse)
            cli_alert_info("GSVA sparse algorithm")
        else
            cli_alert_info("GSVA dense (classical) algorithm")
    }

    list(kernel=kernel, Gaussk=Gaussk)
}



#' @importFrom cli cli_alert_info cli_abort
.compute_row_norm <- function(expr, rowNorm, kcdf, kcdf.min.ssize,
                              sparse, any_na, na_use, verbose,
                              BPPARAM=NULL, maxmem=Inf, rowstats=NULL,
                              ondisk=FALSE) {

    if (verbose) {
        if (rowNorm =="ecdf") 
            cli_alert_info("Calculating row ECDFs")
        else if (rowNorm == "clr")
            cli_alert_info("Calculating row CLRs")
    }

    if (nrow(expr) == 0) ## this may happen when errorOnTooFewRows=FALSE
        return(expr[0, , drop=FALSE])

    kcdfparam <- .parse_rownorm_param(expr, rowNorm, kcdf, kcdf.min.ssize,
                                      sparse, verbose)
    kernel <- kcdfparam$kernel
    Gaussk <- kcdfparam$Gaussk

    ## the classical algorithm on sparse input gives dense blocks and output
    densify <- is_sparse(expr) && !sparse
    mf <- .step_mem_factors("rownorm", expr, sparse=is_sparse(expr) && sparse,
                            insparse=is_sparse(expr))
    Z <- NULL
    if (rowNorm == "ecdf")
        Z <- .processMatrixRows(expr, FUN=compute.gene.cdf, Gaussk=Gaussk,
                                kernel=kernel, sparse=sparse, any_na=any_na,
                                na_use=na_use, verbose=verbose, minparrows=100,
                                minparcols=100, BPPARAM=BPPARAM, maxmem=maxmem,
                                workfactor=mf$workfactor,
                                outfactor=mf$outfactor, outextra=mf$outextra,
                                forkcopy=mf$forkcopy, dense=densify,
                                sinkout=(ondisk || is(expr, "DelayedMatrix")),
                                step="Normalizing rows")
    else if (rowNorm == "clr") {
        ## the statistics of the rows are calculated through blocks of
        ## columns, unless they were already calculated while filtering rows
        if (is.null(rowstats))
            rowstats <- .rowStats(expr, logsums=TRUE, verbose=verbose,
                                  BPPARAM=BPPARAM, maxmem=maxmem)
        Z <- .rownorm_clr(expr, rowstats, sparse=sparse, any_na=any_na,
                          na_use=na_use, ondisk=ondisk, verbose=verbose,
                          BPPARAM=BPPARAM, maxmem=maxmem)
    }
    else
        cli_abort(c("x"=paste(".compute_row_norm: 'rowNorm' should be one of",
                              "'ecdf' or 'clr'.")))

    return(Z)
}



## here 'ties.method="last"' allows one to obtain the result
## from 'order()' based on ranks
## pending how to propagate verbosity if necessary

#' @importFrom MatrixGenerics colRanks
#' @importFrom sparseMatrixStats colRanks
compute.col.ranks <- function(Z, ties.method="last", drop.sparsity=FALSE,
                              nthreads=1L, verbose=TRUE) {
    R <- NULL

    if (drop.sparsity)
        Z <- as.matrix(Z)

    if (is(Z, "dgCMatrix")) { ## assumes expression values are positive
        R <- .sparseColumnApplyAndReplace(Z, rank, ties.method=ties.method)
    } else if (is(Z, "SVT_SparseMatrix")) {
        R <- .colRanks_SVT_SparseMatrix(Z, ties.method=ties.method,
                                        nthreads=nthreads)
    } else {
        R <- colRanks(Z, ties.method=ties.method, preserveShape=TRUE)
    }

    .release_block_mem(ncol(Z)) ## allocated by the rank calculations

    return(R)
}

## parallel back-end with which the column ranks of the matrix 'X' are
## calculated: sparse input other than a dgCMatrix object, held in main
## memory ('inmemory=TRUE') as an SVT_SparseMatrix object, which is the case
## of such input on disk once loaded in main memory, is ranked in this R
## process, without the parallel workers of 'BPPARAM'. a full collection of
## garbage in a forked worker, which R eventually runs in workers ranking many
## blocks, copies the memory page of each vector of the columns of that
## object, about the whole object with memory pages of 16 KiB, see
## .release_block_mem() and .fork_copied_mem(), while the ranks calculated in
## C, see .colRanks_SVT_SparseMatrix(), take in this process about twice the
## time of 10 forked workers and about half their memory, e.g., 13 s and 21 GB
## against 7 s and 43 GB with 500,000 cells, as measured on macOS, in one
## thread, and they are now calculated by as many threads as workers in
## 'BPPARAM', see .ranks_nthreads()
#' @importFrom BiocParallel SerialParam bpprogressbar
#' @importFrom S4Arrays is_sparse
.ranks_bpparam <- function(X, BPPARAM, inmemory=TRUE) {
    if (inmemory && is_sparse(X) && !is(X, "dgCMatrix") &&
        !is.null(BPPARAM) && !is(BPPARAM, "SerialParam"))
        return(SerialParam(progressbar=bpprogressbar(BPPARAM)))

    BPPARAM
}

## number of threads with which the column ranks are calculated in C in this R
## process, see colranks_svt_last_R(): as many as the workers of 'BPPARAM'
## when .ranks_bpparam() replaced it by a serial back-end 'rnkBPPARAM', since
## the threads share the memory of this process, unlike forked workers, and
## one otherwise, so that parallel workers do not start threads themselves
#' @importFrom BiocParallel bpnworkers
.ranks_nthreads <- function(BPPARAM, rnkBPPARAM) {
    if (is(rnkBPPARAM, "SerialParam") && !is.null(BPPARAM) &&
        !is(BPPARAM, "SerialParam"))
        return(as.integer(bpnworkers(BPPARAM)))

    1L
}

#' @importFrom cli cli_alert_info
#' @importFrom cli cli_progress_done cli_abort
.compute_gsva_ranks <- function(Z, sparse, verbose, BPPARAM=NULL, maxmem=Inf,
                                ondisk=FALSE, density=NA, nthreads=1L) {
    if (verbose) {
        if (sparse)
            cli_alert_info("Calculating sparse column ranks")
        else
            cli_alert_info("Calculating column ranks")
    }
 
    ## here 'ties.method="last"' allows one to obtain the result
    ## from 'order()' based on ranks; blocks of sparse data read from disk
    ## take their memory by their sparse size, from the fraction 'density' of
    ## nonzero values of 'Z', see .ondisk_mem_factors()
    mf <- .ondisk_mem_factors(.step_mem_factors("colranks", Z), Z, density)
    R <- .processMatrixCols(Z, FUN=compute.col.ranks, ties.method="last",
                            drop.sparsity=FALSE, nthreads=nthreads,
                            verbose=verbose,
                            minparrows=100, minparcols=100,
                            BPPARAM=BPPARAM, maxmem=maxmem,
                            workfactor=mf$workfactor, outfactor=mf$outfactor,
                            outextra=mf$outextra,
                            sinkout=(ondisk || is(Z, "DelayedMatrix")),
                            step="Ranking columns", forkcopy=mf$forkcopy)

    return(R)
}

## given a decreasing order statistic in the 'dos' vector, a vector of indices
## 'gSetIdx' containing the positions of the genes in a gene set, and a vector
## 'whz' containing the positions of the genes with zero expression values,
## re-distribute the zeros of the gene set in the 'dos' vector, so that those
## zeros are placed evenly spaced among all the zeros in the 'dos' vector
.redistribute_geneset_zeros <- function(dos, gset, whz) {
    dos2 <- dos
    whz_gset <- intersect(gset, whz)
    if (length(whz_gset) > 0) {                 ## if gene set has zeros, then
        whz2 <- integer(length(whz))            ## create a new vector where
        step <- 0                               ## redistribute gene set zeros
        if (length(whz_gset) > 1)               ## evenly among all zeros, at
            step <- (length(whz) - 1) / (length(whz_gset) - 1)
        ## positions 1 + i * step, i=0,...,length(whz_gset)-1, rounding halves
        ## up, as round() does in the C code, instead of rounding them to the
        ## even integer, as R's round() does, e.g., round(2.5) == 2 in R or
        ## whz_gset2 <- round(seq(1, length(whz2), length.out=length(whz_gset)))
        whz_gset2 <- floor((seq_along(whz_gset) - 1) * step + 1 + 0.5)
        whz2[whz_gset2] <- whz_gset
        whz2[whz2 == 0] <- setdiff(whz, whz_gset)  ## fill in remaining zeros
        nnz <- length(dos) - length(whz)        ## number of nonzero values
        dos2[whz2] <- nnz + seq_along(whz2)     ## assign new dos to rearranged
                                                ## zeros
    }

    dos2
}

## here gSetIdx, decOrderStat and symRnkStat contain the positions with respect
## to the original order of genes in the data
.gsvaRndWalk <- function(gSetIdx, decOrderStat, symRnkStat, tau) {
    n <- length(decOrderStat)
    k <- length(gSetIdx)
    gSetRnk <- decOrderStat[gSetIdx]

    stepCDFinGeneSet <- integer(n)
    if (tau == 1)
      stepCDFinGeneSet[gSetRnk] <- symRnkStat[gSetIdx]
    else {
      stepCDFinGeneSet <- numeric(n)
      stepCDFinGeneSet[gSetRnk] <- symRnkStat[gSetIdx]^tau
    }

    stepCDFinGeneSet <- cumsum(stepCDFinGeneSet)
    stepCDFoutGeneSet <- rep(1L, n)
    stepCDFoutGeneSet[gSetRnk] <- 0L
    stepCDFoutGeneSet <- cumsum(stepCDFoutGeneSet)

    walkStat <- rep(NA_real_, n)
    if (stepCDFinGeneSet[n] > 0 && stepCDFoutGeneSet[n] > 0) {
        stepCDFinGeneSet <- stepCDFinGeneSet / stepCDFinGeneSet[n]
        stepCDFoutGeneSet <- stepCDFoutGeneSet / stepCDFoutGeneSet[n]

        walkStat <- stepCDFinGeneSet - stepCDFoutGeneSet
    }

    walkStat
}

.gsva_score_genesets_Rimp <- function(geneSetsIdx, decOrdStat, symRnkStat, whz,
                                      maxDiff, absRanking, tau, any_na, na_use,
                                      minSize) {
   md <- lapply(geneSetsIdx, function(gSetIdx, decOrdStat, symRnkStat) {
       maxDev <- c(NA_real_, NA_real_)
       if (any_na) {
           walkStat <- .gsvaRndWalk_nas(gSetIdx, decOrdStat, symRnkStat,
                                        tau, na_use, minSize)
           if (any(!is.na(walkStat))) ## NAs beyond the nonmissing genes
               maxDev <- c(max(c(0, max(walkStat, na.rm=TRUE))),
                           min(c(0, min(walkStat, na.rm=TRUE))))
       } else {
           decOrdStat <- .redistribute_geneset_zeros(decOrdStat, gSetIdx, whz)
           walkStat <- .gsvaRndWalk(gSetIdx, decOrdStat, symRnkStat, tau)
           maxDev <- c(max(c(0, max(walkStat))), min(c(0, min(walkStat))))
       }
       maxDev
   }, decOrdStat, symRnkStat)
   md <- do.call("rbind", md)
   if (maxDiff && absRanking)
       md[, 2] <- -1 * md[, 2]
   sco <- rowSums(md)
   if (!maxDiff) {
       if (any_na) {
         mask <- is.na(sco)
         sco[!mask] <- md[cbind(seq_len(sum(!mask)), ifelse(sco[!mask] > 0, 1, 2))]
       } else
         sco <- md[cbind(seq_along(sco), ifelse(sco > 0, 1, 2))]
   }
   sco
}

## here gSetIdx, decOrderStat and symRnkStat contain the positions with respect
## to the original order of genes in the data. the random walk runs only along
## the nonmissing genes, whose decreasing order statistics go from 1 to their
## number 'nnotna', and the returned vector has length equal to the number of
## genes, with NA values in the positions beyond 'nnotna'
.gsvaRndWalk_nas <- function(gSetIdx, decOrderStat, symRnkStat, tau, na_use,
                             minSize=1L, wna_env) {
    n <- length(decOrderStat)
    nnotna <- sum(!is.na(decOrderStat))
    gSetRnk <- decOrderStat[gSetIdx]

    if (anyNA(gSetRnk)) {
        if (na_use == "everything")
            return(rep(NA_real_, n))
        else if (na_use == "all.obs")
            cli_abort(c("x"="Input GSVA ranks have NA values."))
        else if (na_use == "na.rm") {
            gSetIdx <- gSetIdx[!is.na(gSetRnk)]
            gSetRnk <- gSetRnk[!is.na(gSetRnk)]
        }
    }
    k <- length(gSetIdx)

    walkStat <- rep(NA_real_, n)
    if (k >= minSize) {

        stepCDFinGeneSet <- integer(nnotna)
        if (tau == 1)
          stepCDFinGeneSet[gSetRnk] <- symRnkStat[gSetIdx]
        else {
          stepCDFinGeneSet <- numeric(nnotna)
          stepCDFinGeneSet[gSetRnk] <- symRnkStat[gSetIdx]^tau
        }

        stepCDFinGeneSet <- cumsum(stepCDFinGeneSet)
        stepCDFoutGeneSet <- rep(1L, nnotna)
        stepCDFoutGeneSet[gSetRnk] <- 0L
        stepCDFoutGeneSet <- cumsum(stepCDFoutGeneSet)

        if (stepCDFinGeneSet[nnotna] > 0 && stepCDFoutGeneSet[nnotna] > 0) {
            stepCDFinGeneSet <- stepCDFinGeneSet / stepCDFinGeneSet[nnotna]
            stepCDFoutGeneSet <- stepCDFoutGeneSet / stepCDFoutGeneSet[nnotna]

            walkStat[seq_len(nnotna)] <- stepCDFinGeneSet - stepCDFoutGeneSet
        }
    } else if (!get("w", envir=wna_env)) ## warn only once. it can only happen
        assign("w", TRUE, envir=wna_env) ## with na_use="na.rm"

    walkStat
}

## check that the ranks 'r' of a column are either zero, for zero values in
## sparse data, or between 1 and the number of nonzero nonmissing values,
## which is required to convert them into decreasing order statistics; this
## may not hold, e.g., when rows are removed after calculating the ranks
#' @importFrom cli cli_abort
.check_rank_bounds <- function(r) {
    nz <- !is.na(r) & r != 0
    if (any(r[nz] < 1 | r[nz] > sum(nz)))
        cli_abort(c("x"=paste("GSVA ranks are out of range for the",
                              "{length(r)} rows of the input data."),
                    "i"=paste("This may happen when rows are removed after",
                              "calculating the ranks with 'gsvaColRanks()';",
                              "remove them before calling 'gsvaRowNorm()'",
                              "instead.")))

    invisible(TRUE)
}

## convert ranks into decreasing order statistics and symmetric rank statistics
.ranks2stats <- function(r, sparse) {
    .check_rank_bounds(r)
    mask <- r == 0
    p <- length(r)
    r_dense <- as.integer(r)          ## assume ranks are integer

    if (any(mask)) {                  ## sparse ranks into dense ranks
        nzs <- sum(mask)
        r_dense[!mask] <- r_dense[!mask] + nzs ## shift ranks of nonzero values
        r_dense[mask] <- seq.int(nzs)          ## zeros get increasing ranks
    }

    dos <- p - r_dense + 1L           ## dense ranks into decreasing order stats
    srs <- numeric(p)

    whz <- NULL
    if (any(mask) && sparse) {
        whz <- which(mask)            ## indices of zeros in the original ranks
        r[!mask] <- r[!mask] + 1      ## shift ranks of nonzero values by one
        r[mask] <- 1                  ## all zeros get the same first rank
        srs <- abs(max(r)/2 - r)
    } else
        srs <- abs(p/2 - r_dense)

    list(dos=dos, srs=srs, whz=whz)
}

## convert ranks into decreasing order statistics and symmetric rank statistics
## skipping NA values
.ranks2stats_nas <- function(r, sparse) {
    .check_rank_bounds(r)
    na_mask <- is.na(r)

    if (all(na_mask))
        return(list(dos=rep(NA, length(r)), srs=rep(NA, length(r))))

    n_nas <- sum(na_mask)
    mode(n_nas) <- "integer"
    mask <- !na_mask & r == 0
    p <- length(r)
    r_dense <- as.integer(r)          ## assume ranks are integer

    if (any(mask)) {                  ## sparse ranks into dense ranks
        nzs <- sum(mask)
        mode(nzs) <- "integer"
        r_dense[!mask] <- r_dense[!mask] + nzs ## shift ranks of nonzero values
        r_dense[mask] <- seq.int(nzs)          ## zeros get increasing ranks
    }

    dos <- p - n_nas - r_dense + 1L   ## dense ranks into decreasing order stats
    srs <- numeric(p)

    whz <- NULL
    if (any(mask) && sparse) {
        whz <- which(mask)            ## indices of zeros in the original ranks
        r[!mask] <- r[!mask] + 1L     ## shift ranks of nonzero values by one
        r[mask] <- 1L                 ## all zeros get the same first rank
        srs <- abs(max(r, na.rm=TRUE)/2 - r)
    } else
        srs <- abs((p - n_nas)/2 - r_dense)

    list(dos=dos, srs=srs, whz=whz)
}


## this function computes the GSVA scores for all gene sets in geneSetsIdx for
## a given rank matrix R in main memory. when the scores are stored on disk,
## e.g., because they do not fit in main memory, R is a block of columns of
## the ranks and the scores are written on disk by .processMatrixCols(), see
## .ondisk_blocks()
#' @importFrom cli cli_alert_warning
#' @importFrom S4Arrays is_sparse
.compute_gsva_scores <- function(R, geneSetsIdx, tau, maxDiff, absRanking,
                                 sparse, any_na, na_use, minSize, verbose,
                                 device) {
    if (sparse && !is_sparse(R))
        sparse <- FALSE
    intrnks <- type(R) == "integer"

    wna_env <- new.env()
    assign("w", FALSE, envir=wna_env) ## warn only once abt small gene sets
    assign("u", 0, envir=wna_env)     ## number of undefined random walks
    es <- .gsva_score_genesets(R, geneSetsIdx, intrnks, sparse, maxDiff,
                               absRanking, tau, any_na, na_use, minSize,
                               wna_env, verbose, device)

    if (any_na && na_use == "na.rm")
        if (get("w", envir=wna_env)) {
            msg <- paste("NA enrichment scores in gene sets with less",
                         "than {minSize} genes after removing missing values")
            cli_alert_warning(msg)
        }

    nundef <- get("u", envir=wna_env)
    if (nundef > 0) {
        msg <- paste("{nundef} NA enrichment score{?s} from undefined random",
                     "walks, which happen when a gene set contains all genes",
                     "or all its genes have a zero rank statistic, e.g., a",
                     "single gene at the middle rank")
        cli_alert_warning(msg)
    }

    .release_block_mem(ncol(R)) ## allocated by the score calculations

    return(es)
}

#' @importFrom S4Arrays is_sparse
.gsva_enrichment_data <- function(R, column, geneSetIdx, maxDiff,
                                  absRanking, tau, sparse, any_na,
                                  na_use, minSize) {
    n <- ncol(R)
    es <- NULL
    if (!is_sparse(R))
        sparse <- FALSE
    wna_env <- new.env()
    assign("w", FALSE, envir=wna_env)

    if (any_na) {
        rnkstats <- .ranks2stats_nas(R[, column], sparse)
        rnkstats$dos <- .redistribute_geneset_zeros(rnkstats$dos, geneSetIdx,
                                                    rnkstats$whz)
        walkStat <- .gsvaRndWalk_nas(geneSetIdx, rnkstats$dos, rnkstats$srs,
                                     tau, na_use, minSize, wna_env=wna_env)
        maxDev <- whMaxDev <- c(NA, NA)
        if (any(!is.na(walkStat))) ## NAs beyond the nonmissing genes
            maxDev <- c(max(c(0, max(walkStat, na.rm=TRUE))),
                        min(c(0, min(walkStat, na.rm=TRUE))))
        if (length(which.max(walkStat)) > 0)
            whMaxDev[1] <- which.max(walkStat)
        if (length(which.min(walkStat)) > 0)
            whMaxDev[2] <- which.min(walkStat)
    } else {
        rnkstats <- .ranks2stats(R[, column], sparse)
        rnkstats$dos <- .redistribute_geneset_zeros(rnkstats$dos, geneSetIdx,
                                                    rnkstats$whz)
        walkStat <- .gsvaRndWalk(geneSetIdx, rnkstats$dos, rnkstats$srs, tau)
        maxDev <- c(max(c(0, max(walkStat))), min(c(0, min(walkStat))))
        whMaxDev <- c(which.max(walkStat), which.min(walkStat))
        whMaxDev[maxDev == 0] <- NA
    }
    
    if (any_na && na_use == "na.rm")
        if (get("w", envir=wna_env)) {
            msg <- paste("Gene set has fewer than {minSize} genes after",
                         "removing missing values, no enrichment data",
                         "available")
            cli_alert_warning(msg)
            return(list())
        }

    if (maxDiff && absRanking)
        maxDev[2] <- -1 * maxDev[2]
    sco <- sum(maxDev)
    if (!maxDiff) {
        if (any_na) {
            if (!is.na(sco)) {
                sco <- maxDev[1]
                if (abs(maxDev[2]) > maxDev[1])
                    sco <- maxDev[2]
            }
        }
    }

    edat <- data.frame(rank=seq.int(nrow(R)),
                       stat=walkStat)
    rownames(edat)[na.omit(rnkstats$dos)] <- rownames(R)[!is.na(rnkstats$dos)]

    geneSetIdx <- geneSetIdx[!is.na(rnkstats$dos[geneSetIdx])]
    gsetrnk <- rnkstats$dos[geneSetIdx]
    lepos <- leneg <- NA
    if (!is.na(whMaxDev[1]))
        lepos <- geneSetIdx[gsetrnk <= whMaxDev[1]]
    if (!is.na(whMaxDev[2])) {
        if (!is.na(whMaxDev[1]) && whMaxDev[2] < whMaxDev[1]) {
            mask <- gsetrnk >= whMaxDev[2] & gsetrnk <= whMaxDev[1]
            lepos <- leneg <- geneSetIdx[mask]
        } else
            leneg <- geneSetIdx[gsetrnk >= whMaxDev[2]]
    }
    if (all(!is.na(lepos)))
        lepos <- rownames(R)[lepos]
    if (all(!is.na(leneg)))
        leneg <- rownames(R)[leneg]

    res <- list(stats=edat,
                gsetidx=geneSetIdx,
                gsetrnk=gsetrnk,
                maxPos=maxDev[1],
                whichMaxPos=whMaxDev[1],
                maxNeg=maxDev[2],
                whichMaxNeg=whMaxDev[2],
                leadingEdgePos=lepos,
                leadingEdgeNeg=leneg,
                score=sco,
                tau=tau,
                maxDiff=maxDiff,
                absRanking=absRanking,
                sparse=sparse)

    return(res)
}

#' @importFrom graphics plot abline grid lines segments
.plot_enrichment_base <- function(edata, ...) {
    ylim <- range(edata$stats$stat)
    hgsetticks <- (ylim[2] - ylim[1]) * 0.1
    plot(edata$stats, type="l", lwd=2, las=1, panel.first=grid(),
         xlab="Gene Ranking", ylab="Random Walk Statistic", col="green", ...)
    abline(h=0, lwd=2, lty=2, col="grey")
    lines(edata$stats, lwd=2, col="green")
    segments(edata$gsetrnk, -hgsetticks/2, edata$gsetrnk, hgsetticks/2, lwd=2)
    if (!is.na(edata$whichMaxPos) &&
        (edata$maxDiff || edata$maxPos >= abs(edata$maxNeg)))
        segments(edata$whichMaxPos, 0, edata$whichMaxPos, edata$maxPos,
                 lwd=2, lty=2, col="darkred")
    if (!is.na(edata$whichMaxNeg) &&
        (edata$maxDiff || edata$maxPos < abs(edata$maxNeg)))
        segments(edata$whichMaxNeg, 0, edata$whichMaxNeg, edata$maxNeg,
                 lwd=2, lty=2, col="darkred")
}

#' @importFrom cli cli_abort
#' @importFrom utils globalVariables
.plot_enrichment_ggplot <- function(edata, ...) {
    if (!.isPackageLoaded("ggplot2")) {
        loaded <- suppressPackageStartupMessages(requireNamespace("ggplot2"))
        if (!loaded)
            cli_abort(c("x"="ggplot2 could not be loaded"))
    }

    ylim <- range(edata$stats$stat)
    hgsetticks <- (ylim[2] - ylim[1]) * 0.1
    gsetticks <- data.frame(gsetrnk=edata$gsetrnk)
    ## from https://stackoverflow.com/a/39877048
    fintticks <- function(x) unique(floor(pretty(seq(min(x),
                                    (max(x) + 1) * 1.1))))
    .data <- ggplot2::.data
    ggplot2::ggplot(data=edata$stats) +
        ggplot2::scale_x_continuous(breaks=fintticks) +
        ggplot2::geom_line(ggplot2::aes(x=.data$rank, y=.data$stat),
                           color="green") +
        ggplot2::geom_segment(data=gsetticks,
                     mapping=ggplot2::aes(x=.data$gsetrnk, y=-hgsetticks/2,
                                 xend=.data$gsetrnk, yend=hgsetticks/2),
                     linewidth=1) +
        ggplot2::geom_hline(yintercept=0, colour="grey", linetype="dashed") +
        { if (!is.na(edata$whichMaxPos) &&
              (edata$maxDiff || edata$maxPos >= abs(edata$maxNeg)))
              ggplot2::geom_segment(data=data.frame(whichMaxPos=edata$whichMaxPos,
                                                    maxPos=edata$maxPos),
                           mapping=ggplot2::aes(x=.data$whichMaxPos, y=0,
                                       xend=.data$whichMaxPos,
                                       yend=.data$maxPos),
                           colour="darkred", linetype="dashed") } +
        { if (!is.na(edata$whichMaxPos) &&
              (edata$maxDiff || edata$maxPos < abs(edata$maxNeg)))
              ggplot2::geom_segment(data=data.frame(whichMaxNeg=edata$whichMaxNeg,
                                                    maxNeg=edata$maxNeg),
                           mapping=ggplot2::aes(x=.data$whichMaxNeg, y=0,
                                       xend=.data$whichMaxNeg,
                                       yend=.data$maxNeg),
                           colour="darkred", linetype="dashed") } +
        ggplot2::theme(panel.background=ggplot2::element_blank(),
              panel.grid.major=ggplot2::element_line(colour="grey",
                                                     linetype="dotted"),
              panel.grid.minor=ggplot2::element_line(colour=NA),
              axis.text=ggplot2::element_text(size=12),
              axis.title=ggplot2::element_text(size=14),
              panel.border=ggplot2::element_rect(colour="black", fill=NA)) +
        ggplot2::labs(x="Gene Ranking", y="Random Walk Statistic")
}

##
## functions interfacing C code
##

.fetch_row_nzvals <- function(X, i, whimin1=NULL) {
  stopifnot(is(X, "SVT_SparseMatrix")) ## QC
  stopifnot(is.numeric(i)) ## QC
  if (!is.null(whimin1)) {
      stopifnot(is.numeric(whimin1)) ## QC
      whimin1 <- as.integer(whimin1)
      stopifnot(length(whimin1) == ncol(X)) ## QC
  }
  .Call("fetch_row_nzvals_R", X, as.integer(i), whimin1)
}

.ecdfvals_svt_to_dense <- function(X, verbose) {
  stopifnot(is(X, "SVT_SparseMatrix")) ## QC
  stopifnot(is.logical(verbose)) ## QC
  .Call("ecdfvals_svt_to_dense_R", X, verbose)
}

.ecdfvals_svt_to_svt <- function(X, verbose) {
  stopifnot(is(X, "SVT_SparseMatrix")) ## QC
  stopifnot(is.logical(verbose)) ## QC
  .Call("ecdfvals_svt_to_svt_R", X, verbose)
}

.ecdfvals_sparse_to_sparse <- function(X, verbose) {
  stopifnot(is(X, "CsparseMatrix")) ## QC
  Xrsp <- as(X, "RsparseMatrix")
  stopifnot(is.logical(verbose)) ## QC
  .Call("ecdfvals_sparse_to_sparse_R", X, Xrsp, verbose)
}

.ecdfvals_sparse_to_dense <- function(X, verbose) {
  stopifnot(is(X, "CsparseMatrix")) ## QC
  Xrsp <- as(X, "RsparseMatrix")
  stopifnot(is.logical(verbose)) ## QC
  .Call("ecdfvals_sparse_to_dense_R", X, Xrsp, verbose)
}

.ecdfvals_dense_to_dense <- function(X, verbose) {
  stopifnot(is.matrix(X)) ## QC
  stopifnot(is.logical(verbose)) ## QC
  .Call("ecdfvals_dense_to_dense_R", X, verbose)
}

.ecdfvals_dense_to_dense_nas <- function(X, verbose) {
  stopifnot(is.matrix(X)) ## QC
  stopifnot(is.logical(verbose)) ## QC
  .Call("ecdfvals_dense_to_dense_nas_R", X, verbose)
}

.kcdfvals_svt_to_dense <- function(X, Gaussk, verbose) {
  stopifnot(is(X, "SVT_SparseMatrix")) ## QC
  stopifnot(is.logical(Gaussk)) ## QC
  stopifnot(is.logical(verbose)) ## QC
  .Call("kcdfvals_svt_to_dense_R", X, Gaussk, verbose)
}

.kcdfvals_svt_to_svt <- function(X, Gaussk, verbose) {
  stopifnot(is(X, "SVT_SparseMatrix")) ## QC
  stopifnot(is.logical(Gaussk)) ## QC
  stopifnot(is.logical(verbose)) ## QC
  .Call("kcdfvals_svt_to_svt_R", X, Gaussk, verbose)
}

.kcdfvals_sparse_to_sparse <- function(X, Gaussk, verbose) {
  stopifnot(is(X, "CsparseMatrix")) ## QC
  Xrsp <- as(X, "RsparseMatrix")
  stopifnot(is.logical(Gaussk)) ## QC
  stopifnot(is.logical(verbose)) ## QC
  .Call("kcdfvals_sparse_to_sparse_R", X, Xrsp, Gaussk, verbose)
}

.kcdfvals_sparse_to_dense <- function(X, Gaussk, verbose) {
  stopifnot(is(X, "CsparseMatrix")) ## QC
  Xrsp <- as(X, "RsparseMatrix")
  stopifnot(is.logical(Gaussk)) ## QC
  stopifnot(is.logical(verbose)) ## QC
  .Call("kcdfvals_sparse_to_dense_R", X, Xrsp, Gaussk, verbose)
}

#' @importFrom cli cli_abort
.gsva_score_genesets <- function(R, geneSetsIdx, intrnks, sparse, maxDiff,
                                 absRanking, tau, any_na, na_use, minSize,
                                 wna_env, verbose, device) {
    minSize <- as.integer(minSize)
    stopifnot(is.list(geneSetsIdx)) ## QC
    stopifnot(length(geneSetsIdx) > 0) ## QC
    stopifnot(is.integer(geneSetsIdx[[1]])) ## QC
    stopifnot(is.logical(intrnks)) ## QC
    stopifnot(is.logical(sparse)) ## QC
    stopifnot(is.logical(maxDiff)) ## QC
    stopifnot(is.logical(absRanking)) ## QC
    stopifnot(is.numeric(tau)) ## QC but it still might be an integer!!
    stopifnot(is.logical(any_na)) ## QC
    stopifnot(is.character(na_use)) ## QC
    stopifnot(is.integer(minSize)) ## QC
    stopifnot(is.logical(verbose)) ## QC
    na_use <- as.integer(factor(na_use, levels=c("everything", "all.obs",
                                                 "na.rm")))

    if (device == "gpu") {
        .check_gpu_device()
    }

    n_gsets <- length(geneSetsIdx)
    n_cols  <- ncol(R)

    if (!any_na && device == "gpu") {
        gset_sizes  <- lengths(geneSetsIdx)
        max_gpu_sz  <- .gsva_cuda_max_gset_size()
        walk_safe   <- .gsva_cuda_walk_safe(nrow(R), gset_sizes, tau)
        full_set    <- gset_sizes == nrow(R)

        gpu_idxs    <- which(gset_sizes <= max_gpu_sz & walk_safe & !full_set)
        cpu_idxs    <- which(gset_sizes > max_gpu_sz | !walk_safe | full_set)

        if (length(cpu_idxs) > 0 && verbose) {
            n_gpu_gsets <- length(gpu_idxs)
            n_cpu_gsets <- length(cpu_idxs)
            max_csize   <- max(gset_sizes[cpu_idxs])
            n_unsafe    <- sum(!walk_safe)
            n_full      <- sum(full_set)
            cli_alert_info(paste("Hybrid GPU/CPU dispatch: {n_gpu_gsets} gene sets at most",
                                 "{max_gpu_sz} genes on GPU,",
                                 "{n_cpu_gsets} gene sets max {max_csize} genes on CPU"))
            if (n_unsafe > 0)
                cli_alert_info(paste("{n_unsafe} gene sets at risk of float overflow",
                                     "or underflow at tau={tau} scored on CPU"))
            if (n_full > 0)
                cli_alert_info(paste("{n_full} gene sets containing all genes",
                                     "scored on CPU"))
        }
    } else {
        gpu_idxs <- integer(0)
        cpu_idxs <- seq_len(n_gsets)
    }

    if (length(gpu_idxs) > 0) {
        sco_gpu <- .Call("gsva_score_genesets_gpu_R", R,
                         geneSetsIdx[gpu_idxs], intrnks, sparse,
                         maxDiff, absRanking, as.double(tau))

        nundef_gpu <- attr(sco_gpu, "attrUndefWalks")
        if (!is.null(nundef_gpu))
            assign("u", get("u", envir=wna_env) + nundef_gpu, envir=wna_env)
        attr(sco_gpu, "attrUndefWalks") <- NULL

        # fast path for the GPU-only computation
        if (length(cpu_idxs) == 0)
            return(sco_gpu)
    }

    sco <- matrix(NA_real_, nrow = n_gsets, ncol = n_cols)

    if (length(gpu_idxs) > 0)
        sco[gpu_idxs, ] <- sco_gpu

    if (length(cpu_idxs) > 0) {
        sco_cpu <- .Call("gsva_score_genesets_R", R, geneSetsIdx[cpu_idxs],
                         intrnks, sparse, maxDiff, absRanking,
                         as.double(tau), any_na, na_use, minSize, verbose)

        if (any_na) {
            if (na_use == 2 && !is.null(attr(sco_cpu, "attrNAs")))
                cli_abort(c("x" = "Input GSVA ranks have NA values."))

            if (na_use == 3 && !is.null(attr(sco_cpu, "attrNAs")))
                assign("w", TRUE, envir = wna_env)

            attr(sco_cpu, "attrNAs") <- NULL ## clean up the NA informing attribute
        }

        nundef <- attr(sco_cpu, "attrUndefWalks")
        if (!is.null(nundef)) {
            assign("u", get("u", envir=wna_env) + nundef, envir=wna_env)
            attr(sco_cpu, "attrUndefWalks") <- NULL ## clean up informing attribute
        }

        sco[cpu_idxs, ] <- sco_cpu
    }

    sco
}

## calculate the ranks of the nonzero values of each column of an
## SVT_SparseMatrix object. with ties.method="last", the one of GSVA, they are
## calculated in C by 'nthreads' threads, see colranks_svt_last_R(), which in
## one thread takes about four times less time than rank() and allocates only
## the integer ranks, while rank() takes about 4.4 times the size of a block
## of columns in temporary vectors, as measured on single-cell data. the
## leaves of columns whose nonzero values are all equal to 1, which have no
## values ('lacunar' leaves), are all ties
.colRanks_SVT_SparseMatrix <- function(X, ties.method="last", nthreads=1L) {
    R <- X
    if (ties.method == "last") {
        R@SVT <- .Call("colranks_svt_last_R", X@SVT, as.integer(nthreads))
        R@type <- "integer" ## rank() w/ ties.method="last" returns integer
        return(R)
    }

    whposlen <- which(lengths(X@SVT) > 0L)
    rnks <- lapply(X@SVT[whposlen], function(leaf) {
        vals <- leaf[[1]]
        if (is.null(vals))
            vals <- rep(1, length(leaf[[2]]))
        rank(vals, ties.method=ties.method)
    })
    R@SVT[whposlen] <- mapply(list, rnks, lapply(X@SVT[whposlen], "[[", 2),
                              SIMPLIFY=FALSE)
    if (length(rnks) > 0L) ## e.g., double with ties.method="average"
        R@type <- typeof(rnks[[1L]])

    R
}
