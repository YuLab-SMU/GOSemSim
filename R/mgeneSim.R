#' Calculate pairwise semantic similarities for a given list of genes.
#'
#'
#' @title Pairwise semantic similarity for a list of genes
#' @param genes A list of Entrez gene IDs
#' @template params-measure-combine
#' @param drop Evidence codes to drop; use `NULL` to keep all GO annotations
#' @param verbose Whether to show a progress bar
#' @param BPPARAM optional [BiocParallel::BiocParallelParam-class] object for
#' parallel pairwise similarity calculation. The default `NULL` uses the
#' original serial implementation.
#' @details Parallel calculation is opt-in. With the default `BPPARAM = NULL`,
#' `mgeneSim()` keeps the original serial behavior and can show a progress bar
#' when `verbose = TRUE`. When a `BPPARAM` object is supplied, pairwise
#' similarities are calculated through [BiocParallel::bplapply()] and the
#' progress bar is not shown.
#' @return similarity matrix
#' @seealso [goSim()] [mgoSim()] [geneSim()] [mgeneSim()] [clusterSim()] [mclusterSim()]
#' @export
#' @importFrom utils setTxtProgressBar txtProgressBar
#' @examples
#' d <- godata('org.Hs.eg.db', ont = "MF", computeIC = FALSE)
#' mgeneSim(c("835", "5261", "241"), semData = d, measure = "Wang")
#' @author Guangchuang Yu <https://yulab-smu.top>
mgeneSim <- function(genes, semData, measure="Wang", drop="IEA", combine="BMA", verbose=TRUE,
                     BPPARAM = NULL) {
    genes <- unique(as.character(genes))
    n <- length(genes)
    gos <- genes2GO(genes, godata = semData, dropCodes = drop)
    uniqueGO <- uniqueGOFrom(gos)
    go_matrix <- if (length(uniqueGO) == 0L) {
        matrix(numeric(0), nrow = 0L, ncol = 0L)
    } else {
        buildGoMatrix(uniqueGO, semData, measure)
    }

    if (verbose && is.null(BPPARAM) && n > 0L) {
        total_pairs <- max(1L, as.integer(n * (n + 1) / 2))
        pb <- txtProgressBar(min = 0L, max = total_pairs, style = 3L)
        scores <- pairwiseCombineMatrix(genes, gos, go_matrix, combine, BPPARAM = NULL)
        setTxtProgressBar(pb, total_pairs)
        close(pb)
    } else {
        scores <- pairwiseCombineMatrix(genes, gos, go_matrix, combine, BPPARAM = BPPARAM)
    }

    removeRowNA <- rowSums(!is.na(scores)) > 0
    removeColNA <- colSums(!is.na(scores)) > 0
    return(scores[removeRowNA, removeColNA, drop = FALSE])
}

