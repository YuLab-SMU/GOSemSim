#' Calculate pairwise semantic similarities for a list of gene clusters.
#'
#'
#' @title Pairwise semantic similarities for a list of gene clusters
#' @param clusters A list of gene clusters
#' @template params-measure-combine
#' @param drop Evidence codes to drop; use `NULL` to keep all GO annotations
#' @param BPPARAM optional [BiocParallel::BiocParallelParam-class] object for
#' parallel pairwise similarity calculation. The default `NULL` uses serial
#' calculation.
#' @return similarity matrix
#' @seealso [goSim()] [mgoSim()] [geneSim()] [mgeneSim()] [clusterSim()] [mclusterSim()]
#' @export
#' @examples
#' d <- godata('org.Hs.eg.db', ont = "MF", computeIC = FALSE)
#' cluster1 <- c("835", "5261", "241")
#' cluster2 <- c("578", "582")
#' cluster3 <- c("307", "308", "317")
#' clusters <- list(a = cluster1, b = cluster2, c = cluster3)
#' mclusterSim(clusters, semData = d, measure = "Wang")
#' @author Guangchuang Yu <https://yulab-smu.top>
mclusterSim <- function(clusters, semData, measure="Wang", drop="IEA", combine="BMA",
                        BPPARAM = NULL) {
    u_all <- unique(as.character(unlist(clusters, use.names = FALSE)))
    gmap <- genes2GO(u_all, godata = semData, dropCodes = drop)
    cluster_gos <- lapply(clusters, function(cl) {
        gos <- unlist(gmap[as.character(cl)], use.names = FALSE)
        gos[!is.na(gos)]
    })

    uniqueGO <- uniqueGOFrom(cluster_gos)
    go_matrix <- buildGoMatrix(uniqueGO, semData, measure)

    labels <- names(clusters)
    if (is.null(labels) || all(is.na(labels)) || all(labels == "")) {
        labels <- NULL
    }
    scores <- pairwiseCombineMatrix(labels, cluster_gos, go_matrix, combine, BPPARAM = BPPARAM)

    removeRowNA <- rowSums(!is.na(scores)) > 0
    removeColNA <- colSums(!is.na(scores)) > 0
    return(scores[removeRowNA, removeColNA, drop = FALSE])
}
