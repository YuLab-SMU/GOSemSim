#' Semantic similarity between two gene clusters
#'
#'
#' @title Semantic similarity between two gene clusters
#' @param cluster1 A set of gene IDs
#' @param cluster2 Another set of gene IDs
#' @template params-measure-combine
#' @param drop Evidence codes to drop; use `NULL` to keep all GO annotations
#' @return similarity
#' @seealso [goSim()] [mgoSim()] [geneSim()] [mgeneSim()] [clusterSim()] [mclusterSim()]
#' @export
#' @examples
#' d <- godata('org.Hs.eg.db', ont = "MF", computeIC = FALSE)
#' cluster1 <- c("835", "5261", "241", "994")
#' cluster2 <- c("307", "308", "317", "321", "506", "540", "378", "388", "396")
#' clusterSim(cluster1, cluster2, semData = d, measure = "Wang")
#' @author Guangchuang Yu <https://yulab-smu.top>
clusterSim <- function(cluster1, cluster2, semData, measure="Wang", drop="IEA", combine="BMA") {
    u_all <- unique(as.character(c(cluster1, cluster2)))
    gmap <- genes2GO(u_all, godata = semData, dropCodes = drop)
    cgo1 <- unlist(gmap[as.character(cluster1)], use.names = FALSE)
    cgo2 <- unlist(gmap[as.character(cluster2)], use.names = FALSE)
    res <- mgoSim(cgo1, cgo2, semData, measure = measure, combine = combine)
    return(res)
}
