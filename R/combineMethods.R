#' combining similarity matrix to similarity score
#'
#' Functions for combining similarity matrix to similarity score
#'
#'
#' @param SimScores similarity matrix
#' @param combine combine method, one of "avg", "max", "rcmax", "rcmax.avg"
#'   or "BMA"
#' @return similarity value
#' @export
#' @author Guangchuang Yu <https://yulab-smu.top>
combineScores <- function(SimScores, combine) {

    if (length(combine) == 0) {  #if not define combine
        return(round(SimScores, digits=3))
    }

    if (length(SimScores) == 0L) {
        return(NA)
    }

    ## a bare vector is treated as a single row, so that one set of row and
    ## column rules applies to every input shape
    if (is.null(dim(SimScores))) {
        SimScores <- matrix(as.double(SimScores), nrow = 1L)
    } else if (!is.double(SimScores)) {
        storage.mode(SimScores) <- "double"
    }

    result <- combineScores_cpp(SimScores, as.character(combine)[1L])
    if (is.na(result)) {
        return(NA)
    }
    return(round(result, digits = 3))
}
