#' @keywords internal
buildGoMatrix <- function(uniqueGO, semData, measure) {
    mgoSim(uniqueGO, uniqueGO, semData, measure = measure, combine = NULL)
}

#' @keywords internal
uniqueGOFrom <- function(golist) {
    unique(unlist(golist))
}

#' @keywords internal
subsetCombine <- function(go_matrix, gos1, gos2, combine) {
    combineScores(go_matrix[gos1, gos2, drop = FALSE], combine = combine)
}

pairwiseCombineMatrix <- function(labels, golist, go_matrix, combine, BPPARAM = NULL) {
    n <- length(golist)
    scores <- matrix(NA_real_, nrow = n, ncol = n)
    if (!is.null(labels)) {
        rownames(scores) <- labels
        colnames(scores) <- labels
    }

    compute_pair <- function(idx) {
        if (length(idx) == 1) {
            i <- idx
            j <- idx
        } else {
            i <- idx[1]
            j <- idx[2]
        }

        gos1 <- golist[[i]]
        gos2 <- golist[[j]]
        if (length(gos1) == 0 || length(gos2) == 0) {
            return(list(i = i, j = j, score = NA_real_))
        }
        list(i = i, j = j, score = subsetCombine(go_matrix, gos1, gos2, combine))
    }

    if (is.null(BPPARAM)) {
        for (i in seq_len(n)) {
            for (j in seq_len(i)) {
                x <- compute_pair(c(i, j))
                scores[x$i, x$j] <- x$score
                scores[x$j, x$i] <- x$score
            }
        }
        return(scores)
    }

    pair_index <- as.list(seq_len(n))
    if (n > 1) {
        pair_index <- c(pair_index, utils::combn(seq_len(n), 2, simplify = FALSE))
    }
    rlang::check_installed("BiocParallel", "for parallel pairwise similarity calculation")
    res <- BiocParallel::bplapply(pair_index, compute_pair, BPPARAM = BPPARAM)

    for (x in res) {
        scores[x$i, x$j] <- x$score
        scores[x$j, x$i] <- x$score
    }

    scores
}

getOffspringIdx <- function(ont, goids) {
    key <- paste0("offspring_idx_", ont, "_", digest::digest(goids))
    res <- yulab.utils::get_cache_element("GOSemSim_offspring_idx", key)
    if (!is.null(res)) return(res)
    off <- getOffsprings(ont)

    ## Resolve every offspring ID in one pass. The previous per-term
    ## `pos[ids]` scanned the names of a 2.4e4-element vector linearly for
    ## each of the ~5e5 lookups, which cost ~20 s for BP on a cold cache.
    ## `match()` builds the lookup table once; `split()` restores the
    ## per-term grouping. Empty entries (terms without offspring) and
    ## offspring absent from `goids` are preserved exactly as before.
    off_goids <- off[goids]
    sizes <- lengths(off_goids)
    idx <- split(match(unlist(off_goids, use.names = FALSE), goids),
                 factor(rep.int(seq_along(goids), sizes), levels = seq_along(goids)))
    idx <- lapply(idx, function(z) z[!is.na(z)])
    names(idx) <- goids
    e <- list()
    e[[key]] <- idx
    yulab.utils::update_cache_item("GOSemSim_offspring_idx", e)
    idx
}
