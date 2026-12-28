#' Addding indirect GO annotation
#'
#' provided by a data.frame of GO TERM (column 1), GENE (column 2) and ONTOLOGY (optional) that
#' describes GO direct annotation,
#' this function will add indirect GO annotation of genes.
#'
#' @title buildGOmap
#' @param TERM2GENE data.frame with two or three columns of GO TERM, GENE and ONTOLOGY (optional)
#' @return data.frame, GO annotation with direct and indirect annotation
#' @importMethodsFrom AnnotationDbi as.list
#' @importFrom GO.db GOMFANCESTOR
#' @importFrom GO.db GOBPANCESTOR
#' @importFrom GO.db GOCCANCESTOR
#' @export
#' @author Yu Guangchuang
buildGOmap <- function(TERM2GENE) {
    if (is.null(TERM2GENE) || nrow(TERM2GENE) == 0L) {
        return(TERM2GENE)
    }
    mfanc <- getAncestors("MF")
    ccanc <- getAncestors("CC")
    bpanc <- getAncestors("BP")

    if (!'ONTOLOGY' %in% names(TERM2GENE)) {
        anc <- c(mfanc, ccanc, bpanc)
        res <- buildGOmap_internal(TERM2GENE, anc)
        return(res)
    }

    anc <- list(MF=mfanc, CC=ccanc, BP=bpanc)
    ont_vals <- as.character(TERM2GENE$ONTOLOGY)
    valid_ont <- !is.na(ont_vals) & ont_vals %in% names(anc)
    y <- split(TERM2GENE[valid_ont, , drop = FALSE], ont_vals[valid_ont])

    res_list <- lapply(names(y), function(i) {
        d <- buildGOmap_internal(y[[i]], anc[[i]])
        d$ONTOLOGY <- i
        d[, names(TERM2GENE), drop = FALSE]
    })
    res <- do.call('rbind', res_list)
    if (any(!valid_ont)) {
        res <- rbind(res, TERM2GENE[!valid_ont, , drop = FALSE])
    }
    rownames(res) <- NULL
    return(res)
}

##' @importFrom stats setNames
##' @importFrom yulab.utils ls2df
buildGOmap_internal <- function(TERM2GENE, anc) {
    nms <- names(TERM2GENE)
    ## Detect whether GO IDs are in column 1 (legacy TERM2GENE) or named 'GO' / column 2 (standardized read.gaf / read.blast2go)
    go_col <- if ("GO" %in% nms && !grepl("^GO:\\d{7}$", as.character(TERM2GENE[[1]][1])) &&
                  any(grepl("^GO:\\d{7}$", as.character(TERM2GENE[["GO"]])))) {
        match("GO", nms)
    } else if (ncol(TERM2GENE) >= 2L &&
               !any(grepl("^GO:\\d{7}$", as.character(TERM2GENE[[1]]))) &&
               any(grepl("^GO:\\d{7}$", as.character(TERM2GENE[[2]])))) {
        2L
    } else {
        1L
    }
    gene_col <- if (go_col == 1L) 2L else 1L

    go_vec   <- as.character(TERM2GENE[[go_col]])
    gene_vec <- as.character(TERM2GENE[[gene_col]])
    has_ev   <- "EVIDENCE" %in% nms

    anc_sub <- anc[go_vec]
    lens <- lengths(anc_sub)
    has_a <- lens > 0L
    if (!any(has_a)) {
        return(unique(TERM2GENE[, intersect(c(nms[1:2], "EVIDENCE"), nms), drop = FALSE]))
    }

    anc_go <- unlist(anc_sub[has_a], use.names = FALSE)
    keep <- !is.na(anc_go) & anc_go != "all"
    if (!any(keep)) {
        return(unique(TERM2GENE[, intersect(c(nms[1:2], "EVIDENCE"), nms), drop = FALSE]))
    }

    anc_gene <- rep.int(gene_vec[has_a], lens[has_a])[keep]
    anc_go   <- anc_go[keep]

    if (has_ev) {
        ev_vec <- as.character(TERM2GENE[["EVIDENCE"]])
        anc_ev <- rep.int(ev_vec[has_a], lens[has_a])[keep]
        ind_df <- data.frame(
            c1 = if (go_col == 1L) anc_go else anc_gene,
            c2 = if (go_col == 1L) anc_gene else anc_go,
            EVIDENCE = anc_ev,
            stringsAsFactors = FALSE
        )
        names(ind_df)[1:2] <- nms[1:2]
        base_cols <- c(nms[1:2], "EVIDENCE")
        out <- unique(rbind(TERM2GENE[, base_cols, drop = FALSE], ind_df))
    } else {
        ind_df <- data.frame(
            c1 = if (go_col == 1L) anc_go else anc_gene,
            c2 = if (go_col == 1L) anc_gene else anc_go,
            stringsAsFactors = FALSE
        )
        names(ind_df) <- nms[1:2]
        out <- unique(rbind(TERM2GENE[, 1:2, drop = FALSE], ind_df))
    }
    rownames(out) <- NULL
    return(out)
}

# old and slow version
##' @importMethodsFrom AnnotationDbi mget
##' @importFrom utils stack
buildGOmap2 <- function(gomap) {

    ## remove empty GO annotation
    gomap <- gomap[gomap[,1] != "", ]
    
    Gene2GO <- split(as.character(gomap[,1]), as.character(gomap[,2]))

    Gene2ALLGO <- lapply(Gene2GO,
                         function(i) {
                             mfans <- unlist(mget(i, GOMFANCESTOR, ifnotfound=NA))
                             bpans <- unlist(mget(i, GOBPANCESTOR, ifnotfound=NA))
                             ccans <- unlist(mget(i, GOCCANCESTOR, ifnotfound=NA))
                             ans <- c(mfans, bpans, ccans)
                             ans <- ans[ !is.na(ans) ]
                             ans <- c(i, ans)
                             ans <- unique(ans)
                             ans <- ans[ans != "all"]
                             return(ans)
                         })

    ## AMF <- as.list(GOMFANCESTOR)
    ## ACC <- as.list(GOCCANCESTOR)
    ## ABP <- as.list(GOBPANCESTOR)

    ## Gene2ALLGO <- lapply(Gene2GO, function(i) {
    ##     mfans <- AMF[i]
    ##     bpans <- ABP[i]
    ##     ccans <- ACC[i]
    ##     ans <- unlist(c(mfans,  bpans,  ccans))
    ##     ans <- ans[ !is.na(ans) ]
    ##     ans <- c(i, ans)
    ##     ans <- unique(ans)
    ##     ans <- ans[ans != "all"]
    ##     return(ans)
    ## })

    go2gene <- stack(Gene2ALLGO)
    colnames(go2gene) <- c("GO", "Gene")
    
    return(go2gene)
}
