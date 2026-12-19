wangMethod <- function(t1, t2, ont) {
    n1 <- length(t1)
    n2 <- length(t2)

    rel_df <- get_wang_rel_df(ont)

    terms <- unique(c(t1, t2))
    sv_list <- lapply(terms, getSV, ont = ont, rel_df = rel_df)
    names(sv_list) <- terms

    calc_sim <- function(ID1, ID2) {
        if (ID1 == ID2) {
            return(1)
        }
        sv.a <- sv_list[[ID1]]
        sv.b <- sv_list[[ID2]]

        if(all(is.na(sv.a)) || all(is.na(sv.b)))
            return (NA)

        idx         <- intersect(names(sv.a), names(sv.b))
        inter.sva   <- sv.a[idx]
        inter.svb   <- sv.b[idx]
        if (is.null(inter.sva) ||
            is.null(inter.svb) ||
            length(inter.sva) == 0 ||
            length(inter.svb) ==0) {
            return (NA)
        }

        sum(inter.sva,inter.svb) / sum(sv.a, sv.b)
    }

    res <- matrix(NA_real_, nrow = n1, ncol = n2, dimnames = list(t1, t2))
    if (identical(t1, t2)) {
        for (i in seq_len(n1)) {
            for (j in seq_len(i)) {
                res[i, j] <- calc_sim(t1[i], t2[j])
                res[j, i] <- res[i, j]
            }
        }
        return(res)
    }

    for (j in seq_len(n2)) {
        for (i in seq_len(n1)) {
            res[i, j] <- calc_sim(t1[i], t2[j])
        }
    }
    res
}


#' Method Wang for semantic similarity measuring
#'
#' @title wangMethod
#' @param ID1 Ontology Term
#' @param ID2 Ontology Term
#' @param ont Ontology
#' @return semantic similarity score
#' @export
#' @author Guangchuang Yu <https://yulab-smu.top>
wangMethod_internal <- function(ID1, ID2, ont="BP") {
    if (ID1 == ID2)
        return (sim=1)

    rel_df <- get_wang_rel_df(ont)
    
    
    sv.a <- getSV(ID1, ont, rel_df)
    sv.b <- getSV(ID2, ont, rel_df)

    if(all(is.na(sv.a)) || all(is.na(sv.b)))
        return (NA)

    idx         <- intersect(names(sv.a), names(sv.b))
    inter.sva   <- sv.a[idx]
    inter.svb   <- sv.b[idx]
    if (is.null(inter.sva) ||
        is.null(inter.svb) ||
        length(inter.sva) == 0 ||
        length(inter.svb) ==0) {
        return (NA)
    } 
    
    sim <- sum(inter.sva,inter.svb) / sum(sv.a, sv.b)
    return(sim)
}

get_rel_df <- function(ont) {
    ontbl <- sprintf("%stbl", ont)

    res <- yulab.utils::get_cache_element(".GOSemSimEnv", ontbl)
    if (!is.null(res)) return(res)

    if (is_supported_go(ont)) {
        ## Build the GO graph from the installed GO.db, not from the `gotbl`
        ## table shipped in data/. That table was last rebuilt in 2021: terms
        ## GO.db has added since then were absent from it and scored 0 against
        ## every other term, and edges whose relationship changed kept the old
        ## one (issue #53). getParents() reads the installed GO.db and is
        ## already cached per ontology by onto_relation().
        parents <- getParents(ont)
        n <- lengths(parents)
        rel_df <- data.frame(
            go_id = rep(names(parents), n),
            relationship = unlist(lapply(parents, names), use.names = FALSE),
            parent = unlist(parents, use.names = FALSE),
            Ontology = ont,
            stringsAsFactors = FALSE
        )
        rel_df <- rel_df[!is.na(rel_df$go_id), , drop = FALSE]
    } else {
        ont_db <- load_onto(ont)
        gtb <- toTable(ont_db)
        gtb <- gtb[,1, drop=FALSE]
        gtb <- unique(gtb)

        id <- gtb$id
        parent <- getParents(ont)
        pid <- parent[id]
        cid <- rep(names(pid), times=sapply(pid, length))

        ptb <- data.frame(id=cid,
                          relationship = 'other',
                          parent = unlist(pid),
                          Ontology = ont,
                          stringsAsFactors = FALSE)

        rel_df <- merge(gtb, ptb, by="id")
        rel_df <- rel_df[!is.na(rel_df$id), ]
    }
    rel_df <- rel_df[!is.na(rel_df$parent), ]
    rel_df$relationship <- normalize_wang_relationship(rel_df$relationship)
    attr(rel_df, "wang_edges") <- wang_edges(rel_df)

    e <- list()
    e[[ontbl]] <- rel_df
    yulab.utils::update_cache_item(".GOSemSimEnv", e)
    return(rel_df)
}

normalize_wang_relationship <- function(relationship) {
    ## GO.db and the other ontology tables spell relationships differently
    ## ("isa" / "is_a" / "is a", "part of" / "part_of"). Without normalising
    ## these, every edge fails the weight lookup and is remapped to "other",
    ## so Wang similarity silently uses a uniform 0.7 weight instead of
    ## is_a = 0.8 / part_of = 0.6.
    relationship[relationship %in% c("isa", "is a")] <- "is_a"
    relationship[relationship %in% c("part of")]     <- "part_of"
    relationship[!relationship %in% c("is_a", "part_of")] <- "other"
    relationship
}

wang_edges <- function(rel_df) {
    ## row indices of the outgoing edges (child -> parent) indexed by child
    split(seq_len(nrow(rel_df)), rel_df[[1]])
}

get_wang_rel_df <- function(ont) {
    if (is_supported_go(ont) || is_supported_do(ont)) {
        return(get_rel_df(ont))
    }

    rel_df <- meshes::mesh_tree()
    rel_df <- rel_df[rel_df$Ontology == ont, , drop = FALSE]
    if (! 'relationship' %in% colnames(rel_df))
        rel_df$relationship <- "other"
    rel_df$relationship <- normalize_wang_relationship(rel_df$relationship)
    attr(rel_df, "wang_edges") <- wang_edges(rel_df)
    rel_df
}


getSV <- function(ID, ont, rel_df, weight=NULL) {
    if (ont == "HDO") {
        topNode <- "DOID:4"
    } else if (ont == "MPO") {
       topNode <- "MP:0000001"
    } else {
        topNode <- "all"
    }
    
    if (ID == topNode) {
        sv <- 1
        names(sv) <- topNode
        return (sv)
    }
    
    if (is.null(weight)) {
        weight <- c(0.8, 0.6, 0.7)
        names(weight) <- c("is_a", "part_of", "other")
    }

    weight_key <- paste(names(weight), weight, sep = "=", collapse = ";")
    cache_key <- paste(ID, ont, weight_key, sep = "|")
    sv <- yulab.utils::get_cache_element("GOSemSim_SemSimCache", cache_key)
    if (!is.null(sv)) return(sv)

    edges <- attr(rel_df, "wang_edges")
    if (is.null(edges)) {
        rel_df <- rel_df[rel_df$Ontology == ont, , drop = FALSE]
        if (! 'relationship' %in% colnames(rel_df))
            rel_df$relationship <- "other"
        rel_df$relationship <- normalize_wang_relationship(rel_df$relationship)
        edges <- wang_edges(rel_df)
    }

    ## Wang et al. (2007) define the semantic contribution S(t) as the maximum
    ## product of edge weights over all paths from the term to t. The old
    ## level-by-level walk kept the first value it reached for each ancestor
    ## and propagated the first value for each child, so a path found later
    ## could not replace an earlier, smaller one. Relax the edges until no
    ## value increases, keeping the maximum per ancestor.
    sv <- stats::setNames(1, ID)
    queue <- ID
    while (length(queue) != 0) {
        cur <- queue[1]
        queue <- queue[-1]
        e <- edges[[cur]]
        if (is.null(e) || length(e) == 0) next
        cand <- unname(weight[rel_df$relationship[e]]) * sv[[cur]]
        p <- rel_df$parent[e]
        for (k in seq_along(e)) {
            if (is.na(p[k])) next
            old <- sv[p[k]]
            if (is.na(old) || cand[k] > old) {
                sv[p[k]] <- cand[k]
                queue <- c(queue, p[k])
            }
        }
    }

    if (!(ont %in% c("DO", "MPO")))
        sv[topNode] <- 0

    e <- list()
    e[[cache_key]] <- sv
    yulab.utils::update_cache_item("GOSemSim_SemSimCache", e)
    
    return(sv)
}
