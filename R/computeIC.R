computeIC <- function(goAnno, ont, closure = c("auto", "direct", "preclosed"),
                      verbose = TRUE) {
    ## goAnno, see godata function
    closure <- match.arg(closure)
    goAnno <- declose_goAnno_for_IC(goAnno, ont = ont, closure = closure,
                                    verbose = verbose)

    ## The set of terms to score has to come from the *installed* GO.db, not from
    ## the `gotbl` table shipped in data/. That table was last rebuilt in 2021,
    ## and 524 BP terms added to GO.db since then are missing from it. They were
    ## therefore given no IC at all, and goSim()/geneSim() returned NA for them
    ## even though their descendants carry annotations and their IC is perfectly
    ## computable -- 167 of those terms are annotated in org.Hs.eg.db (issue
    ## #33). The missing terms also biased every other IC slightly: they are
    ## counted in the `sum(gocount)` denominator below but can never contribute
    ## to an ancestor's descendant sum.
    ##
    ## names(getAncestors(ont)) is exactly the set of terms of `ont` in the
    ## installed GO.db, root included, and onto_relation() caches it. Terms
    ## annotated in this organism are added on top, so that a term the local
    ## annotation package still uses keeps its IC even if GO.db has retired it.
    goids <- union(names(getAncestors(ont)), goAnno$GO)

    ## all GO terms appearing in an given ontology ###########
    goterms=goAnno$GO
    gocount <- table(goterms)
    ## goid of specific organism and selected category.
    goname  <- names(gocount) 

    ## ensure goterms not appearing in the specific annotation have 0 frequency..
    go.diff        <- setdiff(goids, goname)
    m              <- double(length(go.diff))
    names(m)       <- go.diff
    gocount        <- as.vector(gocount)
    names(gocount) <- goname
    gocount        <- c(gocount, m)

    offspring_idx <- getOffspringIdx(ont, goids)
    gc <- gocount[goids]
    desc_sum <- vapply(goids, function(id) {
        ids <- offspring_idx[[id]]
        if (length(ids) == 0) 0 else sum(gc[ids], na.rm = TRUE)
    }, numeric(1))
    cnt <- gc + desc_sum
    names(cnt) <- goids
    
    ## the probabilities of occurrence of GO terms in a specific corpus.
    denom <- sum(gocount)
    if (denom <= 0) {
        IC <- rep(Inf, length(cnt))
        names(IC) <- goids
        return(IC)
    }
    p <- cnt / denom
    ## IC of GO terms was quantified as the negative log likelihood.
    IC <- -log(p)
    return(IC)
}

## Direct-parent DAG transitive reduction for pre-closed GO corpora (e.g.
## `clusterProfiler::gson_GO()` querying `GOALL`, or `read.gaf(add_indirect_GO = TRUE)`).
## Theorem: On an upward-closed term set S_g (u in S_g => Anc+(u) subseteq S_g),
## an element a in S_g belongs to U_{u in S_g} Anc+(u) iff a in U_{u in S_g} Parents(u).
## When `by_evidence = TRUE` and `EVIDENCE` is present (for `godata()@geneAnno`),
## reduction is stratified per `(GENE, EVIDENCE)` slice so direct experimental
## ancestor annotations (e.g. IDA) are never stripped by electronic (IEA) children.
## Encoding (slice_idx, term_idx) as 64-bit IEEE-754 integers reduces ~1.45M human BP
## rows in < 0.25 s (~80x faster than per-gene GOBPANCESTOR expansion) while leaving
## unclosed direct annotations (OrgDb / raw GAF, where closure_ratio << 0.95) untouched.
declose_goAnno <- function(goAnno, ont, closure = c("auto", "direct", "preclosed"),
                           by_evidence = FALSE, verbose = TRUE) {
    closure <- match.arg(closure)
    if (closure == "direct" || is.null(goAnno) || nrow(goAnno) <= 1L) {
        return(goAnno)
    }

    parents_map <- tryCatch(getParents(ont), error = function(e) NULL)
    if (is.null(parents_map) || length(parents_map) == 0L) {
        return(goAnno)
    }

    use_ev <- isTRUE(by_evidence) && ("EVIDENCE" %in% names(goAnno))
    genes_raw <- as.character(goAnno[[1]])
    gos_chr   <- as.character(goAnno[["GO"]])
    valid <- !is.na(genes_raw) & !is.na(gos_chr)
    if (!any(valid)) return(goAnno)

    if (use_ev) {
        ev_chr <- as.character(goAnno[["EVIDENCE"]])
        ev_chr[is.na(ev_chr)] <- ""
        grp_chr <- paste(genes_raw, ev_chr, sep = "\r")
    } else {
        grp_chr <- genes_raw
    }

    u_grps <- unique(grp_chr[valid])
    u_gos  <- union(names(parents_map), unique(gos_chr[valid]))
    n_gos  <- as.double(length(u_gos))

    g_idx <- match(grp_chr[valid], u_grps)
    t_idx <- match(gos_chr[valid], u_gos)
    row_keys <- as.double(g_idx - 1L) * n_gos + as.double(t_idx)
    u_keys   <- unique(row_keys)

    ug_idx <- as.integer((u_keys - 1) %/% n_gos) + 1L
    ut_idx <- as.integer(u_keys - as.double(ug_idx - 1L) * n_gos)

    p_list <- parents_map[u_gos[ut_idx]]
    p_lens <- lengths(p_list)
    has_p  <- p_lens > 0L
    if (!any(has_p)) return(goAnno)

    p_terms <- unlist(p_list[has_p], use.names = FALSE)
    keep_p  <- !is.na(p_terms) & p_terms != "all"
    if (!any(keep_p)) return(goAnno)

    exp_g <- rep.int(ug_idx[has_p], p_lens[has_p])[keep_p]
    exp_p <- match(p_terms[keep_p], u_gos)
    ok_p  <- !is.na(exp_p)
    if (!any(ok_p)) return(goAnno)

    exp_g <- exp_g[ok_p]
    exp_p <- exp_p[ok_p]
    parent_keys <- unique(as.double(exp_g - 1L) * n_gos + as.double(exp_p))

    closure_ratio <- mean(parent_keys %in% u_keys)
    if (closure == "auto") {
        if (length(parent_keys) < 4L || closure_ratio < 0.95) {
            ## If evidence-stratified check was < 0.95 on a table with mixed/unpropagated
            ## evidence, check unstratified closure once before returning:
            if (use_ev) {
                return(declose_goAnno(goAnno, ont = ont, closure = "auto",
                                      by_evidence = FALSE, verbose = verbose))
            }
            return(goAnno)
        }
        if (isTRUE(verbose)) {
            message(sprintf(
                "detected pre-closed GO annotations (%.1f%% ancestor closure); reducing indirect ancestor terms...",
                100 * closure_ratio
            ))
        }
    }

    ## When strictly upward-closed (closure_ratio == 1), direct-parent reduction is
    ## mathematically identical to full-ancestor reduction by DAG depth induction
    ## in O(|E|) time. When imperfectly closed (0.95 <= closure_ratio < 1) or
    ## explicitly requested (`closure == "preclosed"`), fall back to full ancestors
    ## so grand-ancestors across missing intermediate nodes are also removed:
    if (closure == "preclosed" || closure_ratio < 1.0 - 1e-12) {
        anc_map <- tryCatch(getAncestors(ont), error = function(e) NULL)
        if (!is.null(anc_map) && length(anc_map) > 0L) {
            a_list <- anc_map[u_gos[ut_idx]]
            a_lens <- lengths(a_list)
            has_a  <- a_lens > 0L
            if (any(has_a)) {
                a_terms <- unlist(a_list[has_a], use.names = FALSE)
                keep_a  <- !is.na(a_terms) & a_terms != "all"
                if (any(keep_a)) {
                    ag <- rep.int(ug_idx[has_a], a_lens[has_a])[keep_a]
                    ap <- match(a_terms[keep_a], u_gos)
                    oka <- !is.na(ap)
                    if (any(oka)) {
                        parent_keys <- unique(as.double(ag[oka] - 1L) * n_gos + as.double(ap[oka]))
                    }
                }
            }
        }
    }

    redundant_valid <- row_keys %in% parent_keys
    keep_rows <- rep(TRUE, nrow(goAnno))
    keep_rows[which(valid)[redundant_valid]] <- FALSE
    out <- goAnno[keep_rows, , drop = FALSE]

    valid_out <- !is.na(out[[1]]) & !is.na(out[["GO"]])
    if (any(valid_out)) {
        if (use_ev) {
            ev_out <- as.character(out[["EVIDENCE"]])
            ev_out[is.na(ev_out)] <- ""
            out_keys <- paste(as.character(out[[1]]), as.character(out[["GO"]]), ev_out, sep = "\r")
        } else {
            out_keys <- paste(as.character(out[[1]]), as.character(out[["GO"]]), sep = "\r")
        }
        out <- out[!duplicated(out_keys), , drop = FALSE]
    }
    attr(out, "was_declosed") <- TRUE
    out
}

declose_goAnno_for_IC <- function(goAnno, ont, closure = c("auto", "direct", "preclosed"),
                                  verbose = TRUE) {
    declose_goAnno(goAnno, ont = ont, closure = closure,
                   by_evidence = FALSE, verbose = verbose)
}


