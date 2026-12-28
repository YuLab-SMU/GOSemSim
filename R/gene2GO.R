gene2GO <- function(gene, godata, dropCodes) {
    genes2GO(gene, godata = godata, dropCodes = dropCodes)[[1L]]
}

genes2GO <- function(genes, godata, dropCodes) {
    genes_chr <- as.character(genes)
    res <- replicate(length(genes_chr), character(0), simplify = FALSE)
    names(res) <- genes_chr
    if (length(genes_chr) == 0L) {
        return(res)
    }

    goAnno <- godata@geneAnno
    has_drop <- !is.null(dropCodes) && length(dropCodes) > 0L && any(!is.na(dropCodes) & nzchar(as.character(dropCodes)))
    if (has_drop) {
        if (!"EVIDENCE" %in% colnames(goAnno)) {
            warning("Evidence codes not found, 'drop' parameter will be ignored...")
        } else {
            goAnno <- goAnno[!goAnno$EVIDENCE %in% dropCodes, , drop = FALSE]
        }
    }

    if (nrow(goAnno) == 0L) {
        return(res)
    }

    g_col <- as.character(goAnno[[1L]])
    go_col <- as.character(goAnno[["GO"]])
    keep <- !is.na(g_col) & !is.na(go_col) & (g_col %in% unique(genes_chr))
    if (!any(keep)) {
        return(res)
    }

    grouped <- split(go_col[keep], g_col[keep])
    grouped <- lapply(grouped, unique)
    hit <- intersect(unique(genes_chr), names(grouped))
    for (g in hit) {
        idx <- which(genes_chr == g)
        for (k in idx) {
            res[[k]] <- grouped[[g]]
        }
    }
    res
}


