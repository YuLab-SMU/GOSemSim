##' Parse eggNOG-mapper annotation files
##'
##' Extracts standardized Gene Ontology annotations from `eggNOG-mapper` (v1 or
##' v2 `.emapper.annotations` tab-delimited output) ready for [godata()].
##'
##' @title read.eggnog
##' @param file Path to an `eggNOG-mapper` `.emapper.annotations` file (plain
##'   text or gzipped).
##' @param add_indirect_GO logical; whether to append indirect ancestor GO
##'   terms via [buildGOmap()]. Defaults to `FALSE` so that [godata()] receives
##'   unbiased direct annotations for information-content calculation.
##' @return A `data.frame` with four columns: `GENE`, `GO`, `EVIDENCE`
##'   (`"IEA"`) and `ONTOLOGY` (`"BP"`, `"MF"` or `"CC"`).
##' @export
##' @author Guangchuang Yu
read.eggnog <- function(file, add_indirect_GO = FALSE) {
    lines <- readLines(file, warn = FALSE)
    if (length(lines) == 0L) {
        return(data.frame(
            GENE = character(0), GO = character(0),
            EVIDENCE = character(0), ONTOLOGY = character(0),
            stringsAsFactors = FALSE
        ))
    }

    ## eggNOG-mapper v2 prefixes metadata comments with `##` and the header
    ## line with `#query\t...` (whereas v1 may omit `#` on `query_name`).
    is_meta <- startsWith(lines, "##") | !nzchar(trimws(lines))
    lines <- lines[!is_meta]
    if (length(lines) == 0L) {
        return(data.frame(
            GENE = character(0), GO = character(0),
            EVIDENCE = character(0), ONTOLOGY = character(0),
            stringsAsFactors = FALSE
        ))
    }

    has_header <- startsWith(lines[1L], "#query") ||
        grepl("^(#?query(_name)?|gene)\\t", lines[1L], ignore.case = TRUE)

    if (has_header) {
        hdr <- strsplit(sub("^#", "", lines[1L]), "\t", fixed = TRUE)[[1L]]
        body <- lines[-1L]
        body <- body[!startsWith(body, "#")]
    } else {
        hdr <- NULL
        body <- lines[!startsWith(body, "#")]
    }

    if (length(body) == 0L) {
        return(data.frame(
            GENE = character(0), GO = character(0),
            EVIDENCE = character(0), ONTOLOGY = character(0),
            stringsAsFactors = FALSE
        ))
    }

    fields <- strsplit(body, "\t", fixed = TRUE)
    gene_idx <- 1L
    go_idx <- NA_integer_
    if (!is.null(hdr)) {
        q_hit <- which(tolower(hdr) %in% c("query", "query_name", "gene"))
        if (length(q_hit) >= 1L) gene_idx <- q_hit[1L]
        g_hit <- which(tolower(hdr) %in% c("gos", "go_terms", "go"))
        if (length(g_hit) >= 1L) go_idx <- g_hit[1L]
    }
    if (is.na(go_idx)) {
        ## Auto-detect column containing GO:XXXXXXX tokens (standard v2 is col 10, v1 is col 6)
        probe <- fields[seq_len(min(length(fields), 50L))]
        max_col <- max(lengths(probe))
        scores <- vapply(seq_len(max_col), function(col_j) {
            vals <- vapply(probe, function(r) if (length(r) >= col_j) r[col_j] else "", character(1))
            sum(grepl("GO:\\d{7}", vals))
        }, integer(1))
        if (max(scores) > 0L) {
            go_idx <- which.max(scores)
        } else {
            stop("Could not locate a GO annotation column ('GOs') in eggNOG-mapper file.")
        }
    }

    genes_raw <- vapply(fields, function(r) if (length(r) >= gene_idx) trimws(r[gene_idx]) else "", character(1))
    gos_raw   <- vapply(fields, function(r) if (length(r) >= go_idx) trimws(r[go_idx]) else "", character(1))

    keep_row <- nzchar(genes_raw) & nzchar(gos_raw) & gos_raw != "-"
    if (!any(keep_row)) {
        return(data.frame(
            GENE = character(0), GO = character(0),
            EVIDENCE = character(0), ONTOLOGY = character(0),
            stringsAsFactors = FALSE
        ))
    }

    genes_raw <- genes_raw[keep_row]
    gos_split <- strsplit(gos_raw[keep_row], "[,;\\s]+", perl = TRUE)
    lens <- lengths(gos_split)

    exp_gene <- rep.int(genes_raw, lens)
    exp_go   <- trimws(unlist(gos_split, use.names = FALSE))
    bare_go  <- grepl("^\\d{7}$", exp_go)
    if (any(bare_go)) {
        exp_go[bare_go] <- paste0("GO:", exp_go[bare_go])
    }

    valid_fmt <- grepl("^GO:\\d{7}$", exp_go)
    exp_gene <- exp_gene[valid_fmt]
    exp_go   <- exp_go[valid_fmt]

    if (length(exp_go) == 0L) {
        return(data.frame(
            GENE = character(0), GO = character(0),
            EVIDENCE = character(0), ONTOLOGY = character(0),
            stringsAsFactors = FALSE
        ))
    }

    u_go <- unique(exp_go)
    ont_map <- AnnotationDbi::Ontology(GO.db::GOTERM)[u_go]
    exp_ont <- unname(ont_map[exp_go])
    has_ont <- !is.na(exp_ont)
    if (any(!has_ont)) {
        warning("dropped ", sum(!has_ont),
                " eggNOG annotation(s) whose GO ID is not found in 'GO.db'.")
    }

    res <- data.frame(
        GENE = exp_gene[has_ont],
        GO = exp_go[has_ont],
        EVIDENCE = rep("IEA", sum(has_ont)),
        ONTOLOGY = exp_ont[has_ont],
        stringsAsFactors = FALSE
    )
    dedup_key <- paste(res$GENE, res$GO, sep = "\r")
    res <- res[!duplicated(dedup_key), , drop = FALSE]
    rownames(res) <- NULL

    if (!add_indirect_GO) {
        return(res)
    }
    buildGOmap(res)
}
