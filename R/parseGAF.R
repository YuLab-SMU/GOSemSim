##' parse GAF files
##'
##' given a GAF file, this function extracts the information from it
##' @title read.gaf
##' @rdname read-gaf
##' @param file GAF file
##' @param asis logical, whether output the original contains of the file and only works if 'add_indirect_GO = FALSE'
##' @param add_indirect_GO whether to add indirect GO annotation 
##' @return A data.frame. Original table if 'asis' works, otherwise contains 4 columns of 'GENE', 'GO', 'EVIDENCE' and 'ONTOLOGY'
##' @export
read.gaf <- function(file, asis = FALSE, add_indirect_GO = FALSE) {
  GafFile <- read.gaf2(file)
  if (!add_indirect_GO && asis) {
    attr(GafFile, "qualifier") <- NULL
    return(GafFile)
  }

  qual <- attr(GafFile, "qualifier")
  if (!is.null(qual) && length(qual) == nrow(GafFile)) {
    is_neg <- !is.na(qual) & grepl("(^|\\|)NOT($|\\|)", trimws(qual), ignore.case = TRUE)
    if (any(is_neg)) {
      GafFile <- GafFile[!is_neg, , drop = FALSE]
    }
  }

  new.data.frame <- GafFile[, c("DB_Object_ID", "GOID", "Evidence_Code", "Aspect"), drop = FALSE]
  names(new.data.frame) <- c("GENE", "GO", "EVIDENCE", "ONTOLOGY")
  ont <- setNames(c("MF", "CC", "BP"), c("F", "C", "P"))
  new.data.frame$ONTOLOGY <- unname(ont[trimws(as.character(new.data.frame$ONTOLOGY))])
  keep <- !is.na(new.data.frame$GENE) & nzchar(trimws(as.character(new.data.frame$GENE))) &
          !is.na(new.data.frame$GO) & nzchar(trimws(as.character(new.data.frame$GO))) &
          !is.na(new.data.frame$ONTOLOGY)
  new.data.frame <- new.data.frame[keep, , drop = FALSE]
  rownames(new.data.frame) <- NULL

  if (!add_indirect_GO) return(new.data.frame)

  ## use buildGOmap function to append indirect annotation
  buildGOmap(new.data.frame)
}

##' @importFrom GO.db GO.db
##' @importFrom AnnotationDbi columns
goid2term <- function(simplify = TRUE) {
  go.ALL <- AnnotationDbi::select(GO.db, keys(GO.db), columns(GO.db))
  if (simplify) {
    go.ALL <- go.ALL[, c("GOID", "TERM")]
  }

  return(go.ALL)
}

##' @rdname read-gaf
##' @export
parse_gff <- read.gaf

# only read the file with selected columns
##' @importFrom utils read.delim
read.gaf2 <- function(GafFile, nrows = -1) {
  raw_df <-
    read.delim(
      GafFile,
      sep = "\t",
      as.is = TRUE,
      quote = "",
      fill = TRUE,
      header = FALSE,
      nrows = nrows,
      comment.char = "!"
    )
  if (ncol(raw_df) < 10L) {
    stop("Invalid GAF file: expected at least 10 tab-delimited columns.")
  }
  qual <- as.character(raw_df[[4L]])
  out <- raw_df[, c(2, 3, 5, 7, 9, 10), drop = FALSE]
  names(out) <- c(
    "DB_Object_ID",
    "DB_Object_Symbol",
    "GOID",
    "Evidence_Code",
    "Aspect",
    "DB_Object_Name"
  )
  attr(out, "qualifier") <- qual
  message("Reading ", GafFile, ": found ", nrow(out), " rows in this GAF file.")
  return(out)
}
