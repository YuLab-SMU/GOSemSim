\name{read.eggnog}
\alias{read.eggnog}
\title{read.eggnog}
\usage{
read.eggnog(file, add_indirect_GO = FALSE)
}
\arguments{
\item{file}{Path to an \code{eggNOG-mapper} \code{.emapper.annotations} file (plain text or gzipped).}

\item{add_indirect_GO}{logical; whether to append indirect ancestor GO terms via \code{\link[=buildGOmap]{buildGOmap()}}. Defaults to \code{FALSE}.}
}
\value{
A \code{data.frame} with four columns: \code{GENE}, \code{GO}, \code{EVIDENCE} (\code{"IEA"}) and \code{ONTOLOGY} (\code{"BP"}, \code{"MF"} or \code{"CC"}).
}
\description{
Parse eggNOG-mapper annotation files
}
\details{
Extracts standardized Gene Ontology annotations from \code{eggNOG-mapper} (v1 or v2 \code{.emapper.annotations} tab-delimited output) ready for \code{\link[=godata]{godata()}}.
}
\author{
Guangchuang Yu
}
