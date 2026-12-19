library(GOSemSim)

context("Wang")

test_that("Wang's method", {
    hsGO <- godata(annoDb = "org.Hs.eg.db", ont = "MF", computeIC = FALSE)
    x <- goSim("GO:0004022", "GO:0005515", semData=hsGO, measure="Wang")
    expect_true(x >= 0 && x<=1)
})

test_that("Wang semantic value cache is ontology-specific", {
    yulab.utils::initial_cache()
    rel_df <- data.frame(
        go_id = c("GO:test", "GO:test"),
        relationship = c("is_a", "is_a"),
        parent = c("GO:bp_parent", "GO:mf_parent"),
        Ontology = c("BP", "MF"),
        stringsAsFactors = FALSE
    )

    bp_sv <- GOSemSim:::getSV("GO:test", "BP", rel_df)
    mf_sv <- GOSemSim:::getSV("GO:test", "MF", rel_df)

    expect_equal(unname(bp_sv["GO:bp_parent"]), 0.8)
    expect_true(is.na(bp_sv["GO:mf_parent"]))
    expect_equal(unname(mf_sv["GO:mf_parent"]), 0.8)
    expect_true(is.na(mf_sv["GO:bp_parent"]))
})

test_that("Wang's method reads the MeSH tree through the meshes accessor", {
    skip_if_not_installed("meshes")
    library(meshes)
    data(hsamd, package = "meshes")

    x <- termSim("D000005", "D000005", hsamd, method = "Wang")
    expect_equal(unname(x[1, 1]), 1)

    y <- termSim("D000005", "D004312", hsamd, method = "Wang")
    expect_true(is.finite(y[1, 1]) && y[1, 1] >= 0 && y[1, 1] <= 1)
})

test_that("getSV keeps the maximum semantic contribution across paths", {
    yulab.utils::initial_cache()
    rel_df <- data.frame(
        go_id = c("GO:child", "GO:child", "GO:mid"),
        relationship = c("part_of", "is_a", "is_a"),
        parent = c("GO:top", "GO:mid", "GO:top"),
        Ontology = "BP",
        stringsAsFactors = FALSE
    )

    ## the direct part_of edge gives 0.6, but child -> mid -> top gives
    ## 0.8 * 0.8 = 0.64; Wang (2007) takes the maximum over paths
    sv <- GOSemSim:::getSV("GO:child", "BP", rel_df)
    expect_equal(unname(sv["GO:top"]), 0.64)
    expect_equal(unname(sv["GO:mid"]), 0.8)
})

test_that("Wang similarity reads the GO graph from the installed GO.db", {
    skip_if_not_installed("GO.db")
    library(GO.db)
    bp <- as.list(GOBPPARENTS)

    e <- new.env()
    data("gotbl", package = "GOSemSim", envir = e)
    old <- unique(e$gotbl$go_id[e$gotbl$Ontology == "BP"])

    ## terms GO.db added after the 2021 shipped table was built; they had no
    ## entry in gotbl and scored 0 against every other term (issue #53)
    new_terms <- setdiff(names(bp), old)
    new_terms <- new_terms[vapply(bp[new_terms],
                                  function(p) any(p != "all"), logical(1))]
    skip_if(length(new_terms) == 0)

    term <- new_terms[1]
    parent <- bp[[term]]
    parent <- parent[parent != "all"][1]

    d <- godata(ont = "BP", computeIC = FALSE)
    expect_gt(goSim(term, parent, d, "Wang"), 0)
})
