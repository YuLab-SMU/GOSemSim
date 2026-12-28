library(GOSemSim)

context("issue #44 & #34: IC transitive de-closure, EVIDENCE contract, genes2GO & read.eggnog")

test_that("computeIC auto-decloses pre-closed annotations to match direct IC identically", {
    ## Construct a non-redundant direct BP corpus across distinct leaf/mid-level terms
    direct_df <- data.frame(
        GENE = c("g1", "g2", "g3", "g4", "g5", "g6"),
        GO = c("GO:0006954", "GO:0006955", "GO:0006281",
               "GO:0006915", "GO:0007049", "GO:0006412"),
        EVIDENCE = c("IDA", "IMP", "IDA", "IEA", "IDA", "IEA"),
        ONTOLOGY = "BP",
        stringsAsFactors = FALSE
    )

    ## Append full transitive ancestor closure via buildGOmap()
    closed_df <- buildGOmap(direct_df)
    expect_gt(nrow(closed_df), nrow(direct_df) * 5L)
    expect_identical(names(closed_df), c("GENE", "GO", "EVIDENCE", "ONTOLOGY"))

    ## Direct IC vs auto-declosed IC on pre-closed table must agree to machine precision!
    d_dir <- godata(annoDb = direct_df, ont = "BP", computeIC = TRUE)
    expect_message(
        d_auto <- godata(annoDb = closed_df, ont = "BP", computeIC = TRUE, closure = "auto"),
        "pre-closed"
    )
    d_raw_closed <- godata(annoDb = closed_df, ont = "BP", computeIC = TRUE, closure = "direct")

    fin <- is.finite(d_dir@IC) & is.finite(d_auto@IC)
    expect_gt(sum(fin), 10L)
    expect_equal(d_auto@IC[fin], d_dir@IC[fin], tolerance = 1e-12)

    ## Verify raw un-declosed IC was indeed systematically inflated (old bug!)
    expect_gt(median(d_raw_closed@IC[fin] - d_dir@IC[fin]), 1.0)

    ## Verify Wang BMA similarity (even with computeIC = FALSE!) is also de-closed
    ## identically to direct annotations, avoiding shared-ancestor 1.0 self-match bias:
    d_wang_dir  <- godata(annoDb = direct_df, ont = "BP", computeIC = FALSE)
    d_wang_auto <- suppressMessages(godata(annoDb = closed_df, ont = "BP", computeIC = FALSE, closure = "auto"))
    s_w_dir  <- mgeneSim(c("g1", "g2", "g3"), semData = d_wang_dir,  measure = "Wang", drop = "IEA", verbose = FALSE)
    s_w_auto <- mgeneSim(c("g1", "g2", "g3"), semData = d_wang_auto, measure = "Wang", drop = "IEA", verbose = FALSE)
    expect_equal(s_w_auto, s_w_dir, tolerance = 1e-12)

    ## Evidence-stratified de-closure: if g1 carries child GO:0006284 as IEA and parent
    ## GO:0006281 as IDA, closing via buildGOmap() and auto-declosing must preserve
    ## (g1, GO:0006281, IDA) when drop = "IEA"!
    mixed_df <- rbind(
        direct_df,
        data.frame(GENE = "g1", GO = "GO:0006284", EVIDENCE = "IEA", ONTOLOGY = "BP", stringsAsFactors = FALSE),
        data.frame(GENE = "g1", GO = "GO:0006281", EVIDENCE = "IDA", ONTOLOGY = "BP", stringsAsFactors = FALSE)
    )
    mixed_closed <- buildGOmap(mixed_df)
    d_mixed <- suppressMessages(godata(annoDb = mixed_closed, ont = "BP", computeIC = FALSE, closure = "auto"))
    expect_equal(
        geneSim("g1", "g3", semData = d_mixed, measure = "Wang", drop = "IEA")$geneSim,
        geneSim("g1", "g3", semData = godata(annoDb = mixed_df, ont = "BP", computeIC = FALSE), measure = "Wang", drop = "IEA")$geneSim,
        tolerance = 1e-12
    )

    ## Verify legacy 2-column (GO, GENE) buildGOmap contract remains 100% intact
    legacy_t2g <- data.frame(GO = c("GO:0006954", "GO:0006281"), Gene = c("g1", "g3"), stringsAsFactors = FALSE)
    legacy_out <- buildGOmap(legacy_t2g)
    expect_identical(names(legacy_out), c("GO", "Gene"))
    expect_true("GO:0008150" %in% legacy_out$GO)
})

test_that("read.gaf retains EVIDENCE, supports add_indirect_GO, and enables drop = 'IEA'", {
    tf <- tempfile(fileext = ".gaf")
    on.exit(unlink(tf), add = TRUE)
    gaf_lines <- c(
        "!gaf-version: 2.2",
        paste("UniProtKB", "P01", "GENE1", "", "GO:0006281", "PMID:1", "IDA", "", "P", "DNA repair 1", "", "protein", "taxon:9606", "20260101", "UniProt", "", "", sep = "\t"),
        paste("UniProtKB", "P01", "GENE1", "", "GO:0006412", "GO_REF:1", "IEA", "", "P", "DNA repair 1", "", "protein", "taxon:9606", "20260101", "UniProt", "", "", sep = "\t"),
        paste("UniProtKB", "P02", "GENE2", "", "GO:0006281", "PMID:2", "EXP", "", "P", "DNA repair 2", "", "protein", "taxon:9606", "20260101", "UniProt", "", "", sep = "\t"),
        paste("UniProtKB", "P03", "GENE3", "", "GO:0003677", "PMID:3", "IDA", "", "F", "DNA binding", "", "protein", "taxon:9606", "20260101", "UniProt", "", "", sep = "\t")
    )
    writeLines(gaf_lines, tf)

    gaf_df <- read.gaf(tf)
    expect_identical(names(gaf_df), c("GENE", "GO", "EVIDENCE", "ONTOLOGY"))
    expect_identical(gaf_df$EVIDENCE, c("IDA", "IEA", "EXP", "IDA"))
    expect_identical(gaf_df$ONTOLOGY, c("BP", "BP", "BP", "MF"))

    gaf_ind <- read.gaf(tf, add_indirect_GO = TRUE)
    expect_identical(names(gaf_ind), c("GENE", "GO", "EVIDENCE", "ONTOLOGY"))
    expect_true("GO:0008150" %in% gaf_ind$GO[gaf_ind$ONTOLOGY == "BP"])

    gd <- godata(annoDb = gaf_df, ont = "BP", computeIC = FALSE)
    ## With drop = "IEA", P01 keeps only GO:0006281 (matching P02 identically -> Wang sim = 1)
    s_drop <- geneSim("P01", "P02", semData = gd, measure = "Wang", drop = "IEA")$geneSim
    s_keep <- geneSim("P01", "P02", semData = gd, measure = "Wang", drop = NULL)$geneSim
    expect_equal(s_drop, 1.0, tolerance = 1e-8)
    expect_lt(s_keep, 1.0)
})

test_that("GSON optional evidence column and single-warning / zero-warning drop hygiene work", {
    skip_if_not_installed("gson")

    ## 1. GSON WITH optional evidence column in @gsid2gene supports drop = "IEA" with zero warnings
    gs_ev <- gson::gson(
        gsid2gene = data.frame(
            gsid = c("GO:0006281", "GO:0006412", "GO:0006281"),
            gene = c("G1", "G1", "G2"),
            stringsAsFactors = FALSE
        )
    )
    gs_ev@gsid2gene$evidence <- c("IDA", "IEA", "IDA")
    gd_ev <- godata(annoDb = gs_ev, ont = "BP", computeIC = FALSE)
    expect_true("EVIDENCE" %in% names(gd_ev@geneAnno))
    expect_silent(m_ev <- mgeneSim(c("G1", "G2"), semData = gd_ev, measure = "Wang", drop = "IEA", verbose = FALSE))
    expect_equal(unname(m_ev["G1", "G2"]), 1.0, tolerance = 1e-8)

    ## 2. GSON WITHOUT evidence column: drop = NULL emits ZERO warnings, drop = "IEA" emits EXACTLY ONE warning (not N warnings!)
    gs_noev <- gson::gson(
        gsid2gene = data.frame(
            gsid = c("GO:0006281", "GO:0006954", "GO:0007049"),
            gene = c("G1", "G2", "G3"),
            stringsAsFactors = FALSE
        )
    )
    gd_noev <- godata(annoDb = gs_noev, ont = "BP", computeIC = FALSE)
    expect_silent(mgeneSim(c("G1", "G2", "G3"), semData = gd_noev, measure = "Wang", drop = NULL, verbose = FALSE))

    w_count <- 0L
    withCallingHandlers(
        mgeneSim(c("G1", "G2", "G3"), semData = gd_noev, measure = "Wang", drop = "IEA", verbose = FALSE),
        warning = function(w) {
            w_count <<- w_count + 1L
            invokeRestart("muffleWarning")
        }
    )
    expect_equal(w_count, 1L)
})

test_that("read.eggnog parses eggNOG-mapper v2 annotations directly into godata and mgeneSim", {
    tf <- tempfile(fileext = ".emapper.annotations")
    on.exit(unlink(tf), add = TRUE)
    emapper_lines <- c(
        "## emapper-2.1.12",
        "## Mon Dec 27 2026",
        paste("#query", "seed_ortholog", "evalue", "score", "eggNOG_OGs", "max_annot_lvl", "COG_category", "Description", "Preferred_name", "GOs", "EC", "KEGG_ko", sep = "\t"),
        paste("prot_PARP1", "9606.ENSP0001", "0.0", "1200", "COG1", "9606", "L", "Poly ADP-ribose", "PARP1", "GO:0006281,GO:0006974,GO:0003677", "2.4.2.30", "ko:K10798", sep = "\t"),
        paste("prot_XRCC1", "9606.ENSP0002", "0.0", "980", "COG2", "9606", "L", "DNA repair XRCC1", "XRCC1", "GO:0006281,GO:0006284", "-", "ko:K10803", sep = "\t"),
        paste("prot_UNANN", "9606.ENSP0003", "1e-5", "60", "COG3", "9606", "S", "Unknown", "-", "-", "-", "-", sep = "\t"),
        paste("prot_IMMUN", "9606.ENSP0004", "0.0", "850", "COG4", "9606", "U", "Inflammatory", "IL6", "GO:0006954,GO:0006955", "-", "ko:K05405", sep = "\t")
    )
    writeLines(emapper_lines, tf)

    eg_df <- read.eggnog(tf)
    expect_identical(names(eg_df), c("GENE", "GO", "EVIDENCE", "ONTOLOGY"))
    expect_false("prot_UNANN" %in% eg_df$GENE)
    expect_true(all(eg_df$EVIDENCE == "IEA"))
    expect_setequal(unique(eg_df$ONTOLOGY), c("BP", "MF"))

    gd_eg <- godata(annoDb = eg_df, ont = "BP", computeIC = TRUE)
    ## Note: eggNOG annotations carry EVIDENCE = "IEA", so drop = NULL retains them for similarity
    sim_eg <- mgeneSim(c("prot_PARP1", "prot_XRCC1", "prot_IMMUN"),
                       semData = gd_eg, measure = "Lin", drop = NULL, verbose = FALSE)
    expect_equal(dim(sim_eg), c(3L, 3L))
    ## DNA repair pair (PARP1, XRCC1) must be dramatically more similar than DNA repair vs Inflammation (IL6)!
    expect_gt(sim_eg["prot_PARP1", "prot_XRCC1"], sim_eg["prot_PARP1", "prot_IMMUN"] + 0.3)
})

test_that("read.gaf filters negative NOT qualifiers and handles unescaped quotes in DB_Object_Name", {
    tf <- tempfile(fileext = ".gaf")
    on.exit(unlink(tf), add = TRUE)
    ## Include unescaped double/single quotes in Column 10 (DB_Object_Name) and NOT qualifiers in Column 4:
    gaf_lines <- c(
        "!gaf-version: 2.2",
        paste("UniProtKB", "Q01", "G1", "", "GO:0006281", "PMID:1", "IDA", "", "P", "5'-3' \"putative\" DNA repair nuclease", "", "protein", "taxon:9606", "20260101", "UniProt", "", "", sep = "\t"),
        paste("UniProtKB", "Q01", "G1", "NOT", "GO:0006954", "PMID:2", "IDA", "", "P", "5'-3' \"putative\" DNA repair nuclease", "", "protein", "taxon:9606", "20260101", "UniProt", "", "", sep = "\t"),
        paste("UniProtKB", "Q02", "G2", "NOT|involved_in", "GO:0006412", "PMID:3", "IMP", "", "P", "Other \"quoted\" factor", "", "protein", "taxon:9606", "20260101", "UniProt", "", "", sep = "\t"),
        paste("UniProtKB", "Q02", "G2", "involved_in", "GO:0006281", "PMID:4", "IDA", "", "P", "Other \"quoted\" factor", "", "protein", "taxon:9606", "20260101", "UniProt", "", "", sep = "\t")
    )
    writeLines(gaf_lines, tf)

    raw_gaf <- suppressMessages(read.gaf(tf, asis = TRUE))
    expect_equal(nrow(raw_gaf), 4L)

    clean_gaf <- suppressMessages(read.gaf(tf, asis = FALSE))
    expect_equal(nrow(clean_gaf), 2L)
    expect_identical(clean_gaf$GENE, c("Q01", "Q02"))
    expect_identical(clean_gaf$GO, c("GO:0006281", "GO:0006281"))
})

test_that("multi-evidence IC round-trip, partial-closure gap fallback, cluster multiplicity, and C++ pairwise combiner hold", {
    ## 1. Multi-evidence direct table ((g1, GO:0006281) has BOTH IDA and IMP) round-trips with 0 IC error
    multi_ev_dir <- data.frame(
        GENE = c("g1", "g1", "g2", "g3", "g4", "g5"),
        GO = c("GO:0006281", "GO:0006281", "GO:0006954", "GO:0006955", "GO:0007049", "GO:0006412"),
        EVIDENCE = c("IDA", "IMP", "IDA", "IMP", "IDA", "IDA"),
        ONTOLOGY = "BP",
        stringsAsFactors = FALSE
    )
    multi_ev_closed <- buildGOmap(multi_ev_dir)
    ic_dir <- suppressMessages(godata(annoDb = multi_ev_dir, ont = "BP", computeIC = TRUE))@IC
    ic_dec <- suppressMessages(godata(annoDb = multi_ev_closed, ont = "BP", computeIC = TRUE, closure = "auto"))@IC
    fin <- is.finite(ic_dir) & is.finite(ic_dec)
    expect_equal(ic_dec[fin], ic_dir[fin], tolerance = 1e-12)

    ## 2. Imperfectly pre-closed corpus (~97% closure: drop 1 intermediate parent so grand-ancestor has a 1-hop gap)
    no_ev_closed <- unique(multi_ev_closed[, c("GENE", "GO", "ONTOLOGY")])
    p_g1 <- GOSemSim:::getParents("BP")[["GO:0006281"]]
    gap_closed <- no_ev_closed[!(no_ev_closed$GENE == "g1" & no_ev_closed$GO == p_g1[1L]), , drop = FALSE]
    d_gap <- suppressMessages(godata(annoDb = gap_closed, ont = "BP", computeIC = FALSE, closure = "auto"))
    ## Root GO:0008150 and all other ancestors of GO:0006281 on g1 must still be completely stripped!
    expect_identical(d_gap@geneAnno$GO[d_gap@geneAnno$GENE == "g1"], "GO:0006281")

    ## 3. clusterSim & mclusterSim preserve shared-term frequency multiplicity across genes in a cluster
    cl_anno <- data.frame(
        GENE = c("g1", "g2", "g3", "g3", "g4"),
        GO = c("GO:0006281", "GO:0006281", "GO:0006281", "GO:0006954", "GO:0006954"),
        EVIDENCE = "IDA",
        ONTOLOGY = "BP",
        stringsAsFactors = FALSE
    )
    gd_cl <- suppressMessages(godata(annoDb = cl_anno, ont = "BP", computeIC = TRUE))
    ## Cluster {g1, g2, g3} carries GO:0006281 three times and GO:0006954 once
    c1 <- c("g1", "g2", "g3")
    c2 <- c("g4")
    ref_cgo1 <- unlist(lapply(c1, function(g) GOSemSim:::gene2GO(g, gd_cl, dropCodes = "IEA")))
    ref_cgo2 <- unlist(lapply(c2, function(g) GOSemSim:::gene2GO(g, gd_cl, dropCodes = "IEA")))
    expect_equal(length(ref_cgo1), 4L) # 3x GO:0006281 + 1x GO:0006954
    expect_equal(
        clusterSim(c1, c2, semData = gd_cl, measure = "Rel", combine = "BMA"),
        mgoSim(ref_cgo1, ref_cgo2, semData = gd_cl, measure = "Rel", combine = "BMA")
    )
    mc_mat <- mclusterSim(list(C1 = c1, C2 = c2), semData = gd_cl, measure = "Rel", combine = "BMA")
    expect_equal(unname(mc_mat["C1", "C2"]),
                 mgoSim(ref_cgo1, ref_cgo2, semData = gd_cl, measure = "Rel", combine = "BMA"))

    ## 4. C++ pairwise combiner agrees across all 5 combine modes and handles 0-annotation gene queries safely
    for (cmb in c("BMA", "rcmax.avg", "rcmax", "max", "avg")) {
        m_ser <- mgeneSim(c("g1", "g3", "g4"), semData = gd_cl, measure = "Rel", combine = cmb, verbose = FALSE)
        expect_equal(unname(m_ser["g3", "g4"]),
                     geneSim("g3", "g4", semData = gd_cl, measure = "Rel", combine = cmb)$geneSim)
    }
    m_empty <- mgeneSim(c("unknown_1", "unknown_2"), semData = gd_cl, measure = "Rel", verbose = FALSE)
    expect_equal(dim(m_empty), c(0L, 0L))
})
