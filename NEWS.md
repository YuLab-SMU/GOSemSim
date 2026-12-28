# GOSemSim 2.41.1.001

- detect transitively pre-closed GO annotations (such as `clusterProfiler::gson_GO()` querying `GOALL` or `read.gaf(..., add_indirect_GO = TRUE)`) in `godata(..., closure = c("auto", "direct", "preclosed"))` / `computeIC()` and remove redundant ancestor rows via direct-parent DAG reduction (with full-ancestor fallback on partially closed inputs) from `geneAnno` (stratified by `EVIDENCE` when present) and before scoring `IC`, eliminating both shared-ancestor BMA distortion and systematic IC inflation while leaving direct `OrgDb` annotations unchanged (#44, 2026-12-28, Mon)
- keep the `EVIDENCE` column and exclude negative `NOT` qualifiers (with `quote = ""` unquoted GAF 2.2 parsing) in `read.gaf()`, support both `(GO, GENE)` and `(GENE, GO)` layouts with `EVIDENCE` propagation in `buildGOmap()`, preserve optional `evidence` in `parse_gson()`, add `read.eggnog()` for `eggNOG-mapper` v1/v2 `.emapper.annotations` files, vectorise gene-to-GO lookup via `genes2GO()`, and replace the R `as.data.frame()` score-combination loop in `combineScores()`, `mgeneSim()`, and `mclusterSim()` with compiled C++ `combineScores_cpp()` / `pairwiseCombine_cpp()` (#44, 2026-12-28, Mon)

# GOSemSim 2.41.1
- build the GO graph used by the Wang method from the installed 'GO.db' instead of the `gotbl` table shipped in `data/`. That table was last rebuilt in 2021: terms added to GO since then had no entry and scored 0 against every other term, including their own parent, and edges whose relationship had changed kept the old one (#53, 2026-12-19, Sat)
- keep the maximum semantic contribution over all paths in `getSV()` instead of the first path reached, as the Wang method defines `S(t) = max(w * S(t'))`. The old level-by-level walk discarded a larger value found later (#53, 2026-12-19, Sat)
- read the MeSH tree table through the exported `meshes::mesh_tree()` accessor in `wangMethod()`/`wangMethod_internal()` instead of fetching the internal `.meshesEnv` object from the global environment; a regression test covers MeSH Wang similarity via the `hsamd` data (2026-12-15, Tue)
- normalize `NULL` ancestors from `meshes:::getAncestors()` to empty vectors in the MeSH branch of `infoContentMethod()`. Tree-root descriptors (e.g. D009420 "Nervous System") own no meshtbl rows, so `getAncestors()` returned `NULL`, which the compiled IC code rejects with "Expecting a string vector" and crashed `geneSim()` whenever such a term was in the input. An empty ancestor list is already handled by the compiled path (the term still gets its own IC-based score, `NA` only when absent from the IC table), so matrices for terms with proper ancestors are unchanged (2026-12-15, Tue)
- score ontology roots as defined values instead of `NA`. A term with zero information content was treated as missing by the compiled IC code, so `goSim(root, root, ...)` returned `NA` for all four measures in BP, MF and CC. Zero IC means `-log(1)` at the root, not absent data: Resnik is now 0, Jiang 1, and Lin and Rel define their 0/0 case as 0. Terms genuinely absent from the IC table (unknown IDs, or no annotation in the species) still return `NA`, and a root paired with an ordinary term now returns a finite score. A regression test covers all three root IDs and both boundary cases (2026-12-14, Sun)

# GOSemSim 2.41.0.004

- key the cached normalized-IC map by the IC vector itself instead of by a short signature. The signature used the ontology, vector length, first and last name and all IC values; two IC vectors with the same values and boundary names but different terms in the middle shared one entry, so the second dataset silently scored with the first one's term set. A slot access on `GOSemSimDATA` returns the same SEXP every time, so the pointer is an exact key at no hashing cost; cached vectors are preserved and released when the eight-entry cache is cleared. Two regression tests cover the collision and the HDO/HPO root terms below (2026-12-12, Sat)
- zero the root term for HDO (`DOID:4`) and HPO (`HP:0000001`) in the IC measures. Both ontologies used to fall through to a branch that zeroed a term named `all`, leaving the real root with positive IC: with synthetic IC `root=1, A=2, B=2`, `Resnik(A,B)` was 0.5 instead of 0. The other five ontologies keep their existing root handling (2026-12-12, Sat)
- drop the unused `term_set_t` alias left over from the old string-set intersection (2026-12-12, Sat)
- rewrite the inner loop of `infoContentMethod_cpp()` with integer term indices and a two-pointer ancestor intersection, and compute only one triangle when the two term vectors are identical (the `buildGoMatrix()` case). The old path allocated a `std::set<std::string>` for every pair and intersected string sets; a 2000x2000 BP Resnik matrix drops from 6.73 s to 1.23 s against the release build, and from 37.8 s to 1.2 s when both builds use the same compiler flags. Matrices for BP/MF/CC, all four IC measures, symmetric and asymmetric inputs, and root/unknown terms are byte-identical to the previous implementation (2026-12-12, Sat)
- cache the normalized-IC map built inside `infoContentMethod_cpp()` and reuse it across calls with the same ontology and IC vector. It was rebuilt over all ~2.4e4 BP terms on every `goSim()`/`termSim()` call, costing ~3.26 ms of a ~3.3 ms call; the cached signature costs ~0.24 ms per call, so repeated single-term calls are much faster: 100 `goSim(Resnik)` calls drop from ~0.55 s to 0.17 s in an installed build. The cache is capped at 8 entries, and term-level matrices are byte-identical to the uncached path (2026-12-12, Sat)
- speed up the cold-cache construction of the offspring index used by `computeIC()`: `getOffspringIdx()` resolved every offspring ID with a per-term character lookup into a named vector, scanning all ~2.4e4 names for each of ~5e5 lookups (~20 s for BP on first use). IDs are now resolved in one vectorised `match()` and regrouped with `split()`; the resulting index is identical, and the same build takes 0.5 s on a cold cache (about 40x faster), cutting a cold `godata(..., computeIC = TRUE)` from ~28 s to ~8 s (2026-12-12, Sat)

# GOSemSim 2.40.0

+ Bioconductor RELEASE_3_24 (2026-11-25, Wed)

# GOSemSim 2.39.5

- fix `combineScores()` handing back the maximum instead of the best-match average when one of the two term sets holds a single term. The early return for a one-row or one-column score matrix applied `max()` to every method but `avg()`, so `mgoSim()`, `geneSim()`, `clusterSim()` and `mclusterSim()` scored a single-term set 1 against any set whose annotation contained that term, however many terms the other side carried. The branch is the common route rather than an edge case: `drop = FALSE` in `subsetCombine()` (#48) sends every single-term gene through it, and 25% of the genes annotated in MF in 'org.Hs.eg.db' have exactly one term. Such a matrix now follows the same definition as a larger one -- the row and column maxima average, `(max + sum) / (n + 1)` for a single row or column -- which leaves `max` and `rcmax` where they were, since both do equal the maximum there. The result is identical for all five methods on 12,500 two-dimensional score matrices; in a 24-gene `mgeneSim()` run 134 pairs that read 1.0 took their proper value and no pair between multi-term genes moved. The `combine` documentation now states what BMA averages (#52, 2026-11-21, Sat)

# GOSemSim 2.39.4

- let `godata()` take a 'GSON' object of GO annotations as `annoDb`, closing the `## to be supported` branch of #44. The branch was already present but could never fire -- it tested `inherits(annoDb, 'gson')` while the S4 class is `GSON` -- so passing e.g. the output of `clusterProfiler::gson_GO()` fell through to `check_goAnno()` and failed with "annoDb as a data.frame should contains 'GO' and 'ONTOLOGY' columns". `GSON` carries no ontology information, so `ONTOLOGY` is recovered from 'GO.db' term by term; against `AnnotationDbi::toTable(GOTERM)` on an 80,000-row sample of `gson_GO(org.Hs.eg.db, ont = "ALL")` the resulting BP/CC/MF split (51058/16942/12000) agrees with GO.db for every term. GO IDs held without the `GO:` prefix are recognised, terms absent from 'GO.db' are dropped with a warning, and a gene set containing no GO IDs at all is now rejected instead of quietly yielding an empty dataset. 'gson' goes to Suggests rather than Imports, because reading the slots autoloads the namespace and the route should cost nothing to users who do not take it (2026-10-08, Thu)

# GOSemSim 2.39.3

- take the set of terms to score in `computeIC()` from the installed 'GO.db' instead of from the `gotbl` table shipped in `data/`. That table was last rebuilt in 2021 and 524 BP terms added to GO.db since then are missing from it, so `goSim()` and `geneSim()` returned NA for them even though their descendants carry annotations and their IC is computable -- 167 of them are annotated in org.Hs.eg.db, plus 45 for CC and 367 for MF (#33). The missing terms also biased every other IC slightly, since they count towards the denominator but can never contribute to an ancestor's descendant sum; about 0.3% of terms were overestimated by more than 0.5 (2026-09-22, Tue)
- import a symbol from 'Rcpp', so that the compiled `infoContentMethod_cpp()` can actually be called. 'Rcpp' was listed in `LinkingTo` only, so loading GOSemSim never loaded the Rcpp namespace, and the `Rcpp::RNGScope` in the generated wrapper resolved `enterRNGScope` through `R_GetCCallable("Rcpp", ...)` only if the user happened to attach Rcpp first. Without it every `Resnik`, `Lin`, `Jiang` and `Rel` call failed with `function 'enterRNGScope' not provided by package 'Rcpp'` (2026-09-21, Mon)
- cache the ontology mappings behind `getAncestors()`, `getParents()` and `getOffsprings()`. Each call rebuilt its whole mapping -- `AnnotationDbi::as.list(GOBPANCESTOR)` and friends cost about 0.5 s -- while callers only ever pick out one or two terms, so the same mapping was rebuilt hundreds of times within a single `geneSim()` call. The mappings are now cached per ontology, which makes TCSS and the IC-based measures several times faster without changing any result (2026-09-21, Mon)
- fix TCSS similarity collapsing to a constant. A cluster is normalised by the largest finite IC among its members, so a cluster with exactly one finite-IC member always yielded an ICA of 1, however general that term was. `GO:0008150`, the root of BP, is such a cluster at the default cutoff and is a common ancestor of every BP pair, so `max(sim_value)` returned 1 for all 300 random BP pairs tested and `mgeneSim(measure = "TCSS")` was an all-ones matrix. The collapse also made the objective of `tcss_cutoff()` degenerate: at cutoffs of 3.5 and above the predictions were constant and AUC was pinned at exactly 0.5, so only F1 carried any signal. Such clusters are now normalised by the global maximum IC instead. The change is confined to exactly those clusters -- the set of clusters whose ICA changes equals the set with a single finite-IC member, at every cutoff and ontology tested -- and it removes the same collapse at other settings, e.g. `GO:0050896`, `GO:0046683`, `GO:0014074`, `GO:0018193` (BP), `GO:0016651`, `GO:0052745`, `GO:0003824` (MF) and `GO:0005575`, `GO:0098644`, `GO:0019898` (CC) (2026-09-21, Mon)

# GOSemSim 2.39.2

- fix `termSim(..., method = "TCSS")` for terms belonging to more than one cluster, where `ica[[clusid[[term]]]]` attempted recursive indexing ("subscript out of bounds") (2026-09-21, Mon)
- add `set_auto_update()` to control auto-update of ontology databases (2026-06-29, Mon)

# GOSemSim 2.39.1

- improve pairwise similarity performance by reducing repeated matrix scans in score combination (2026-06-28, Sun)
- support optional `BiocParallel` parallel pairwise calculation in `mgeneSim()` and `mclusterSim()` (#31, 2026-06-28, Sun)
- improve TCSS robustness and document TCSS usage with topology cutoff preprocessing (2026-06-28, Sun)
- fix Wang method semantic value cache to avoid reusing GO term values across ontologies (#30, 2026-06-28, Sun)
- fix Wang method edge weighting for GO relationships by normalizing `isa` and `part of` relationship names (#51, 2026-06-28, Sun)

# GOSemSim 2.38.0

- Bioconductor RELEASE_3_23 (2026-04-29, Wed)

# GOSemSim 2.37.2

- refactor `.initial()` to use a controlled environment for robust data loading (2026-01-15, Thu)
- enhance cache reading robustness in `computeIC()` and `wangMethod_internal()` (2026-01-15, Thu)
- update `load_onto()` documentation (2026-01-12, Mon)
- enhance `godata()` input validation (2026-01-12, Mon)
- refactor internal ontology type checking (2026-01-12, Mon)
- fix cache integration in `.initial` and refactor consumers to use `get_cache_element` (2026-01-12, Mon)
- fix `load_onto()` using cache incorrectly (2026-01-12, Mon)
- use cache mechanisms defined in 'yulab.utils' for caching (2026-01-12, Mon)
- update URLs, fix typos and refine roxygen documentation (2026-01-12, Mon)

# GOSemSim 2.37.1

- use cache mechanisms defined in 'yulab.utils' for caching (2025-12-08, Mon)
- update roxygen to use 'markdown' syntax and unify duplicated docs into templates (in 'man-roxygen' folder) (2025-12-07, Sun)
- move `get_organism()` from 'DOSE' (2025-12-07, Sun)
- move `load_OrgDb()` to 'yulab.utils' (2025-12-05, Fri)

# GOSemSim 2.36.0

- Bioconductor RELEASE_3_22 (2025-11-01, Sat)

# GOSemSim 2.35.2

- bug fixed that introduced in previous commit (2025-10-03, Fri)
  - <https://github.com/YuLab-SMU/DOSE/issues/86#issuecomment-3361787836>

# GOSemSim 2.35.1

- alternative url for `load_onto()` (2025-08-12, Tue)

# GOSemSim 2.34.0

- Bioconductor RELEASE_3_21 (2025-04-17, Thu)

# GOSemSim 2.32.0

- Bioconductor RELEASE_3_20 (2024-10-30, Wed)

# GOSemSim 2.31.1

- `get_rel_df()` to access ontology relation data frame required by the Wang method (2024-08-13, Tue)
- a set of 'OntDb' methods for accessing sqlite data generated by the 'obolite' package (2024-08-13, Tue)
- use `yulab.utils::yulab_msg()` for startup message (2024-07-26, Fri)

# GOSemSim 2.30.0

- Bioconductor RELEASE_3_19 (2024-05-15, Wed)

# GOSemSim 2.29.2

- update `buildGOmap()` parameter to be consistent with `enricher()` and `GSEA()` (2024-02-06, Tue, #47)

# GOSemSim 2.29.1

- extend `godata()` to support passing a data.frame (can be output of `read.gaf()` or `read.blast2go()`) to 'annoDb' (2023-01-16, Tue)
- deprecate 'OrgDb' and introduce new parameter 'annoDb' in `godata()`
- standardize the output of `read.gaf()` and `read.blast2go()`
- optimize `buildGOmap()`

# GOSemSim 2.28.0

- Bioconductor RELEASE_3_18 (2023-10-25, Wed)

# GOSemSim 2.27.3

- use `check_installed()` to check package dependency (2023-09-12, Tue, #43)

# GOSemSim 2.27.2

- `read.blast2go()` to parse 'blast2go' result (2023-07-10, Mon, #41, #42)
- move `buildGOmap()` and `read.gaf()` from 'clusterProfiler' (2023-07-10, Mon)

# GOSemSim 2.27.1

- semantic similarity measurement support for MPO (2023-04-06, Thu)
- TCSS semantic similarity measurement support for DO and MPO (2023-04-06, Thu)

# GOSemSim 2.26.0

- Bioconductor RELEASE_3_17 (2023-05-03, Wed)

# GOSemSim 2.24.0

- Bioconductor RELEASE_3_16 (2022-11-02, Wed)

# GOSemSim 2.23.1

- Replacing DO.db with HDO.db (2022-07-29, Mon)

# GOSemSim 2.22.0

- Bioconductor 3.15 release

# GOSemSim 2.21.1

- Avoid eval-parse in `load_OrgDb()` (2022-01-10, Mon)

# GOSemSim 2.20

- Bioconductor 3.14 release

# GOSemSim 2.19.1

- TCSS method (@qibaiqi, #35; 2021-08-02, Mon)

# GOSemSim 2.18.0

- Bioconductor 3.13 release

# GOSemSim 2.17.1

- bug fixed according to the update of GO.db (2020-10-29, Thu)
  - <https://github.com/YuLab-SMU/GOSemSim/issues/32>

# GOSemSim 2.16.0

- Bioconductor 3.12 release (2020-10-28, Wed)

# GOSemSim 2.15.2

- new site, <https://yulab-smu.top/biomedical-knowledge-mining-book/> for documentation (2020-09-04, Fri)
- update vignette
- update `data/gotbl`

# GOSemSim 2.15.1

- bug fixed of IC method when input IDs contain invalid terms. (2020-07-25, Sat)

# GOSemSim 2.14.0

- Bioconductor 3.11 release


# GOSemSim 2.13.1

- add new citation (2020-03-19, Thu)
- fixed compiling error due to the change of Rcpp
  - <https://github.com/YuLab-SMU/GOSemSim/issues/27>

# GOSemSim 2.7.1

- `mgeneSim` and `mclusterSim` now always return matrix (2018-08-08, Wed)
  - <https://www.biostars.org/p/330642/#331598>

# GOSemSim 2.5.1

- return NA for deprecated IDs (2018-01-09, Fri)
  - <https://support.bioconductor.org/p/105822/#105840>
