#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: capture_snapshot.R <phase: before|after> <output_rds>")
}
phase <- args[1]
out_rds <- args[2]

suppressPackageStartupMessages({
  library(ape)
  library(dplyr)
  library(tibble)
  library(pkgload)
  library(treelayout)
  library(bench)
})

## Load tidytree directly from the local repo checkout
pkgload::load_all("/home/antigravity/tidytree", quiet = TRUE)

safe_eval <- function(expr) {
  tryCatch(
    list(ok = TRUE, value = force(expr), error = NULL),
    error = function(e) list(ok = FALSE, value = NULL, error = conditionMessage(e))
  )
}

## Helper: extract layout + node/group table using official treelayout engine
layout_with_group <- function(tree_obj, group_col = "group") {
  if (inherits(tree_obj, "phylo")) {
    tb <- as_tibble(tree_obj)
    lay <- treelayout::tree_layout(tree_obj, branch.length = "none")
  } else if (inherits(tree_obj, "treedata")) {
    tb <- as_tibble(tree_obj)
    lay <- treelayout::tree_layout(as.phylo(tree_obj), branch.length = "none")
  } else if (inherits(tree_obj, "tbl_tree")) {
    tb <- tree_obj
    ## Build phylo for layout from ordered table if needed
    tb_ord <- tb[order(tb$node), ]
    lay <- treelayout::tree_layout(tb_ord, branch.length = "none")
  } else {
    stop("Unsupported object")
  }
  grp_df <- tibble(node = tb$node, group_val = as.character(tb[[group_col]]))
  lay <- dplyr::left_join(lay, grp_df, by = "node")
  lay
}

## ---------------------------------------------------------------------------
## Suite 1: Issue #51 exact GTDB taxonomy tree
## ---------------------------------------------------------------------------
nwk_gtdb <- paste0(
  "(((((((Terriglobusroseus)Terriglobus)Acidobacteriaceae)Acidobacteriales)Acidobacteriae)Acidobacteriota,",
  "(((((Corynebacteriumglutamicum)Corynebacterium)Mycobacteriaceae)Mycobacteriales,",
  "(((Nocardiopsisdassonvillei)Nocardiopsis)Streptosporangiaceae)Streptosporangiales)Actinomycetia)Actinobacteriota,",
  "(((((Echinicolavietnamensis)Echinicola)Cyclobacteriaceae)Cytophagales)Bacteroidia)Bacteroidota,",
  "(((((Meiothermus_Bsilvanus)Meiothermus_B)Thermaceae)Deinococcales)Deinococci)Deinococcota,",
  "(((((Hungateiclostridiumthermocellum)Hungateiclostridium)Acetivibrionaceae)Acetivibrionales,",
  "(((Clostridium_Pperfringens)Clostridium_P)Clostridiaceae)Clostridiales)Clostridia)Firmicutes_A,",
  "(((((Desulfosporosinusacidiphilus)Desulfosporosinus)Desulfitobacteriaceae)Desulfitobacteriales)Desulfitobacteriia)Firmicutes_B)Bacteria);"
)
tr_gtdb <- read.tree(text = nwk_gtdb)

res_gtdb_vec <- safe_eval(groupClade(tr_gtdb, c(35, 30)))
res_gtdb_list <- safe_eval(groupClade(tr_gtdb, list(Clostridia = 35, Deinococci = 30), group_name = "Taxon"))
res_gtdb_tbl <- safe_eval(groupClade(as_tibble(tr_gtdb), c(35, 30)))

suite1 <- list(
  phylo_vec = if (res_gtdb_vec$ok) list(ok = TRUE, layout = layout_with_group(res_gtdb_vec$value, "group"),
                                        tb = as_tibble(res_gtdb_vec$value)) else res_gtdb_vec,
  phylo_list = if (res_gtdb_list$ok) list(ok = TRUE, layout = layout_with_group(res_gtdb_list$value, "Taxon"),
                                          tb = as_tibble(res_gtdb_list$value)) else res_gtdb_list,
  tbl_vec = if (res_gtdb_tbl$ok) list(ok = TRUE, layout = layout_with_group(res_gtdb_tbl$value, "group"),
                                      tb = res_gtdb_tbl$value) else res_gtdb_tbl
)

## ---------------------------------------------------------------------------
## Suite 2: Generalization topologies (zero overfitting)
## ---------------------------------------------------------------------------
## 2a: Deep unary chain (nwk3 from #51 comment)
nwk3 <- "(test1(test2(test3(test7(test10)),test4(test8(test11)))),(test5(test6(test9(test12)))));"
tr_nwk3 <- read.tree(text = nwk3)
res_2a <- safe_eval(groupClade(tr_nwk3, c(6, 12)))

## 2b: Multi-tip clade with a unary stem above its MRCA
## Phylum_A -> Class_A -> (sp1, sp2); Phylum_B -> Class_B -> (sp3, sp4)
nwk_stem <- "((((sp1,sp2)Class_A)Phylum_A,(((sp3,sp4)Class_B)Phylum_B))Root);"
tr_stem <- read.tree(text = nwk_stem)
tb_stem <- as_tibble(tr_stem)
phylum_a_id <- tb_stem$node[tb_stem$label == "Phylum_A"]
phylum_b_id <- tb_stem$node[tb_stem$label == "Phylum_B"]
res_2b <- safe_eval(groupClade(tr_stem, c(Phylum_A = phylum_a_id, Phylum_B = phylum_b_id)))

## 2c: Tip node as clade root + internal node on standard tree
nwk_std <- "((((A:1,B:1):1,(C:1,D:1):1):1,((E:1,F:1):1,G:1):1):1,H:3);"
tr_std <- read.tree(text = nwk_std)
## Tip H is node 8, internal clade (A,B,C,D) is node 11
tb_std <- as_tibble(tr_std)
tip_h <- nodeid(tr_std, "H")
clade_ab <- MRCA(tr_std, "A", "B")
clade_efg <- MRCA(tr_std, "E", "G")
res_2c <- safe_eval(groupClade(tr_std, c(TipH = tip_h, CladeAB = clade_ab, CladeEFG = clade_efg)))

## 2d: Nested clades with overlap = "origin" vs "overwrite" on phylo
## Outer clade: MRCA(A, D); Inner clade: MRCA(A, B)
clade_ad <- MRCA(tr_std, "A", "D")
res_2d_origin <- safe_eval(groupClade(tr_std, c(OuterAD = clade_ad, InnerAB = clade_ab), overlap = "origin"))
res_2d_abandon <- safe_eval(groupClade(tr_std, c(OuterAD = clade_ad, InnerAB = clade_ab), overlap = "abandon"))

suite2 <- list(
  unary_chain = if (res_2a$ok) list(ok = TRUE, layout = layout_with_group(res_2a$value), tb = as_tibble(res_2a$value), nodes = c(6, 12)) else res_2a,
  multi_tip_unary_stem = if (res_2b$ok) list(ok = TRUE, layout = layout_with_group(res_2b$value), tb = as_tibble(res_2b$value), nodes = c(Phylum_A = phylum_a_id, Phylum_B = phylum_b_id)) else res_2b,
  tip_clade = if (res_2c$ok) list(ok = TRUE, layout = layout_with_group(res_2c$value), tb = as_tibble(res_2c$value), nodes = c(TipH = tip_h, CladeAB = clade_ab, CladeEFG = clade_efg), base_layout = treelayout::tree_layout(tr_std, branch.length = "none")) else c(res_2c, list(base_layout = treelayout::tree_layout(tr_std, branch.length = "none"), nodes = c(TipH = tip_h, CladeAB = clade_ab, CladeEFG = clade_efg))),
  overlap_origin = if (res_2d_origin$ok) list(ok = TRUE, layout = layout_with_group(res_2d_origin$value), tb = as_tibble(res_2d_origin$value), nodes = c(OuterAD = clade_ad, InnerAB = clade_ab)) else res_2d_origin,
  overlap_abandon = if (res_2d_abandon$ok) list(ok = TRUE, layout = layout_with_group(res_2d_abandon$value), tb = as_tibble(res_2d_abandon$value), nodes = c(OuterAD = clade_ad, InnerAB = clade_ab)) else res_2d_abandon
)

## ---------------------------------------------------------------------------
## Suite 3: Reordered tbl_tree inverse-permutation bug + single-named bug
## ---------------------------------------------------------------------------
nwk_test <- "(((((((A:4,B:4):6,C:5):8,D:6):3,E:21):10,((F:4,G:12):14,H:8):13):13,((I:5,J:2):30,(K:11,L:11):2):17):4,M:56);"
tr_test <- read.tree(text = nwk_test)
tb_orig <- as_tibble(tr_test)
## Reorder rows (e.g. descending node ID or alphabetical by label, as after dplyr::arrange)
set.seed(42)
tb_shuf <- tb_orig[sample(nrow(tb_orig)), ]
class(tb_shuf) <- class(tb_orig)

res_3_orig <- safe_eval(groupClade(tb_orig, c(Clade17 = 17, Clade21 = 21)))
res_3_shuf <- safe_eval(groupClade(tb_shuf, c(Clade17 = 17, Clade21 = 21)))
res_3_single_named <- safe_eval(groupClade(tb_orig, c(SingleNamed = 17)))

suite3 <- list(
  orig_order = if (res_3_orig$ok) list(ok = TRUE, layout = layout_with_group(res_3_orig$value), tb = res_3_orig$value) else res_3_orig,
  shuffled_order = if (res_3_shuf$ok) list(ok = TRUE, layout = layout_with_group(res_3_shuf$value), tb = res_3_shuf$value) else res_3_shuf,
  single_named = if (res_3_single_named$ok) list(ok = TRUE, tb = res_3_single_named$value) else res_3_single_named
)

## ---------------------------------------------------------------------------
## Suite 4: Performance & memory benchmarks
## ---------------------------------------------------------------------------
bench_one <- function(expr_fn, min_iter = 3L) {
  gc(FALSE)
  bm <- bench::mark(expr_fn(), iterations = min_iter, check = FALSE, memory = TRUE)
  list(
    median_ms = as.numeric(bm$median) * 1000,
    min_ms = as.numeric(bm$min) * 1000,
    mem_bytes = as.numeric(bm$mem_alloc)
  )
}

## 4A: Scaling with tree size N (phylo, K = 50 clades)
sizes_N <- c(500L, 2000L, 5000L, 12000L)
bench_4a <- lapply(sizes_N, function(N) {
  set.seed(100 + N)
  tr <- rtree(N)
  internals <- (N + 2L):(N + tr$Nnode)
  clades <- sample(internals, 50L)
  m <- bench_one(function() groupClade(tr, clades), min_iter = if (N >= 10000L) 2L else 5L)
  tibble(bench = "phylo_scale_N", N = N, K = 50L, median_ms = m$median_ms, mem_bytes = m$mem_bytes)
}) %>% bind_rows()

## 4B: Scaling with number of clades K (phylo, N = 3000)
ks <- c(1L, 10L, 50L, 150L, 300L)
set.seed(2026)
tr_3k <- rtree(3000L)
internals_3k <- (3000L + 2L):(3000L + tr_3k$Nnode)
bench_4b <- lapply(ks, function(K) {
  set.seed(300 + K)
  clades <- sample(internals_3k, K)
  m <- bench_one(function() groupClade(tr_3k, clades), min_iter = if (K >= 150L) 2L else 5L)
  tibble(bench = "phylo_scale_K", N = 3000L, K = K, median_ms = m$median_ms, mem_bytes = m$mem_bytes)
}) %>% bind_rows()

## 4C: Deep ladder / caterpillar tree (N = 800, K = 50) on both phylo and tbl_tree
tr_lad <- stree(800L, type = "left")
tb_lad <- as_tibble(tr_lad)
set.seed(404)
lad_clades <- sample((800L + 2L):(800L + tr_lad$Nnode), 50L)
m_lad_phylo <- bench_one(function() groupClade(tr_lad, lad_clades), min_iter = 2L)
m_lad_tbl   <- bench_one(function() groupClade(tb_lad, lad_clades), min_iter = 2L)
bench_4c <- bind_rows(
  tibble(bench = "ladder_phylo", N = 800L, K = 50L, median_ms = m_lad_phylo$median_ms, mem_bytes = m_lad_phylo$mem_bytes),
  tibble(bench = "ladder_tbl_tree", N = 800L, K = 50L, median_ms = m_lad_tbl$median_ms, mem_bytes = m_lad_tbl$mem_bytes)
)

## 4D: tbl_tree with many clades (N = 5000, K = 200) -> catches O(K*N) as.numeric(foc) bottleneck
set.seed(505)
tr_5k <- rtree(5000L)
tb_5k <- as_tibble(tr_5k)
clades_5k <- sample((5000L + 2L):(5000L + tr_5k$Nnode), 200L)
m_tbl_5k <- bench_one(function() groupClade(tb_5k, clades_5k), min_iter = 3L)
bench_4d <- tibble(bench = "tbl_tree_5k_200K", N = 5000L, K = 200L, median_ms = m_tbl_5k$median_ms, mem_bytes = m_tbl_5k$mem_bytes)

## 4E: offspring_bulk on phylo (N = 3000) and treedata support check
m_ob <- bench_one(function() offspring_bulk(tr_3k), min_iter = 5L)
td_small <- as.treedata(as_tibble(tr_std))
ob_td <- safe_eval(offspring_bulk(td_small))

benchmarks <- list(
  scale_N = bench_4a,
  scale_K = bench_4b,
  ladder = bench_4c,
  tbl_5k = bench_4d,
  offspring_bulk_3k = tibble(bench = "offspring_bulk_3k", N = 3000L, K = NA_integer_, median_ms = m_ob$median_ms, mem_bytes = m_ob$mem_bytes),
  offspring_bulk_treedata_ok = ob_td$ok,
  offspring_bulk_treedata_err = ob_td$error
)

snapshot <- list(
  phase = phase,
  timestamp = Sys.time(),
  suite1 = suite1,
  suite2 = suite2,
  suite3 = suite3,
  benchmarks = benchmarks
)

saveRDS(snapshot, out_rds)
cat(sprintf("[%s] Snapshot saved to %s\n", phase, out_rds))
cat("--- Quick Summary ---\n")
cat("Suite 1 GTDB phylo vec ok:", suite1$phylo_vec$ok, "| nodes in group 2 (expected 30..33 + tip 4):",
    paste(sort(suite1$phylo_vec$tb$node[as.character(suite1$phylo_vec$tb$group) == "2"]), collapse = ","), "\n")
cat("Suite 1 GTDB phylo list ok:", suite1$phylo_list$ok, if (!suite1$phylo_list$ok) paste("ERR:", suite1$phylo_list$error) else "", "\n")
cat("Suite 2a unary chain node 12 group:",
    paste(sort(suite2$unary_chain$tb$node[as.character(suite2$unary_chain$tb$group) == "2"]), collapse = ","), "\n")
cat("Suite 2b multi-tip unary stem Phylum_A included?:",
    as.character(suite2$multi_tip_unary_stem$tb$group[suite2$multi_tip_unary_stem$tb$node == phylum_a_id]), "\n")
cat("Suite 2c tip clade ok:", suite2$tip_clade$ok, if (!suite2$tip_clade$ok) paste("ERR:", suite2$tip_clade$error) else "", "\n")
cat("Suite 2d overlap=origin InnerAB node group:",
    as.character(suite2$overlap_origin$tb$group[suite2$overlap_origin$tb$node == clade_ab]), "\n")
cat("Suite 3 shuffled tbl_tree matches orig?:",
    identical(
      setNames(as.character(suite3$orig_order$tb$group), suite3$orig_order$tb$node)[order(suite3$orig_order$tb$node)],
      setNames(as.character(suite3$shuffled_order$tb$group), suite3$shuffled_order$tb$node)[order(suite3$shuffled_order$tb$node)]
    ), "\n")
cat("Suite 3 single named tbl_tree levels:", paste(levels(suite3$single_named$tb$group), collapse = ","), "\n")
cat("Benchmarks:\n")
print(bind_rows(bench_4a, bench_4b, bench_4c, bench_4d, benchmarks$offspring_bulk_3k))
cat("offspring_bulk(treedata) ok:", ob_td$ok, if (!ob_td$ok) paste("ERR:", ob_td$error) else "", "\n")
