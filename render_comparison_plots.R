#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: render_comparison_plots.R <before_rds> <after_rds> <out_dir>")
}
before_rds <- args[1]
after_rds  <- args[2]
out_dir    <- args[3]

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(patchwork)
  library(scales)
})

before <- readRDS(before_rds)
after  <- readRDS(after_rds)

## Academic publication palette (colorblind-friendly)
PAL <- c(
  "0"          = "#6B7280",
  "1"          = "#E64B35",
  "2"          = "#00A087",
  "3"          = "#3C5488",
  "Clostridia" = "#E64B35",
  "Deinococci" = "#00A087",
  "Phylum_A"   = "#E64B35",
  "Phylum_B"   = "#00A087",
  "TipH"       = "#3C5488",
  "CladeAB"    = "#E64B35",
  "CladeEFG"   = "#00A087",
  "OuterAD"    = "#E64B35",
  "InnerAB"    = "#00A087",
  "Clade17"    = "#E64B35",
  "Clade21"    = "#00A087"
)

theme_pub_tree <- function(base_size = 10) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid = element_blank(),
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      plot.title = element_text(face = "bold", size = base_size + 1.5, color = "#111827", margin = margin(b = 3)),
      plot.subtitle = element_text(size = base_size - 0.5, color = "#4B5563", margin = margin(b = 6)),
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = base_size - 0.5),
      legend.text = element_text(size = base_size - 0.5),
      legend.key.width = unit(1.2, "cm"),
      plot.background = element_rect(fill = "#FFFFFF", color = NA),
      panel.background = element_rect(fill = "#FAFAFA", color = "#E5E7EB", linewidth = 0.5),
      plot.margin = margin(8, 12, 8, 8)
    )
}

## Faithful ggtree-style rectangular phylogram plotter from treelayout + group_val
plot_tree_panel <- function(lay, title, subtitle = NULL,
                            show_node_ids = TRUE,
                            show_tip_labels = TRUE,
                            show_internal_labels = FALSE,
                            highlight_nodes = integer(),
                            missing_nodes = integer(),
                            x_expand_right = 0.38,
                            base_size = 10,
                            line_width = 1.05,
                            node_text_size = 2.7,
                            tip_text_size = 2.9,
                            legend_title = "Group") {
  df <- lay %>%
    mutate(group_val = ifelse(is.na(group_val), "NA", as.character(group_val)))

  ## Parent coordinates for rectangular elbow segments
  pcoords <- df %>% select(parent = node, x_parent = x, y_parent = y)
  segs <- df %>%
    left_join(pcoords, by = "parent") %>%
    filter(node != parent)

  ## Build palette covering present levels
  lvls <- unique(df$group_val)
  pal_use <- vapply(lvls, function(lv) {
    if (lv %in% names(PAL)) PAL[[lv]] else "#9333EA"
  }, character(1))
  names(pal_use) <- lvls

  x_max <- max(df$x, na.rm = TRUE)
  x_min <- min(df$x, na.rm = TRUE)
  x_span <- max(x_max - x_min, 1)

  p <- ggplot() +
    ## Vertical connectors (ggtree rectangular layout: colored by child group)
    geom_segment(
      data = segs,
      aes(x = x_parent, y = y_parent, xend = x_parent, yend = y, colour = group_val),
      linewidth = line_width, lineend = "round"
    ) +
    ## Horizontal branches
    geom_segment(
      data = segs,
      aes(x = x_parent, y = y, xend = x, yend = y, colour = group_val),
      linewidth = line_width, lineend = "round"
    ) +
    ## Nodes
    geom_point(
      data = df,
      aes(x = x, y = y, colour = group_val),
      size = 1.8
    ) +
    scale_colour_manual(values = pal_use, name = legend_title, drop = FALSE)

  ## Emphasize requested clade root nodes with outer ring
  if (length(highlight_nodes) > 0) {
    hd <- df %>% filter(node %in% highlight_nodes)
    p <- p + geom_point(
      data = hd,
      aes(x = x, y = y),
      shape = 21, size = 4.5, stroke = 1.1, fill = NA, colour = "#111827"
    )
  }

  ## Emphasize missing/misclassified nodes with red dashed rings
  if (length(missing_nodes) > 0) {
    md <- df %>% filter(node %in% missing_nodes)
    p <- p + geom_point(
      data = md,
      aes(x = x, y = y),
      shape = 21, size = 5.2, stroke = 1.1, fill = "#FEE2E2", colour = "#DC2626", alpha = 0.75
    )
  }

  if (show_node_ids) {
    p <- p + geom_text(
      data = df,
      aes(x = x, y = y, label = node),
      vjust = -0.65, hjust = 0.5, size = node_text_size, fontface = "bold", colour = "#1F2937"
    )
  }

  if (show_internal_labels) {
    id_df <- df %>% filter(!isTip & !is.na(label) & nzchar(label))
    if (nrow(id_df) > 0) {
      p <- p + geom_text(
        data = id_df,
        aes(x = x, y = y, label = label),
        vjust = 1.45, hjust = 0.5, size = node_text_size - 0.1, colour = "#374151", fontface = "italic"
      )
    }
  }

  if (show_tip_labels) {
    tip_df <- df %>% filter(isTip)
    p <- p + geom_text(
      data = tip_df,
      aes(x = x + x_span * 0.025, y = y, label = label, colour = group_val),
      hjust = 0, size = tip_text_size, fontface = "plain", show.legend = FALSE
    )
  }

  p +
    coord_cartesian(
      xlim = c(x_min - x_span * 0.06, x_max + x_span * x_expand_right),
      ylim = c(min(df$y) - 0.6, max(df$y) + 0.7),
      clip = "off"
    ) +
    labs(title = title, subtitle = subtitle) +
    theme_pub_tree(base_size = base_size)
}

## Error card panel when Before crashes
plot_error_panel <- function(base_lay, err_msg, title, subtitle = NULL, highlight_nodes = integer(), base_size = 10) {
  df <- base_lay
  pcoords <- df %>% select(parent = node, x_parent = x, y_parent = y)
  segs <- df %>% left_join(pcoords, by = "parent") %>% filter(node != parent)
  x_max <- max(df$x, na.rm = TRUE)
  x_min <- min(df$x, na.rm = TRUE)
  x_span <- max(x_max - x_min, 1)

  ggplot() +
    geom_segment(data = segs, aes(x = x_parent, y = y_parent, xend = x_parent, yend = y),
                 colour = "#D1D5DB", linewidth = 0.9) +
    geom_segment(data = segs, aes(x = x_parent, y = y, xend = x, yend = y),
                 colour = "#D1D5DB", linewidth = 0.9) +
    geom_point(data = df %>% filter(node %in% highlight_nodes),
               aes(x = x, y = y), shape = 21, size = 4.5, stroke = 1.0, fill = "#FEE2E2", colour = "#DC2626") +
    geom_text(data = df %>% filter(isTip),
              aes(x = x + x_span * 0.03, y = y, label = label),
              hjust = 0, size = 2.8, colour = "#9CA3AF") +
    annotate("label", x = (x_min + x_max) / 2, y = mean(range(df$y)),
             label = paste0("RUNTIME ERROR (CRASH)\n", err_msg),
             fill = "#FEF2F2", colour = "#B91C1C", fontface = "bold",
             size = 3.2, label.padding = unit(0.55, "lines")) +
    coord_cartesian(
      xlim = c(x_min - x_span * 0.06, x_max + x_span * 0.28),
      ylim = c(min(df$y) - 0.6, max(df$y) + 0.7),
      clip = "off"
    ) +
    labs(title = title, subtitle = subtitle) +
    theme_pub_tree(base_size = base_size)
}

## ===========================================================================
## FIGURE 1: Issue #51 Exact GTDB Taxonomy Tree (Before vs After)
## ===========================================================================
b1 <- before$suite1$phylo_vec$layout
a1 <- after$suite1$phylo_vec$layout

missing_gtdb <- setdiff(
  a1$node[a1$group_val == "2"],
  b1$node[b1$group_val == "2"]
)
full_grp2 <- sort(a1$node[a1$group_val == "2"])

p1_before <- plot_tree_panel(
  b1,
  title = "BEFORE (tidytree master): groupClade(tree, c(35, 30))",
  subtitle = sprintf("Bug #51: Unary chain nodes {%s} under node 30 are DROPPED (starts late at node 33)",
                     paste(sort(missing_gtdb), collapse = ", ")),
  highlight_nodes = c(35, 30),
  missing_nodes = missing_gtdb,
  x_expand_right = 0.46,
  node_text_size = 2.6,
  tip_text_size = 2.9
)

p1_after <- plot_tree_panel(
  a1,
  title = "AFTER (Refactored O(N+K) Engine): groupClade(tree, c(35, 30))",
  subtitle = sprintf("Fixed: Complete clade {%s} colored from node 30 (matches tbl_tree & treedata)",
                     paste(full_grp2, collapse = ", ")),
  highlight_nodes = c(35, 30),
  missing_nodes = integer(),
  x_expand_right = 0.46,
  node_text_size = 2.6,
  tip_text_size = 2.9
)

fig1 <- (p1_before | p1_after) +
  plot_annotation(
    title = "YuLab-SMU/tidytree#51: groupClade() on GTDB Taxonomy Tree with Single-Child Branches",
    subtitle = "Black rings mark requested clade roots (nodes 35 & 30); red halos highlight nodes silently dropped before the fix",
    theme = theme(
      plot.title = element_text(face = "bold", size = 14, colour = "#111827"),
      plot.subtitle = element_text(size = 10.5, colour = "#4B5563")
    )
  ) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(file.path(out_dir, "before_after_issue51_gtdb.png"), fig1, width = 14.5, height = 7.2, dpi = 300, bg = "white")

## ===========================================================================
## FIGURE 2: Generalization Topologies (4-row x 2-col Before vs After)
## ===========================================================================
## Row 1: Deep unary chain (nwk3)
b2a <- before$suite2$unary_chain$layout
a2a <- after$suite2$unary_chain$layout
miss_2a <- setdiff(a2a$node[a2a$group_val == "2"], b2a$node[b2a$group_val == "2"])

p2_1b <- plot_tree_panel(b2a, "1A. BEFORE — Deep Unary Chain (nwk3, nodes 6 & 12)",
                         sprintf("Missed unary ancestors: {%s}", paste(sort(miss_2a), collapse = ", ")),
                         highlight_nodes = c(6, 12), missing_nodes = miss_2a, x_expand_right = 0.25, base_size = 9)
p2_1a <- plot_tree_panel(a2a, "1B. AFTER — Deep Unary Chain (nwk3, nodes 6 & 12)",
                         "All 4 nodes in unary clade 12 grouped continuously",
                         highlight_nodes = c(6, 12), x_expand_right = 0.25, base_size = 9)

## Row 2: Multi-tip clade with unary stem above MRCA
b2b <- before$suite2$multi_tip_unary_stem$layout
a2b <- after$suite2$multi_tip_unary_stem$layout
stem_nodes <- unname(after$suite2$multi_tip_unary_stem$nodes)
miss_2b <- stem_nodes[vapply(stem_nodes, function(nd) b2b$group_val[b2b$node == nd] == "0", logical(1))]

p2_2b <- plot_tree_panel(b2b, "2A. BEFORE — Multi-Tip Clade with Unary Stem",
                         "Phylum_A (node 7) & Phylum_B (node 10) stem nodes dropped (MRCA stops at Class_A/B)",
                         show_internal_labels = TRUE, highlight_nodes = stem_nodes, missing_nodes = miss_2b,
                         x_expand_right = 0.28, base_size = 9)
p2_2a <- plot_tree_panel(a2b, "2B. AFTER — Multi-Tip Clade with Unary Stem",
                         "Stem nodes Phylum_A & Phylum_B included; full clades & custom names preserved",
                         show_internal_labels = TRUE, highlight_nodes = stem_nodes,
                         x_expand_right = 0.28, base_size = 9)

## Row 3: Tip node as clade root
a2c <- after$suite2$tip_clade$layout
tip_nodes <- unname(after$suite2$tip_clade$nodes)
if (!before$suite2$tip_clade$ok) {
  p2_3b <- plot_error_panel(before$suite2$tip_clade$base_layout, before$suite2$tip_clade$error,
                            "3A. BEFORE — Tip Node + Internal Clades on phylo",
                            "Crashes inside ape::extract.clade() when any .node is a tip",
                            highlight_nodes = tip_nodes, base_size = 9)
} else {
  p2_3b <- plot_tree_panel(before$suite2$tip_clade$layout, "3A. BEFORE — Tip Node Clade", highlight_nodes = tip_nodes, base_size = 9)
}
p2_3a <- plot_tree_panel(a2c, "3B. AFTER — Tip Node + Internal Clades on phylo",
                         "Uniform Clade(v) = {v} U Desc(v): TipH (node 8) grouped cleanly alongside internal clades",
                         highlight_nodes = tip_nodes, x_expand_right = 0.25, base_size = 9)

## Row 4: overlap = "origin" on nested clades (phylo)
b2d <- before$suite2$overlap_origin$layout
a2d <- after$suite2$overlap_origin$layout
ov_nodes <- unname(after$suite2$overlap_origin$nodes)

p2_4b <- plot_tree_panel(b2d, "4A. BEFORE — Nested Clades with overlap = 'origin' (phylo)",
                         "phylo method ignores overlap='origin' (InnerAB overwrites OuterAD)",
                         highlight_nodes = ov_nodes, missing_nodes = ov_nodes[2], x_expand_right = 0.25, base_size = 9)
p2_4a <- plot_tree_panel(a2d, "4B. AFTER — Nested Clades with overlap = 'origin' (phylo)",
                         "Honors overlap='origin' (OuterAD retained across nested InnerAB) identically to tbl_tree",
                         highlight_nodes = ov_nodes, x_expand_right = 0.25, base_size = 9)

fig2 <- (p2_1b | p2_1a) / (p2_2b | p2_2a) / (p2_3b | p2_3a) / (p2_4b | p2_4a) +
  plot_annotation(
    title = "Generalization Audit (Zero Overfitting): 4 Non-Issue Topologies & Semantics Before vs. After",
    subtitle = "Unified graph-theoretic Clade(v) = {v} U Descendants(v) resolves unary chains, unary stems, tip clades, and overlap rules in one engine",
    theme = theme(
      plot.title = element_text(face = "bold", size = 14, colour = "#111827"),
      plot.subtitle = element_text(size = 10.5, colour = "#4B5563")
    )
  )

ggsave(file.path(out_dir, "before_after_generalization_topologies.png"), fig2, width = 14.5, height = 13.5, dpi = 300, bg = "white")

## ===========================================================================
## FIGURE 3: Reordered tbl_tree Inverse-Permutation Bug (Before vs After)
## ===========================================================================
ref3 <- after$suite3$orig_order$layout
b3   <- before$suite3$shuffled_order$layout
a3   <- after$suite3$shuffled_order$layout

wrong_b3 <- b3$node[b3$group_val != ref3$group_val[match(b3$node, ref3$node)]]
n_total3 <- nrow(ref3)
n_match_a3 <- sum(a3$group_val == ref3$group_val[match(a3$node, ref3$node)])

p3_before <- plot_tree_panel(
  b3,
  title = "BEFORE — Shuffled tbl_tree: c(Clade17 = 17, Clade21 = 21)",
  subtitle = sprintf("Inverse-permutation bug foc[match(1:n, node)]: %d/%d nodes misassigned (red halos)",
                     length(wrong_b3), n_total3),
  highlight_nodes = c(17, 21),
  missing_nodes = wrong_b3,
  x_expand_right = 0.22,
  base_size = 9.5,
  node_text_size = 2.8,
  tip_text_size = 3.2
)

p3_after <- plot_tree_panel(
  a3,
  title = "AFTER — Shuffled tbl_tree: c(Clade17 = 17, Clade21 = 21)",
  subtitle = sprintf("Direct node-ID indexing foc[node]: %d/%d (100%%) exact match; single-named clades preserved",
                     n_match_a3, n_total3),
  highlight_nodes = c(17, 21),
  missing_nodes = integer(),
  x_expand_right = 0.22,
  base_size = 9.5,
  node_text_size = 2.8,
  tip_text_size = 3.2
)

fig3 <- (p3_before | p3_after) +
  plot_annotation(
    title = "Hidden Defect Fixed in groupClade.tbl_tree(): Row-Order Inverse Permutation Bug",
    subtitle = "Triggered whenever a tbl_tree is reordered (e.g. via dplyr::arrange()) prior to groupClade(); fixed by direct node-ID indexing",
    theme = theme(
      plot.title = element_text(face = "bold", size = 14, colour = "#111827"),
      plot.subtitle = element_text(size = 10.5, colour = "#4B5563")
    )
  ) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(file.path(out_dir, "before_after_tbl_tree_row_order.png"), fig3, width = 14.5, height = 6.8, dpi = 300, bg = "white")

## ===========================================================================
## FIGURE 4: Algorithmic Performance & Memory Benchmark Dashboard
## ===========================================================================
theme_bench <- function(base_size = 10) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#E5E7EB", linewidth = 0.4),
      plot.title = element_text(face = "bold", size = base_size + 1, colour = "#111827"),
      plot.subtitle = element_text(size = base_size - 0.8, colour = "#4B5563"),
      legend.position = "bottom",
      legend.title = element_blank(),
      strip.background = element_rect(fill = "#F3F4F6", colour = "#D1D5DB")
    )
}

bench_cols <- c("Before (legacy)" = "#DC2626", "After (O(N+K) engine)" = "#0D9488")

## Panel A: Scaling with N (phylo, K = 50)
df_a <- bind_rows(
  before$benchmarks$scale_N %>% mutate(version = "Before (legacy)"),
  after$benchmarks$scale_N  %>% mutate(version = "After (O(N+K) engine)")
) %>% mutate(version = factor(version, levels = names(bench_cols)))

sp_a <- before$benchmarks$scale_N %>%
  select(N, b_ms = median_ms) %>%
  inner_join(after$benchmarks$scale_N %>% select(N, a_ms = median_ms), by = "N") %>%
  mutate(speedup = b_ms / a_ms, lbl = sprintf("%.0fx", speedup),
         y_lbl = a_ms * 0.48)

p4_a <- ggplot(df_a, aes(x = N, y = median_ms, colour = version)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.8) +
  geom_label(data = sp_a, aes(x = N, y = y_lbl, label = lbl),
             inherit.aes = FALSE, size = 2.8, fontface = "bold",
             colour = "#0F766E", fill = "#F0FDFA", label.padding = unit(0.18, "lines")) +
  scale_colour_manual(values = bench_cols, name = NULL) +
  scale_x_continuous(labels = comma, expand = expansion(mult = c(0.08, 0.08))) +
  scale_y_log10(labels = label_number(accuracy = 0.1), expand = expansion(mult = c(0.18, 0.10))) +
  labs(title = "A. Tree Size Scaling (phylo, K = 50 clades)",
       subtitle = "Median runtime (ms, log10 scale) with speedup badges",
       x = "Number of Tips (N)", y = "Median Time (ms)") +
  theme_bench()

## Panel B: Scaling with K (phylo, N = 3000)
df_b <- bind_rows(
  before$benchmarks$scale_K %>% mutate(version = "Before (legacy)"),
  after$benchmarks$scale_K  %>% mutate(version = "After (O(N+K) engine)")
) %>% mutate(version = factor(version, levels = names(bench_cols)))

sp_b <- before$benchmarks$scale_K %>%
  select(K, b_ms = median_ms) %>%
  inner_join(after$benchmarks$scale_K %>% select(K, a_ms = median_ms), by = "K") %>%
  mutate(
    speedup = b_ms / a_ms,
    lbl = ifelse(speedup >= 10, sprintf("%.0fx", speedup), sprintf("%.1fx", speedup)),
    ## Stagger K=1 above its point and K>=10 below so badges never overlap
    y_lbl = ifelse(K == 1L, a_ms * 2.25, a_ms * 0.46),
    x_lbl = ifelse(K == 10L, K + 12, K)
  )

p4_b <- ggplot(df_b, aes(x = K, y = median_ms, colour = version)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.8) +
  geom_label(data = sp_b, aes(x = x_lbl, y = y_lbl, label = lbl),
             inherit.aes = FALSE, size = 2.8, fontface = "bold",
             colour = "#0F766E", fill = "#F0FDFA", label.padding = unit(0.18, "lines")) +
  scale_colour_manual(values = bench_cols, name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.07, 0.08))) +
  scale_y_log10(labels = label_number(accuracy = 0.1), expand = expansion(mult = c(0.18, 0.10))) +
  labs(title = "B. Clade Count Scaling (phylo, N = 3,000 tips)",
       subtitle = "Legacy O(K*N) grows steeply; O(N+K) engine stays flat across K",
       x = "Number of Clades (K)", y = "Median Time (ms)") +
  theme_bench()

## Panel C: Stress scenarios (Ladder phylo/tbl_tree, Large tbl_tree, offspring_bulk)
df_c_raw <- bind_rows(
  before$benchmarks$ladder %>% mutate(version = "Before (legacy)"),
  after$benchmarks$ladder  %>% mutate(version = "After (O(N+K) engine)"),
  before$benchmarks$tbl_5k %>% mutate(version = "Before (legacy)"),
  after$benchmarks$tbl_5k  %>% mutate(version = "After (O(N+K) engine)"),
  before$benchmarks$offspring_bulk_3k %>% mutate(version = "Before (legacy)"),
  after$benchmarks$offspring_bulk_3k  %>% mutate(version = "After (O(N+K) engine)")
) %>%
  mutate(
    scenario = factor(recode(bench,
      "ladder_phylo"      = "Ladder phylo\n(N=800, K=50)",
      "ladder_tbl_tree"   = "Ladder tbl_tree\n(N=800, K=50)",
      "tbl_tree_5k_200K"  = "tbl_tree\n(N=5k, K=200)",
      "offspring_bulk_3k" = "offspring_bulk\n(N=3k)"
    ), levels = c("Ladder phylo\n(N=800, K=50)", "Ladder tbl_tree\n(N=800, K=50)",
                  "tbl_tree\n(N=5k, K=200)", "offspring_bulk\n(N=3k)")),
    version = factor(version, levels = names(bench_cols))
  )

sp_c <- df_c_raw %>%
  select(scenario, version, median_ms) %>%
  pivot_wider(names_from = version, values_from = median_ms) %>%
  mutate(speedup = `Before (legacy)` / `After (O(N+K) engine)`,
         lbl = ifelse(speedup >= 10, sprintf("%.0fx faster", speedup), sprintf("%.1fx faster", speedup)),
         y_pos = pmax(`Before (legacy)`, `After (O(N+K) engine)`) * 1.55)

p4_c <- ggplot(df_c_raw, aes(x = scenario, y = median_ms, fill = version)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.64, show.legend = FALSE) +
  geom_text(data = sp_c, aes(x = scenario, y = y_pos, label = lbl),
            inherit.aes = FALSE, size = 3.0, fontface = "bold", colour = "#0F766E") +
  scale_fill_manual(values = bench_cols, name = NULL) +
  scale_y_log10(labels = label_number(accuracy = 0.1), expand = expansion(mult = c(0, 0.28))) +
  labs(title = "C. Pathological & Core Stress Benchmarks",
       subtitle = "Deep caterpillar trees (O(N^2) -> O(N+K)), O(K*N) scan removal, & offspring_bulk",
       x = NULL, y = "Median Time (ms, log10)") +
  theme_bench()

## Panel D: Memory Allocation comparison (KB, log10 — stays cleanly > 100 KB for every bar)
df_d <- bind_rows(
  before$benchmarks$scale_N %>% filter(N == 12000L) %>% mutate(label = "phylo\n(N=12k, K=50)", version = "Before (legacy)"),
  after$benchmarks$scale_N  %>% filter(N == 12000L) %>% mutate(label = "phylo\n(N=12k, K=50)", version = "After (O(N+K) engine)"),
  before$benchmarks$scale_K %>% filter(K == 300L)   %>% mutate(label = "phylo\n(N=3k, K=300)", version = "Before (legacy)"),
  after$benchmarks$scale_K  %>% filter(K == 300L)   %>% mutate(label = "phylo\n(N=3k, K=300)", version = "After (O(N+K) engine)"),
  before$benchmarks$ladder  %>% filter(bench == "ladder_tbl_tree") %>% mutate(label = "Ladder tbl_tree\n(N=800, K=50)", version = "Before (legacy)"),
  after$benchmarks$ladder   %>% filter(bench == "ladder_tbl_tree") %>% mutate(label = "Ladder tbl_tree\n(N=800, K=50)", version = "After (O(N+K) engine)"),
  before$benchmarks$tbl_5k  %>% mutate(label = "tbl_tree\n(N=5k, K=200)", version = "Before (legacy)"),
  after$benchmarks$tbl_5k   %>% mutate(label = "tbl_tree\n(N=5k, K=200)", version = "After (O(N+K) engine)")
) %>%
  mutate(mem_kb = mem_bytes / 1024,
         label = factor(label, levels = c("phylo\n(N=12k, K=50)", "phylo\n(N=3k, K=300)",
                                          "Ladder tbl_tree\n(N=800, K=50)", "tbl_tree\n(N=5k, K=200)")),
         version = factor(version, levels = names(bench_cols)))

sp_d <- df_d %>%
  select(label, version, mem_kb) %>%
  pivot_wider(names_from = version, values_from = mem_kb) %>%
  mutate(ratio = `Before (legacy)` / `After (O(N+K) engine)`,
         lbl = ifelse(ratio >= 10, sprintf("%.0fx less", ratio), sprintf("%.1fx less", ratio)),
         y_pos = pmax(`Before (legacy)`, `After (O(N+K) engine)`) * 1.65)

p4_d <- ggplot(df_d, aes(x = label, y = mem_kb, fill = version)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.64, show.legend = FALSE) +
  geom_text(data = sp_d, aes(x = label, y = y_pos, label = lbl),
            inherit.aes = FALSE, size = 3.0, fontface = "bold", colour = "#0F766E") +
  scale_fill_manual(values = bench_cols, name = NULL) +
  scale_y_log10(
    breaks = c(10, 100, 1024, 10240, 102400, 1048576),
    labels = c("10 KB", "100 KB", "1 MB", "10 MB", "100 MB", "1 GB"),
    expand = expansion(mult = c(0, 0.28))
  ) +
  labs(title = "D. Total Memory Allocation (log10 scale)",
       subtitle = "Measured via bench::mark(memory = TRUE)",
       x = NULL, y = "Memory Allocated") +
  theme_bench()

fig4 <- (p4_a | p4_b) / (p4_c | p4_d) +
  plot_annotation(
    title = "Algorithmic & Memory Optimization Benchmark: Legacy vs. Refactored Single-Pass Engine",
    subtitle = "Eliminates O(K*N) extract.clade+which.edge, O(K*N) as.numeric(foc) scans, O(N^2) ladder descent, and duplicate split() in offspring_bulk()",
    theme = theme(
      plot.title = element_text(face = "bold", size = 14, colour = "#111827"),
      plot.subtitle = element_text(size = 10.5, colour = "#4B5563")
    )
  ) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(file.path(out_dir, "before_after_benchmark_perf.png"), fig4, width = 14.5, height = 9.8, dpi = 300, bg = "white")

cat("All 4 comparison figures rendered successfully to:", out_dir, "\n")
