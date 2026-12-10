# Figure 2 (4-Row Full-Page Nature Methods Edition: 184 x 228 mm, 13 panels a-m)
# DISTINCT Bright `thisplot` `npg` Palette: Sky-Cyan (#4DBBD5 hero PICN), Warm Peach (#F39B7F), Bright Aqua (#54C4AE), Lavender (#98A4CC)!
# ZERO borders on bars/violins/heatmaps/legends! Diverse chart types across 4 compact balanced rows:
# Row 1: a (23-cytokine transfer lollipop) + b (Borderless win-rate bars) + c (Dodged pointrange context shrinkage)
# Row 2: d (Borderless square scorecard) + e (Pareto scatter) + f (1:1 square PICN vs NicheNet scatter)
# Row 3: g (736-unit Pearson r violin+jitter) + h (Cumulative Top-K recall curve K=1..10) + i (23-cytokine multi-metric bubble plot!)
# Row 4: j-m (4 equal borderless efficiency & composite score bars: Runtime, Memory, Throughput, Composite)
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1]))), "style_polished.R"))

B_DIR   <- file.path(OUT_ROOT, "benchmarks")
ta_lig  <- tab(file.path(B_DIR, "loso_taskA_by_ligand.tsv"))
ta_u    <- tab(file.path(B_DIR, "loso_taskA_units.tsv"))
sol_s   <- tab(file.path(B_DIR, "loso_solvers_summary.tsv"))
sol_lig <- tab(file.path(B_DIR, "loso_solvers_by_ligand.tsv"))
sol_u   <- tab(file.path(B_DIR, "loso_solvers_units.tsv"))
ctx_cl  <- tab(file.path(B_DIR, "loso_context_cluster_ci.tsv"))
cl_aud  <- tab(file.path(B_DIR, "loso_cluster_and_observed_audit.tsv"))
scal    <- tab(file.path(B_DIR, "scalability_benchmark.tsv"))

m_map <- c(
  Ridge           = "PICN",
  Joint_OLS       = "OLS",
  Full_NNLS_Ridge = "NNLS+L2",
  LASSO           = "LASSO",
  ElasticNet      = "Elastic Net",
  NicheNet_v2     = "NicheNet v2",
  Independent     = "Independent"
)
f2_cols <- c(
  "PICN"        = f2_hero,
  "OLS"         = f2_navy,
  "NNLS+L2"     = f2_mint,
  "LASSO"       = f2_lav,
  "Elastic Net" = f2_peach,
  "NicheNet v2" = g_md,
  "Independent" = g_lt
)

# --- Panel a: 23-cytokine transfer lollipop ---
ta_lig <- ta_lig[order(ta_lig$delta_vs_wrong, decreasing = TRUE), ]
ta_lig$lab <- paste0(ta_lig$ligand, " (", ta_lig$n_studies, ")")
ta_lig$lab <- factor(ta_lig$lab, levels = ta_lig$lab)

p_a <- ggplot(ta_lig, aes(y = lab)) +
  geom_vline(xintercept = 0, colour = g_dk, linewidth = 0.38, linetype = "dashed") +
  geom_segment(aes(x = 0, xend = delta_vs_wrong, yend = lab), colour = g_pale, linewidth = 0.55) +
  geom_errorbar(aes(xmin = lo_wrong, xmax = hi_wrong), orientation = "y", width = 0.25, colour = mid, linewidth = 0.28) +
  geom_point(aes(x = delta_vs_wrong, fill = median_r_fixed), shape = 21, size = 1.8, colour = ink, stroke = 0.24) +
  scale_fill_gradientn(colours = pal_f2_sq, limits = c(0, 0.72), name = "Med. r",
                       guide = guide_colorbar(barheight = unit(13, "mm"), barwidth = unit(2.0, "mm"),
                                              frame.colour = NA, ticks.colour = ink)) +
  labs(title = "Transfer across 23 cytokines (599 st.)", x = expression(Delta * "MSE vs wrong ligand"), y = NULL) +
  theme_nature(base_size = 6.4) +
  theme(axis.text.y = element_text(size = 4.6, colour = ink), legend.position = c(0.18, 0.28))

# --- Panel b: Borderless Win-Rate Bars ---
cl_g <- cl_aud[cl_aud$section == "TaskA_global", ]
cl_g$comp_f <- factor(cl_g$comparison, levels = c("vs Shuffled genes", "vs Wrong ligand", "vs Zero baseline"),
                      labels = c("vs Shuffled", "vs Wrong", "vs Zero"))

p_b <- ggplot(cl_g, aes(x = comp_f, y = win_unit * 100, fill = comp_f)) +
  geom_hline(yintercept = 50, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_col(width = 0.54, colour = NA) +
  geom_text(aes(label = sprintf("%.1f%%", win_unit * 100)),
            vjust = -0.35, size = 1.88, family = "Arial", fontface = "bold", colour = ink) +
  scale_fill_manual(values = c("vs Shuffled" = f2_hero, "vs Wrong" = f2_mint, "vs Zero" = f2_peach)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.04)), limits = c(0, 108)) +
  labs(title = "Identity vs amplitude", x = NULL, y = "Win rate (%)") +
  theme_nature(base_size = 6.4)

# --- Panel c: Context Shrinkage Dodged Pointrange (NO discrete line!) ---
ctx_sub <- ctx_cl[ctx_cl$stratum != "All", ]
ctx_sub$bin <- factor(ctx_sub$stratum, levels = c("n_same=1", "n_same=2-3", "n_same>=4"),
                      labels = c("1\n(81)", "2\u20133\n(56)", "\u22654\n(57)"))
ref_map <- c(Shrinkage_50_50 = "PICN", Same_cell_Q = "Cell-matched", Pooled_Q = "Pooled", Different_cell_Q = "Cross-cell")
ctx_sub$ref <- factor(ref_map[ctx_sub$reference], levels = c("PICN", "Pooled", "Cross-cell", "Cell-matched"))

p_c <- ggplot(ctx_sub, aes(x = bin, y = delta_vs_pooled, colour = ref)) +
  geom_hline(yintercept = 0, colour = g_dk, linewidth = 0.38, linetype = "dashed") +
  geom_pointrange(aes(ymin = lo_pool_cl, ymax = hi_pool_cl, size = ifelse(ref == "PICN", 0.42, 0.32)),
                  position = position_dodge(width = 0.56), linewidth = 0.46) +
  scale_size_identity() +
  annotate("text", x = 1.79, y = -0.036, label = "*", size = 3.1, fontface = "bold", colour = f2_hero) +
  annotate("text", x = 2.79, y = -0.025, label = "*", size = 3.1, fontface = "bold", colour = f2_hero) +
  scale_colour_manual(values = c("PICN" = f2_hero, "Cell-matched" = f2_red, "Pooled" = g_dk, "Cross-cell" = f2_peach), name = NULL) +
  coord_cartesian(ylim = c(-0.045, 0.228)) +
  labs(title = "Context shrinkage (185 st.)", x = "Same-cell studies", y = expression(Delta * "MSE vs Pooled")) +
  theme_nature(base_size = 6.4) +
  theme(legend.position = c(0.73, 0.80))

# --- Panel d: Borderless Square-Tile 7-Method Scorecard ---
sol_s$label <- factor(m_map[sol_s$method],
                      levels = rev(c("PICN", "OLS", "NNLS+L2", "LASSO", "Elastic Net", "NicheNet v2", "Independent")))
mets <- list(
  list(col = "top1",     lbl = "Top-1", inv = FALSE, fmt = function(x) sprintf("%.0f%%", x * 100)),
  list(col = "top3",     lbl = "Top-3", inv = FALSE, fmt = function(x) sprintf("%.0f%%", x * 100)),
  list(col = "mrr",      lbl = "MRR",   inv = FALSE, fmt = function(x) sprintf("%.2f", x)),
  list(col = "auroc",    lbl = "AUC",   inv = FALSE, fmt = function(x) sprintf("%.2f", x)),
  list(col = "mean_mse", lbl = "MSE",   inv = TRUE,  fmt = function(x) sprintf("%.3f", x)),
  list(col = "median_r", lbl = "r",     inv = FALSE, fmt = function(x) sprintf("%.2f", x))
)
score_df <- do.call(rbind, lapply(mets, function(mt) {
  v <- sol_s[[mt$col]]; fin <- is.finite(v)
  vv <- if (mt$inv) -v else v
  rng <- range(vv[fin])
  nm <- if (diff(rng) > 1e-12) (vv - rng[1]) / diff(rng) else rep(0.5, length(v))
  data.frame(label = sol_s$label, metric = mt$lbl, norm = ifelse(fin, nm, NA_real_),
             txt = ifelse(fin, mt$fmt(v), "\u2014"), stringsAsFactors = FALSE)
}))
score_df$metric <- factor(score_df$metric, levels = c("Top-1", "Top-3", "MRR", "AUC", "MSE", "r"))
p_d <- plot_nature_scorecard(score_df, pal_f2_sq, "23-ligand scorecard (N = 736)", hero_label = "PICN", hero_col = "#1E8EA8")

# --- Panel e: Clean Open-Axis Pareto Frontier ---
sol_p <- sol_s[!is.na(sol_s$mean_mse), ]
lbl_off <- list(
  "PICN"        = c(0.011,  1.5),
  "NNLS+L2"     = c(0.012,  0.7),
  "LASSO"       = c(0.014, -0.5),
  "OLS"         = c(0.012, -2.5),
  "Elastic Net" = c(0.014, -4.4),
  "Independent" = c(-0.010, 2.2)
)
sol_p$lx <- mapply(function(m, x) x + lbl_off[[as.character(m)]][1], sol_p$label, sol_p$mean_mse)
sol_p$ly <- mapply(function(m, y) y * 100 + lbl_off[[as.character(m)]][2], sol_p$label, sol_p$top1)
sol_p$hj <- ifelse(sol_p$label == "Independent", 1, 0)

p_e <- ggplot(sol_p, aes(x = mean_mse, y = top1 * 100, fill = label)) +
  geom_hline(yintercept = sol_s$top1[sol_s$method == "NicheNet_v2"] * 100,
             colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  annotate("text", x = 0.335, y = 46.8, label = "NicheNet v2", hjust = 1, size = 1.8, family = "Arial", colour = mid) +
  geom_point(aes(size = ifelse(label == "PICN", 3.2, 2.1)), shape = 21, colour = ink, stroke = 0.30) + scale_size_identity() +
  geom_text(aes(x = lx, y = ly, label = label, hjust = hj, fontface = ifelse(label == "PICN", "bold", "plain")),
            colour = ink, size = 1.82, family = "Arial") +
  scale_fill_manual(values = f2_cols) +
  coord_cartesian(xlim = c(0.128, 0.340), ylim = c(45.5, 65.5)) +
  labs(title = "Top-1 vs response MSE", x = "Held-out MSE", y = "Top-1 (%)") +
  theme_nature(base_size = 6.4)

# --- Panel f: 1:1 Square PICN vs NicheNet v2 Scatter ---
sl_sub <- sol_lig[sol_lig$method %in% c("Ridge", "NicheNet_v2"), ]
sl_w <- reshape(sl_sub[, c("ligand", "method", "top1")], idvar = "ligand", timevar = "method", direction = "wide")
sl_w$win <- ifelse(sl_w$top1.Ridge > sl_w$top1.NicheNet_v2, "PICN",
            ifelse(sl_w$top1.Ridge == sl_w$top1.NicheNet_v2, "Tie", "NicheNet"))
hi_ligs <- sl_w[sl_w$ligand %in% c("IL4", "IFNG", "TNFA", "IFNB", "IGF1"), ]

p_f <- ggplot(sl_w, aes(x = top1.NicheNet_v2 * 100, y = top1.Ridge * 100, fill = win)) +
  geom_abline(slope = 1, intercept = 0, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_point(shape = 21, size = 2.1, colour = ink, stroke = 0.28) +
  geom_text(data = hi_ligs, aes(label = ligand), nudge_y = 6.5, size = 1.75, family = "Arial", colour = ink) +
  scale_fill_manual(values = c("PICN" = f2_hero, "Tie" = f2_mint, "NicheNet" = g_lt)) +
  coord_fixed(ratio = 1, xlim = c(-4, 102), ylim = c(-4, 102)) +
  labs(title = "PICN vs NicheNet v2", x = "NicheNet v2 Top-1 (%)", y = "PICN Top-1 (%)") +
  theme_nature(base_size = 6.4)

# --- Row 3 NEW Panel g: Borderless Violin of 736-Unit Held-Out Correlation (Wrong -> Zero-shot -> Deconv.) ---
r_deconv <- sol_u[sol_u$method == "Ridge", "r_eval"]
v736 <- rbind(
  data.frame(stage = "Wrong\nligand",  r = ta_u$r_wrong),
  data.frame(stage = "Zero-shot\nPICN", r = ta_u$r_fixed),
  data.frame(stage = "Deconv.\nPICN",   r = r_deconv)
)
v736$stage <- factor(v736$stage, levels = c("Wrong\nligand", "Zero-shot\nPICN", "Deconv.\nPICN"))
v736_med <- aggregate(r ~ stage, v736, median)

p_g <- ggplot(v736, aes(x = stage, y = r, fill = stage)) +
  geom_hline(yintercept = 0, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_violin(width = 0.72, colour = NA, alpha = 0.55, trim = TRUE) +
  stat_summary(fun = median, geom = "point", shape = 21, size = 2.0, fill = white, colour = ink, stroke = 0.45) +
  geom_text(data = v736_med, aes(y = 0.96, label = sprintf("%.2f", r)), size = 1.85, family = "Arial", fontface = "bold", colour = ink) +
  scale_fill_manual(values = c("Wrong\nligand" = g_md, "Zero-shot\nPICN" = f2_mint, "Deconv.\nPICN" = f2_hero)) +
  coord_cartesian(ylim = c(-0.35, 1.04)) +
  labs(title = "Correlation dist. (N = 736)", x = NULL, y = "Held-out Pearson r") +
  theme_nature(base_size = 6.4)

# --- Row 3 NEW Panel h: Cumulative Top-K Recall Curve (K = 1..10 across 736 units!) ---
ks <- 1:10
top_methods <- c("Ridge", "Joint_OLS", "Full_NNLS_Ridge", "LASSO", "NicheNet_v2", "Independent")
rk_df <- do.call(rbind, lapply(top_methods, function(mt) {
  sub <- sol_u[sol_u$method == mt, ]
  data.frame(method = m_map[mt], K = ks, recall = sapply(ks, function(k) mean(sub$rank_true <= k) * 100), stringsAsFactors = FALSE)
}))
rk_df$method <- factor(rk_df$method, levels = c("PICN", "OLS", "NNLS+L2", "LASSO", "NicheNet v2", "Independent"))

p_h <- ggplot(rk_df, aes(x = K, y = recall, colour = method)) +
  geom_line(aes(linewidth = ifelse(method == "PICN", 0.92, 0.52))) +
  scale_linewidth_identity() +
  geom_point(size = 1.15) +
  scale_colour_manual(values = f2_cols, name = NULL) +
  scale_x_continuous(breaks = c(1, 3, 5, 8, 10)) +
  coord_cartesian(ylim = c(44, 98)) +
  labs(title = "Cumulative Top-K recall", x = "Rank threshold (K)", y = "Recovery (%)") +
  theme_nature(base_size = 6.4) +
  theme(legend.position = c(0.75, 0.32))

# --- Row 3 NEW Panel i: 23-Cytokine Multi-Metric Bubble Plot (Studies vs Top-1%, size=r, color=MSE!) ---
bub <- sol_lig[sol_lig$method == "Ridge", ]
if (!"n_studies" %in% names(bub)) bub$n_studies <- ta_lig$n_studies[match(bub$ligand, ta_lig$ligand)]
hi_b <- bub[bub$ligand %in% c("TGFB1", "IFNG", "IL4", "IFNB", "IFNA", "FGF2"), ]
hi_b$ly <- hi_b$top1 * 100 + c(FGF2 = 7.0, IFNA = 7.5, IFNB = -9.5, IFNG = 8.5, IL4 = 8.0, TGFB1 = -9.5)[hi_b$ligand]
hi_b$lx <- hi_b$n_studies * c(FGF2 = 1.12, IFNA = 1.0, IFNB = 0.90, IFNG = 0.82, IL4 = 1.0, TGFB1 = 0.86)[hi_b$ligand]

p_i <- ggplot(bub, aes(x = n_studies, y = top1 * 100, size = pmax(median_r, 0.1), fill = pmin(mean_mse, 0.45))) +
  geom_point(shape = 21, colour = ink, stroke = 0.28, alpha = 0.88) +
  geom_text(data = hi_b, aes(x = lx, y = ly, label = ligand), size = 1.70, family = "Arial", colour = ink, show.legend = FALSE) +
  scale_size_continuous(range = c(1.6, 4.6), guide = "none") +
  scale_fill_gradientn(colours = c("#E8F8FB", "#94DCEB", "#F3B69E", "#E66B5B"), limits = c(0, 0.45), name = "MSE",
                       guide = guide_colorbar(barheight = unit(11, "mm"), barwidth = unit(1.9, "mm"),
                                              frame.colour = NA, ticks.colour = ink)) +
  scale_x_log10(breaks = c(10, 20, 50, 100)) +
  coord_cartesian(ylim = c(-4, 102)) +
  labs(title = "Cytokine landscape (size = r)", x = "Independent studies (log10)", y = "PICN Top-1 (%)") +
  theme_nature(base_size = 6.4) +
  theme(legend.position = c(0.84, 0.28))

# --- Row 4: FOUR EQUAL BORDERLESS EFFICIENCY & COMPOSITE BARS (j, k, l, m) ---
sc400 <- scal[scal$sweep == "sweep_K" & scal$K == 400, ]
sc400$label <- m_map[sc400$method]
sc400$qps   <- 20.0 / (sc400$runtime_ms / 1000.0)
comp_m <- merge(sol_s[sol_s$method != "NicheNet_v2", ], sc400[, c("method", "runtime_ms", "peak_mb", "qps")], by = "method")
norm01 <- function(x, inv = FALSE) { v <- if (inv) -x else x; (v - min(v)) / (max(v) - min(v)) }
comp_m$overall <- (norm01(comp_m$top1) + norm01(comp_m$mrr) + norm01(comp_m$mean_mse, TRUE) +
                   norm01(log10(comp_m$runtime_ms), TRUE) + norm01(log10(comp_m$peak_mb), TRUE)) / 5.0
comp_m$label <- m_map[comp_m$method]

make_mini_bar <- function(df, x_col, title_txt, x_lbl, fmt_fn, xlim_max, ord_desc = FALSE) {
  df <- df[order(df[[x_col]], decreasing = !ord_desc), ]
  df$lab_f <- factor(df$label, levels = df$label)
  df$is_h  <- df$label == "PICN"
  ggplot(df, aes(x = .data[[x_col]], y = lab_f, fill = is_h)) +
    geom_col(width = 0.62, colour = NA) +
    geom_text(aes(x = .data[[x_col]] + xlim_max * 0.03, label = fmt_fn(.data[[x_col]]),
                  fontface = ifelse(is_h, "bold", "plain")),
              hjust = 0, size = 1.80, family = "Arial", colour = ink) +
    scale_fill_manual(values = c("TRUE" = f2_hero, "FALSE" = g_lt)) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.02)), limits = c(0, xlim_max)) +
    labs(title = title_txt, x = x_lbl, y = NULL) +
    theme_nature(base_size = 6.2) +
    theme(axis.text.y = element_text(size = 5.4, colour = ink))
}

p_j <- make_mini_bar(sc400,  "runtime_ms", "Runtime (K=400)",   "Time (ms)",   function(x) sprintf("%.0f", x),  475, ord_desc = FALSE)
p_k <- make_mini_bar(sc400,  "peak_mb",    "Traced alloc.",     "Alloc. (MB)", function(x) sprintf("%.1f", x),   42, ord_desc = FALSE)
p_l <- make_mini_bar(sc400[sc400$method != "Independent", ], "qps", "Joint throughput", "Queries/s", function(x) sprintf("%.0f", x), 720, ord_desc = TRUE)
p_m <- make_mini_bar(comp_m, "overall",    "Composite score",   "Mean norm.", function(x) sprintf("%.2f", x), 1.05, ord_desc = TRUE)

savefig(2, 228, function() {
  rect_g(0, 0, width_mm, H, fill = white, stroke = NA)

  # Row 1 (y: 3..61, h=58mm)
  plotat(2.5,   3.5, 78.0, 57.5, p_a)
  plotat(82.0,  3.5, 46.5, 57.5, p_b)
  plotat(130.5, 3.5, 51.5, 57.5, p_c)

  # Row 2 (y: 64..121, h=57mm)
  plotat(2.5,   65.0, 65.5, 55.5, p_d)
  plotat(69.5,  65.0, 56.5, 55.5, p_e)
  plotat(127.5, 65.0, 54.5, 55.5, p_f)

  # Row 3 (y: 124..176, h=52mm): Violin g + Top-K recall curve h + Multi-metric bubble plot i
  plotat(2.5,   125.0, 58.0, 50.5, p_g)
  plotat(62.5,  125.0, 60.0, 50.5, p_h)
  plotat(124.5, 125.0, 57.5, 50.5, p_i)

  # Row 4 (y: 179..226, h=47mm): 4 equal borderless efficiency bars j-m
  plotat(2.0,   180.5, 44.5, 45.5, p_j)
  plotat(47.5,  180.5, 44.5, 45.5, p_k)
  plotat(93.0,  180.5, 44.5, 45.5, p_l)
  plotat(138.5, 180.5, 44.0, 45.5, p_m)

  plab(1.5,   2.0,   "a"); plab(81.2,  2.0,   "b"); plab(129.8, 2.0,   "c")
  plab(1.5,   63.5,  "d"); plab(68.8,  63.5,  "e"); plab(126.8, 63.5,  "f")
  plab(1.5,   123.5, "g"); plab(61.5,  123.5, "h"); plab(123.5, 123.5, "i")
  plab(1.5,   179.0, "j"); plab(46.8,  179.0, "k"); plab(92.2,  179.0, "l"); plab(137.8, 179.0, "m")
})
