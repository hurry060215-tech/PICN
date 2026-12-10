# Figure 4 (4-Row Full-Page Nature Methods Edition: 184 x 226 mm, 10 panels a-j)
# DISTINCT Bright `thisplot` `Vivid`/`Set2` Palette: Bright Emerald-Teal (#42B89B hero PICN/BMMC), Warm Apricot-Coral (#F2856D), Sky (#6EB4E8), Honey Gold (#F4C562)!
# ZERO borders on bars/violins/heatmaps/legends! Diverse chart types across 4 compact balanced rows:
# Row 1: a (ST2 WT-KO MSE borderless bars + paired folds) + b (KO-arm MSE + sign accuracy) + c (2D Density Contour + Scatter Fold-1 ST2 genes!)
# Row 2: d (Clean pure-white 7-D null-space identifiability + borderless bars) + e (Collinearity aggregate-sum error curve)
# Row 3: f (ST2 Predicted-vs-Observed Calibration Deciles ± SE!) + g (ST2 Gene Absolute Error ECDF: 8,954 BMMC & 8,129 BMB!) + h (In Vivo Glial cKO Paired Library Slopegraph!)
# Row 4: i (In vivo glial cKO GSE200457 borderless ΔMSE% bars) + j (4-Contrast Transfer Boundary: Spearman + Cosine equal-width borderless bars + Sign%)
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1]))), "style_polished.R"))

B_DIR   <- file.path(OUT_ROOT, "benchmarks")
st      <- evidence("f4_st2.tsv")
st_enr  <- tab(file.path(B_DIR, "st2_enriched.tsv"))
st_sc   <- tab(file.path(B_DIR, "st2_gene_scatter.tsv"))
geom    <- evidence("f4_geometry.tsv")
sim     <- tab(file.path(B_DIR, "collinearity_simulation.tsv"))
gl      <- evidence("f4_glia.tsv")
ext     <- evidence("f4_external.tsv")

# --- Panel a: Borderless BMMC & BMB WT-KO MSE + paired fold lines ---
methods <- c("Common Q1", "State gate", "Estimated QR")
st$cell_f <- factor(ifelse(st$series == "GSE96695", "BMMC (GSE96695)", "BMB (GSE96694)"),
                    levels = c("BMMC (GSE96695)", "BMB (GSE96694)"))
st$x0 <- match(st$method, methods)
st$x  <- st$x0 + unit_offset(st$fold, 0.11)
agg_a <- aggregate(MSE ~ cell_f + method + x0, st, mean)
ann_a <- data.frame(
  cell_f = factor(c("BMMC (GSE96695)", "BMB (GSE96694)"), levels = c("BMMC (GSE96695)", "BMB (GSE96694)")),
  y_brk  = c(0.300, 0.165), y_l1 = c(0.255, 0.125), y_l2 = c(0.115, 0.088),
  lbl    = c("\u221259.1%", "\u221235.7%")
)

p_a <- ggplot(st, aes(x = x, y = MSE)) +
  geom_col(data = agg_a, aes(x = x0, y = MSE, fill = method), inherit.aes = FALSE, width = 0.50, colour = NA) +
  geom_line(aes(group = fold), colour = g_dk, linewidth = 0.28, alpha = 0.72) +
  geom_point(aes(fill = method), shape = 21, colour = ink, size = 1.5, stroke = 0.26) +
  geom_segment(data = ann_a, aes(x = 1, xend = 2, y = y_brk, yend = y_brk), inherit.aes = FALSE, colour = ink, linewidth = 0.36) +
  geom_segment(data = ann_a, aes(x = 1, xend = 1, y = y_l1, yend = y_brk), inherit.aes = FALSE, colour = ink, linewidth = 0.32) +
  geom_segment(data = ann_a, aes(x = 2, xend = 2, y = y_l2, yend = y_brk), inherit.aes = FALSE, colour = ink, linewidth = 0.32) +
  geom_text(data = ann_a, aes(x = 1.5, y = y_brk + 0.022, label = lbl),
            inherit.aes = FALSE, colour = "#258C74", size = 2.0, fontface = "bold", family = "Arial") +
  facet_wrap(~ cell_f, nrow = 1) +
  scale_fill_manual(values = c("Common Q1" = g_lt, "State gate" = f4_hero, "Estimated QR" = f4_gold)) +
  scale_x_continuous(breaks = 1:3, labels = c("Ungated", "PICN", "Res."), limits = c(0.45, 3.55)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02)), limits = c(0, 0.345)) +
  labs(title = "ST2 receptor-state gating", x = NULL, y = "WT \u2212 KO MSE") +
  theme_nature(base_size = 6.4)

# --- Panel b: Borderless KO-arm MSE & Sign Accuracy ---
st_ko <- rbind(
  data.frame(cell = st_enr$cell, fold = st_enr$fold, mode = "Ungated KO", mse = st_enr$mse_ko_ungated),
  data.frame(cell = st_enr$cell, fold = st_enr$fold, mode = "PICN KO",    mse = st_enr$mse_ko_gated)
)
st_ko$cell <- factor(st_ko$cell, levels = c("BMMC", "BMB"))
st_ko$mode <- factor(st_ko$mode, levels = c("Ungated KO", "PICN KO"))
st_ko_m <- aggregate(mse ~ cell + mode, st_ko, mean)

st_ann <- aggregate(cbind(pearson_r, sign_top20, mse_ko_ungated, mse_ko_gated) ~ cell, st_enr, mean)
st_ann$cell <- factor(st_ann$cell, levels = c("BMMC", "BMB"))
st_ann <- st_ann[order(st_ann$cell), ]
st_ann$drop_pct <- 100 * (st_ann$mse_ko_gated - st_ann$mse_ko_ungated) / st_ann$mse_ko_ungated
st_ann$lbl <- sprintf("%.1f%%\n(%.1f%% sign)", st_ann$drop_pct, st_ann$sign_top20 * 100)
st_ann$x_pos <- c(1.24, 2.02); st_ann$y_pos <- c(0.140, 0.195)

p_b <- ggplot(st_ko, aes(x = cell, y = mse, fill = mode)) +
  geom_col(data = st_ko_m, position = position_dodge(width = 0.64, preserve = "single"), width = 0.52, colour = NA) +
  geom_point(position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.64),
             shape = 21, size = 1.45, colour = ink, stroke = 0.26) +
  geom_text(data = st_ann, aes(x = x_pos, y = y_pos, label = lbl),
            inherit.aes = FALSE, size = 1.80, family = "Arial", fontface = "bold", colour = "#258C74", lineheight = 0.92) +
  scale_fill_manual(values = c("Ungated KO" = g_lt, "PICN KO" = f4_hero), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02)), limits = c(0, 0.355)) +
  labs(title = "KO-arm MSE reduction", x = NULL, y = "KO-arm MSE") +
  theme_nature(base_size = 6.4) +
  theme(legend.position = c(0.72, 0.88))

# --- Panel c: 2D Density Contour + Scatter (Fold-1 ST2 Genes) ---
set.seed(42)
sc_sub <- do.call(rbind, lapply(split(st_sc, st_sc$cell), function(g) {
  ext_i <- order(abs(g$observed) + abs(g$predicted), decreasing = TRUE)[1:240]
  rem   <- setdiff(seq_len(nrow(g)), ext_i)
  bg_i  <- sample(rem, min(520, length(rem)))
  g[c(bg_i, ext_i), ]
}))
sc_sub$cell <- factor(sc_sub$cell, levels = c("BMMC", "BMB"))

p_c <- ggplot(sc_sub, aes(x = predicted, y = observed, colour = cell)) +
  geom_abline(slope = 1, intercept = 0, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_point(size = 0.60, alpha = 0.48, stroke = 0) +
  stat_density_2d(bins = 5, linewidth = 0.28, alpha = 0.72) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.72) +
  annotate("text", x = -2.95, y = 2.82, label = "BMMC: r = 0.84", hjust = 0, size = 1.90, family = "Arial", fontface = "bold", colour = "#258C74") +
  annotate("text", x = -2.95, y = 2.22, label = "BMB: r = 0.59",  hjust = 0, size = 1.90, family = "Arial", fontface = "bold", colour = "#D9664E") +
  scale_colour_manual(values = c("BMMC" = f4_hero, "BMB" = f4_warn)) +
  coord_fixed(ratio = 1, xlim = c(-3.1, 3.1), ylim = c(-3.1, 3.1)) +
  labs(title = "Held-out WT\u2212KO (Fold 1)",
       x = expression("Predicted " * Delta * log[2] * "FC"),
       y = expression("Observed " * Delta * log[2] * "FC")) +
  theme_nature(base_size = 6.4)

# --- Panel e: Continuous Collinearity Simulation ---
sim_agg <- aggregate(sum_err ~ cosine + method, sim, mean)
sim_map <- c("PICN-Ridge" = "PICN", "PICN-OLS" = "OLS", "PICN-NNLS" = "NNLS+L2", "Independent" = "Independent")
sim_agg$method <- factor(sim_map[sim_agg$method], levels = c("PICN", "OLS", "NNLS+L2", "Independent"))
scols <- c("PICN" = f4_hero, "OLS" = f4_sky, "NNLS+L2" = f4_gold, "Independent" = f4_warn)

p_e <- ggplot(sim_agg, aes(x = cosine, y = sum_err, colour = method, fill = method)) +
  geom_line(aes(linewidth = ifelse(method %in% c("PICN", "Independent"), 0.85, 0.52))) +
  scale_linewidth_identity() +
  geom_point(shape = 21, size = 1.7, colour = ink, stroke = 0.24) +
  scale_colour_manual(values = scols, name = NULL) + scale_fill_manual(values = scols, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)), limits = c(0, max(sim_agg$sum_err) * 1.10)) +
  labs(title = "Aggregate sum under collinearity", x = "Active-pair cosine similarity", y = "Aggregate sum error") +
  theme_nature(base_size = 6.4) +
  theme(legend.position = c(0.24, 0.78))

# --- Row 3 NEW Panel f: ST2 Predicted-vs-Observed Calibration Deciles (10 quantile bins ± 95% CI!) ---
cal_df <- do.call(rbind, lapply(split(st_sc, st_sc$cell), function(g) {
  qs <- quantile(g$predicted, probs = seq(0, 1, length.out = 11))
  g$dec <- cut(g$predicted, breaks = unique(qs), include.lowest = TRUE)
  res <- aggregate(cbind(predicted, observed) ~ dec, g, mean)
  se  <- aggregate(observed ~ dec, g, function(x) 1.96 * sd(x) / sqrt(length(x)))
  res$se <- se$observed
  res$cell <- unique(g$cell)
  res
}))
cal_df$cell <- factor(cal_df$cell, levels = c("BMMC", "BMB"))

p_f <- ggplot(cal_df, aes(x = predicted, y = observed, colour = cell)) +
  geom_abline(slope = 1, intercept = 0, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_errorbar(aes(ymin = observed - se, ymax = observed + se), width = 0.04, linewidth = 0.38) +
  geom_line(linewidth = 0.70) +
  geom_point(size = 1.75) +
  scale_colour_manual(values = c("BMMC" = f4_hero, "BMB" = f4_warn), name = NULL) +
  labs(title = "ST2 calibration deciles", x = expression("Bin mean pred. " * Delta * log[2] * "FC"),
       y = expression("Bin mean obs. " * Delta * log[2] * "FC")) +
  theme_nature(base_size = 6.4) +
  theme(legend.position = c(0.24, 0.84))

# --- Row 3 NEW Panel g: ST2 Gene Absolute Error ECDF (Ungated vs PICN across 17,083 genes!) ---
ec4 <- rbind(
  data.frame(cell = st_sc$cell, mode = "PICN",    err = abs(st_sc$observed - st_sc$predicted)),
  data.frame(cell = st_sc$cell, mode = "Ungated", err = abs(st_sc$observed))
)
ec4$grp <- paste0(ec4$cell, " ", ec4$mode)
ec4$grp <- factor(ec4$grp, levels = c("BMMC PICN", "BMMC Ungated", "BMB PICN", "BMB Ungated"))

p_g <- ggplot(ec4, aes(x = err, colour = grp, linetype = grp)) +
  stat_ecdf(linewidth = 0.72, pad = FALSE) +
  scale_colour_manual(values = c("BMMC PICN" = f4_hero, "BMMC Ungated" = f4_mint,
                                 "BMB PICN" = f4_warn,  "BMB Ungated" = "#F8BFA8"), name = NULL) +
  scale_linetype_manual(values = c("BMMC PICN" = "solid", "BMMC Ungated" = "dashed",
                                   "BMB PICN" = "solid",  "BMB Ungated" = "dashed"), name = NULL) +
  coord_cartesian(xlim = c(0, 1.0), ylim = c(0, 1.02)) +
  labs(title = "WT\u2212KO gene error ECDF", x = expression("Absolute error |" * hat(y) * " \u2212 y|"), y = "Cumulative fraction") +
  theme_nature(base_size = 6.4) +
  theme(legend.position = c(0.73, 0.30))

# --- Row 3 NEW Panel h: In Vivo Glial cKO Paired Library Slopegraph (Zero -> PICN, 12 libraries!) ---
sg <- merge(gl[gl$method == "fit_Q", ], gl[gl$method == "zero", c("gsm", "MSE")], by = "gsm", suffixes = c("", "_zero"))
sg$pct <- 100 * (sg$MSE - sg$MSE_zero) / sg$MSE_zero
arm_names <- c(CD11b = "Areg \u2192 AS", GFAP = "Egfr \u2192 AS", IL33 = "Il33 \u2192 MG", ST2 = "ST2 \u2192 MG")
sg$arm_lbl <- factor(arm_names[sg$arm], levels = c("Areg \u2192 AS", "Egfr \u2192 AS", "Il33 \u2192 MG", "ST2 \u2192 MG"))

slp4 <- rbind(
  data.frame(gsm = sg$gsm, arm = sg$arm_lbl, state = "Zero", mse = sg$MSE_zero),
  data.frame(gsm = sg$gsm, arm = sg$arm_lbl, state = "PICN", mse = sg$MSE)
)
slp4$state <- factor(slp4$state, levels = c("Zero", "PICN"))

p_h <- ggplot(slp4, aes(x = state, y = mse, colour = arm)) +
  geom_line(aes(group = gsm), linewidth = 0.55, alpha = 0.85) +
  geom_point(size = 1.65) +
  scale_colour_manual(values = c("Areg \u2192 AS" = f4_hero, "Egfr \u2192 AS" = f4_sky,
                                 "Il33 \u2192 MG" = f4_warn, "ST2 \u2192 MG" = f4_gold), name = NULL) +
  scale_x_discrete(expand = expansion(add = 0.32)) +
  coord_cartesian(ylim = c(0.08, 0.385)) +
  labs(title = "Paired glial MSE (n = 12)", x = NULL, y = "Library MSE") +
  theme_nature(base_size = 6.4) +
  theme(legend.position = c(0.50, 0.93), legend.direction = "horizontal") +
  guides(colour = guide_legend(nrow = 2))

# --- Row 4 Panel i: Borderless In Vivo Glial cKO ΔMSE% Bars ---
agg_i <- aggregate(pct ~ arm_lbl, sg, mean)
p_i <- ggplot(sg, aes(x = arm_lbl, y = pct)) +
  geom_hline(yintercept = 0, colour = ink, linewidth = 0.38) +
  geom_col(data = agg_i, aes(x = arm_lbl, y = pct), fill = f4_mint, colour = NA, width = 0.48) +
  geom_jitter(width = 0.10, shape = 21, size = 1.7, fill = f4_hero, colour = ink, stroke = 0.26) +
  geom_text(data = agg_i, aes(x = arm_lbl, y = 0.45, label = sprintf("%.2f%%", pct)),
            size = 1.85, colour = "#258C74", fontface = "bold", family = "Arial") +
  coord_cartesian(ylim = c(-4.6, 0.90)) +
  labs(title = "In vivo glial cKO (GSE200457)", x = NULL, y = expression(Delta * "MSE vs Zero (%)")) +
  theme_nature(base_size = 6.4)

# --- Row 4 Panel j: Equal-Width Borderless 4-Contrast Biological Transfer Boundary ---
c_map <- c(
  AREG_drops    = "AREG drops\n(GSE218732)",
  Il33_condKO   = "Il33 cKO\n(GSE218732)",
  ST2_condKO    = "ST2 cKO\n(GSE218732)",
  Il33_globalKO = "Il33 global KO\n(GSE109353)"
)
ext$c_lbl <- factor(c_map[ext$check], levels = unname(c_map))
ext_long <- rbind(
  data.frame(c_lbl = ext$c_lbl, metric = "Spearman \u03c1", val = ext$spearman),
  data.frame(c_lbl = ext$c_lbl, metric = "Cosine",         val = ext$cosine)
)
ext_long$metric <- factor(ext_long$metric, levels = c("Spearman \u03c1", "Cosine"))
agg_j <- aggregate(val ~ c_lbl + metric, ext_long, mean)
sign_j <- aggregate(same_direction ~ c_lbl, ext, mean)
sign_j$y_pos <- c(0.258, 0.318, 0.088, 0.068)
sign_j$lbl   <- sprintf("%.0f%% sign", sign_j$same_direction * 100)
sign_j$col   <- ifelse(sign_j$c_lbl == "Il33 global KO\n(GSE109353)", "#D9664E", "#258C74")

p_j <- ggplot(ext_long, aes(x = c_lbl, y = val, fill = metric)) +
  geom_vline(xintercept = 3.5, colour = rule_c, linetype = "dashed", linewidth = 0.40) +
  geom_hline(yintercept = 0, colour = ink, linewidth = 0.38) +
  geom_col(data = agg_j, position = position_dodge(width = 0.66, preserve = "single"), width = 0.54, colour = NA) +
  geom_point(position = position_jitterdodge(jitter.width = 0.07, dodge.width = 0.66),
             shape = 21, size = 1.35, colour = ink, stroke = 0.24) +
  geom_text(data = sign_j, aes(x = c_lbl, y = y_pos, label = lbl, colour = col),
            inherit.aes = FALSE, size = 1.80, fontface = "bold", family = "Arial") +
  scale_colour_identity() +
  scale_fill_manual(values = c("Spearman \u03c1" = f4_hero, "Cosine" = f4_sky), name = NULL) +
  coord_cartesian(ylim = c(-0.11, 0.36)) +
  labs(title = "Acute orthogonal vs developmental KO", x = NULL, y = "Alignment (\u03c1 / cosine)") +
  theme_nature(base_size = 6.4) +
  theme(axis.text.x = element_text(size = 5.4, lineheight = 0.90), legend.position = c(0.84, 0.88))

savefig(4, 226, function() {
  rect_g(0, 0, width_mm, H, fill = white, stroke = NA)

  # ROW 1 (y: 3..57, h=54mm)
  plotat(2.5,   3.5, 71.5, 53.0, p_a)
  plotat(75.5,  3.5, 49.5, 53.0, p_b)
  plotat(126.5, 3.5, 55.5, 53.0, p_c)

  # ROW 2 (y: 59..114, h=55mm): d (pure white wiring + borderless bars) + e
  tx(6.2, 60.5, "7-D null-space identifiability (MCAO MG Tgfb1)", 6.8, ink, TRUE)
  rect_g(5.5, 82.0, 12.2, 9.8, fill = "#EAF8F3", stroke = f4_hero, l = 0.55)
  tx(11.6, 85.2, "MG", 6.0, "#258C74", TRUE, "center")
  tx(11.6, 88.9, "Tgfb1", 6.0, ink, TRUE, "center")

  recs <- c("Tgfbr1/2", "Eng", "Itgb1", "Itgb5", "Acvrl1")
  ry_pos <- seq(70.0, 102.0, length.out = 5)
  for (k in seq_along(recs)) {
    is_focal <- (k == 1)
    ec <- if (is_focal) f4_warn else mid
    arr(18.0, 86.9, 24.5, ry_pos[k], c = ec, l = if (is_focal) 0.78 else 0.48)
    rect_g(25.0, ry_pos[k] - 2.2, 14.5, 4.4,
           fill = if (is_focal) "#FEF0EC" else "#F6F8FA",
           stroke = if (is_focal) f4_warn else rule_c, l = if (is_focal) 0.55 else 0.38)
    tx(32.2, ry_pos[k], recs[k], 5.6, if (is_focal) "#D9664E" else ink, is_focal, "center")
  }
  ln(40.2, 68.5, 41.6, 68.5, f4_hero, 0.72)
  ln(41.6, 68.5, 41.6, 103.5, f4_hero, 0.72)
  ln(40.2, 103.5, 41.6, 103.5, f4_hero, 0.72)

  g_df <- data.frame(
    idx   = 3:1,
    label = c("Aggregate\n(Tgfb1 total)", "Receptor\n(Tgfbr1/2)", "Single edge\n(MG \u2192 MG)"),
    gap   = geom$relative_gap_max,
    uniq  = tolower(as.character(geom$identifiable)) == "true",
    stringsAsFactors = FALSE
  )
  g_df$log_gap <- log10(pmax(g_df$gap, 1e-16))
  g_df$ann <- ifelse(g_df$uniq, sprintf("%.1e", g_df$gap), sprintf("%.2f", g_df$gap))
  g_df$col_key <- ifelse(g_df$uniq, "unique", "ambig")
  g_df$lbl_x   <- ifelse(g_df$uniq, g_df$log_gap + 0.6, g_df$log_gap + 0.4)

  g_geom <- ggplot(g_df, aes(y = idx)) +
    geom_vline(xintercept = -10, linetype = "dashed", colour = g_dk, linewidth = 0.38) +
    geom_rect(aes(xmin = -16, xmax = log_gap, ymin = idx - 0.22, ymax = idx + 0.22, fill = col_key), colour = NA) +
    geom_text(aes(x = lbl_x, y = idx, label = ann, colour = col_key),
              hjust = 0, size = 1.85, fontface = "bold", family = "Arial") +
    annotate("text", x = -10.4, y = 3.58, label = "Unique", hjust = 1, size = 1.85, fontface = "bold", colour = "#258C74", family = "Arial") +
    annotate("text", x = -9.6,  y = 3.58, label = "Non-unique", hjust = 0, size = 1.85, fontface = "bold", colour = "#D9664E", family = "Arial") +
    scale_fill_manual(values = c(unique = f4_hero, ambig = f4_warn)) +
    scale_colour_manual(values = c(unique = "#258C74", ambig = "#D9664E")) +
    scale_y_continuous(breaks = 3:1, labels = g_df$label, limits = c(0.45, 3.85)) +
    scale_x_continuous(breaks = c(-15, -10, -5, 0),
                       labels = c(expression(10^{-15}), expression(10^{-10}), expression(10^{-5}), expression(10^{0})),
                       limits = c(-16.0, 2.2), expand = c(0.01, 0)) +
    labs(x = "Max relative null-space shift (log10)", y = NULL) +
    theme_nature(base_size = 6.3)

  plotat(44.5,  62.8, 71.5, 49.5, g_geom)
  plotat(117.5, 59.5, 64.5, 53.0, p_e)

  # ROW 3 (y: 116..169, h=53mm): Calibration deciles f + Error ECDF g + Paired glial slopegraph h
  plotat(2.5,   117.5, 59.5, 51.0, p_f)
  plotat(64.0,  117.5, 59.5, 51.0, p_g)
  plotat(125.5, 117.5, 56.5, 51.0, p_h)

  # ROW 4 (y: 171..224, h=53mm): i + j
  plotat(2.5,  172.5, 77.5, 51.5, p_i)
  plotat(82.0, 172.5, 100.0, 51.5, p_j)

  plab(1.5,   2.0,   "a"); plab(74.8,  2.0,   "b"); plab(125.8, 2.0,   "c")
  plab(1.5,   58.5,  "d"); plab(116.8, 58.5,  "e")
  plab(1.5,   116.0, "f"); plab(63.0,  116.0, "g"); plab(124.5, 116.0, "h")
  plab(1.5,   171.0, "i"); plab(81.2,  171.0, "j")
})
