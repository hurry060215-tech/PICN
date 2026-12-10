# Figure 1 (4-Row Full-Page Nature Methods Edition: 184 x 224 mm, 9 panels a-i)
# Bright thisplot Sky-Blue (#5B9BD5) + Luminous Salmon-Coral (#F08570) + Seafoam (#66C2A5) harmonized with embedded Figure 1a!
# ZERO borders on bars/violins/heatmaps/legends! Diverse chart types:
# Row 1: a (Embedded user-generated Figure 1a workflow illustration!)
# Row 2: b (Borderless 23x23 square heatmaps) + c (2D Density Contour + Scatter, 4,470 genes)
# Row 3: d-f (Borderless Violins + raw donor dots + median/CI — ZERO black box borders!)
# Row 4: g (Top-12 Hallmark Genes Predicted vs Observed Dumbbell) + h (Gene Error ECDF across 4,470 genes) + i (Paired 22-Donor Slopegraph Zero -> PICN)
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1]))), "style_polished.R"))

B_DIR <- file.path(OUT_ROOT, "benchmarks")
hm    <- evidence("f2_heatmap.tsv")
ci    <- evidence("f2_ci.tsv")
diff  <- evidence("f2_differences.tsv")
err   <- evidence("f2_errors.tsv")
sc    <- tab(file.path(B_DIR, "asmc_gene_scatter.tsv"))
enr   <- tab(file.path(B_DIR, "asmc_donor_enriched.tsv"))

img1a <- jpeg::readJPEG(file.path(data_root, "picn_polished_manuscript_20261209", "figures", "Figure1a_art.jpg"))

# --- Panel b: Borderless 23x23 Square Heatmaps ---
clamp_lim <- 1.5
hm13_all <- hm[hm$direction == "omit_IL13", ]
genes23  <- unique(hm13_all[order(hm13_all$gene_order), "gene"])

make_hm <- function(dir_name, title_txt, show_y = TRUE, show_leg = FALSE) {
  sub <- hm[hm$direction == dir_name, ]
  donors <- setdiff(unique(sub$unit), "Reference")
  donors <- donors[order(suppressWarnings(as.numeric(donors)))]
  sub$gene_f <- factor(sub$gene, levels = rev(genes23))
  sub$x_pos  <- ifelse(sub$unit == "Reference", 1.0, match(sub$unit, donors) + 1.65)
  sub$val_c  <- pmax(pmin(sub$value, clamp_lim), -clamp_lim)

  ggplot(sub, aes(x = x_pos, y = gene_f, fill = val_c)) +
    geom_tile(width = 0.92, height = 0.92, colour = NA) +
    scale_fill_gradientn(colours = pal_f1_div, limits = c(-clamp_lim, clamp_lim),
                         breaks = c(-1.5, 0, 1.5), name = expression(Delta * log[2] * "FC"),
                         guide = guide_colorbar(barheight = unit(20, "mm"), barwidth = unit(2.1, "mm"),
                                                frame.colour = NA, ticks.colour = ink)) +
    scale_x_continuous(breaks = c(1.0, 13.15), labels = c("Ref", "22 donors"), expand = c(0.01, 0.01)) +
    coord_fixed(ratio = 1) +
    labs(title = title_txt, x = NULL, y = NULL) +
    theme_nature(base_size = 6.5) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.y = if (show_y) element_text(size = 4.7, colour = ink) else element_blank(),
          axis.text.x = element_text(size = 5.8, colour = ink),
          legend.position = if (show_leg) "right" else "none",
          plot.margin = margin(0.8, 0.6, 0.8, 0.6))
}
p_b1 <- make_hm("omit_IL13",  "Omit IL-13",  TRUE,  FALSE)
p_b2 <- make_hm("omit_IL17A", "Omit IL-17A", FALSE, TRUE)

# --- Panel c: 2D Density Contour + Scatter (4,470 genes) ---
set.seed(42)
sc_plot <- do.call(rbind, lapply(split(sc, sc$arm), function(g) {
  ext_idx <- order(abs(g$observed) + abs(g$predicted), decreasing = TRUE)[1:260]
  rem <- setdiff(seq_len(nrow(g)), ext_idx)
  bg_idx <- sample(rem, min(550, length(rem)))
  g[c(bg_idx, ext_idx), ]
}))
sc_plot$arm <- factor(sc_plot$arm, levels = c("Omit IL-13", "Omit IL-17A"))

p_c <- ggplot(sc_plot, aes(x = predicted, y = observed, colour = arm)) +
  geom_abline(slope = 1, intercept = 0, colour = g_dk, linetype = "dashed", linewidth = 0.40) +
  geom_point(size = 0.62, alpha = 0.48, stroke = 0) +
  stat_density_2d(bins = 5, linewidth = 0.30, alpha = 0.72) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.72) +
  annotate("text", x = -2.05, y = 1.94, label = "IL-13: r = 0.93", hjust = 0, size = 1.95, family = "Arial", fontface = "bold", colour = "#3B7AB8") +
  annotate("text", x = -2.05, y = 1.50, label = "IL-17A: r = 0.63", hjust = 0, size = 1.95, family = "Arial", fontface = "bold", colour = "#D9604B") +
  scale_colour_manual(values = c("Omit IL-13" = f1_blue, "Omit IL-17A" = f1_coral)) +
  coord_fixed(ratio = 1, xlim = c(-2.15, 2.15), ylim = c(-2.15, 2.15)) +
  labs(title = "Gene-level transfer (4,470)",
       x = expression("Predicted " * Delta * log[2] * "FC"),
       y = expression("Observed " * Delta * log[2] * "FC")) +
  theme_nature(base_size = 6.5)

# --- Panel d: Borderless Violin + Jitter + CI for Specificity Gain (NO box borders!) ---
d_ctrl <- diff[diff$direction == "both" & diff$comparator %in% c("zero", "shuffled", "swapped"), ]
d_ctrl$comp <- factor(d_ctrl$comparator, levels = c("zero", "shuffled", "swapped"),
                      labels = c("vs Zero", "vs Shuffled", "vs Wrong"))
ci_ctrl <- ci[ci$direction == "both" & ci$comparator %in% c("zero", "shuffled", "swapped"), ]
ci_ctrl$comp <- factor(ci_ctrl$comparator, levels = c("zero", "shuffled", "swapped"),
                       labels = c("vs Zero", "vs Shuffled", "vs Wrong"))

p_d <- ggplot(d_ctrl, aes(x = comp, y = difference, fill = comparator)) +
  geom_hline(yintercept = 0, colour = g_dk, linewidth = 0.38, linetype = "dashed") +
  geom_violin(width = 0.68, colour = NA, alpha = 0.45, trim = FALSE) +
  geom_jitter(aes(colour = comparator), width = 0.11, size = 1.15, shape = 16, alpha = 0.85) +
  geom_pointrange(data = ci_ctrl, aes(x = comp, y = mean, ymin = ci_lo, ymax = ci_hi),
                  inherit.aes = FALSE, colour = ink, fill = white, shape = 23, size = 0.38, linewidth = 0.55) +
  geom_text(data = ci_ctrl, aes(x = comp, y = 0.0042, label = sprintf("%.4f", mean)),
            inherit.aes = FALSE, size = 1.85, family = "Arial", colour = ink) +
  scale_fill_manual(values = c(zero = f1_sky, shuffled = f1_coral, swapped = f1_gold)) +
  scale_colour_manual(values = c(zero = f1_blue, shuffled = f1_coral, swapped = "#C99A3B")) +
  coord_cartesian(ylim = c(-0.042, 0.008)) +
  labs(title = "Specificity gain (n = 22)", x = NULL, y = expression(Delta * "MSE (PICN \u2212 Ctrl)")) +
  theme_nature(base_size = 6.5)

# --- Panel e: Borderless Violin + Jitter for Directional Sign Concordance ---
enr$arm <- factor(enr$arm, levels = c("Omit IL-13", "Omit IL-17A"))
enr_mw <- enr[enr$model %in% c("Matched", "Wrong ligand"), ]
enr_mw$model <- factor(ifelse(enr_mw$model == "Matched", "PICN", "Wrong ligand"), levels = c("PICN", "Wrong ligand"))
sc_m <- aggregate(sign_top20 ~ arm + model, enr_mw, mean)
sc_m$y_lbl <- ifelse(sc_m$model == "PICN", ifelse(sc_m$arm == "Omit IL-13", 98.0, 79.0), 41.0)

p_e <- ggplot(enr_mw, aes(x = arm, y = sign_top20 * 100, fill = model)) +
  geom_hline(yintercept = 50, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_violin(position = position_dodge(width = 0.64), width = 0.56, colour = NA, alpha = 0.45, trim = FALSE) +
  geom_point(aes(colour = model), position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.64),
             size = 1.05, shape = 16, alpha = 0.85) +
  stat_summary(aes(group = model), fun = median, geom = "point", position = position_dodge(width = 0.64),
               shape = 21, size = 1.75, fill = white, colour = ink, stroke = 0.42) +
  geom_text(data = sc_m, aes(y = y_lbl, label = sprintf("%.1f%%", sign_top20 * 100)),
            position = position_dodge(width = 0.64), size = 1.85, family = "Arial", colour = ink) +
  scale_fill_manual(values = c("PICN" = f1_blue, "Wrong ligand" = g_md)) +
  scale_colour_manual(values = c("PICN" = "#3B7AB8", "Wrong ligand" = g_dk)) +
  coord_cartesian(ylim = c(37, 108)) +
  labs(title = "Directional concordance", x = NULL, y = "Sign agreement (top 20%, %)", fill = NULL, colour = NULL) +
  theme_nature(base_size = 6.5) +
  theme(legend.position = c(0.75, 0.90))

# --- Panel f: Borderless Violin + Jitter for Per-Donor Correlation ---
enr_m <- enr[enr$model == "Matched", ]
cor_l <- rbind(
  data.frame(arm = enr_m$arm, metric = "Pearson r",    val = enr_m$pearson_r),
  data.frame(arm = enr_m$arm, metric = "Spearman \u03c1", val = enr_m$spearman_rho)
)
cor_l$metric <- factor(cor_l$metric, levels = c("Pearson r", "Spearman \u03c1"))
cm <- aggregate(val ~ arm + metric, cor_l, median)
cm$y_lbl <- ifelse(cm$arm == "Omit IL-13",
                   ifelse(cm$metric == "Pearson r", 0.89, 0.70),
                   ifelse(cm$metric == "Pearson r", 0.59, 0.39))

p_f <- ggplot(cor_l, aes(x = arm, y = val, fill = metric)) +
  geom_hline(yintercept = 0, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_violin(position = position_dodge(width = 0.64), width = 0.56, colour = NA, alpha = 0.45, trim = FALSE) +
  geom_point(aes(colour = metric), position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.64),
             size = 1.05, shape = 16, alpha = 0.85) +
  stat_summary(aes(group = metric), fun = median, geom = "point", position = position_dodge(width = 0.64),
               shape = 21, size = 1.75, fill = white, colour = ink, stroke = 0.42) +
  geom_text(data = cm, aes(y = y_lbl, label = sprintf("%.2f", val)),
            position = position_dodge(width = 0.64), size = 1.85, family = "Arial", colour = ink) +
  scale_fill_manual(values = c("Pearson r" = f1_blue, "Spearman \u03c1" = f1_coral)) +
  scale_colour_manual(values = c("Pearson r" = "#3B7AB8", "Spearman \u03c1" = "#D9604B")) +
  coord_cartesian(ylim = c(-0.08, 1.05)) +
  labs(title = "Donor-level correlation", x = NULL, y = "Correlation (4,470 genes)", fill = NULL, colour = NULL) +
  theme_nature(base_size = 6.5) +
  theme(legend.position = c(0.75, 0.90))

# --- Row 4 NEW Panel g: Top-12 Hallmark Genes Predicted vs Observed Dumbbell (REAL HGNC genes!) ---
hm13_ref <- hm13_all[hm13_all$unit == "Reference", c("gene", "value")]
hm13_obs <- aggregate(value ~ gene, hm13_all[hm13_all$unit != "Reference", ], mean)
db_df <- merge(hm13_ref, hm13_obs, by = "gene", suffixes = c("_pred", "_obs"))
db_df <- db_df[order(abs(db_df$value_obs), decreasing = TRUE)[1:12], ]
db_df <- db_df[order(db_df$value_obs), ]
db_df$gene_f <- factor(db_df$gene, levels = db_df$gene)

p_g <- ggplot(db_df, aes(y = gene_f)) +
  geom_vline(xintercept = 0, colour = g_dk, linetype = "dashed", linewidth = 0.36) +
  geom_segment(aes(x = value_pred, xend = value_obs, yend = gene_f), colour = g_md, linewidth = 0.70) +
  geom_point(aes(x = value_pred, colour = "Predicted"), size = 2.0) +
  geom_point(aes(x = value_obs,  colour = "Observed"),  size = 2.0) +
  scale_colour_manual(values = c("Predicted" = f1_blue, "Observed" = f1_coral), name = NULL) +
  labs(title = "Hallmark IL-13 genes", x = expression("Mean " * Delta * log[2] * "FC"), y = NULL) +
  theme_nature(base_size = 6.5) +
  theme(axis.text.y = element_text(size = 5.3, colour = ink),
        legend.position = c(0.76, 0.20))

# --- Row 4 NEW Panel h: Empirical Cumulative Gene Error Distribution (ECDF, 4,470 genes!) ---
ecdf_df <- rbind(
  data.frame(arm = sc$arm, mode = "PICN", err = abs(sc$observed - sc$predicted)),
  data.frame(arm = sc$arm, mode = "Zero", err = abs(sc$observed))
)
ecdf_df$grp <- paste0(ifelse(ecdf_df$arm == "Omit IL-13", "IL-13 ", "IL-17A "), ecdf_df$mode)
ecdf_df$grp <- factor(ecdf_df$grp, levels = c("IL-13 PICN", "IL-13 Zero", "IL-17A PICN", "IL-17A Zero"))

p_h <- ggplot(ecdf_df, aes(x = err, colour = grp, linetype = grp)) +
  stat_ecdf(linewidth = 0.72, pad = FALSE) +
  scale_colour_manual(values = c("IL-13 PICN" = f1_blue, "IL-13 Zero" = f1_sky,
                                 "IL-17A PICN" = f1_coral, "IL-17A Zero" = f1_peach), name = NULL) +
  scale_linetype_manual(values = c("IL-13 PICN" = "solid", "IL-13 Zero" = "dashed",
                                   "IL-17A PICN" = "solid", "IL-17A Zero" = "dashed"), name = NULL) +
  coord_cartesian(xlim = c(0, 0.55), ylim = c(0, 1.02)) +
  labs(title = "Gene error ECDF (4,470)", x = expression("Absolute error |" * hat(y) * " \u2212 y|"), y = "Cumulative fraction") +
  theme_nature(base_size = 6.5) +
  theme(legend.position = c(0.73, 0.30))

# --- Row 4 NEW Panel i: Paired 22-Donor Slopegraph (Zero MSE -> PICN MSE, 22/22 improved!) ---
err_b <- aggregate(cbind(zero, real) ~ donor, err[err$direction %in% c("omit_IL13", "omit_IL17A"), ], mean)
slp_df <- rbind(
  data.frame(donor = err_b$donor, state = "Zero", mse = err_b$zero),
  data.frame(donor = err_b$donor, state = "PICN", mse = err_b$real)
)
slp_df$state <- factor(slp_df$state, levels = c("Zero", "PICN"))
slp_m <- aggregate(mse ~ state, slp_df, mean)

p_i <- ggplot(slp_df, aes(x = state, y = mse)) +
  geom_line(aes(group = donor), colour = f1_sky, linewidth = 0.42, alpha = 0.85) +
  geom_point(aes(colour = state), size = 1.65, alpha = 0.85) +
  geom_line(data = slp_m, aes(group = 1), colour = ink, linewidth = 0.85) +
  geom_point(data = slp_m, colour = ink, fill = white, shape = 21, size = 2.2, stroke = 0.6) +
  scale_colour_manual(values = c("Zero" = f1_coral, "PICN" = f1_blue)) +
  scale_x_discrete(expand = expansion(add = 0.35)) +
  labs(title = "Paired donor MSE (22/22)", x = NULL, y = "Donor mean MSE") +
  theme_nature(base_size = 6.5)

savefig(1, 224, function() {
  rect_g(0, 0, width_mm, H, fill = white, stroke = NA)

  # Row 1 (y: 3..49, h=46mm): Embedded user-generated Figure 1a artwork!
  pushViewport(viewport(x = mm(92.0), y = mm(H - 25.5), width = mm(179.0), height = mm(44.5)))
  grid.raster(img1a, interpolate = TRUE)
  popViewport()

  # Row 2 (y: 52..108, h=56mm): Borderless 23x23 heatmaps + 2D density contour scatter
  plotat(2.5,   53.0, 59.5, 54.5, p_b1)
  plotat(62.2,  53.0, 62.5, 54.5, p_b2)
  plotat(127.0, 53.0, 55.0, 54.5, p_c)

  # Row 3 (y: 111..164, h=53mm): Borderless violins + jitter (d, e, f)
  plotat(2.5,   112.0, 58.0, 51.0, p_d)
  plotat(63.0,  112.0, 58.5, 51.0, p_e)
  plotat(124.0, 112.0, 58.0, 51.0, p_f)

  # Row 4 (y: 167..222, h=55mm): Hallmark dumbbell g + ECDF h + Paired donor slopegraph i
  plotat(2.5,   168.5, 62.0, 53.0, p_g)
  plotat(66.5,  168.5, 58.0, 53.0, p_h)
  plotat(126.5, 168.5, 55.5, 53.0, p_i)

  plab(1.5,   1.8,   "a")
  plab(1.5,   51.2,  "b")
  plab(125.8, 51.2,  "c")
  plab(1.5,   110.2, "d")
  plab(62.0,  110.2, "e")
  plab(123.0, 110.2, "f")
  plab(1.5,   166.8, "g")
  plab(65.5,  166.8, "h")
  plab(125.5, 166.8, "i")
})
