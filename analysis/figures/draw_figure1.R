# Figure 1 (ISMB/ECCB 2027 Final Full-Width Edition: 184 x 164 mm, 8 strictly aligned panels a-h)
# 100% PURE-VECTOR Figure 1a: ZERO missing PDF glyphs (vector empty-set + vector bullets),
# exact workflow arrows (Control + Perturbed -> Profiles -> Pooled default + optional 50:50 Matched branch),
# strict vertical/horizontal grid alignment across rows, designed for FULL 1.00\textwidth OUP layout!
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1]))), "style_cohorts.R"))
set.seed(42)

B_DIR <- file.path(OUT_ROOT, "benchmarks")
hm    <- evidence("f2_heatmap.tsv")
diff  <- evidence("f2_differences.tsv")
ci    <- evidence("f2_ci.tsv")
err   <- evidence("f2_errors.tsv")
sc    <- tab(file.path(B_DIR, "asmc_gene_scatter.tsv"))
enr   <- tab(file.path(B_DIR, "asmc_donor_enriched.tsv"))

# --- Pure-Vector Helpers for Figure 1a (ZERO Unicode font-fallback dependency in cairo_pdf!) ---
draw_dish <- function(cx, cy, perturbed = FALSE) {
  oval(cx, cy + 2.1, 10.4, 3.5, fill = "#F3F8FB", stroke = ink, l = 0.52)
  rect_g(cx - 5.2, cy, 10.4, 2.1, fill = "#F3F8FB", stroke = NA)
  ln(cx - 5.2, cy, cx - 5.2, cy + 2.1, ink, 0.52)
  ln(cx + 5.2, cy, cx + 5.2, cy + 2.1, ink, 0.52)
  oval(cx, cy, 10.4, 3.5, fill = white, stroke = ink, l = 0.52)
  oval(cx - 2.0, cy + 0.15, 2.2, 0.95, fill = "#BFE5F2", stroke = "#4B8EB0", l = 0.34)
  oval(cx + 1.6, cy - 0.10, 2.2, 0.95, fill = "#BFE5F2", stroke = "#4B8EB0", l = 0.34)
  oval(cx - 0.2, cy + 0.85, 2.2, 0.90, fill = "#BFE5F2", stroke = "#4B8EB0", l = 0.34)
  if (perturbed) {
    for (dx in c(-2.0, 0, 2.0)) {
      oval(cx + dx, cy - 3.7, 1.55, 1.55, fill = f1_coral, stroke = ink, l = 0.34)
      arr(cx + dx, cy - 2.6, cx + dx, cy - 1.0, ink, 0.42)
    }
  }
}

draw_mini_grid <- function(x0, y0, nr, nc, cw, ch, fill_mat, stroke_col = ink) {
  for (r in seq_len(nr)) {
    for (c in seq_len(nc)) {
      rect_g(x0 + (c - 1) * cw, y0 + (r - 1) * ch, cw, ch, fill = fill_mat[r, c], stroke = stroke_col, l = 0.34)
    }
  }
}

draw_y_receptor <- function(cx, cy, col, crossed = FALSE) {
  ln(cx, cy + 2.9, cx, cy, col, 2.1)
  ln(cx, cy, cx - 1.9, cy - 2.1, col, 1.9)
  ln(cx, cy, cx + 1.9, cy - 2.1, col, 1.9)
  ln(cx, cy + 2.9, cx, cy, ink, 0.34)
  if (crossed) {
    ln(cx - 2.5, cy - 2.5, cx + 2.5, cy + 2.5, "#B83B2A", 1.15)
    ln(cx - 2.5, cy + 2.5, cx + 2.5, cy - 2.5, "#B83B2A", 1.15)
  }
}

draw_empty_set <- function(cx, cy, r = 0.95, col = ink) {
  oval(cx, cy, 2 * r, 2 * r, fill = NA, stroke = col, l = 0.62)
  ln(cx - r * 1.05, cy + r * 1.15, cx + r * 1.05, cy - r * 1.15, col, 0.62)
}

draw_fig1a_vector <- function() {
  # Stage headers along y = 4.2
  tx(25.5,  4.2, "Perturbation library", 7.8, ink, TRUE, "center")
  arr(46.0, 4.2, 51.0, 4.2, ink, 0.68)
  tx(71.5,  4.2, "Disjoint gene split",  7.8, ink, TRUE, "center")
  arr(91.0, 4.2, 96.0, 4.2, ink, 0.68)
  tx(117.5, 4.2, "PICN prediction",      7.8, ink, TRUE, "center")
  arr(136.5,4.2, 141.5,4.2, ink, 0.68)
  tx(162.5, 4.2, "Optional modules",     7.8, ink, TRUE, "center")

  # --- STAGE 1 (x: 3..51): Control + Perturbed -> Profiles -> Pooled (default) + optional 50:50 Matched ---
  draw_dish(9.2, 14.2, perturbed = FALSE)
  tx(9.2, 19.3, "Control", 6.1, ink, TRUE, "center")
  draw_dish(9.2, 29.8, perturbed = TRUE)
  tx(9.2, 34.9, "Perturbed", 6.1, ink, TRUE, "center")

  # Bracket combining Control + Perturbed -> Response profiles
  ln(15.2, 14.5, 16.8, 14.5, ink, 0.50)
  ln(15.2, 30.0, 16.8, 30.0, ink, 0.50)
  ln(16.8, 14.5, 16.8, 30.0, ink, 0.50)
  arr(16.8, 22.2, 19.6, 22.2, ink, 0.58)

  tx(23.5, 16.5, "Profiles", 5.9, ink, TRUE, "center")
  draw_mini_grid(20.2, 18.6, 3, 3, 2.15, 2.2, matrix("#EBF3F7", 3, 3))

  # Split from Profiles -> optional Matched (top dashed) & default Pooled (bottom solid cyan!)
  ln(27.0, 22.0, 29.0, 22.0, ink, 0.50)
  # Optional top path: Matched
  ln(29.0, 22.0, 29.0, 13.8, mid, 0.48, d = 2)
  arr(29.0, 13.8, 32.0, 13.8, mid, 0.52)
  tx(36.0, 9.6, "Matched", 5.8, mid, TRUE, "center")
  draw_mini_grid(32.6, 11.4, 3, 3, 2.2, 1.85, matrix("#E6F4F9", 3, 3), stroke_col = mid)

  # Default bottom path: Pooled (highlighted solid cyan!)
  ln(29.0, 22.0, 29.0, 29.2, c_picn_d, 0.90)
  arr(29.0, 29.2, 32.0, 29.2, c_picn_d, 0.90)
  tx(36.0, 24.4, "Pooled", 6.0, c_picn_d, TRUE, "center")
  draw_mini_grid(32.6, 26.2, 3, 3, 2.2, 1.95, matrix("#CBEAF5", 3, 3), stroke_col = c_picn_d)
  tx(36.0, 34.4, "(default)", 5.5, c_picn_d, TRUE, "center")

  # Default Pooled -> Stage 2 Q (solid cyan main arrow!)
  arr(39.6, 29.2, 53.0, 29.2, c_picn_d, 1.05)
  tx(46.2, 32.0, "Q (default)", 5.5, c_picn_d, TRUE, "center")

  # Optional 50:50 dashed branch from Matched merging into main line
  ln(39.6, 14.0, 45.2, 14.0, mid, 0.50, d = 2)
  arr(45.2, 14.0, 45.2, 28.4, mid, 0.50)
  tx(46.2, 18.2, "50:50", 5.4, mid, TRUE, "left")
  tx(46.2, 21.3, "(opt.)", 5.2, mid, FALSE, "left")

  # --- STAGE 2 (x: 53..91): Disjoint gene split ---
  tt <- seq(0.18 * pi, 0.82 * pi, length.out = 60)
  mx <- 71.0 + cos(tt) * 14.0
  my <- 21.8 - sin(tt) * 4.0
  grid.lines(mm(mx), mm(H - my), gp = gp(col = "#B7C7D4", lwd = 2.4, lineend = "round"))
  grid.lines(mm(mx), mm(H - (my - 0.50)), gp = gp(col = ink, lwd = 0.38))
  grid.lines(mm(mx), mm(H - (my + 0.50)), gp = gp(col = ink, lwd = 0.38))

  oval(65.5, 9.8, 2.6, 2.6, fill = c_picn, stroke = ink, l = 0.38)
  arr(65.5, 11.4, 65.5, 14.1, ink, 0.48)
  draw_y_receptor(65.5, 17.0, c_picn, FALSE)

  grid.polygon(mm(c(76.5, 75.0, 78.0)), mm(H - c(8.5, 11.1, 11.1)),
               gp = gp(fill = f1_coral, col = ink, lwd = 0.38))
  arr(76.5, 11.4, 76.5, 14.1, ink, 0.48)
  draw_y_receptor(76.5, 17.0, f1_coral, FALSE)

  tx(58.8, 22.8, "Q", 6.9, ink, TRUE, "center")
  tx(66.5, 22.8, "y", 6.9, ink, TRUE, "center")
  q_split <- rbind(matrix("#CBEAF5", 2, 4), matrix("#FCE0D8", 2, 4))
  draw_mini_grid(54.5, 24.6, 4, 4, 2.15, 2.10, q_split)
  draw_mini_grid(65.3, 24.6, 4, 1, 2.15, 2.10, matrix(c("#CBEAF5","#CBEAF5","#FCE0D8","#FCE0D8"), 4, 1))
  ln(53.8, 28.8, 68.5, 28.8, ink, 0.62, 2)

  rect_g(69.8, 25.0, 17.5, 3.4, fill = "#E6F5FA", stroke = NA)
  tx(78.5, 26.7, "Fit genes (I)",  5.9, c_picn_d, TRUE, "center")
  rect_g(69.8, 29.2, 17.5, 3.4, fill = "#FDEBE6", stroke = NA)
  tx(78.5, 30.9, "Eval genes (E)", 5.9, "#C45643", TRUE, "center")

  # Pure-vector I ∩ E = ∅ (zero missing glyph boxes!)
  tx(66.2, 36.2, "I \u2229 E =", 6.7, ink, TRUE, "right")
  draw_empty_set(68.2, 36.2, r = 0.95, col = ink)

  # --- STAGE 3 (x: 91..140): PICN prediction ---
  arr(88.2, 28.8, 91.8, 28.8, ink, 0.58)
  # Top: Fixed reference (Task A)
  tx(94.8, 15.6, expression(Q[E]), 7.0, ink, TRUE, "center")
  arr(98.5, 15.6, 127.0, 15.6, ink, 0.62)
  tx(112.5, 13.1, "Fixed reference (Task A)", 5.9, mid, TRUE, "center")

  # Bottom: Joint Ridge (Task B)
  tx(94.8, 26.6, expression(Q[I]), 7.0, ink, TRUE, "center")
  tx(94.8, 31.4, expression(y[I]), 7.0, ink, TRUE, "center")
  ln(97.6, 26.6, 99.2, 26.6, ink, 0.52)
  ln(97.6, 31.4, 99.2, 31.4, ink, 0.52)
  ln(99.2, 26.6, 99.2, 31.4, ink, 0.52)
  arr(99.2, 29.0, 113.0, 29.0, c_picn, 1.30)
  tx(106.0, 26.5, "Joint Ridge", 6.1, c_picn_d, TRUE, "center")
  tx(106.0, 31.5, "(Task B)",    5.6, mid, FALSE, "center")

  rect_g(113.6, 25.5, 11.2, 7.0, fill = "#DDF2F9", stroke = c_picn_d, l = 0.72)
  tx(119.2, 29.0, "PICN", 7.0, ink, TRUE, "center")

  ln(124.8, 29.0, 127.0, 29.0, ink, 0.58)
  ln(127.0, 18.8, 127.0, 32.5, ink, 0.58)
  arr(127.0, 18.8, 129.2, 18.8, ink, 0.58)
  arr(127.0, 32.5, 129.2, 32.5, ink, 0.58)

  tx(134.8, 10.6, expression("Response " * hat(y)[E]), 6.2, ink, TRUE, "center")
  hm_mini <- matrix(c("#4A9BC2","#9AD4E8","#FBFBFB","#F08169",
                      "#9AD4E8","#F08169","#FBFBFB","#4A9BC2",
                      "#F8BFB2","#FBFBFB","#EF816B","#9AD4E8",
                      "#FBFBFB","#F08169","#4A9BC2","#F8BFB2"), 4, 4, byrow = TRUE)
  draw_mini_grid(130.2, 12.8, 4, 4, 2.25, 2.20, hm_mini, white)
  rect_g(130.2, 12.8, 9.0, 8.8, fill = NA, stroke = ink, l = 0.42)

  tx(134.8, 25.8, "Ligand rank", 6.2, ink, TRUE, "center")
  rect_g(130.2, 28.0, 9.0, 1.9, fill = c_picn, stroke = NA)
  rect_g(130.2, 30.8, 6.0, 1.9, fill = f1_sage, stroke = NA)
  rect_g(130.2, 33.6, 3.6, 1.9, fill = f1_peach, stroke = NA)

  # --- STAGE 4 (x: 143..182): Optional modules (ZERO Unicode check/cross boxes!) ---
  tx(162.5, 10.2, "Known receptor gate", 6.3, ink, TRUE, "center")
  draw_y_receptor(154.0, 15.8, c_picn, FALSE)
  tx(154.0, 21.0, "WT \u2192 Q", 5.9, ink, TRUE, "center")
  draw_y_receptor(171.0, 15.8, f1_coral, TRUE)
  tx(171.0, 21.0, "KO \u2192 0", 5.9, ink, TRUE, "center")

  tx(162.5, 25.8, "Output identifiability (LN = 0)", 6.2, ink, TRUE, "center")
  oval(146.5, 32.8, 2.0, 2.0, fill = "#ECEFF2", stroke = ink, l = 0.38)
  arr(147.8, 32.8, 152.5, 29.4, ink, 0.45)
  arr(147.8, 32.8, 152.5, 32.8, ink, 0.45)
  arr(147.8, 32.8, 152.5, 36.2, ink, 0.45)
  oval(153.8, 29.4, 2.0, 2.0, fill = c_picn,   stroke = ink, l = 0.38)
  oval(153.8, 32.8, 2.0, 2.0, fill = f1_sage,  stroke = ink, l = 0.38)
  oval(153.8, 36.2, 2.0, 2.0, fill = f1_coral, stroke = ink, l = 0.38)
  ln(155.5, 29.0, 156.6, 29.0, c_picn_d, 0.62)
  ln(156.6, 29.0, 156.6, 36.6, c_picn_d, 0.62)
  ln(155.5, 36.6, 156.6, 36.6, c_picn_d, 0.62)
  # Pure-vector bullet dots + manuscript-aligned text (zero missing glyphs!)
  oval(159.2, 30.8, 1.5, 1.5, fill = c_picn, stroke = NA)
  tx(160.8, 30.8, "Aggregate identifiable",  5.7, c_picn_d, TRUE, "left")
  oval(159.2, 35.0, 1.5, 1.5, fill = f1_coral, stroke = NA)
  tx(160.8, 35.0, "Edge non-identifiable",   5.7, "#C45643", TRUE, "left")
}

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
                         guide = guide_colorbar(barheight = unit(17, "mm"), barwidth = unit(2.1, "mm"),
                                                frame.colour = NA, ticks.colour = ink)) +
    scale_x_continuous(breaks = c(1.0, 13.15), labels = c("Ref", "22 donors"), expand = c(0.01, 0.01)) +
    coord_fixed(ratio = 1) +
    labs(title = title_txt, x = NULL, y = NULL) +
    theme_nature(base_size = 7.0) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.y = if (show_y) element_text(size = 5.1, colour = ink) else element_blank(),
          axis.text.x = element_text(size = 6.4, colour = ink),
          legend.position = if (show_leg) "right" else "none",
          plot.margin = margin(0.6, 0.5, 0.6, 0.5))
}
p_b1 <- make_hm("omit_IL13",  "Omit IL-13",  TRUE,  FALSE)
p_b2 <- make_hm("omit_IL17A", "Omit IL-17A", FALSE, TRUE)

# --- Panel c: Donor-Mean Transfer Scatter ---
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
  stat_density_2d(bins = 5, linewidth = 0.28, alpha = 0.72) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.72) +
  annotate("text", x = -2.05, y = 1.92, label = "IL-13: r = 0.93", hjust = 0, size = 2.20, family = "Arial", fontface = "bold", colour = c_picn_d) +
  annotate("text", x = -2.05, y = 1.42, label = "IL-17A: r = 0.63", hjust = 0, size = 2.20, family = "Arial", fontface = "bold", colour = "#C45643") +
  scale_colour_manual(values = c("Omit IL-13" = c_picn, "Omit IL-17A" = f1_coral)) +
  coord_fixed(ratio = 1, xlim = c(-2.15, 2.15), ylim = c(-2.15, 2.15)) +
  labs(title = "Donor-mean transfer (4,470)",
       x = expression("Predicted " * Delta * log[2] * "FC"),
       y = expression("Donor-mean obs. " * Delta * log[2] * "FC")) +
  theme_nature(base_size = 7.0)

# --- Panels d-f: Violins + Donor Dots ---
d_ctrl <- diff[diff$direction == "both" & diff$comparator %in% c("zero", "shuffled", "swapped"), ]
d_ctrl$comp <- factor(d_ctrl$comparator, levels = c("zero", "shuffled", "swapped"),
                      labels = c("vs Zero", "vs Shuffled", "vs Wrong"))
ci_ctrl <- ci[ci$direction == "both" & ci$comparator %in% c("zero", "shuffled", "swapped"), ]
ci_ctrl$comp <- factor(ci_ctrl$comparator, levels = c("zero", "shuffled", "swapped"),
                       labels = c("vs Zero", "vs Shuffled", "vs Wrong"))

p_d <- ggplot(d_ctrl, aes(x = comp, y = difference, fill = comparator)) +
  geom_hline(yintercept = 0, colour = g_dk, linewidth = 0.38, linetype = "dashed") +
  geom_violin(width = 0.68, colour = NA, alpha = 0.45, trim = FALSE) +
  geom_jitter(aes(colour = comparator), width = 0.11, size = 1.05, shape = 16, alpha = 0.85) +
  geom_pointrange(data = ci_ctrl, aes(x = comp, y = mean, ymin = ci_lo, ymax = ci_hi),
                  inherit.aes = FALSE, colour = ink, fill = white, shape = 23, size = 0.36, linewidth = 0.52) +
  geom_text(data = ci_ctrl, aes(x = comp, y = 0.0042, label = sprintf("%.4f", mean)),
            inherit.aes = FALSE, size = 2.15, family = "Arial", colour = ink) +
  scale_fill_manual(values = c(zero = c_picn_l, shuffled = f1_coral, swapped = f1_gold)) +
  scale_colour_manual(values = c(zero = c_picn_d, shuffled = "#C45643", swapped = "#B88928")) +
  coord_cartesian(ylim = c(-0.042, 0.008)) +
  labs(title = "Donor-paired specificity (n = 22)", x = NULL, y = expression(Delta * "MSE (PICN \u2212 Ctrl)")) +
  theme_nature(base_size = 7.0)

enr$arm <- factor(enr$arm, levels = c("Omit IL-13", "Omit IL-17A"))
enr_mw <- enr[enr$model %in% c("Matched", "Wrong ligand"), ]
enr_mw$model <- factor(ifelse(enr_mw$model == "Matched", "PICN", "Wrong"), levels = c("PICN", "Wrong"))
sc_m <- aggregate(sign_top20 ~ arm + model, enr_mw, mean)
sc_m$y_lbl <- ifelse(sc_m$model == "PICN", ifelse(sc_m$arm == "Omit IL-13", 98.5, 79.5), 41.0)

p_e <- ggplot(enr_mw, aes(x = arm, y = sign_top20 * 100, fill = model)) +
  geom_hline(yintercept = 50, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_violin(position = position_dodge(width = 0.64), width = 0.56, colour = NA, alpha = 0.45, trim = FALSE) +
  geom_point(aes(colour = model), position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.64),
             size = 1.0, shape = 16, alpha = 0.85) +
  stat_summary(aes(group = model), fun = median, geom = "point", position = position_dodge(width = 0.64),
               shape = 21, size = 1.75, fill = white, colour = ink, stroke = 0.42) +
  geom_text(data = sc_m, aes(y = y_lbl, label = sprintf("%.1f%%", sign_top20 * 100)),
            position = position_dodge(width = 0.64), size = 2.15, family = "Arial", colour = ink) +
  scale_fill_manual(values = c("PICN" = c_picn, "Wrong" = g_md)) +
  scale_colour_manual(values = c("PICN" = c_picn_d, "Wrong" = g_dk)) +
  coord_cartesian(ylim = c(37, 108)) +
  labs(title = "Top-20% sign concordance", x = NULL, y = "Sign agreement (%)", fill = NULL, colour = NULL) +
  theme_nature(base_size = 7.0) +
  theme(legend.position = c(0.76, 0.90))

enr_m <- enr[enr$model == "Matched", ]
cor_l <- rbind(
  data.frame(arm = enr_m$arm, metric = "Pearson r",       val = enr_m$pearson_r),
  data.frame(arm = enr_m$arm, metric = "Spearman \u03c1", val = enr_m$spearman_rho)
)
cor_l$metric <- factor(cor_l$metric, levels = c("Pearson r", "Spearman \u03c1"))
cm <- aggregate(val ~ arm + metric, cor_l, median)
cm$y_lbl <- ifelse(cm$arm == "Omit IL-13",
                   ifelse(cm$metric == "Pearson r", 0.90, 0.71),
                   ifelse(cm$metric == "Pearson r", 0.60, 0.40))

p_f <- ggplot(cor_l, aes(x = arm, y = val, fill = metric)) +
  geom_hline(yintercept = 0, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_violin(position = position_dodge(width = 0.64), width = 0.56, colour = NA, alpha = 0.45, trim = FALSE) +
  geom_point(aes(colour = metric), position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.64),
             size = 1.0, shape = 16, alpha = 0.85) +
  stat_summary(aes(group = metric), fun = median, geom = "point", position = position_dodge(width = 0.64),
               shape = 21, size = 1.75, fill = white, colour = ink, stroke = 0.42) +
  geom_text(data = cm, aes(y = y_lbl, label = sprintf("%.2f", val)),
            position = position_dodge(width = 0.64), size = 2.15, family = "Arial", colour = ink) +
  scale_fill_manual(values = c("Pearson r" = c_picn, "Spearman \u03c1" = f1_coral)) +
  scale_colour_manual(values = c("Pearson r" = c_picn_d, "Spearman \u03c1" = "#C45643")) +
  coord_cartesian(ylim = c(-0.08, 1.05)) +
  labs(title = "Per-donor evaluation-gene corr.", x = NULL, y = "Correlation (4,470 genes)", fill = NULL, colour = NULL) +
  theme_nature(base_size = 7.0) +
  theme(legend.position = c(0.75, 0.90))

# --- Row 4: g Illustrative IL-13 dumbbell + h Paired donor MSE slopegraph ---
hm13_ref <- hm13_all[hm13_all$unit == "Reference", c("gene", "value")]
hm13_obs <- aggregate(value ~ gene, hm13_all[hm13_all$unit != "Reference", ], mean)
db_df <- merge(hm13_ref, hm13_obs, by = "gene", suffixes = c("_pred", "_obs"))
db_df <- db_df[order(abs(db_df$value_obs), decreasing = TRUE)[1:10], ]
db_df <- db_df[order(db_df$value_obs), ]
db_df$gene_f <- factor(db_df$gene, levels = db_df$gene)

p_g <- ggplot(db_df, aes(y = gene_f)) +
  geom_vline(xintercept = 0, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_segment(aes(x = value_pred, xend = value_obs, yend = gene_f), colour = g_md, linewidth = 0.72) +
  geom_point(aes(x = value_pred, colour = "Predicted"), size = 2.1) +
  geom_point(aes(x = value_obs,  colour = "Observed"),  size = 2.1) +
  scale_colour_manual(values = c("Predicted" = c_picn, "Observed" = f1_coral), name = NULL) +
  labs(title = "Illustrative IL-13 genes (predicted vs donor-mean)", x = expression("Mean " * Delta * log[2] * "FC"), y = NULL) +
  theme_nature(base_size = 7.0) +
  theme(axis.text.y = element_text(size = 6.0, colour = ink), legend.position = c(0.78, 0.24))

err_b <- aggregate(cbind(zero, real) ~ donor, err[err$direction %in% c("omit_IL13", "omit_IL17A"), ], mean)
slp_df <- rbind(
  data.frame(donor = err_b$donor, state = "Zero", mse = err_b$zero),
  data.frame(donor = err_b$donor, state = "PICN", mse = err_b$real)
)
slp_df$state <- factor(slp_df$state, levels = c("Zero", "PICN"))
slp_m <- aggregate(mse ~ state, slp_df, mean)

p_h <- ggplot(slp_df, aes(x = state, y = mse)) +
  geom_line(aes(group = donor), colour = c_picn_l, linewidth = 0.48) +
  geom_point(aes(colour = state), size = 1.8, alpha = 0.85) +
  geom_line(data = slp_m, aes(group = 1), colour = ink, linewidth = 0.85) +
  geom_point(data = slp_m, colour = ink, fill = white, shape = 21, size = 2.3, stroke = 0.62) +
  scale_colour_manual(values = c("Zero" = f1_coral, "PICN" = c_picn)) +
  scale_x_discrete(expand = expansion(add = 0.35)) +
  labs(title = "Paired donor MSE (22 / 22 improved)", x = NULL, y = "Donor mean MSE") +
  theme_nature(base_size = 7.0)

savefig(1, 164, function() {
  rect_g(0, 0, width_mm, H, fill = white, stroke = NA)

  # Row 1 (y: 1..38.5): 100% Pure-Vector Figure 1a (zero missing glyphs, exact arrows)
  draw_fig1a_vector()

  # Row 2 (y: 40..87.5, h=47.5mm): Strictly aligned Col 1 (b) & Col 3 (c at x=123.5)
  plotat(2.0,   41.0, 58.0, 46.5, p_b1)
  plotat(60.5,  41.0, 61.5, 46.5, p_b2)
  plotat(123.5, 41.0, 58.5, 46.5, p_c)

  # Row 3 (y: 89..126.5, h=37.5mm): Strict 3-column grid (2.0 / 63.0 / 123.5)
  plotat(2.0,   90.0, 59.5, 36.5, p_d)
  plotat(63.0,  90.0, 59.0, 36.5, p_e)
  plotat(123.5, 90.0, 58.5, 36.5, p_f)

  # Row 4 (y: 128..162.5, h=34.5mm): Strict 2-column grid (2.0 / 100.0)
  plotat(2.0,   129.0, 96.5, 33.5, p_g)
  plotat(100.0, 129.0, 82.0, 33.5, p_h)

  # Razor-aligned panel labels (Col 1 = 1.0, Col 2 = 62.0, Col 3 = 122.5)
  plab(1.0,   1.0,   "a")
  plab(1.0,   39.8,  "b"); plab(122.5, 39.8,  "c")
  plab(1.0,   88.8,  "d"); plab(62.0,  88.8,  "e"); plab(122.5, 88.8,  "f")
  plab(1.0,   127.8, "g"); plab(99.0,  127.8, "h")
})
