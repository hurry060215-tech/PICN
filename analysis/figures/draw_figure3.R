# Figure 3 (4-Row Full-Page Nature Methods Edition: 184 x 226 mm, 11 panels a-k)
# DISTINCT Bright `thisplot` `Pastel`/`Set2` Palette: Luminous Rose-Pink (#F07A9B hero PICN), Periwinkle (#8AAAE8), Turquoise (#66C5CC), Sunny Gold (#F6CF71)!
# ZERO borders on bars/violins/heatmaps/legends! Diverse chart types across 4 compact balanced rows:
# Row 1: a (Cross-cohort transfer lollipop) + b (Combined-arm trade-off scatter) + c (Per-donor waterfall 66/66)
# Row 2: d (Borderless 4x8 square scorecard) + e (Borderless per-arm MSE) + f (Borderless violin+jitter Asthma CV)
# Row 3: g (Paired 66-test Slopegraph Indep -> PICN) + h (Open-pool MSE ECDF across 66 tests) + i (IL-17A True-Ligand Rank Violin across tools!)
# Row 4: j (Transposed horizontal 3x6 borderless native heatmap) + k (Strictly equal-width borderless rank-percentile bars)
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1]))), "style_polished.R"))

B_DIR <- file.path(OUT_ROOT, "benchmarks")
refs  <- reference("reference_units.tsv")
cv    <- reference("context_units.tsv")
op_s  <- tab(file.path(B_DIR, "openpool30_extended_summary.tsv"))
op_u  <- tab(file.path(B_DIR, "openpool30_extended_units.tsv"))
nat_s <- tab(file.path(B_DIR, "native_multicohort_summary.tsv"))
nat_u <- tab(file.path(B_DIR, "native_multicohort_units.tsv"))

m_map <- c(
  Ridge       = "PICN",
  Joint_OLS   = "OLS",
  Full_PICN   = "NNLS+L2",
  LASSO       = "LASSO",
  ElasticNet  = "Elastic Net",
  Indep_Q_sum = "Indep. (NN)",
  Indep_OLS   = "Independent",
  NicheNet_v2 = "NicheNet v2"
)
f3_cols <- c(
  "PICN"        = f3_hero,
  "OLS"         = f3_peri,
  "NNLS+L2"     = f3_aqua,
  "LASSO"       = f3_gold,
  "Elastic Net" = f3_lav,
  "Indep. (NN)" = g_dk,
  "Independent" = g_md,
  "NicheNet v2" = g_lt,
  "CytoSig"     = f3_peri,
  "Lignature"   = g_pale
)

# --- Panel a: Cross-cohort reference transfer lollipop ---
u <- refs[refs$reference %in% c("study_pool", "matched"), ]
u <- reshape(u[c("dataset", "endpoint", "unit", "reference", "mse")],
             direction = "wide", idvar = c("dataset", "endpoint", "unit"), timevar = "reference")
u$delta <- u$mse.study_pool - u$mse.matched
names0 <- c("GSE123603 combined_response", "GSE146374 combined_response",
            "GSE146374 conditional_omission", "GSE46903 paired_IL4", "GSE46903 IL4_increment")
lbl <- c("GSE123603 Comb.", "GSE146374 Comb.", "GSE146374 Omit", "GSE46903 IL-4", "GSE46903 Incr.")
u$y <- match(paste(u$dataset, u$endpoint), rev(names0))
u$j <- u$y + ave(u$y, interaction(u$dataset, u$endpoint),
                 FUN = function(z) if (length(z) == 1) 0 else seq(-0.14, 0.14, length.out = length(z)))
u$regime <- ifelse(u$dataset == "GSE46903", "pool_wins", "matched_wins")
agg_a <- aggregate(delta ~ y + regime, u, mean)
agg_a_max <- aggregate(delta ~ y, u, max)
agg_a_min <- aggregate(delta ~ y, u, min)
agg_a$lbl <- sprintf("%+.3f", agg_a$delta)
agg_a$lbl_x <- ifelse(agg_a$delta >= 0,
                      pmax(agg_a$delta, agg_a_max$delta[match(agg_a$y, agg_a_max$y)]) + 0.015,
                      pmin(agg_a$delta, agg_a_min$delta[match(agg_a$y, agg_a_min$y)]) - 0.015)

p_a <- ggplot(u, aes(delta, j)) +
  geom_hline(yintercept = 2.5, colour = rule_c, linewidth = 0.35, linetype = "11") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = g_dk, linewidth = 0.38) +
  geom_segment(data = agg_a, aes(x = 0, xend = delta, y = y, yend = y, colour = regime), inherit.aes = FALSE, linewidth = 0.80) +
  geom_point(aes(colour = regime), shape = 16, size = 1.2, alpha = 0.65) +
  geom_point(data = agg_a, aes(x = delta, y = y, fill = regime), inherit.aes = FALSE, shape = 23, size = 2.0, colour = ink, stroke = 0.35) +
  geom_text(data = agg_a, aes(x = lbl_x, y = y, label = lbl, hjust = ifelse(delta >= 0, 0, 1)),
            inherit.aes = FALSE, size = 1.80, colour = ink, family = "Arial") +
  scale_colour_manual(values = c(matched_wins = f3_peri, pool_wins = f3_hero)) +
  scale_fill_manual(values = c(matched_wins = f3_peri, pool_wins = f3_hero)) +
  scale_y_continuous(breaks = 1:5, labels = rev(lbl), limits = c(0.45, 5.55)) +
  scale_x_continuous(breaks = c(-0.1, 0, 0.1, 0.2, 0.3), limits = c(-0.15, 0.34)) +
  labs(title = "Cross-cohort transfer", x = expression(Delta * "MSE (Pooled \u2212 In-study)"), y = NULL) +
  theme_nature(base_size = 6.4)

# --- Panel b: Combined-arm trade-off scatter ---
comb_df <- op_s[op_s$arm == "Combined" &
                op_s$method %in% c("Ridge", "Joint_OLS", "Full_PICN", "LASSO", "ElasticNet", "Indep_Q_sum", "Indep_OLS"), ]
comb_df$label <- factor(m_map[comb_df$method],
                        levels = c("PICN", "OLS", "NNLS+L2", "LASSO", "Elastic Net", "Indep. (NN)", "Independent"))
c_off <- list(
  "PICN"        = c(0.0020, -2.1),
  "OLS"         = c(0.0020,  0.5),
  "NNLS+L2"     = c(0.0020,  2.2),
  "LASSO"       = c(0.0020,  0.3),
  "Elastic Net" = c(0.0020, -0.5),
  "Indep. (NN)" = c(-0.0016, 1.5),
  "Independent" = c(-0.0018, -2.4)
)
comb_df$lx <- mapply(function(m, x) x + c_off[[as.character(m)]][1], comb_df$label, comb_df$mean_mse)
comb_df$ly <- mapply(function(m, y) y * 100 + c_off[[as.character(m)]][2], comb_df$label, comb_df$recall_at_k)
comb_df$hj <- ifelse(comb_df$label %in% c("Indep. (NN)", "Independent"), 1, 0)

p_b <- ggplot(comb_df, aes(x = mean_mse, y = recall_at_k * 100, fill = label)) +
  geom_segment(x = comb_df$mean_mse[comb_df$method == "Indep_OLS"],
               y = comb_df$recall_at_k[comb_df$method == "Indep_OLS"] * 100,
               xend = comb_df$mean_mse[comb_df$method == "Ridge"],
               yend = comb_df$recall_at_k[comb_df$method == "Ridge"] * 100,
               inherit.aes = FALSE, colour = f3_hero, linewidth = 0.52, linetype = "dashed",
               arrow = arrow(length = unit(1.25, "mm"), type = "closed")) +
  geom_point(aes(size = ifelse(label == "PICN", 3.1, 2.1)), shape = 21, colour = ink, stroke = 0.30) + scale_size_identity() +
  geom_text(aes(x = lx, y = ly, label = label, hjust = hj, fontface = ifelse(label == "PICN", "bold", "plain")),
            colour = ink, size = 1.80, family = "Arial") +
  scale_fill_manual(values = f3_cols) +
  coord_cartesian(xlim = c(0.025, 0.059), ylim = c(80, 102)) +
  labs(title = "Combined-arm trade-off", x = "Response MSE", y = "Recall@2 (%)") +
  theme_nature(base_size = 6.4)

# --- Panel c: Borderless Per-Donor Waterfall (66/66) ---
u_r <- op_u[op_u$method == "Ridge", c("arm", "donor", "mse")]
u_i <- op_u[op_u$method == "Indep_OLS", c("arm", "donor", "mse")]
wf  <- merge(u_r, u_i, by = c("arm", "donor"), suffixes = c("_picn", "_ind"))
wf$pct <- 100 * (wf$mse_picn - wf$mse_ind) / wf$mse_ind
wf$arm_f <- factor(wf$arm, levels = c("IL13", "IL17", "Combined"), labels = c("IL-13", "IL-17A", "Combined"))
wf <- wf[order(wf$pct), ]
wf$idx <- seq_len(nrow(wf))

p_c <- ggplot(wf, aes(x = idx, y = pct, fill = arm_f)) +
  geom_hline(yintercept = 0, colour = ink, linewidth = 0.38) +
  geom_col(width = 0.84, colour = NA) +
  annotate("text", x = 65, y = -76, label = sprintf("%d / %d (med. %.1f%%)",
                                                    sum(wf$pct < 0), nrow(wf), median(wf$pct)),
           hjust = 1, size = 1.85, family = "Arial", fontface = "bold", colour = "#C84E73") +
  scale_fill_manual(values = c("IL-13" = f3_hero, "IL-17A" = f3_peri, "Combined" = f3_gold), name = NULL) +
  coord_cartesian(ylim = c(-85, 6)) +
  labs(title = "Per-donor error gain (n = 66)", x = "Sorted donor-arm tests", y = expression(Delta * "MSE (%)")) +
  theme_nature(base_size = 6.4) +
  theme(legend.position = c(0.78, 0.36))

# --- Panel d: Borderless Exact-Fit 4x8 Square-Tile Scorecard ---
op_all <- op_s[op_s$arm == "All_3_arms" & op_s$method != "Zero", ]
op_all$label <- factor(m_map[op_all$method],
                       levels = rev(c("PICN", "OLS", "NNLS+L2", "LASSO", "Elastic Net",
                                      "Indep. (NN)", "Independent", "NicheNet v2")))
mets3 <- list(
  list(col = "mean_mse",    lbl = "MSE",    inv = TRUE,  fmt = function(x) sprintf("%.3f", x)),
  list(col = "recall_at_k", lbl = "Recall", inv = FALSE, fmt = function(x) sprintf("%.0f%%", x * 100)),
  list(col = "ap",          lbl = "AP",     inv = FALSE, fmt = function(x) sprintf("%.2f", x)),
  list(col = "auroc",       lbl = "AUC",    inv = FALSE, fmt = function(x) sprintf("%.2f", x))
)
sc3 <- do.call(rbind, lapply(mets3, function(mt) {
  v <- op_all[[mt$col]]; fin <- is.finite(v)
  vv <- if (mt$inv) -v else v
  rng <- range(vv[fin])
  nm <- if (diff(rng) > 1e-12) (vv - rng[1]) / diff(rng) else rep(0.5, length(v))
  data.frame(label = op_all$label, metric = mt$lbl, norm = ifelse(fin, nm, NA_real_),
             txt = ifelse(fin, mt$fmt(v), "\u2014"), stringsAsFactors = FALSE)
}))
sc3$metric <- factor(sc3$metric, levels = c("MSE", "Recall", "AP", "AUC"))
p_d <- plot_nature_scorecard(sc3, pal_f3_sq, "30-pool scorecard", hero_label = "PICN", hero_col = "#D45379")

# --- Panel e: Borderless Equal-Width Per-Arm Open-Pool MSE ---
arm_df <- op_s[op_s$arm %in% c("IL13", "IL17", "Combined") &
               op_s$method %in% c("Ridge", "Joint_OLS", "Full_PICN", "LASSO", "Indep_OLS"), ]
arm_df$label <- factor(m_map[arm_df$method], levels = c("PICN", "OLS", "NNLS+L2", "LASSO", "Independent"))
arm_df$arm_f <- factor(arm_df$arm, levels = c("IL13", "IL17", "Combined"), labels = c("IL-13", "IL-17A", "Combined"))

p_e <- ggplot(arm_df, aes(x = arm_f, y = mean_mse, fill = label)) +
  geom_col(position = position_dodge(width = 0.78, preserve = "single"), width = 0.66, colour = NA) +
  geom_errorbar(aes(ymin = lo_mse, ymax = hi_mse),
                position = position_dodge(width = 0.78, preserve = "single"), width = 0.22, linewidth = 0.26, colour = ink) +
  scale_fill_manual(values = f3_cols[c("PICN", "OLS", "NNLS+L2", "LASSO", "Independent")], name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.04)), limits = c(0, 0.140)) +
  labs(title = "Open-pool MSE by arm", x = NULL, y = "Mean response MSE") +
  theme_nature(base_size = 6.4) +
  theme(legend.position = c(0.58, 0.88), legend.direction = "horizontal") +
  guides(fill = guide_legend(nrow = 2))

# --- Panel f: Borderless Violin + Paired Donor Hairlines Asthma CV ---
cschemes <- c("pooled", "matched", "half")
train <- cv[cv$split == "training_CV", ]
base_cv <- train[train$scheme == "pooled", c("donor", "mse")]
train$delta <- train$mse - base_cv$mse[match(train$donor, base_cv$donor)]
train$x0 <- match(train$scheme, cschemes)
train$x  <- train$x0 + unit_offset(train$donor, 0.12)
agg_f <- aggregate(delta ~ scheme + x0, train, mean)
agg_f$lbl <- c("Ref", sprintf("%+.4f", agg_f$delta[2]), sprintf("%+.4f", agg_f$delta[3]))

p_f <- ggplot(train, aes(x, delta)) +
  geom_hline(yintercept = 0, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_line(aes(group = donor), colour = g_pale, linewidth = 0.22) +
  geom_violin(aes(x = x0, fill = scheme, group = scheme), width = 0.56, colour = NA, alpha = 0.42, trim = TRUE) +
  geom_point(aes(colour = scheme), shape = 16, size = 0.90, alpha = 0.75) +
  geom_point(data = agg_f, aes(x = x0, y = delta), inherit.aes = FALSE, shape = 23, size = 1.75, fill = white, colour = ink, stroke = 0.40) +
  geom_text(data = agg_f, aes(x = x0, y = max(train$delta) * 1.12, label = lbl),
            inherit.aes = FALSE, size = 1.80, colour = ink, family = "Arial") +
  scale_fill_manual(values = c(pooled = f3_peri, matched = f3_hero, half = f3_gold)) +
  scale_colour_manual(values = c(pooled = "#5B80CE", matched = "#D45379", half = "#C99A3B")) +
  scale_x_continuous(breaks = 1:3, labels = c("Pooled", "Asthma", "50:50"), limits = c(0.5, 3.5)) +
  coord_cartesian(ylim = c(-0.0011, max(train$delta) * 1.24)) +
  labs(title = "Asthma CV (n = 45)", x = NULL, y = expression(Delta * "MSE vs Pooled")) +
  theme_nature(base_size = 6.4)

# --- Row 3 NEW Panel g: Paired 66-Test Slopegraph (Independent MSE -> PICN MSE, colored by arm!) ---
slp3 <- rbind(
  data.frame(id = paste(wf$arm_f, wf$donor), arm = wf$arm_f, state = "Independent", mse = wf$mse_ind),
  data.frame(id = paste(wf$arm_f, wf$donor), arm = wf$arm_f, state = "PICN",        mse = wf$mse_picn)
)
slp3$state <- factor(slp3$state, levels = c("Independent", "PICN"))

p_g <- ggplot(slp3, aes(x = state, y = mse, colour = arm)) +
  geom_line(aes(group = id), linewidth = 0.34, alpha = 0.55) +
  geom_point(size = 1.15, alpha = 0.75) +
  scale_colour_manual(values = c("IL-13" = f3_hero, "IL-17A" = f3_peri, "Combined" = f3_gold), name = NULL) +
  scale_x_discrete(expand = expansion(add = 0.32)) +
  coord_cartesian(ylim = c(0, 0.20)) +
  labs(title = "Paired open-pool MSE (n = 66)", x = NULL, y = "Held-out MSE") +
  theme_nature(base_size = 6.4) +
  theme(legend.position = c(0.76, 0.84))

# --- Row 3 NEW Panel h: Open-Pool Donor-Arm MSE ECDF across 66 tests ---
ec3 <- op_u[op_u$method %in% c("Ridge", "Joint_OLS", "Full_PICN", "LASSO", "Indep_Q_sum", "Indep_OLS"), ]
ec3$label <- factor(m_map[ec3$method], levels = c("PICN", "OLS", "NNLS+L2", "LASSO", "Indep. (NN)", "Independent"))

p_h <- ggplot(ec3, aes(x = mse, colour = label)) +
  stat_ecdf(aes(linewidth = ifelse(label == "PICN", 0.90, 0.55)), pad = FALSE) +
  scale_linewidth_identity() +
  scale_colour_manual(values = f3_cols, name = NULL) +
  coord_cartesian(xlim = c(0, 0.145), ylim = c(0, 1.02)) +
  labs(title = "Open-pool MSE ECDF", x = "Donor-arm MSE", y = "Cumulative fraction") +
  theme_nature(base_size = 6.4) +
  theme(legend.position = c(0.74, 0.36))

# --- Row 3 NEW Panel i: IL-17A True-Ligand Rank Distribution across Tools (log10 rank violin+jitter!) ---
# Combine PICN open-pool IL17 donor ranks (pct_rank -> rank = 1 + (1 - auroc)*29) + native tool ranks on GSE146374 IL17A
nat17 <- nat_u[nat_u$dataset == "GSE146374" & nat_u$target == "IL17A", ]
nat17$tool <- ifelse(nat17$method == "CytoSig_native", "CytoSig",
              ifelse(nat17$method == "NicheNet_v2_native", "NicheNet", "Lignature"))
op17_picn <- op_u[op_u$arm == "IL17" & op_u$method == "Ridge", ]
picn17_rk <- data.frame(tool = "PICN", rank = pmax(1, round(1 + (1 - op17_picn$auroc) * 29)))
rk17 <- rbind(picn17_rk, data.frame(tool = nat17$tool, rank = nat17$rank))
rk17$tool <- factor(rk17$tool, levels = c("PICN", "CytoSig", "NicheNet", "Lignature"))

p_i <- ggplot(rk17, aes(x = tool, y = rank, fill = tool)) +
  geom_violin(width = 0.68, colour = NA, alpha = 0.45, trim = TRUE) +
  geom_jitter(aes(colour = tool), width = 0.11, size = 1.0, shape = 16, alpha = 0.85) +
  stat_summary(fun = median, geom = "point", shape = 21, size = 1.9, fill = white, colour = ink, stroke = 0.45) +
  scale_fill_manual(values = c("PICN" = f3_hero, "CytoSig" = f3_peri, "NicheNet" = f3_aqua, "Lignature" = f3_gold)) +
  scale_colour_manual(values = c("PICN" = "#D45379", "CytoSig" = "#5B80CE", "NicheNet" = "#399AA3", "Lignature" = "#C99A3B")) +
  scale_y_log10(breaks = c(1, 3, 10, 30, 100, 300)) +
  labs(title = "ASMC IL-17A target rank", x = NULL, y = "Target rank (log10)") +
  theme_nature(base_size = 6.4)

# --- Row 4 Panel j: TRANSPOSED HORIZONTAL 3x6 BORDERLESS SQUARE-TILE HEATMAP ---
tasks <- c("GSE146374\nIL-13", "GSE146374\nIL-17A", "GSE123603\nIL-4",
           "GSE123603\nIL-6", "GSE46903\nIL-4", "GSE46903\nIncr.")
t_key <- function(ds, tgt) {
  if (ds == "GSE146374" && tgt == "IL13")  return(tasks[1])
  if (ds == "GSE146374" && tgt == "IL17A") return(tasks[2])
  if (ds == "GSE123603" && tgt == "IL4")   return(tasks[3])
  if (ds == "GSE123603" && tgt == "IL6")   return(tasks[4])
  if (ds == "GSE46903_paired_IL4")         return(tasks[5])
  if (ds == "GSE46903_IL4_increment")      return(tasks[6])
  NA
}
nat_s$task_lbl <- mapply(t_key, nat_s$dataset, nat_s$target)
nat_s$m_lbl <- ifelse(nat_s$method == "CytoSig_native", "CytoSig",
               ifelse(nat_s$method == "NicheNet_v2_native", "NicheNet v2", "Lignature"))
grid_j <- expand.grid(task_lbl = tasks, m_lbl = c("CytoSig", "NicheNet v2", "Lignature"), stringsAsFactors = FALSE)
grid_j <- merge(grid_j, nat_s[, c("task_lbl", "m_lbl", "top1", "median_rank", "mrr", "mean_pct_rank")],
                by = c("task_lbl", "m_lbl"), all.x = TRUE)
grid_j$task_lbl <- factor(grid_j$task_lbl, levels = tasks)
grid_j$m_lbl    <- factor(grid_j$m_lbl, levels = rev(c("CytoSig", "NicheNet v2", "Lignature")))
grid_j$txt      <- ifelse(is.na(grid_j$top1), "\u2014", sprintf("%.0f%%\n(#%.0f)", grid_j$top1 * 100, grid_j$median_rank))

p_j <- ggplot(grid_j, aes(x = task_lbl, y = m_lbl)) +
  geom_tile(aes(fill = mrr), width = 0.90, height = 0.90, colour = white, linewidth = 0.65) +
  geom_text(aes(label = txt), colour = ink, size = 1.72, family = "Arial", lineheight = 0.86) +
  scale_fill_gradientn(colours = pal_f3_sq, limits = c(0, 1), breaks = c(0, 0.5, 1.0),
                       na.value = "#F2F4F6", name = "MRR",
                       guide = guide_colorbar(barheight = unit(15, "mm"), barwidth = unit(2.0, "mm"),
                                              frame.colour = NA, ticks.colour = ink)) +
  coord_fixed(ratio = 1) +
  labs(title = "Native tools: Top-1% (rank)", x = NULL, y = NULL) +
  theme_nature(base_size = 6.3) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(size = 5.2, colour = ink, lineheight = 0.88),
        axis.text.y = element_text(size = 5.7, colour = ink),
        legend.position = "right")

# --- Row 4 Panel k: STRICTLY EQUAL-WIDTH BORDERLESS RANK PERCENTILE BARS ---
op_pct <- op_s[op_s$arm %in% c("IL13", "IL17") & op_s$method == "Ridge", ]
picn_rows <- data.frame(task_lbl = ifelse(op_pct$arm == "IL13", tasks[1], tasks[2]),
                        tool = "PICN", pct = op_pct$auroc * 100, stringsAsFactors = FALSE)
nat_pct <- data.frame(task_lbl = nat_s$task_lbl, tool = nat_s$m_lbl, pct = nat_s$mean_pct_rank * 100, stringsAsFactors = FALSE)
k_df <- expand.grid(task_lbl = tasks, tool = c("PICN", "CytoSig", "NicheNet v2", "Lignature"), stringsAsFactors = FALSE)
k_df <- merge(k_df, rbind(picn_rows, nat_pct), by = c("task_lbl", "tool"), all.x = TRUE)
k_df$task_lbl <- factor(k_df$task_lbl, levels = tasks)
k_df$tool     <- factor(k_df$tool, levels = c("PICN", "CytoSig", "NicheNet v2", "Lignature"))

p_k <- ggplot(k_df, aes(x = task_lbl, y = pct, fill = tool)) +
  geom_hline(yintercept = 50, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_col(position = position_dodge(width = 0.78, preserve = "single"), width = 0.66, colour = NA, na.rm = TRUE) +
  scale_fill_manual(values = f3_cols[c("PICN", "CytoSig", "NicheNet v2", "Lignature")], name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  coord_cartesian(ylim = c(40, 114)) +
  labs(title = "Rank percentile across cohorts", x = NULL, y = "Rank percentile (%)") +
  theme_nature(base_size = 6.3) +
  theme(axis.text.x = element_text(size = 5.2, colour = ink, lineheight = 0.88),
        legend.position = c(0.52, 0.94), legend.direction = "horizontal")

savefig(3, 226, function() {
  rect_g(0, 0, width_mm, H, fill = white, stroke = NA)

  # Row 1 (y: 3..57, h=54mm)
  plotat(2.5,   3.5, 65.0, 53.0, p_a)
  plotat(69.5,  3.5, 55.0, 53.0, p_b)
  plotat(126.0, 3.5, 56.0, 53.0, p_c)

  # Row 2 (y: 59..116, h=57mm)
  plotat(2.5,   60.0, 57.5, 55.0, p_d)
  plotat(61.5,  60.0, 62.5, 55.0, p_e)
  plotat(125.5, 60.0, 56.5, 55.0, p_f)

  # Row 3 (y: 118..171, h=53mm): Slopegraph g + ECDF h + Rank violin i
  plotat(2.5,   119.5, 60.0, 51.0, p_g)
  plotat(64.5,  119.5, 59.5, 51.0, p_h)
  plotat(126.0, 119.5, 56.0, 51.0, p_i)

  # Row 4 (y: 173..224, h=51mm): Horizontal 3x6 heatmap j + Equal-bar-width percentile k
  plotat(2.5,   175.0, 90.0, 48.0, p_j)
  plotat(94.0,  174.0, 88.0, 50.0, p_k)

  plab(1.5,   2.0,   "a"); plab(68.5,  2.0,   "b"); plab(125.0, 2.0,   "c")
  plab(1.5,   58.5,  "d"); plab(60.5,  58.5,  "e"); plab(124.5, 58.5,  "f")
  plab(1.5,   118.0, "g"); plab(63.5,  118.0, "h"); plab(125.0, 118.0, "i")
  plab(1.5,   173.0, "j"); plab(93.0,  173.0, "k")
})
