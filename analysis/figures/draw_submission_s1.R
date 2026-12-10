# 3 Supplementary Figures S1-S3 (ISMB/ECCB 2027 Publication Edition)
# Consistent PICN Cyan-Blue (#3BA3C8) + Distinct Bright `thisplot` Accents, 7pt typography,
# Pure white, open L-axes, borderless bars/legends, zero gridlines, NON-TRUNCATED S2d AUROC axis (0-1.08)!
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1]))), "style_submission.R"))

B_DIR <- file.path(OUT_ROOT, "benchmarks")

m_map <- c(Ridge = "PICN", Joint_OLS = "OLS", Full_NNLS_Ridge = "NNLS+L2",
           LASSO = "LASSO", ElasticNet = "Elastic Net", NicheNet_v2 = "NicheNet v2", Independent = "Independent")
s1_cols <- c("PICN" = c_picn, "OLS" = f2_navy, "NNLS+L2" = f2_mint,
             "LASSO" = f2_lav, "Elastic Net" = f2_peach, "Independent" = g_md)

# ==============================================================================
# SUPPLEMENTARY FIGURE S1: Masked-4,038 Audit, Win-Rate Invariance & Scaling Curves
# ==============================================================================
cl_aud <- tab(file.path(B_DIR, "loso_cluster_and_observed_audit.tsv"))
scal   <- tab(file.path(B_DIR, "scalability_benchmark.tsv"))

s1_a <- cl_aud[cl_aud$section %in% c("TaskA_global", "TaskA_observed_fixed4038"), ]
s1_a$mode_lbl <- ifelse(s1_a$mode == "global_4038_genes", "Fixed 4,038 (zero-fill)", "Masked 4,038 (no fill)")
s1_a$comp_f <- factor(s1_a$comparison, levels = c("vs Zero baseline", "vs Wrong ligand", "vs Shuffled genes"))

p_s1a <- ggplot(s1_a, aes(x = comp_f, y = unit_mean, colour = mode_lbl)) +
  geom_hline(yintercept = 0, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_pointrange(aes(ymin = unit_lo, ymax = unit_hi), position = position_dodge(width = 0.42),
                  size = 0.46, linewidth = 0.56) +
  scale_colour_manual(values = c("Fixed 4,038 (zero-fill)" = c_picn, "Masked 4,038 (no fill)" = f2_red), name = NULL) +
  labs(title = "Single-factor masked-4,038 audit (599-study CI)", x = NULL, y = expression(Delta * "MSE (95% cluster CI)")) +
  theme_nature(base_size = 7.2) +
  theme(legend.position = c(0.73, 0.84))

s1_b <- rbind(
  data.frame(comp = s1_a$comparison[s1_a$mode == "global_4038_genes"], wt = "736 units (4,038)",      win = s1_a$win_unit[s1_a$mode == "global_4038_genes"] * 100),
  data.frame(comp = s1_a$comparison[s1_a$mode == "global_4038_genes"], wt = "599 studies (equal wt)", win = s1_a$win_study[s1_a$mode == "global_4038_genes"] * 100),
  data.frame(comp = s1_a$comparison[s1_a$mode == "masked_4038_genes"], wt = "Masked 4,038 (599 st.)", win = s1_a$win_study[s1_a$mode == "masked_4038_genes"] * 100)
)
s1_b$comp <- factor(s1_b$comp, levels = c("vs Zero baseline", "vs Wrong ligand", "vs Shuffled genes"))
p_s1b <- ggplot(s1_b, aes(x = comp, y = win, fill = wt)) +
  geom_col(position = position_dodge(width = 0.72, preserve = "single"), width = 0.60, colour = NA) +
  geom_text(aes(label = sprintf("%.1f%%", win)), position = position_dodge(width = 0.72),
            vjust = -0.35, size = 1.95, family = "Arial", colour = ink) +
  scale_fill_manual(values = c(c_picn, f2_mint, f2_peach), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.04)), limits = c(0, 115)) +
  labs(title = "Win-rate invariance across weighting & masking", x = NULL, y = "Win rate (%)") +
  theme_nature(base_size = 7.2) +
  theme(legend.position = c(0.32, 0.88))

sc_k <- scal[scal$sweep == "sweep_K", ]; sc_k$label <- factor(m_map[sc_k$method], levels = names(s1_cols))
sc_g <- scal[scal$sweep == "sweep_G", ]; sc_g$label <- factor(m_map[sc_g$method], levels = names(s1_cols))

p_s1c <- ggplot(sc_k, aes(x = K, y = runtime_ms, colour = label, fill = label)) +
  geom_line(aes(linewidth = ifelse(label == "PICN", 0.92, 0.55))) + scale_linewidth_identity() +
  geom_point(shape = 21, size = 1.9, colour = ink, stroke = 0.25) +
  scale_y_log10(breaks = c(1, 3, 10, 30, 100, 300)) +
  scale_colour_manual(values = s1_cols, name = NULL) + scale_fill_manual(values = s1_cols, name = NULL) +
  labs(title = "20-query runtime scaling across K (G = 5,000)", x = "Candidate pool size (K)", y = "Wall-clock time (ms)") +
  theme_nature(base_size = 7.2) +
  theme(legend.position = c(0.78, 0.28))

p_s1d <- ggplot(sc_g, aes(x = G / 1000, y = runtime_ms, colour = label, fill = label)) +
  geom_line(aes(linewidth = ifelse(label == "PICN", 0.92, 0.55))) + scale_linewidth_identity() +
  geom_point(shape = 21, size = 1.9, colour = ink, stroke = 0.25) +
  scale_y_log10(breaks = c(0.3, 1, 3, 10, 30, 100)) +
  scale_colour_manual(values = s1_cols, name = NULL) + scale_fill_manual(values = s1_cols, name = NULL) +
  labs(title = "20-query runtime scaling across G (K = 30)", x = "Number of genes (\u00d71,000)", y = "Wall-clock time (ms)") +
  theme_nature(base_size = 7.2)

savefig_supp(1, 156, function() {
  rect_g(0, 0, width_mm, H, fill = white, stroke = NA)
  plotat(2.5,  3.5, 88.5, 73.0, p_s1a)
  plotat(93.0, 3.5, 89.0, 73.0, p_s1b)
  plotat(2.5,  80.0, 88.5, 73.0, p_s1c)
  plotat(93.0, 80.0, 89.0, 73.0, p_s1d)
  plab(1.5, 2.2, "a"); plab(92.0, 2.2, "b")
  plab(1.5, 78.8, "c"); plab(92.0, 78.8, "d")
})

# ==============================================================================
