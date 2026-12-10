# Nature / Cell 4-Row Multi-Modal Figure System with DISTINCT BRIGHT `thisplot` Palettes per Figure!
# Pure white background, open L-axes, ZERO bar borders, ZERO boxplot borders, ZERO legend borders, ZERO gridlines!
suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
  library(jpeg)
  library(scop)
  library(thisplot)
})

arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)[1]
repo <- dirname(dirname(dirname(normalizePath(sub("^--file=", "", arg)))))
data_root <- Sys.getenv("PICN_DATA_ROOT", file.path(repo, "inputs"))
results_root <- Sys.getenv("PICN_RESULTS", file.path(repo, "results"))
dir.create(file.path(results_root,"figures"), recursive=TRUE, showWarnings=FALSE)
SRC_ROOT <- file.path(data_root, "picn_scop_manuscript_redesign_20261209")
OUT_ROOT <- results_root

mm <- function(x) unit(x, "mm")

ink    <- "#1A1D21"
mid    <- "#525B65"
rule_c <- "#D0D7DE"
white  <- "#FFFFFF"

# Clean light cool neutral grays
g_dk   <- "#85909B"
g_md   <- "#B8C0C8"
g_lt   <- "#D7DCE2"
g_pale <- "#ECEFF2"

# ==============================================================================
# FOUR DISTINCT BRIGHT `thisplot` PALETTES (1 unique bright identity per figure!)
# ==============================================================================
# Figure 1 (Harmonized with generated Figure 1a + thisplot Safe/Set2: Bright Sky-Steel & Luminous Salmon-Coral)
f1_blue   <- "#5B9BD5"   # Hero PICN / IL-13 (matches 1a!)
f1_sky    <- "#88CCEE"   # thisplot Safe ice-sky
f1_coral  <- "#F08570"   # Luminous salmon-coral / IL-17A (matches 1a!)
f1_peach  <- "#F9C0B0"
f1_sage   <- "#66C2A5"   # thisplot Set2 seafoam-sage (matches 1a!)
f1_gold   <- "#F6CF71"   # thisplot Pastel sunny gold
pal_f1_div <- c("#4A89C7", "#9CC8EA", "#FBFBFB", "#F7BEB0", "#E87662")

# Figure 2 (thisplot `npg` Bright Sky-Cyan, Warm Peach-Coral & Soft Lavender)
p_npg     <- thisplot::palette_list$npg
f2_hero   <- "#4DBBD5"   # npg bright sky-cyan (PICN)
f2_navy   <- "#5C7BB5"   # bright royal-slate (OLS)
f2_mint   <- "#54C4AE"   # bright aqua-mint (NNLS+L2)
f2_peach  <- "#F39B7F"   # npg warm peach (Elastic Net / secondary)
f2_red    <- "#E66B5B"   # bright coral-red (highlight / cell-matched)
f2_lav    <- "#98A4CC"   # soft npg lavender (LASSO)
pal_f2_sq <- c("#F3FBFD", "#CFEFF6", "#8DD8EA", "#4DBBD5")

# Figure 3 (thisplot `Pastel` + `Set2` Bright Rose-Pink, Periwinkle, Turquoise & Sunny Gold)
f3_hero   <- "#F07A9B"   # bright luminous rose-pink (PICN)
f3_peri   <- "#8AAAE8"   # Pastel bright periwinkle (OLS)
f3_aqua   <- "#66C5CC"   # Pastel bright turquoise (NNLS+L2)
f3_gold   <- "#F6CF71"   # Pastel sunny gold (LASSO)
f3_lav    <- "#D4A5EC"   # Pastel bright lavender (Elastic Net)
f3_coral  <- "#F89C74"   # Pastel bright apricot
pal_f3_sq <- c("#FFF6F8", "#FDDCE5", "#F8B2C6", "#F07A9B")

# Figure 4 (thisplot `Vivid` + `Set2` Bright Emerald-Teal, Warm Apricot-Orange & Bright Sky)
f4_hero   <- "#42B89B"   # Vivid/Set2 bright emerald-teal (PICN / BMMC)
f4_mint   <- "#95DAC8"   # soft bright mint
f4_warn   <- "#F2856D"   # bright apricot-coral (BMB / Non-unique / Global KO)
f4_sky    <- "#6EB4E8"   # bright sky-blue (OLS / Cosine)
f4_gold   <- "#F4C562"   # bright honey-gold (Res. / LASSO)
f4_lav    <- "#A898D4"   # bright soft violet
pal_f4_sq <- c("#F3FBF8", "#CBEFE4", "#8AD9C2", "#42B89B")

# --- Pure Nature / Cell Open-Axis Theme (NO panel box, NO gridlines, NO legend box!) ---
theme_nature <- function(base_size = 6.6) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      text                  = element_text(family = "Arial", colour = ink, size = base_size),
      plot.title            = element_text(family = "Arial", colour = ink, size = base_size + 0.35,
                                           face = "bold", hjust = 0, margin = margin(b = 2.0)),
      panel.background      = element_rect(fill = white, colour = NA),
      plot.background       = element_rect(fill = NA, colour = NA),
      panel.border          = element_blank(),
      panel.grid            = element_blank(),
      axis.line             = element_line(colour = ink, linewidth = 0.40, lineend = "square"),
      axis.ticks            = element_line(colour = ink, linewidth = 0.34),
      axis.ticks.length     = unit(0.80, "mm"),
      axis.text             = element_text(size = base_size - 0.5, colour = ink),
      axis.title            = element_text(size = base_size - 0.1, colour = ink, face = "plain"),
      axis.title.x          = element_text(margin = margin(t = 1.8)),
      axis.title.y          = element_text(margin = margin(r = 1.8)),
      legend.position       = "none",
      legend.background     = element_blank(),
      legend.key            = element_blank(),
      legend.box.background = element_blank(),
      legend.key.size       = unit(2.2, "mm"),
      legend.text           = element_text(size = base_size - 1.0, colour = ink),
      legend.title          = element_text(size = base_size - 0.8, colour = ink, face = "bold"),
      strip.background      = element_blank(),
      strip.text            = element_text(size = base_size - 0.2, colour = ink, face = "bold", margin = margin(b = 1.2)),
      plot.margin           = margin(1.0, 1.8, 1.0, 1.0)
    )
}

width_mm <- 184
H <- 224

gp <- function(...) gpar(fontfamily = "Arial", ...)

tx <- function(x, y, t, sz = 6.8, col = ink, b = FALSE, ha = "left", va = "centre") {
  grid.text(t, mm(x), mm(H - y), just = c(ha, va),
            gp = gp(col = col, fontsize = sz, fontface = if (b) "bold" else "plain"))
}

ln <- function(x, y, xx, yy, c = ink, l = 0.42, d = 1) {
  grid.lines(mm(c(x, xx)), mm(H - c(y, yy)), gp = gp(col = c, lwd = l, lty = d, lineend = "round"))
}

arr <- function(x, y, xx, yy, c = ink, l = 0.62) {
  grid.lines(mm(c(x, xx)), mm(H - c(y, yy)),
             arrow = arrow(type = "closed", length = mm(1.1)),
             gp = gp(col = c, fill = c, lwd = l))
}

rect_g <- function(x, y, w, h, fill = NA, stroke = NA, l = 0.4) {
  grid.rect(mm(x + w / 2), mm(H - y - h / 2), mm(w), mm(h), gp = gp(fill = fill, col = stroke, lwd = l))
}

plab <- function(x, y, letter) {
  tx(x, y, letter, 9.8, ink, TRUE, "left", "top")
}

plotat <- function(x, y, w, h, p) {
  pushViewport(viewport(x = mm(x), y = mm(H - y), width = mm(w), height = mm(h), just = c("left", "top")))
  grid.draw(ggplotGrob(p))
  popViewport()
}

savefig <- function(i, height, draw) {
  H <<- height
  for (ext in c("pdf", "svg", "png")) {
    f <- file.path(OUT_ROOT, "figures", paste0("Figure", i, ".", ext))
    switch(
      ext,
      pdf = cairo_pdf(f, width = width_mm / 25.4, height = H / 25.4, family = "Arial"),
      svg = svglite::svglite(f, width = width_mm / 25.4, height = H / 25.4, system_fonts = list(sans = "Arial")),
      png = ragg::agg_png(f, width = width_mm, height = H, units = "mm", res = 600, background = "white")
    )
    tryCatch({ grid.newpage(); draw() }, finally = dev.off())
  }
  cat("Saved 4-Row Bright Figure", i, "\n")
}

savefig_supp <- function(i, height, draw) {
  H <<- height
  for (ext in c("pdf", "svg", "png")) {
    f <- file.path(OUT_ROOT, "figures", paste0("FigureS", i, ".", ext))
    switch(
      ext,
      pdf = cairo_pdf(f, width = width_mm / 25.4, height = H / 25.4, family = "Arial"),
      svg = svglite::svglite(f, width = width_mm / 25.4, height = H / 25.4, system_fonts = list(sans = "Arial")),
      png = ragg::agg_png(f, width = width_mm, height = H, units = "mm", res = 600, background = "white")
    )
    tryCatch({ grid.newpage(); draw() }, finally = dev.off())
  }
  cat("Saved Bright Supplementary Figure S", i, "\n", sep = "")
}

tab       <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
evidence  <- function(f) tab(file.path(SRC_ROOT, "evidence", f))
reference <- function(f) tab(file.path(SRC_ROOT, "reference", f))

unit_offset <- function(ids, spread = 0.14) {
  k <- match(ids, sort(unique(ids)))
  n <- length(unique(ids))
  if (n == 1) return(k * 0)
  spread * (2 * (k - 1) / (n - 1) - 1)
}

# Borderless crisp square-tile scorecard (NO clunky outer box, crisp editorial hero hairlines!)
plot_nature_scorecard <- function(df, ramp, title_txt, hero_label = "PICN", hero_col = "#1A1D21") {
  df$x_i <- as.numeric(df$metric)
  df$y_i <- as.numeric(df$label)
  df$is_hero <- as.character(df$label) == hero_label
  hero_y <- unique(df$y_i[df$is_hero])

  p <- ggplot(df, aes(x = x_i, y = y_i)) +
    geom_tile(aes(fill = norm), width = 0.90, height = 0.90, colour = white, linewidth = 0.65) +
    geom_text(aes(label = txt, fontface = ifelse(is_hero, "bold", "plain")),
              colour = ink, size = 1.95, family = "Arial") +
    scale_fill_gradientn(colours = ramp, limits = c(0, 1), na.value = "#F2F4F6") +
    scale_x_continuous(breaks = seq_along(levels(df$metric)), labels = levels(df$metric),
                       expand = c(0.01, 0.01), position = "top") +
    scale_y_continuous(breaks = seq_along(levels(df$label)), labels = levels(df$label),
                       expand = c(0.01, 0.01)) +
    coord_fixed(ratio = 1) +
    labs(title = title_txt, x = NULL, y = NULL) +
    theme_nature(base_size = 6.5) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x.top = element_text(size = 5.8, face = "bold", colour = ink, margin = margin(b = 1.2)),
          axis.text.y = element_text(size = 5.9, colour = ink),
          plot.margin = margin(0.8, 0.8, 0.8, 0.8))
  if (length(hero_y) == 1) {
    p <- p +
      geom_segment(x = 0.55, xend = length(levels(df$metric)) + 0.45,
                   y = hero_y - 0.47, yend = hero_y - 0.47, colour = hero_col, linewidth = 0.70, inherit.aes = FALSE) +
      geom_segment(x = 0.55, xend = length(levels(df$metric)) + 0.45,
                   y = hero_y + 0.47, yend = hero_y + 0.47, colour = hero_col, linewidth = 0.70, inherit.aes = FALSE)
  }
  p
}
