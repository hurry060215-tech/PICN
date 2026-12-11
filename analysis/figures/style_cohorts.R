# ISMB/ECCB 2027 (Bioinformatics, OUP) Publication Figure System
# Consistent signature PICN Cyan-Blue (#3BA3C8) across ALL figures + distinct bright `thisplot` biological accents per figure!
# Readable 7-8pt typography, pure white background, open L-axes, ZERO bar/violin/heatmap/legend borders, ZERO gridlines!
if (.Platform$OS.type=="windows" && !l10n_info()[["UTF-8"]]) {
  if (!nzchar(Sys.setlocale("LC_CTYPE", ".UTF-8"))) stop("A UTF-8 locale is required for the manuscript labels")
}
suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
})

arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)[1]
repo <- dirname(dirname(dirname(normalizePath(sub("^--file=", "", arg)))))
data_root <- Sys.getenv("PICN_DATA_ROOT", file.path(repo, "inputs"))
results_root <- Sys.getenv("PICN_RESULTS", file.path(repo, "results"))
dir.create(file.path(results_root,"figures"), recursive=TRUE, showWarnings=FALSE)
SRC_ROOT <- file.path(results_root, "panel_data")
OUT_ROOT <- results_root

mm <- function(x) unit(x, "mm")

ink    <- "#1A1D21"
mid    <- "#4E5761"
rule_c <- "#CFD6DD"
white  <- "#FFFFFF"

g_dk   <- "#828D99"
g_md   <- "#B6BFC8"
g_lt   <- "#D6DCE2"
g_pale <- "#ECF0F3"

# --- Consistent Signature Method Identity Color Across ALL Figures ---
c_picn   <- "#3BA3C8"   # Consistent PICN Cyan-Blue (bright, colorblind-safe, NPG/thisplot)
c_picn_d <- "#1F789C"   # Deepened label ink for PICN annotations
c_picn_l <- "#BCE5F2"   # Soft tint

# --- Distinct Bright `thisplot` Supporting Biological/Accent Palettes per Figure ---
# Fig 1 accents (Sky-Cyan PICN + Salmon-Coral + Seafoam + Sunny Gold)
f1_coral <- "#EF816B"
f1_peach <- "#F8BFB2"
f1_sage  <- "#66C2A5"
f1_gold  <- "#F4C562"
pal_f1_div <- c("#3BA3C8", "#9AD4E8", "#FBFBFB", "#F7BEB0", "#E8745E")

# Fig 2 accents (`npg` Sky-Cyan PICN + Royal-Slate + Mint + Peach + Lavender)
f2_navy  <- "#5C7BB5"
f2_mint  <- "#54C4AE"
f2_peach <- "#F39B7F"
f2_red   <- "#E66B5B"
f2_lav   <- "#98A4CC"
pal_f2_sq <- c("#F2FAFD", "#CBEBF6", "#8AD2EB", "#3BA3C8")

# Fig 3 accents (`Pastel` Sky-Cyan PICN + Luminous Rose + Periwinkle + Sunny Gold + Lavender)
f3_rose  <- "#F07A9B"
f3_peri  <- "#8AAAE8"
f3_aqua  <- "#66C5CC"
f3_gold  <- "#F6CF71"
f3_lav   <- "#D4A5EC"
pal_f3_sq <- c("#FFF6F8", "#FDDCE5", "#F8B2C6", "#F07A9B")

# Fig 4 accents (`Vivid`/`Set2` Sky-Cyan PICN + Bright Emerald + Apricot-Coral + Honey Gold)
f4_emr   <- "#42B89B"
f4_mint  <- "#95DAC8"
f4_warn  <- "#F08169"
f4_gold  <- "#F4C562"

# --- Crisp 7-8pt Nature / Bioinformatics Open-Axis Theme ---
theme_nature <- function(base_size = 7.3) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      text                  = element_text(family = "Arial", colour = ink, size = base_size),
      plot.title            = element_text(family = "Arial", colour = ink, size = base_size + 0.4,
                                           face = "bold", hjust = 0, margin = margin(b = 2.2)),
      panel.background      = element_rect(fill = white, colour = NA),
      plot.background       = element_rect(fill = NA, colour = NA),
      panel.border          = element_blank(),
      panel.grid            = element_blank(),
      axis.line             = element_line(colour = ink, linewidth = 0.42, lineend = "square"),
      axis.ticks            = element_line(colour = ink, linewidth = 0.36),
      axis.ticks.length     = unit(0.85, "mm"),
      axis.text             = element_text(size = base_size - 0.5, colour = ink),
      axis.title            = element_text(size = base_size, colour = ink, face = "plain"),
      axis.title.x          = element_text(margin = margin(t = 2.0)),
      axis.title.y          = element_text(margin = margin(r = 2.0)),
      legend.position       = "none",
      legend.background     = element_blank(),
      legend.key            = element_blank(),
      legend.box.background = element_blank(),
      legend.key.size       = unit(2.4, "mm"),
      legend.text           = element_text(size = base_size - 0.9, colour = ink),
      legend.title          = element_text(size = base_size - 0.7, colour = ink, face = "bold"),
      strip.background      = element_blank(),
      strip.text            = element_text(size = base_size - 0.1, colour = ink, face = "bold", margin = margin(b = 1.4)),
      plot.margin           = margin(1.0, 2.0, 1.0, 1.0)
    )
}

width_mm <- 184
H <- 192

gp <- function(...) gpar(fontfamily = "Arial", ...)

tx <- function(x, y, t, sz = 7.2, col = ink, b = FALSE, ha = "left", va = "centre") {
  grid.text(t, mm(x), mm(H - y), just = c(ha, va),
            gp = gp(col = col, fontsize = sz, fontface = if (b) "bold" else "plain"))
}

ln <- function(x, y, xx, yy, c = ink, l = 0.48, d = 1) {
  grid.lines(mm(c(x, xx)), mm(H - c(y, yy)), gp = gp(col = c, lwd = l, lty = d, lineend = "round"))
}

arr <- function(x, y, xx, yy, c = ink, l = 0.68) {
  grid.lines(mm(c(x, xx)), mm(H - c(y, yy)),
             arrow = arrow(type = "closed", length = mm(1.15)),
             gp = gp(col = c, fill = c, lwd = l))
}

rect_g <- function(x, y, w, h, fill = NA, stroke = NA, l = 0.45) {
  grid.rect(mm(x + w / 2), mm(H - y - h / 2), mm(w), mm(h), gp = gp(fill = fill, col = stroke, lwd = l))
}

oval <- function(x, y, w, h, fill = NA, stroke = ink, l = 0.45) {
  t <- seq(0, 2 * pi, length.out = 65)
  grid.polygon(mm(x + cos(t) * w / 2), mm(H - y + sin(t) * h / 2),
               gp = gp(fill = fill, col = stroke, lwd = l))
}

plab <- function(x, y, letter) {
  tx(x, y, letter, 10.5, ink, TRUE, "left", "top")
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
  cat("Saved Final ISMB Figure", i, "\n")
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
  cat("Saved Final ISMB Supplementary Figure S", i, "\n", sep = "")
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

plot_nature_scorecard <- function(df, ramp, title_txt, hero_label = "PICN", hero_col = c_picn_d) {
  df$x_i <- as.numeric(df$metric)
  df$y_i <- as.numeric(df$label)
  df$is_hero <- as.character(df$label) == hero_label
  hero_y <- unique(df$y_i[df$is_hero])

  p <- ggplot(df, aes(x = x_i, y = y_i)) +
    geom_tile(aes(fill = norm), width = 0.90, height = 0.90, colour = white, linewidth = 0.65) +
    geom_text(aes(label = txt, fontface = ifelse(is_hero, "bold", "plain")),
              colour = ink, size = 1.92, family = "Arial") +
    scale_fill_gradientn(colours = ramp, limits = c(0, 1), na.value = "#F2F4F6") +
    scale_x_continuous(breaks = seq_along(levels(df$metric)), labels = levels(df$metric),
                       expand = c(0.01, 0.01), position = "top") +
    scale_y_continuous(breaks = seq_along(levels(df$label)), labels = levels(df$label),
                       expand = c(0.01, 0.01)) +
    coord_fixed(ratio = 1) +
    labs(title = title_txt, x = NULL, y = NULL) +
    theme_nature(base_size = 6.8) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x.top = element_text(size = 5.3, face = "bold", colour = ink, margin = margin(b = 1.4)),
          axis.text.y = element_text(size = 6.2, colour = ink),
          plot.margin = margin(0.8, 0.8, 0.8, 0.8))
  if (length(hero_y) == 1) {
    p <- p +
      geom_segment(x = 0.55, xend = length(levels(df$metric)) + 0.45,
                   y = hero_y - 0.47, yend = hero_y - 0.47, colour = hero_col, linewidth = 0.72, inherit.aes = FALSE) +
      geom_segment(x = 0.55, xend = length(levels(df$metric)) + 0.45,
                   y = hero_y + 0.47, yend = hero_y + 0.47, colour = hero_col, linewidth = 0.72, inherit.aes = FALSE)
  }
  p
}
