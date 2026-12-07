suppressMessages({
  library(tidyverse)
  library(png)
})

source(file.path(snakemake@scriptdir, 'palette.R'))

# Figure 4/5 panel A: one rosette photo per genotype, stacked
# top-to-bottom in the burden panels' x order, genotype name beneath each.
# Photos come from output/figures/inputs/plant_pictures/
# make_panel_images.py: straightened, background removed, white-balanced to
# the pot rim. No coloured border; each genotype
# label is coloured with repair_genotype_colors and has a pointrange glyph (legend). Every photo is scaled so the pot spans one x
# unit (same pot model throughout), so rosette sizes are on a common scale and
# leaves overhanging the pot extend past it.
# Inputs: $panel_tsv (make_panel_images.py's placement table; images sit next
# to it). Params: $genotypes (top-to-bottom order). Outputs: $rds, $png.
LABEL_PT  <- 10
# legend glyph (panel A doubles as the genotype legend): a
# point with a vertical CI-like line, as in the B/C pointranges, left of the name
GLYPH_X   <- 0.18  # pot widths: glyph centre
TEXT_X    <- 0.30  # pot widths: left edge of the name
GLYPH_PT  <- 2.2   # point size (mm-ish ggplot units)
LABEL_GAP <- 0.02  # pot widths between image bottom and label top
LABEL_H   <- 0.24  # pot widths reserved for a label's text height
SLOT_GAP  <- 0.03  # pot widths between a label and the next image

# bold labels
genotype_labels <- c('Col-0 26' = 'bold("WT")', 'atm' = 'bolditalic("atm")', 'csa' = 'bolditalic("csa1")',
                     'msh2' = 'bolditalic("msh2")', 'dnd1' = 'bolditalic("dnd1")',
                     'snc1-1' = 'bolditalic("snc1-1")', 'snc2-1d' = 'bolditalic("snc2-1d")',
                     'uni-1D/+' = 'bolditalic("uni-1D")*bold("/+")')

genotypes <- snakemake@params$genotypes
# params$glyph = FALSE (Fig 5): no pointrange glyph, name centred under the pot
show_glyph <- is.null(snakemake@params$glyph) || isTRUE(snakemake@params$glyph)
if (!show_glyph) TEXT_X <- 0.5
meta <- read_tsv(snakemake@input$panel_tsv, show_col_types = FALSE) %>%
  filter(genotype %in% genotypes) %>%
  slice(match(genotypes, genotype))
stopifnot(nrow(meta) == length(genotypes))
img_dir <- dirname(snakemake@input$panel_tsv)

p <- ggplot()
labels <- tibble(x = numeric(), y = numeric(), label = character(), col = character())
cursor <- 0; x_lo <- 0; x_hi <- 1
for (i in seq_len(nrow(meta))) {
  m <- meta[i, ]
  k <- 1 / (m$pot_x1 - m$pot_x0)  # px -> pot widths
  img <- readPNG(file.path(img_dir, m$file))
  xmin <- -m$pot_x0 * k; xmax <- (m$width - m$pot_x0) * k
  x_lo <- min(x_lo, xmin); x_hi <- max(x_hi, xmax)
  ymax <- cursor; ymin <- cursor - m$height * k
  p <- p + annotation_raster(as.raster(img), xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
                             interpolate = TRUE)
  labels <- add_row(labels, x = TEXT_X, y = ymin - LABEL_GAP, label = genotype_labels[[m$genotype]],
                    col = unname(repair_genotype_colors[[m$genotype]]))
  cursor <- ymin - LABEL_GAP - LABEL_H - SLOT_GAP
}

# glyph geometry as data columns (aes must not reference globals: the plot is readRDS()'d later)
labels <- mutate(labels, gx = GLYPH_X, y_mid = y - LABEL_H * 0.42,
                 y_lo = y_mid - LABEL_H * 0.4, y_hi = y_mid + LABEL_H * 0.4)
if (show_glyph) p <- p +
  geom_segment(data = labels, aes(x = gx, xend = gx, y = y_lo, yend = y_hi),
               colour = labels$col, linewidth = 0.6) +
  geom_point(data = labels, aes(x = gx, y = y_mid), colour = labels$col, size = GLYPH_PT)
p <- p +
  geom_text(data = labels, aes(x = x, y = y, label = label), parse = TRUE,
            colour = labels$col, size = LABEL_PT / .pt, vjust = 1, hjust = if (show_glyph) 0 else 0.5) +
  scale_y_continuous(limits = c(cursor + SLOT_GAP, 0), expand = c(0, 0)) +
  # x range = widest image (leaves overhanging the pot), not just the pot
  scale_x_continuous(limits = c(x_lo, x_hi), expand = c(0, 0)) +
  coord_fixed(clip = 'off') +
  theme_void()

saveRDS(p, snakemake@output$rds)
ggsave(snakemake@output$png, p, width = 0.8 * (x_hi - x_lo), height = 0.8 * (-cursor - SLOT_GAP) + 0.2, dpi = 300)
