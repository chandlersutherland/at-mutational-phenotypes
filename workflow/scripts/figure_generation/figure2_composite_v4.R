suppressMessages({
  library(tidyverse)
  library(ggh4x)
  library(patchwork)
  library(png)
  library(grid)
})

source(file.path(snakemake@scriptdir, 'palette.R'))

# Figure 2 composite, 8 in wide (journal width). Three rows:
#   row 1: A tissue diagram (static image, resources/figure_graphics/fig2A_graphic.png, native aspect)
#          | B SNV rate by tissue (fig2_tissue_burden.R)
#          | C genic / intergenic / TE SNV-rate fold change vs genome average
#            (genic_intergenic_te_burden_wt_tissue_foldchange.R)
#   row 2: D 6-class SBS spectrum by tissue (fig2_tissue_sbs6.R)
#          | E duplex-bundle ECDF by tissue + shared (fig2_tissue_read_vaf_cdf.R)
#   row 3: F shared-mutation heatmap coloured by read VAF (fig2_E_read_vaf.R), full width
# B-F are ggplot objects read from rds and combined with patchwork; A is a raster. Panel text stays at its native
# size (only widths / heights, margins and legend placement are set here).
COMPOSITE_WIDTH <- 8
ROW1_HEIGHT     <- 2.9
ROW2_HEIGHT     <- 3.6
ROW3_HEIGHT     <- 2.3
D_WIDTH         <- 2.7
TAG_PT          <- FIG_TAG_PT  # shared across figures (palette.R)
PANEL_MARGIN    <- margin(t = 2, r = 3, b = 2, l = 3)  # tight per-panel margins

panel_b <- readRDS(snakemake@input$panel_b_rds)
panel_c <- readRDS(snakemake@input$panel_c_rds)
panel_d <- readRDS(snakemake@input$panel_d_rds)
panel_e <- readRDS(snakemake@input$panel_e_rds)
# panel F optional (strategies without a shared-across-tissue set)
has_f   <- !is.null(snakemake@input$panel_f_rds)
panel_f <- if (has_f) readRDS(snakemake@input$panel_f_rds)
if (!is.null(snakemake@params$row2_height)) ROW2_HEIGHT <- snakemake@params$row2_height
# with $panel_indel_rds, row 1 = A | SNV | indel burden and row 3 = O/E (genic / intergenic / TE) | a smaller
# shared-mutation heatmap
has_indel <- !is.null(snakemake@input$panel_indel_rds)
panel_indel <- if (has_indel) readRDS(snakemake@input$panel_indel_rds)

# panel E x title: the CDF x title used in every figure
panel_e <- panel_e + xlab('No. of duplex bundles')  # one CDF x title in every figure

# ---- Fig 1E facet-label style (strip_lines.R) ----
source(file.path(snakemake@scriptdir, 'strip_lines.R'))
# D: tissue row strips -> thin vertical line in the tissue colour + black horizontal text to its right
d_levels <- levels(panel_d$data$tissue)
d_cols   <- c(tissue_colors_fig2, shared = 'grey55')[d_levels]
panel_d <- panel_d +
  strip_line_layer(GeomRowLine, data.frame(tissue = factor(d_levels, levels = d_levels), col = unname(d_cols))) +
  facet_grid2(tissue ~ ., strip = strip_themed(text_y = elem_list_text(colour = 'black', angle = -90, hjust = 0.5, size = 10))) +  # vertical text
  coord_cartesian(clip = 'off') +
  theme(strip.background = element_blank())
# E: no SNV/Indel strip boxes; the shared-vs-tissue stars (grey, shared line's colour) moved off the line into
# the open space at x = 16, y = 0.5 and enlarged
panel_e <- panel_e + theme(strip.background = element_blank())
for (i in seq_along(panel_e$layers)) {
  if (inherits(panel_e$layers[[i]]$geom, 'GeomText') && 'stars' %in% names(panel_e$layers[[i]]$data)) {
    panel_e$layers[[i]]$data$x <- 16
    panel_e$layers[[i]]$data$y <- 0.5
    panel_e$layers[[i]]$aes_params$size <- 14 / .pt
    panel_e$layers[[i]]$aes_params$vjust <- 0.5
  }
}

# panel C (Fig 3A fold change, saved at 10 x 6.5in with a right-side legend):
# tissue colours match panel B, so the legend moves into the empty top-left
# corner and the y title wraps to fit the ~2.6in column
panel_c <- panel_c +
  ylab(if (is.null(snakemake@params$c_ylab)) 'Fold change in SNV rate\nvs genome average' else snakemake@params$c_ylab) +
  theme(legend.position = 'inside',
        legend.position.inside = c(0.02, 0.98),
        legend.justification = c(0, 1),
        legend.title = element_blank(),
        legend.key.size = unit(8, 'pt'),
        legend.spacing.y = unit(0, 'pt'),
        legend.background = element_blank())

img_a    <- readPNG(snakemake@input$panel_a)
panel_a  <- wrap_elements(full = rasterGrob(img_a, interpolate = TRUE))
width_a  <- ROW1_HEIGHT * dim(img_a)[2] / dim(img_a)[1]
width_bc <- (COMPOSITE_WIDTH - width_a) / 2

row1 <- (panel_a | panel_b | (if (has_indel) panel_indel else panel_c)) + plot_layout(widths = c(width_a, width_bc, width_bc))
# panel D: free() its y title from the left-edge alignment with panel F,
# whose wider tick labels ('pollen') otherwise leave a gap between D's title
# and its axis
panel_d <- panel_d + theme(axis.title.y = element_text(margin = margin(r = 4)))
row2 <- (free(panel_d, type = 'label', side = 'l') | panel_e) + plot_layout(widths = c(D_WIDTH, COMPOSITE_WIDTH - D_WIDTH))

if (!has_f) ROW3_HEIGHT <- 0
if (has_indel && has_f) {
  ROW3_HEIGHT <- 2.6
  OE_WIDTH    <- 3.6
  # heatmap fills the rest of row 3
  # grey tiles get their own legend key ('Absent' = covered > 5, not called) under the read-VAF bar (dummy alpha mapping on one
  # already-grey tile), SNV/indel key below it, and the parenthetical dropped from the x title
  grey_tile <- panel_f$layers[[1]]$data[1, , drop = FALSE]
  panel_f <- panel_f +
    labs(x = 'Mutations shared across tissues') +
    geom_tile(data = grey_tile, aes(alpha = 'Absent'), fill = 'grey80', colour = 'grey90') +
    scale_alpha_manual(values = c(Absent = 1), name = NULL) +
    scale_shape_manual(values = c(SNV = 16, indel = 1), name = NULL) +  # indel open circle
    guides(fill = guide_colourbar(direction = 'vertical', title.position = 'top', order = 1,
             theme = theme(legend.key.width = unit(0.1, 'in'), legend.key.height = unit(0.5, 'in'))),
           alpha = guide_legend(order = 2, override.aes = list(fill = 'grey80', colour = 'grey90'),
                                theme = theme(legend.key.size = unit(10, 'pt'))),
           shape = guide_legend(order = 3)) +
    scale_fill_viridis_c(option = 'plasma', limits = c(0, 1), breaks = c(0, 0.5, 1), na.value = 'grey50',
                         name = 'Read\nVAF') +
    theme(legend.position = 'right', legend.justification = 'center', legend.box = 'vertical',
          legend.box.spacing = unit(4, 'pt'), legend.margin = margin(0, 0, 0, 0),
          legend.spacing.y = unit(10, 'pt'), panel.spacing.x = unit(2, 'pt'))  # SNV/indel key further down
  # rows 1 / 2 as wide as row 3 -- G's right side (legend) freed from the cross-row alignment, so
  # the legend sits inside G's column instead of adding an empty right-hand column to rows 1 and 2. Zero-width
  # trailing spacer: patchwork's free() split.default bug (as figure5_composite.R row 1)
  row3 <- (panel_c | free(panel_f, side = 'r') | plot_spacer()) +
    plot_layout(widths = c(OE_WIDTH, COMPOSITE_WIDTH - OE_WIDTH, 0.001))
  composite <- (row1 / row2 / row3) +
    plot_layout(heights = c(ROW1_HEIGHT, ROW2_HEIGHT, ROW3_HEIGHT)) +
    plot_annotation(tag_levels = 'A') &
    theme(plot.tag = element_text(size = TAG_PT, face = 'bold'), plot.tag.location = 'plot',
          plot.margin = PANEL_MARGIN)
  composite[[2]][[2]] <- composite[[2]][[2]] + theme(plot.margin = margin(t = 2, r = 3, b = 2, l = 14))
  # row-3 tags drawn in a top margin, above the O/E y title and the heatmap's SNV/indel markers
  top_tag <- theme(plot.tag.location = 'plot', plot.tag.position = c(0, 1),
                   plot.tag = element_text(size = TAG_PT, face = 'bold', hjust = 0, vjust = 1))
  composite[[3]][[1]] <- composite[[3]][[1]] + top_tag + theme(plot.margin = margin(t = 16, r = 3, b = 2, l = 3))
  composite[[3]][[2]] <- composite[[3]][[2]] + top_tag + theme(plot.margin = margin(t = 24, r = 3, b = 2, l = 14))
  composite_height <- ROW1_HEIGHT + ROW2_HEIGHT + ROW3_HEIGHT
  ggsave(snakemake@output$png, plot = composite, width = COMPOSITE_WIDTH, height = composite_height, dpi = 300)
  ggsave(snakemake@output$pdf, plot = composite, width = COMPOSITE_WIDTH, height = composite_height, device = cairo_pdf)
  quit(save = 'no')
}
composite <- (if (has_f) row1 / row2 / panel_f else row1 / row2) +
  plot_layout(heights = c(ROW1_HEIGHT, ROW2_HEIGHT, if (has_f) ROW3_HEIGHT)) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(size = TAG_PT, face = 'bold'),
        plot.tag.location = 'plot',
        plot.margin = PANEL_MARGIN)

# panel E: extra left margin so the space freed in D (see free() above)
# widens the D-E gap (set after the global `& theme()`, which would override it)
composite[[2]][[2]] <- composite[[2]][[2]] +
  theme(plot.margin = margin(t = 2, r = 3, b = 2, l = 14))

# panel F: legends below the heatmap, tag drawn in a top margin above the SNV/indel marker row
# so it does not sit on the 'seed' y label
if (has_f) composite[[3]] <- composite[[3]] +
  theme(plot.margin = margin(t = 18, r = 3, b = 2, l = 3),
        legend.position = 'bottom', legend.justification = 'right',
        legend.box.spacing = unit(2, 'pt'),
        legend.margin = margin(0, 0, 0, 0),
        # tag drawn inside the 18pt top margin at the plot's top-left corner (location = 'margin' would add a left
        # column for the tag and push F's and the aligned panel D's axes right)
        plot.tag.location = 'plot', plot.tag.position = c(0, 1),
        plot.tag = element_text(size = TAG_PT, face = 'bold', hjust = 0, vjust = 1))

composite_height <- ROW1_HEIGHT + ROW2_HEIGHT + ROW3_HEIGHT

ggsave(snakemake@output$png, plot = composite,
       width = COMPOSITE_WIDTH, height = composite_height, dpi = 300)
ggsave(snakemake@output$pdf, plot = composite,
       width = COMPOSITE_WIDTH, height = composite_height, device = cairo_pdf)
