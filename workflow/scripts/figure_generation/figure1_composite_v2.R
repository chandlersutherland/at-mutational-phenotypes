library(ggplot2)
library(patchwork)
library(grid)
library(png)

source(file.path(snakemake@scriptdir, 'palette.R'))
source(file.path(snakemake@scriptdir, 'strip_lines.R'))  # Fig 1E strip-line geoms

# Figure 1 composite, 8 in wide (journal full width), one text size across panels:
#   row 1: A library-prep schematic (static image, resources/figure_graphics/fig1A_library_prep_new.png)
#   row 2: B duplex-bundle ECDF, SD vs LD (col0_leaf_sd_vs_ld_duplex_ac_cdf.R; input key panel_d_rds) |
#          C nuclear SNV / indel rate, SD vs LD (fig1_burden_by_chromosome.R) |
#          D indel-class spectrum, SD vs LD (col0_leaf_sd_vs_ld_indel_class.R; input key panel_f_rds)
#   row 3: E SBS96 relative mutation rate, SD vs LD (col0_leaf_sd_vs_ld_sbs96.R)
# Panels are combined as ggplot objects (each panel script saves its plot as .rds) with patchwork, so text keeps its
# point size; A has no ggplot object and is embedded as a raster.
panel_a_img <- readPNG(snakemake@input$panel_a)
# crop the schematic's blank border (rows/cols with no visible, non-white pixel)
ink <- apply(panel_a_img[, , 1:3], c(1, 2), function(v) any(v < 0.97))
if (dim(panel_a_img)[3] == 4) ink <- ink & panel_a_img[, , 4] > 0.05
keep_r <- range(which(rowSums(ink) > 0)); keep_c <- range(which(colSums(ink) > 0))
panel_a_img <- panel_a_img[keep_r[1]:keep_r[2], keep_c[1]:keep_c[2], , drop = FALSE]
panel_a <- wrap_elements(full = rasterGrob(panel_a_img, interpolate = TRUE))
row1_height <- dim(panel_a_img)[1] / dim(panel_a_img)[2]  # native aspect, panel A's own row

# input key panel_b_rds (coverage violin) is not read: that panel is in Supp Fig 1 (sfig1_composite.R)
panel_d <- readRDS(snakemake@input$panel_d_rds)
panel_e <- readRDS(snakemake@input$panel_e_rds)
panel_f <- readRDS(snakemake@input$panel_f_rds)
panel_burden <- readRDS(snakemake@input$panel_burden_rds)

# composite 8 in wide (journal full width), one text size across panels (AXIS_PT, 8 pt), row 3 shorter. Panel scripts still render their standalone
# files at their own sizes; sizes are overridden here only.
COMPOSITE_WIDTH <- 8
AXIS_PT         <- 8
TAG_PT          <- FIG_TAG_PT  # 10 pt, shared across figures (palette.R)
# panel E's 96 rotated trinucleotide ticks: the one exception to AXIS_PT -- at 10pt they would
# need ~13in of width, so they get the largest size that fits the full 7in row without overlapping
TRINUC_PT       <- 6
ROW1_HEIGHT     <- COMPOSITE_WIDTH * dim(panel_a_img)[1] / dim(panel_a_img)[2] + 13 / 72  # cropped A's aspect + tag band
ROW2_HEIGHT     <- 2.3
ROW3_HEIGHT     <- 2.8
PANEL_MARGIN    <- margin(t = 1, r = 2, b = 1, l = 1)

# geom_text annotations (E's 'n = ... SNVs', B's test lines, D's fold change) at AXIS_PT too
set_text_size <- function(p) {
  for (i in seq_along(p$layers)) {
    if (inherits(p$layers[[i]]$geom, 'GeomText')) p$layers[[i]]$aes_params$size <- AXIS_PT / .pt
    if (inherits(p$layers[[i]]$geom, 'GeomSignif')) p$layers[[i]]$aes_params$textsize <- AXIS_PT / .pt
  }
  p
}
# --- per-panel fixes for the 7in layout ---
# B: wrapped titles (x title as Fig 2E); legend to the empty lower right, test lines below it
panel_d <- panel_d +
  labs(x = 'No. of duplex bundles',  # one CDF x title in every figure
       y = 'Cumulative fraction\nof mutations') +
  scale_y_continuous(breaks = c(0, 0.5, 1)) +
  # SNV/indel key stacked below the SD/LD key (was side by side)
  guides(color = guide_legend(order = 1), linetype = guide_legend(order = 2)) +
  theme(legend.position.inside = c(0.98, 0.12), legend.key.height = unit(9, 'pt'),
        legend.key.width = unit(18, 'pt'), legend.box = 'vertical', legend.box.just = 'left',
        legend.spacing.y = unit(3, 'pt'))
# (the two test-line labels are gone -- stars next to the lines, placed by the panel script)
# C: smaller points/CI lines and legend keys; fold-change label lifted clear of the bracket
for (i in seq_along(panel_burden$layers)) {
  g <- panel_burden$layers[[i]]$geom
  if (inherits(g, 'GeomPointrange')) panel_burden$layers[[i]]$aes_params[c('size', 'linewidth')] <- list(0.35, 0.5)
}
panel_burden <- panel_burden +  # SD/LD key back, top right above the indel points
  theme(legend.position = 'inside', legend.position.inside = c(0.99, 0.99), legend.justification = c(1, 1),
        legend.key.size = unit(9, 'pt'), legend.margin = margin(0, 0, 0, 0), legend.background = element_blank())
# E: 'n = ... SNVs' on one line, unclipped so it can run left over the low T>C/T>G bars
for (i in seq_along(panel_e$layers)) {
  if (inherits(panel_e$layers[[i]]$geom, 'GeomText')) {
    panel_e$layers[[i]]$data$label <- sub('\n', ', ', panel_e$layers[[i]]$data$label)
    panel_e$layers[[i]]$data$label <- sub('^n = ', '', panel_e$layers[[i]]$data$label)
  }
}
panel_e <- panel_e + coord_cartesian(clip = 'off')
# no boxes on the substitution-class strips; SD/LD row strips = a thin vertical line in the
# SD/LD colour with black text to its right (replaces the filled strips; facet re-specified, same layout)
row_line_df <- data.frame(pyrsub = 'T>G', day_length = factor(c('SD', 'LD'), levels = c('SD', 'LD')),
                          col = unname(day_length_colors[c('SD', 'LD')]))
col_line_df <- data.frame(pyrsub = names(sub_colors), day_length = factor('SD', levels = c('SD', 'LD')),
                          col = unname(sub_colors))
panel_e <- panel_e +
  strip_line_layer(GeomColLine, col_line_df) +
  strip_line_layer(GeomRowLine, row_line_df) +
  ggh4x::facet_grid2(day_length ~ pyrsub, scales = 'free_x',
                     strip = ggh4x::strip_themed(
                       text_y = ggh4x::elem_list_text(colour = 'black', angle = 0, hjust = 0)))
# D (indel classes): legend inside, over the short bottom bars (an outside legend would shift the
# row's panel alignment), wrapped x title, fewer ticks
panel_f <- panel_f +
  scale_y_continuous(breaks = c(0, 0.2, 0.4), expand = expansion(mult = c(0, 0.12))) +
  labs(y = 'Relative indel contribution') +  # one line fits at 8in
  theme(legend.position = 'inside', legend.position.inside = c(1, 0.14), legend.justification = c(1, 0),
        legend.key.size = unit(9, 'pt'), legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(2, 'pt'))

panel_d      <- set_text_size(panel_d)
panel_e      <- set_text_size(panel_e) + theme(axis.text.x = element_text(size = TRINUC_PT))
panel_burden <- set_text_size(panel_burden)

row2 <- (panel_d | panel_burden | panel_f) + plot_layout(widths = c(0.30, 0.38, 0.30))
row3 <- panel_e

composite <- (panel_a / row2 / row3) +
  # row 1 in absolute inches: relative heights are shared out only after rows 2-3's fixed-size
  # titles/strips are subtracted, which left A's raster too short to span the full width
  plot_layout(heights = unit(c(ROW1_HEIGHT, ROW2_HEIGHT, ROW3_HEIGHT), c('in', 'null', 'null'))) +
  plot_annotation(tag_levels = 'A')

# `&` broadcasts to every sub-plot (panel A's raster grob included, so its tag matches B-F)
composite <- composite & theme(
  # tags drawn over each panel's top-left corner instead of in an extra margin band
  plot.tag     = element_text(size = TAG_PT, face = 'bold', hjust = 0, vjust = 0),  # sits in the band above the plot
  plot.tag.location = 'plot', plot.tag.position = c(0, 1),
  strip.text.x = element_text(size = AXIS_PT, margin = margin(2, 2, 2, 2)),
  panel.spacing = unit(3, 'pt'),
  axis.title   = element_text(size = AXIS_PT),
  axis.text.y  = element_text(size = AXIS_PT),
  legend.text  = element_text(size = AXIS_PT),
  strip.text   = element_text(size = AXIS_PT),
  plot.margin  = PANEL_MARGIN,
  axis.line    = element_line(linewidth = 0.4),
  axis.ticks   = element_line(linewidth = 0.4),
  strip.background = element_rect(linewidth = 0.4)
)
# E's x ticks are set after `&` (which would otherwise reset them); other panels' x ticks at AXIS_PT
composite[[2]] <- composite[[2]] & theme(axis.text.x = element_text(size = AXIS_PT))
# every row: a thin top band that holds the tags (tag 'plot' location is anchored at the plot area's
# top edge; vjust = 0 puts the tag above it) so they don't sit on y titles / bar labels
TAG_BAND <- margin(t = 12, r = 2, b = 1, l = 1)
composite[[2]] <- composite[[2]] & theme(plot.margin = TAG_BAND)
# extra gap left of C and D (B|C, C|D) for readability
GAP_LEFT <- margin(t = 12, r = 2, b = 1, l = 16)
composite[[2]][[2]] <- composite[[2]][[2]] + theme(plot.margin = GAP_LEFT)
composite[[2]][[3]] <- composite[[2]][[3]] + theme(plot.margin = margin(t = 12, r = 2, b = 1, l = 26))  # D nudged right (was l = 16)
# B-D tags nudged up into the white space under A's captions
composite[[2]] <- composite[[2]] & theme(plot.tag = element_text(size = TAG_PT, face = 'bold', hjust = 0, vjust = -0.6))
# A gets the same band (its tag would otherwise sit on the plant photo, now that A spans the full width)
composite[[1]] <- composite[[1]] + theme(plot.margin = TAG_BAND)
composite[[3]] <- composite[[3]] + theme(plot.margin = TAG_BAND) + theme(axis.text.x = element_text(size = TRINUC_PT, angle = 90, hjust = 1, vjust = 0.5))
composite[[3]] <- composite[[3]] + theme(strip.background = element_blank(),
  strip.text.x = element_text(size = AXIS_PT, margin = margin(t = 1, r = 2, b = 6, l = 2)))  # room for the class bars  # E: no strip boxes; SD/LD line drawn by GeomRowLine

composite_width  <- COMPOSITE_WIDTH
composite_height <- ROW1_HEIGHT + ROW2_HEIGHT + ROW3_HEIGHT

ggsave(snakemake@output$png, plot = composite, width = composite_width, height = composite_height, dpi = 300)
ggsave(snakemake@output$pdf, plot = composite, width = composite_width, height = composite_height, device = cairo_pdf)
