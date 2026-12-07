library(ggplot2)
library(patchwork)

source(file.path(snakemake@scriptdir, 'palette.R'))
source(file.path(snakemake@scriptdir, 'strip_lines.R'))  # STRIP_LINE_GAP needed when panel rds draw

# Supplementary Figure 3 (extended tissue figure). Patchwork from each panel's rds:
#   A  SBS96 absolute rate per tissue (sfig3_sbs96_tissue.R; strip-line facets)
#   B  ID83 indel rate per tissue (repair_id83.R, group_col = 'tissue')
#   C  relative indel contribution per tissue, right of B (fig2_tissue_indel_class.R; optional $panel_indel_class)
#   D  shared-mutation heatmap, read VAF (fig2_E_read_vaf.R, keep_low_coverage; optional $panel_c -- strategies
#      without --rescue have none)
#   E  SNV rate per tissue-matched expression quartile, right of D (tissue_expr_quartile_rate.R; optional $panel_expr)
# supplementary standard -- PAPER_PT text everywhere, SUPP_WIDTH wide (palette.R).
tick <- function(p, pt) paper_text(p, keep = 'axis.text.x') + theme(axis.text.x = element_text(size = pt))
p_a <- tick(readRDS(snakemake@input$panel_a), SUPP_TICK_PT)
# B (ID83) on its own row; C (relative indel contribution, legend right) | D (expression quartile) in a row;
# shared heatmap (E) last. Tags follow reading order.
p_b <- tick(readRDS(snakemake@input$panel_id83), SUPP_TICK_PT + 1) +
  theme(strip.text.y = element_text(angle = -90, hjust = 0.5, margin = margin(l = 5)))  # tissue labels rotated, as A
p_ic <- if (!is.null(snakemake@input$panel_indel_class)) paper_text(readRDS(snakemake@input$panel_indel_class)) else NULL
p_e  <- if (!is.null(snakemake@input$panel_expr)) paper_text(readRDS(snakemake@input$panel_expr)) else NULL
p_d  <- if (!is.null(snakemake@input$panel_c)) paper_text(readRDS(snakemake@input$panel_c)) else NULL
row3 <- if (!is.null(p_ic) && !is.null(p_e)) (p_ic | p_e) + plot_layout(widths = c(1, 1.1)) else if (!is.null(p_ic)) p_ic else p_e
# A / B / E freed from the left-edge alignment with C's long class labels (was a wide gap between
# y title and axis, panels indented); row heights trimmed to cut white space
rows <- Filter(Negate(is.null), list(free(p_a), free(p_b), row3, if (!is.null(p_d)) free(p_d)))
heights <- c(3.0, 2.6, 2.4, 2.4)[!vapply(list(p_a, p_b, row3, p_d), is.null, logical(1))]
composite <- wrap_plots(rows, ncol = 1, heights = heights)
composite <- composite + plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(size = FIG_TAG_PT, face = 'bold'))

save_supp(composite, snakemake@output$png, snakemake@output$pdf, height = sum(heights))
