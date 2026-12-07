library(ggplot2)
library(patchwork)

source(file.path(snakemake@scriptdir, 'palette.R'))
source(file.path(snakemake@scriptdir, 'strip_lines.R'))  # STRIP_LINE_GAP needed when panel rds draw

# Supplementary Figure 1: genome coverage of HpyCH4V NanoSeq libraries; ID83 indel spectra of WT.
#   A: duplex-consensus coverage along each chromosome, 100 kb bins (fig1_genome_coverage.R, KVKCS002A)
#   B: coverage violin per chromosome (optional $panel_violin_rds)
#   B/C: ID83 indel rate, WT leaf SD and LD (repair_id83.R; every library pooled)
# supplementary standard -- PAPER_PT text everywhere, SUPP_WIDTH wide (palette.R).
# Inputs: $panel_a_rds, $panel_b_rds[, $panel_violin_rds]. Outputs: $png, $pdf.
panel_a <- paper_text(readRDS(snakemake@input$panel_a_rds))
panel_b <- paper_text(readRDS(snakemake@input$panel_b_rds), keep = 'axis.text.x')
panel_b <- panel_b + theme(axis.text.x = element_text(size = SUPP_TICK_PT + 1))
# B (violin) on its own row, left-aligned at ~40% width
rows <- list(panel_a); heights <- 1
if (!is.null(snakemake@input$panel_violin_rds)) {
  violin <- paper_text(readRDS(snakemake@input$panel_violin_rds) + xlab('Chromosome') +
                         scale_x_discrete(labels = function(x) sub('^Chr', '', x)))
  rows <- c(rows, list((violin | plot_spacer()) + plot_layout(widths = c(0.4, 0.6)))); heights <- c(heights, 0.9)
}
rows <- c(rows, list(panel_b)); heights <- c(heights, 1.3)

composite <- wrap_plots(rows, ncol = 1) +
  plot_layout(heights = heights) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(size = FIG_TAG_PT, face = 'bold'))

save_supp(composite, snakemake@output$png, snakemake@output$pdf, height = 1.9 * sum(heights) + 0.3)
