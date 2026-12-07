library(ggplot2)
library(patchwork)

source(file.path(snakemake@scriptdir, 'palette.R'))
source(file.path(snakemake@scriptdir, 'strip_lines.R'))  # STRIP_LINE_GAP needed when panel rds draw

# DNA repair figure composite: paper Figure 3 (rules/files keep the fig4 names; the paper name is
# set in figures.smk FINAL_FIGURE_MAP). 8 in wide, all text PAPER_PT (8 pt), stars PAPER_STAR_PT (palette.R).
#   row 1: A = rosette photos + glyphs (plant_pictures_panel.R) | B / C = nuclear SNV / indel rate, log10
#          (repair_burden_log10.R) | D = indel rate fold change vs WT per class (repair_indel_class_foldchange.R)
#   row 2: E = mutant - WT SBS96 rate (sbs96_delta_vs_wt.R; strip-line facets, stars and peak labels drawn there)
#   row 3: F = observed / expected SNVs, genic / intergenic / TE, stars = O/E vs 1
#          (repair_genic_intergenic_te_foldchange.R) | G = SNV rate by atlas expression quartile, mutant vs WT
#          stars (repair_leaf_expr_quartile_rate.R) | H = msh2 cross-species cosine (repair_msh2_cross_species_cosine.R)
# E's restyle (strip lines, n labels, star / peak labels) and G's centred x title moved into the
# panel scripts; this script only sizes text (paper_text) and lays the panels out.

TAG_POS <- theme(plot.tag.position = c(0, 1))
plants     <- paper_text(readRDS(snakemake@input$plants_rds))
snv        <- paper_text(readRDS(snakemake@input$snv_rds)) + TAG_POS + theme(plot.margin = margin(12, 3, 2, 3))
indel      <- paper_text(readRDS(snakemake@input$indel_rds)) + TAG_POS + theme(plot.margin = margin(12, 3, 2, 3))
# D narrow: axis title on two lines
foldchange <- paper_text(readRDS(snakemake@input$foldchange_rds)) + TAG_POS +
  labs(y = 'Indel rate fold change\nvs WT (log scale)') +
  theme(plot.margin = margin(2, 10, 2, 3))  # 11-23 night: room for the top '***' (was clipped at the right edge)
foldchange$coordinates$clip <- 'off'
# E keeps its 5 pt trinucleotide ticks; its stars / peak labels keep the panel's sizes (.keep_size)
sbs96      <- paper_text(readRDS(snakemake@input$sbs96_rds), keep = 'axis.text.x') + TAG_POS +
  theme(plot.margin = margin(2, 12, 2, 3))  # room for the 'msh2' row label
oe         <- paper_text(readRDS(snakemake@input$oe_rds)) + TAG_POS
expr_q     <- paper_text(readRDS(snakemake@input$expr_rds)) + theme(plot.tag.position = c(0.04, 1))
# H: species labels are drawn left of the tiles (clip off) into the left margin
cosine     <- paper_text(readRDS(snakemake@input$cosine_rds)) + theme(plot.tag.position = c(-0.42, 1),
                                                                     plot.margin = margin(2, 3, 2, 78))

row1 <- ((wrap_elements(full = plants) + TAG_POS) | free(snv, side = 't') | free(indel, side = 't') | foldchange) +
  plot_layout(widths = c(0.9, 1.9, 1.9, 1.9))
row2 <- free(sbs96)
fg   <- (oe | plot_spacer() | expr_q) + plot_layout(widths = c(1, 0.08, 1))
row3 <- (free(fg, side = 'b') | cosine) + plot_layout(widths = c(2.08, 0.9))

ROW_H <- c(2.3, 3.9, 2.6)
composite <- (row1 / row2 / row3) +
  plot_layout(heights = ROW_H) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(size = FIG_TAG_PT, face = 'bold', hjust = 0, vjust = 1), plot.tag.location = 'plot')

ggsave(snakemake@output$png, plot = composite, width = 8, height = sum(ROW_H), dpi = 300)
ggsave(snakemake@output$pdf, plot = composite, width = 8, height = sum(ROW_H), device = cairo_pdf)
