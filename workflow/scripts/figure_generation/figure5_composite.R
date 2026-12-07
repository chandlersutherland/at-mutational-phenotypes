library(ggplot2)
library(patchwork)

source(file.path(snakemake@scriptdir, 'palette.R'))
source(file.path(snakemake@scriptdir, 'strip_lines.R'))  # STRIP_LINE_GAP needed when panel rds draw

# Autoimmune figure composite: paper Figure 4 (rules/files keep the fig5 names; the paper name is
# set in figures.smk FINAL_FIGURE_MAP). 6.5 x 8 in, all text PAPER_PT (8 pt), stars PAPER_STAR_PT (palette.R).
#   row 1: A = rosette photos + glyphs (plant_pictures_panel.R) | B / C = nuclear SNV / indel rate per plant
#          (autoimmune_nuclear_burden.R; shared y, C on 0-1)
#   row 2: D = SBS6 rate per genotype (autoimmune_sbs6_rate.R) | E = duplex-bundle CDF, SNV | Indel
#          (autoimmune_duplex_molecule_cdf.R)
#   row 3: F = SNV rate by atlas expression quartile, mutant vs WT stars (repair_leaf_expr_quartile_rate.R)
#          | G = uni-1D/+ NLR mutations on the gene models (autoimmune_nlr_domain_map.R)
# every panel-specific style (point sizes, 45-degree labels, rotated strip labels, CDF line
# weight / key / star positions / axis title, F's centred x title, G's trimmed y range) is drawn by the panel scripts
# from rule params; this script only sizes text (paper_text) and lays the panels out.
# Inputs: plants_rds, burden_rds (list snv / indel), sbs6_rds, cdf_rds, expr_rds, nlr_rds. Outputs: png, pdf.

TAG_POS <- theme(plot.tag.position = c(0, 1))
plants <- paper_text(readRDS(snakemake@input$plants_rds))
burden <- readRDS(snakemake@input$burden_rds)
snv    <- paper_text(burden$snv) + TAG_POS + theme(plot.margin = margin(10, 3, 2, 3))  # room for B's top bracket
indel  <- paper_text(burden$indel) + TAG_POS
snv$coordinates$clip <- 'off'
sbs6   <- paper_text(readRDS(snakemake@input$sbs6_rds)) + TAG_POS
cdf    <- paper_text(readRDS(snakemake@input$cdf_rds)) + TAG_POS + theme(plot.margin = margin(2, 3, 2, 12))  # tag clear of the y title
expr_q <- paper_text(readRDS(snakemake@input$expr_rds)) + TAG_POS
# F's genotype key sits under G (one row) instead of above F, so row 3 can be shorter
f_key  <- local({
  g <- ggplotGrob(expr_q + guides(colour = guide_legend(nrow = 1)) + theme(legend.position = 'bottom'))
  g$grobs[[grep('^guide-box-bottom', g$layout$name)]]
})
expr_q <- expr_q + theme(legend.position = 'none')
nlr    <- paper_text(readRDS(snakemake@input$nlr_rds)) + TAG_POS +
  theme(plot.margin = margin(2, 3, 0, 3), plot.title = element_text(margin = margin(0, 0, 8, 14)))  # title clear of the TG del label

ROW_H <- c(2.4, 3.6, 2.1)
G_FRAC <- 0.88              # G = top G_FRAC of row 3, F's key below it
# zero-width trailing spacer: patchwork errors (split.default in simplify_gt.free_table) when a nested row holds only
# wrap_elements + free() plots
row1 <- ((wrap_elements(full = plants) + TAG_POS) | free(snv, side = 't') | free(indel, side = 't') | plot_spacer()) +
  plot_layout(widths = c(0.5, 2.6, 2.3, 0.001))
row2 <- (sbs6 | (wrap_elements(full = cdf) + TAG_POS)) + plot_layout(widths = c(0.8, 1.2))
row3 <- (expr_q | plot_spacer() | ((nlr / wrap_elements(full = f_key, ignore_tag = TRUE)) + plot_layout(heights = c(G_FRAC, 1 - G_FRAC)))) +
  plot_layout(widths = c(0.75, 0.03, 1.45))  # F thinner (was 1 : 1.2)

composite <- (row1 / row2 / row3) +
  plot_layout(heights = ROW_H) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(size = FIG_TAG_PT, face = 'bold', hjust = 0, vjust = 1), plot.tag.location = 'plot')

H <- sum(ROW_H) + 0.1
ggsave(snakemake@output$png, plot = composite, width = 6.5, height = H, dpi = 300, limitsize = FALSE)
ggsave(snakemake@output$pdf, plot = composite, width = 6.5, height = H, device = cairo_pdf, limitsize = FALSE)
