library(ggplot2)
library(patchwork)

source(file.path(snakemake@scriptdir, 'palette.R'))
source(file.path(snakemake@scriptdir, 'strip_lines.R'))  # STRIP_LINE_GAP needed when panel rds draw

# Supplementary Figure 5 (autoimmune lines vs WT). Patchwork from each panel's rds:
#   A  observed / expected SNVs, genic / intergenic / TE, stars = O/E vs 1 (repair_genic_intergenic_te_foldchange.R)
#   B  duplex depth across UNI by haplotype per uni-1D/+ plant + gene model (uni_gene_duplex_coverage.R; a patchwork)
#   C  mutant - WT SBS96 rate, no peak labels (sbs96_delta_vs_wt.R; strip-line facets drawn there)
#   D  ID83 indel rate, WT + autoimmune mutants (repair_id83.R)
# strand bias, indel CDF and defense gene-set panels removed; supplementary standard -- PAPER_PT
# text, SUPP_WIDTH wide (palette.R); the SBS96 restyle that was copied from the Fig 3 composite now lives in the panel.
tick <- function(p, pt) paper_text(p, keep = 'axis.text.x') + theme(axis.text.x = element_text(size = pt))
oe      <- paper_text(readRDS(snakemake@input$foldchange_rds), star_pt = PAPER_PT)  # 11-23 night: 5 dodged bars, 10 pt '***' ran together
uni_cov <- paper_text(readRDS(snakemake@input$uni_cov_rds))
sbs96   <- tick(readRDS(snakemake@input$sbs96_rds), SUPP_TICK_PT)
id83    <- tick(readRDS(snakemake@input$id83_rds), SUPP_TICK_PT + 1) +
  theme(strip.text.y = element_text(angle = -90, hjust = 0.5, margin = margin(l = 5)))  # genotype labels rotated, as C

row1 <- (oe | wrap_elements(full = uni_cov)) + plot_layout(widths = c(1, 1.3))  # B is a patchwork: one tag
ROW_H <- c(3.4, 0.6 + 1.0 * length(levels(sbs96$data$row)), 4.6)
composite <- (row1 / free(sbs96) / id83) +
  plot_layout(heights = ROW_H) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(size = FIG_TAG_PT, face = 'bold', hjust = 0, vjust = 1),
        plot.tag.location = 'plot', plot.tag.position = c(0, 1))

save_supp(composite, snakemake@output$png, snakemake@output$pdf, height = sum(ROW_H))
