library(ggplot2)
library(patchwork)

source(file.path(snakemake@scriptdir, 'palette.R'))
source(file.path(snakemake@scriptdir, 'strip_lines.R'))  # STRIP_LINE_GAP needed when panel rds draw

# Supplementary Figure 4 (extended repair figure). Patchwork from each panel's rds:
#   A  ID83 indel rate, msh2 (repair_id83.R; msh2 row only)
#   B  KO - WT SBS96 delta: MSH2 yeast / human / chicken + ATM human (repair_msh2_cross_species_sbs96_delta.R;
#      input name panel_c)
# transcribed/untranscribed strand bias panel removed; supplementary standard -- PAPER_PT text,
# SUPP_WIDTH wide (palette.R).
tick <- function(p, pt) paper_text(p, keep = 'axis.text.x') + theme(axis.text.x = element_text(size = pt))
composite <- wrap_plots(A = tick(readRDS(snakemake@input$panel_a), SUPP_TICK_PT + 1),
                        B = tick(readRDS(snakemake@input$panel_c), SUPP_TICK_PT),
                        design = 'A\nB', heights = c(1, 3.2)) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(size = FIG_TAG_PT, face = 'bold'))

save_supp(composite, snakemake@output$png, snakemake@output$pdf, height = 7.5)
