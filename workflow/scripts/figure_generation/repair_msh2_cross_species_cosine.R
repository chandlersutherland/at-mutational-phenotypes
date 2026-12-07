# Fig 4 H: cosine similarity of msh2 SBS96 delta signatures (KO - WT rate per
# trinucleotide opportunity) across species. Lower triangle incl. the diagonal.
# Source table: msh2-atm-spectra 04_analyze.py -> cross_species_sbs96_delta_cosine.tsv
# CI (sample bootstrap, 1000 draws) is kept in the output tsv only, not drawn.
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})
source(file.path(snakemake@scriptdir, 'palette.R'))  # theme_paper

AXIS_PT <- 10
CELL_PT <- 9

species_order <- c('Arabidopsis', 'S. cerevisiae', 'Human', 'Chicken')
binomial <- c('Arabidopsis' = 'A. thaliana', 'S. cerevisiae' = 'S. cerevisiae',
              'Human' = 'H. sapiens', 'Chicken' = 'G. gallus')
source_study <- c('Arabidopsis' = '(this study)', 'S. cerevisiae' = '(Liu & Zhang 2021)',
                  'Human' = '(Zou et al. 2021)', 'Chicken' = '(N\u00e9meth et al. 2020)')
# y labels (binomial over study) are drawn as text outside the panel rather than
# plotmath atop(), whose line gap is fixed and too wide; LINE_GAP is in tile units
LINE_GAP <- 0.14
# positions/text precomputed as columns: the saved rds is rebuilt in figure4_composite.R,
# where these script-level variables don't exist
ylab <- tibble(y = seq_along(species_order), sp = rev(species_order)) |>
  mutate(y_top = y + LINE_GAP, y_bot = y - LINE_GAP,
         top = unname(binomial[sp]), bot = unname(source_study[sp]))

cos <- read.delim(snakemake@input$cosine_tsv, stringsAsFactors = FALSE) |>
  filter(metric == 'SBS96 delta', gene_a == 'MSH2', gene_b == 'MSH2')

# Keep each pair once, oriented so x comes before y in species_order (lower triangle + diagonal)
tri <- cos |>
  mutate(ia = match(species_a, species_order), ib = match(species_b, species_order),
         x = species_order[pmin(ia, ib)], y = species_order[pmax(ia, ib)]) |>
  distinct(x, y, .keep_all = TRUE) |>
  mutate(x = factor(x, levels = species_order),
         y = factor(y, levels = rev(species_order)),
         label = sprintf('%.2f', cosine),
         text_col = ifelse(cosine > 0.6, 'white', 'black'))

p <- ggplot(tri, aes(x, y, fill = cosine)) +
  geom_tile(colour = 'white', linewidth = 0.8) +
  geom_text(aes(label = label, colour = text_col), size = CELL_PT / .pt) +
  scale_colour_identity() +
  scale_fill_distiller(palette = 'Blues', direction = 1, limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c('0', '0.5', '1'),
                       name = 'SNV cosine similarity',
                       guide = guide_colourbar(direction = 'horizontal', title.position = 'top',
                                               title.hjust = 1)) +
  geom_text(data = ylab, aes(x = 0.4, y = y_top, label = top), inherit.aes = FALSE,
            hjust = 1, fontface = 'italic', size = AXIS_PT / .pt) +
  geom_text(data = ylab, aes(x = 0.4, y = y_bot, label = bot), inherit.aes = FALSE,
            hjust = 1, size = AXIS_PT / .pt) +
  # Δmsh2 in the Fig 4 msh2 colour; the legend title below it completes the phrase
  annotate('text', x = 4.5, y = 4.5, label = 'Delta*italic("msh2")', parse = TRUE,
           hjust = 1, vjust = 1, size = 12 / .pt, colour = repair_genotype_colors[['msh2']]) +
  scale_x_discrete(labels = unname(binomial[species_order])) +
  coord_equal(clip = 'off') +
  labs(x = NULL, y = NULL) +
  theme_paper(base_size = AXIS_PT) +
  theme(axis.text = element_text(size = AXIS_PT), axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = 'italic'),
        axis.text.y = element_blank(), plot.margin = margin(5, 5, 5, 95),
        axis.ticks = element_blank(), axis.line = element_blank(), panel.grid = element_blank(),
        panel.border = element_blank(), panel.background = element_blank(),
        legend.title = element_text(size = AXIS_PT), legend.text = element_text(size = AXIS_PT),
        legend.key.height = unit(0.25, 'cm'), legend.key.width = unit(0.35, 'cm'),
        legend.background = element_blank(),
        legend.position = 'inside', legend.position.inside = c(1, 0.925), legend.justification = c(1, 1))

saveRDS(p, snakemake@output$rds)
write.table(tri |> select(species_x = x, species_y = y, cosine, ci_lo, ci_hi),
            snakemake@output$tsv, sep = '\t', quote = FALSE, row.names = FALSE)
# ragg: plotmath italic() letter-spaces badly on the default png device
ggsave(snakemake@output$png, p, width = 3.9, height = 3.6, dpi = 300, device = ragg::agg_png)
ggsave(snakemake@output$pdf, p, width = 3.9, height = 3.6, device = cairo_pdf)
