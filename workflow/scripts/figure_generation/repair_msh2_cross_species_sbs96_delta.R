library(tidyverse)
library(ggh4x)

source(file.path(snakemake@scriptdir, 'palette.R'))

# Supplementary Figure 4C: MSH2 knockout - WT SBS96 delta (rate per trinucleotide site,
# bootstrap 95% CI) for Arabidopsis (e20), S. cerevisiae, human and chicken, from the cross-species agent
# table results/cross_species/sbs96_delta.tsv (columns delta, delta_lo,
# delta_hi). Restyled in R from that report's fig1_sbs96_delta_MSH2.png so it composites natively.
# Units differ by species (per sample for Arabidopsis/chicken, per time unit for yeast/human), so each row
# has its own free y axis and its power-of-ten scale in the row label.

# rows are chosen by contrast id (params$contrasts, from cross_species_contrasts.tsv) so genes
# can be mixed: Supp Fig 4C = MSH2 yeast / human / chicken + ATM human (Arabidopsis msh2 dropped, redundant with
# Fig 4E). Older params gene / species still work when contrasts is not given (defaults = MSH2, 4 species).
HEIGHT  <- if (is.null(snakemake@params$height)) 6.5 else snakemake@params$height
TEXT_PT <- 10
TICK_PT <- 7

ct_all <- read_tsv(snakemake@input$contrasts, show_col_types = FALSE)
CONTRASTS <- if (!is.null(snakemake@params$contrasts)) snakemake@params$contrasts else {
  gene <- if (is.null(snakemake@params$gene)) 'MSH2' else snakemake@params$gene
  sp   <- if (is.null(snakemake@params$species)) c('Arabidopsis', 'S. cerevisiae', 'Human', 'Chicken') else snakemake@params$species
  ct_all$contrast[ct_all$gene == gene & ct_all$species %in% sp][order(match(ct_all$species[ct_all$gene == gene & ct_all$species %in% sp], sp))]
}
contrasts <- ct_all %>% filter(contrast %in% CONTRASTS) %>% distinct(contrast, gene, species, n_ko, n_wt, normalize)
stopifnot(nrow(contrasts) == length(CONTRASTS))
GENES <- unique(contrasts$gene)

d <- read_tsv(snakemake@input$delta, show_col_types = FALSE) %>%
  filter(contrast %in% CONTRASTS) %>%
  mutate(sub = str_match(channel, '\\[(.>.)\\]')[, 2],
         context = paste0(substr(channel, 1, 1), substr(channel, 3, 3), substr(channel, 7, 7)))
stopifnot(nrow(d) == 96 * length(CONTRASTS))

# gene named in the row label only when the panel mixes genes
scale_df <- d %>% group_by(contrast) %>%
  summarise(exp10 = floor(log10(max(abs(delta_hi), na.rm = TRUE))), .groups = 'drop') %>%
  left_join(contrasts, by = 'contrast') %>%
  mutate(unit = if_else(normalize == 'per_time', 'per site per time unit', 'per site per sample'),
         # plotmath row labels -- binomial species names ('S. cerevisiae') italic, real
         # superscript scale ('x10^-8' was printed raw). Three lines = nested atop(), textstyle() keeps full size.
         sp_pm = if_else(grepl('^[A-Z]\\. [a-z]', species), sprintf('italic("%s")', species), sprintf('"%s"', species)),
         head = if (length(GENES) > 1) sprintf('"%s KO,"~%s', gene, sp_pm) else sp_pm,
         row = sprintf('atop(textstyle(%s), textstyle(atop(textstyle("(n = %d KO / %d WT)"), textstyle("×"*10^%d~"%s"))))',
                       head, n_ko, n_wt, exp10, unit))

plot_df <- d %>% select(-gene, -species, -n_ko, -n_wt, -normalize) %>% left_join(scale_df, by = 'contrast') %>%
  mutate(across(c(delta, delta_lo, delta_hi), ~ .x / 10^exp10),
         row = factor(row, levels = scale_df$row[match(CONTRASTS, scale_df$contrast)]),
         context = fct_inorder(context))
YLAB <- if (length(GENES) > 1) expression(Delta * ' SNV rate, KO - WT') else
  bquote(Delta * ' SNV rate, ' * italic(.(GENES)) * ' KO - WT')

p <- ggplot(plot_df, aes(x = context, y = delta, fill = sub)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = 'grey40') +
  geom_col(width = 0.8) +
  geom_linerange(aes(ymin = delta_lo, ymax = delta_hi), linewidth = 0.25, colour = 'grey20') +
  scale_fill_manual(values = sub_colors, guide = 'none') +
  facet_grid2(row ~ sub, scales = 'free', space = 'free_x', independent = 'none',
              labeller = labeller(row = label_parsed)) +
  # same y label style in every row -- one decimal everywhere ('0.0', '2.0', not '0' / '0.00')
  scale_y_continuous(breaks = scales::breaks_pretty(n = 3), labels = scales::label_number(accuracy = 0.1)) +
  labs(x = NULL, y = YLAB) +
  theme_paper(base_size = TEXT_PT) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = TICK_PT),
        axis.ticks.x = element_blank(), panel.spacing.x = unit(2, 'pt'), panel.spacing.y = unit(6, 'pt'),
        strip.background.x = element_rect(fill = 'white'),
        strip.text.y = element_text(angle = 0, hjust = 0, size = TEXT_PT - 2))

ggsave(snakemake@output$png, plot = p, width = 12, height = HEIGHT, dpi = 300)
ggsave(snakemake@output$pdf, plot = p, width = 12, height = HEIGHT, device = cairo_pdf)
saveRDS(p, snakemake@output$rds)
