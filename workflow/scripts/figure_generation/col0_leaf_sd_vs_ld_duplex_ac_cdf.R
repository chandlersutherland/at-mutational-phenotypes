suppressMessages(library(tidyverse))

source(file.path(snakemake@scriptdir, 'palette.R'))

# Figure 1 panel B: ECDF of duplex AC (number of duplex
# bundles calling each mutation) for Col-0 leaf SD vs LD, SNV and indel
# overlaid in one panel, replacing the VAF histogram (vaf_col0_sd.R). Styled
# after the Fig 2 tissue panel (fig2_tissue_read_vaf_cdf.R, duplex AC ECDF).
# Same 7 plants as the rest of Figure 1 (every library, col_0_1-8 = its 7 libraries pooled), nuclear PASS calls.
# Duplex AC = PASS rows for the site in the uncollapsed *_snv.vcf /
# *_indel.vcf (one row per duplex molecule); sites from the collapsed
# *_pass.vcf (one row per site).
# Test: SD vs LD per mutation type on the fraction of calls supported by >= 2 duplex
# bundles, plants as replicates: quasibinomial GLM (qp_rate_helpers.R qb_prop_test; dispersion floored at 1,
# Wald t), BH over the two types.
# Inputs: $snv, $indel (collapsed PASS), $snv_all, $indel_all (uncollapsed),
#   $sample_meta. Outputs: $png, $pdf, $rds, $tsv (tests).

AXIS_PT <- 10
excluded_individuals <- character(0)
nuclear_chroms <- paste0('Chr', 1:5)

representatives <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) %>%
  filter(genotype == 'Col-0 26', tissue == 'leaf', day_length %in% c('SD', 'LD'),
         !individual %in% excluded_individuals) %>%
  select(sample_id, individual, day_length)
# every library of the 7 plants (col_0_1-8's 7 fmol-series libraries pooled into
# one plant), ECDF pooled per condition
stopifnot(n_distinct(representatives$individual) == 7)

keep_rep <- function(paths) keep(paths, ~ basename(dirname(.x)) %in% representatives$sample_id)

read_rows <- function(path) {
  lines <- read_lines(path)
  lines <- lines[!str_starts(lines, '#')]
  f <- str_split_fixed(lines, '\t', 8)
  tibble(sample_id = basename(dirname(path)), chrom = f[, 1], pos = as.integer(f[, 2]),
         ref = f[, 4], alt = f[, 5], filter = f[, 7]) %>%
    filter(filter == 'PASS', chrom %in% nuclear_chroms)
}
sites <- function(paths, type) {
  map_dfr(keep_rep(paths), read_rows) %>% distinct(sample_id, chrom, pos, ref, alt) %>% mutate(type = type)
}
bundles <- function(paths) {
  map_dfr(keep_rep(paths), read_rows) %>% count(sample_id, chrom, pos, ref, alt, name = 'duplex_ac')
}

calls <- bind_rows(sites(snakemake@input$snv, 'SNV'), sites(snakemake@input$indel, 'Indel')) %>%
  left_join(bind_rows(bundles(snakemake@input$snv_all), bundles(snakemake@input$indel_all)),
            by = c('sample_id', 'chrom', 'pos', 'ref', 'alt')) %>%
  left_join(representatives, by = 'sample_id') %>%
  mutate(type = factor(type, levels = c('SNV', 'Indel')),
         day_length = factor(day_length, levels = c('SD', 'LD')))
stopifnot(n_distinct(calls$individual) == 7, !anyNA(calls$duplex_ac))

# plant-aware proportion test (qp_rate_helpers.R qb_prop_test), as every CDF panel: per type,
# per-plant fraction of calls supported by >= 2 duplex bundles, quasibinomial GLM SD vs LD (one row per plant),
# Pearson dispersion floored at 1, Wald t on the log odds ratio; BH across SNV and indel. No depth covariate.
source(file.path(snakemake@scriptdir, 'qp_rate_helpers.R'))
per_plant <- calls %>% group_by(type, day_length, individual) %>%
  summarise(n_multi = sum(duplex_ac >= 2), n_sites = n(), .groups = 'drop')
tests <- per_plant %>% group_by(type) %>% group_modify(function(d, key) {
  r <- qb_prop_test(d %>% mutate(day_length = as.character(day_length)), 'day_length', list(c('LD', 'SD')))
  tibble(n_plants_SD = sum(d$day_length == 'SD'), n_plants_LD = sum(d$day_length == 'LD'),
         n_SD = r$total_ref, n_LD = r$total_test, frac_ac2_SD = r$frac_ref, frac_ac2_LD = r$frac_test,
         odds_ratio_LD_vs_SD = r$odds_ratio, or_lower = r$ci_low, or_upper = r$ci_high,
         dispersion = r$dispersion, df = r$df, test = r$method, p = r$p)
}) %>% ungroup() %>%
  mutate(p_adj = p.adjust(p, 'BH'),
         stars = case_when(is.na(p_adj) ~ 'ns', p_adj < 0.001 ~ '***', p_adj < 0.01 ~ '**', p_adj < 0.05 ~ '*', TRUE ~ 'ns'))
print(tests, width = Inf)
write_tsv(tests, snakemake@output$tsv)

# one pooled line per condition (day length x type; plants pooled), matching Fig 2E / 5D;
# was one line per plant. Significance = a star next to the LD line (test is LD vs SD) in the LD colour,
# nothing drawn when ns; no text header.
star_lab <- calls %>% filter(day_length == 'LD') %>% group_by(type) %>%
  summarise(y = mean(duplex_ac == 1), .groups = 'drop') %>%
  left_join(tests %>% select(type, stars), by = 'type') %>%
  mutate(slot = as.integer(type), day_length = factor('LD', levels = c('SD', 'LD'))) %>%
  cdf_star_df()

p <- ggplot(calls, aes(x = duplex_ac, color = day_length, linetype = type,
                      group = interaction(day_length, type))) +
  stat_ecdf(geom = 'step', linewidth = 0.8) +
  geom_text(data = star_lab, aes(x = x, y = y, label = stars, color = day_length), inherit.aes = FALSE,
            vjust = 0.2, size = (AXIS_PT + 2) / .pt, show.legend = FALSE) +
  scale_color_manual(values = day_length_colors[c('SD', 'LD')], name = NULL) +
  scale_linetype_manual(values = c(SNV = 'solid', Indel = 'dashed'), name = NULL) +
  scale_x_continuous(trans = 'log2', breaks = 2^(0:6)) +
  labs(x = 'No. of duplex bundles', y = 'Cumulative fraction of mutations') +
  theme_paper(base_size = AXIS_PT) +
  theme(axis.text = element_text(size = AXIS_PT), axis.title = element_text(size = AXIS_PT),
        legend.text = element_text(size = AXIS_PT), legend.key.width = unit(1.2, 'lines'),
        legend.position = 'inside', legend.position.inside = c(0.98, 0.22),
        legend.justification = c(1, 0), legend.background = element_blank(),
        legend.box = 'horizontal')

ggsave(snakemake@output$png, p, width = 4, height = 3.5, dpi = 300)
ggsave(snakemake@output$pdf, p, width = 4, height = 3.5, device = cairo_pdf)
saveRDS(p, snakemake@output$rds)
