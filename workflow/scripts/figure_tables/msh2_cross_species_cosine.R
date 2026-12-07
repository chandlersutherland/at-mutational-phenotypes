# Fig 3H input: Arabidopsis msh2 SBS96 delta (msh2 rate - WT rate per channel; rate = pooled unique SNV sites /
# pooled per-substitution opportunity, count_sub) from the strategy's trinuc tables, then cosine vs the other species'
# MSH2 deltas (rule cs_analyze). Non-Arabidopsis pairs are copied from the cross-species cosine table. No bootstrap
# CI for the Arabidopsis pairs (ci columns NA). WT = Fig 1 SD plants, all libraries.
# Usage: Rscript msh2_cross_species_cosine.R <strategy> <out.tsv> <delta.tsv> <delta_cosine.tsv>
suppressMessages(library(tidyverse))
a <- commandArgs(trailingOnly = TRUE)
strat <- a[1]
stopifnot(length(a) == 4)   # strategy, output tsv, other-species delta + delta-cosine tables (rule cs_analyze)
out_tsv <- a[2]
delta_tsv <- a[3]
cosine_tsv <- a[4]
st <- read_csv('config/sample_file.csv', col_types = cols(.default = 'c')) %>% mutate(g = str_trim(genotype))
libs <- st %>% filter(tissue == 'leaf', day_length == 'SD', seq_id != '20240809_Col_0_pilot',
                      g %in% c('Col-0 26', 'msh2'))
tri <- map_dfr(sprintf('results/dupcaller/%s/%s/nuclear/%s/trinuc_mut_counts.csv', libs$seq_id, strat, libs$sample_id),
               read_csv, show_col_types = FALSE) %>%
  left_join(libs %>% select(sample = sample_id, g), by = 'sample')
rate <- tri %>% group_by(g, pyrcontext, pyrsub) %>%
  summarise(n = sum(mut_counts), opp = sum(count_sub), .groups = 'drop') %>%
  mutate(rate = if_else(opp > 0, n / opp, NA_real_),
         channel = paste0(str_sub(pyrcontext, 1, 1), '[', pyrsub, ']', str_sub(pyrcontext, 3, 3)))
delta_at <- rate %>% select(channel, g, rate) %>% pivot_wider(names_from = g, values_from = rate) %>%
  transmute(channel, delta = msh2 - `Col-0 26`)
others <- read_tsv(delta_tsv, show_col_types = FALSE) %>%
  filter(gene == 'MSH2', species != 'Arabidopsis') %>% select(contrast, species, channel, delta)
cosine <- function(a, b) { ok <- !is.na(a) & !is.na(b); sum(a[ok] * b[ok]) / sqrt(sum(a[ok]^2) * sum(b[ok]^2)) }
new <- map_dfr(c('Arabidopsis', unique(others$species)), function(sp) {
  b <- if (sp == 'Arabidopsis') delta_at else others %>% filter(species == sp) %>% select(channel, delta)
  j <- delta_at %>% inner_join(b, by = 'channel', suffix = c('_a', '_b'))
  stopifnot(nrow(j) == 96)
  tibble(metric = 'SBS96 delta', contrast_a = 'msh2_arabidopsis',
         contrast_b = if (sp == 'Arabidopsis') 'msh2_arabidopsis' else unique(others$contrast[others$species == sp]),
         gene_a = 'MSH2', gene_b = 'MSH2', species_a = 'Arabidopsis', species_b = sp, same_gene = 'True',
         cosine = cosine(j$delta_a, j$delta_b), ci_lo = NA_real_, ci_hi = NA_real_)
})
old <- read_tsv(cosine_tsv, show_col_types = FALSE,
                col_types = cols(.default = 'c')) %>%
  filter(!(contrast_a == 'msh2_arabidopsis' | contrast_b == 'msh2_arabidopsis'))
out <- bind_rows(old, new %>% mutate(across(everything(), as.character)))
print(new %>% select(species_b, cosine))
write_tsv(out, out_tsv)
