suppressMessages({
  library(tidyverse)
  library(ggh4x)
  library(mutspecdist)
})

source(file.path(snakemake@scriptdir, 'palette.R'))

# Figure 2D: 6 substitution classes by tissue. Input: per-sample nuclear trinuc_mut_counts.csv, KVKCS005A
# absent from snakemake@input$tri. Collapsing to 6 classes:
#   rate(class X>Y, tissue) = sum of mut_counts over all contexts / sum of
#   covered-trinucleotide "count" over every context whose centre base is X
# i.e. mutations per covered reference C (or T) bp. AMSD on raw per-sample
# 6-class counts, BH across the 6 tissue pairs, as in the 96-context version.
# Panel D shows the proportion of SNVs per class, with a 'shared' row (see below); the rates feed the cosine
# triangle and the proportion heatmap.
tissue_levels <- c('seed', 'pollen', 'leaf', 'root')
# Panel D font policy: uniform 10pt true-size text, saved at the size it is embedded at in the composite
# (D_WIDTH x D_HEIGHT).
AXIS_PT  <- 10
D_WIDTH  <- 3.2
D_HEIGHT <- 3.6  # = composite ROW2_HEIGHT
sub_levels    <- c('C>A', 'C>G', 'C>T', 'T>A', 'T>C', 'T>G')
cosine_sim <- function(a, b) sum(a * b) / (sqrt(sum(a^2)) * sqrt(sum(b^2)))

sample_meta <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) %>%
  select(sample_id, tissue)
tri_raw <- map_dfr(snakemake@input$tri, read_csv, show_col_types = FALSE) %>%
  left_join(sample_meta, by = c('sample' = 'sample_id')) %>%
  filter(tissue %in% tissue_levels)

# per-sample 6-class counts and reference-base opportunity
sample_counts <- tri_raw %>% filter(!is.na(pyrsub)) %>%
  group_by(sample, tissue, pyrsub) %>% summarise(mut_counts = sum(mut_counts), .groups = 'drop')
# opportunity per sample x class: per-substitution duplex opportunity when the table has it
# (DupCaller v5 count_sub; C>A opportunity is lower than C>T/C>G there), else the reference-base
# (C or T) duplex coverage shared by that base's three classes
sample_opp <- if ('count_sub' %in% names(tri_raw)) {
  tri_raw %>% group_by(sample, tissue, pyrsub) %>% summarise(count = sum(count_sub), .groups = 'drop')
} else {
  tri_raw %>% distinct(sample, tissue, pyrcontext, count) %>%
    mutate(ref = str_sub(pyrcontext, 2, 2)) %>%
    group_by(sample, tissue, ref) %>% summarise(count = sum(count), .groups = 'drop') %>%
    inner_join(tibble(pyrsub = sub_levels, ref = str_sub(sub_levels, 1, 1)), by = 'ref',
               relationship = 'many-to-many') %>%
    select(sample, tissue, pyrsub, count)
}

sbs6_sample <- crossing(distinct(sample_counts, sample, tissue), pyrsub = sub_levels) %>%
  left_join(sample_counts, by = c('sample', 'tissue', 'pyrsub')) %>%
  mutate(mut_counts = coalesce(mut_counts, 0), ref = str_sub(pyrsub, 1, 1))

sbs6_tissue <- sbs6_sample %>%
  group_by(tissue, pyrsub, ref) %>% summarise(mut_counts = sum(mut_counts), .groups = 'drop') %>%
  left_join(sample_opp %>% group_by(tissue, pyrsub) %>% summarise(count = sum(count), .groups = 'drop'),
            by = c('tissue', 'pyrsub')) %>%
  mutate(rate = mut_counts / count,
         tissue = factor(tissue, levels = tissue_levels),
         pyrsub = factor(pyrsub, levels = sub_levels))

# ---- shared row for panel D ----
# SNVs shared across >= 2 tissues of one individual: every shared candidate in
# fig2_E_read_vaf.R's tiles_all (the same set as panel E's grey 'shared' line;
# 64 SNV sites, no duplex-coverage floor -- panel F's subset is 17), each
# (individual, mutation) counted once and folded to the pyrimidine strand.
# A per-bp rate is not defined for shared sites (no meaningful opportunity
# denominator), so panel D shows every row as the proportion of its SNVs in
# each class. No significance test.
# shared row is optional -- left out when the rule passes no shared_tiles
comp <- c(A = 'T', C = 'G', G = 'C', T = 'A')
has_shared <- !is.null(snakemake@input$shared_tiles)
shared_sites <- if (!has_shared) tibble(pyrsub = character(0)) else read_tsv(snakemake@input$shared_tiles, show_col_types = FALSE) %>%
  filter(type == 'SNV') %>%
  distinct(individual, mutation) %>%
  mutate(sub = str_extract(mutation, '[ACGT]>[ACGT]$'),
         ref = str_sub(sub, 1, 1), alt = str_sub(sub, 3, 3),
         pyrsub = if_else(ref %in% c('C', 'T'), sub, paste0(comp[ref], '>', comp[alt])))
stopifnot(!anyNA(shared_sites$pyrsub), all(shared_sites$pyrsub %in% sub_levels))
shared_counts <- count(shared_sites, pyrsub, name = 'mut_counts')

# ---- D: 6-class proportion of SNVs by tissue (+ shared row when shared_tiles is given) ----
# 95% CIs on each row's class proportions: two-stage bootstrap. Tissue rows have only 2-3 samples, too few for a plain sample
# bootstrap, so each draw resamples samples within the tissue and then redraws
# each picked sample's mutations multinomially from its own spectrum. Shared
# row: one unit per site, so resampling sites is the whole bootstrap.
# Percentile intervals, B = 10000. Descriptive only; no test.
N_BOOT <- 10000
boot_prop_ci <- function(m) {
  m <- as.matrix(m)
  two_stage <- any(rowSums(m) > 1)
  draws <- t(replicate(N_BOOT, {
    i <- sample.int(nrow(m), nrow(m), replace = TRUE)
    if (!two_stage) colSums(m[i, , drop = FALSE])
    else rowSums(vapply(i, function(k) if (sum(m[k, ]) == 0) numeric(6)
                        else as.numeric(rmultinom(1, sum(m[k, ]), m[k, ])), numeric(6)))
  }))
  pr <- draws / rowSums(draws)
  tibble(pyrsub = sub_levels, lo = apply(pr, 2, quantile, 0.025), hi = apply(pr, 2, quantile, 0.975))
}
set.seed(42)
d_ci <- bind_rows(
  map_dfr(set_names(tissue_levels), function(t) {
    sbs6_sample %>% filter(tissue == t) %>% select(sample, pyrsub, mut_counts) %>%
      pivot_wider(names_from = pyrsub, values_from = mut_counts) %>%
      select(all_of(sub_levels)) %>% boot_prop_ci()
  }, .id = 'tissue'),
  if (has_shared) map_dfc(set_names(sub_levels), ~ as.numeric(shared_sites$pyrsub == .x)) %>%
    boot_prop_ci() %>% mutate(tissue = 'shared')
)

d_levels <- c(tissue_levels, if (has_shared) 'shared')
d_colors <- c(tissue_colors_fig2[tissue_levels], if (has_shared) c(shared = 'grey55'))
strip_text_colors <- {
  lum <- col2rgb(d_colors[d_levels]) %>% apply(2, function(rgb) sum(rgb * c(0.299, 0.587, 0.114)))
  setNames(if_else(lum > 150, 'black', 'white'), d_levels)
}
sbs6_d <- bind_rows(
  sbs6_tissue %>% transmute(tissue = as.character(tissue), pyrsub = as.character(pyrsub), mut_counts),
  if (has_shared) tibble(tissue = 'shared', pyrsub = sub_levels) %>%
    left_join(shared_counts, by = 'pyrsub') %>% mutate(mut_counts = coalesce(as.numeric(mut_counts), 0))
) %>%
  group_by(tissue) %>% mutate(prop = mut_counts / sum(mut_counts)) %>% ungroup() %>%
  left_join(d_ci, by = c('tissue', 'pyrsub')) %>%
  mutate(tissue = factor(tissue, levels = d_levels), pyrsub = factor(pyrsub, levels = sub_levels))
print(sbs6_d, n = 30)
stopifnot(!anyNA(sbs6_d$hi))
# fixed 0-0.6 y range unless a CI reaches past it (small shared row); no tick at the top edge,
# so a row's top label can't meet the next row's '0'
d_ymax <- if (max(sbs6_d$hi) < 0.6) 0.6 else ceiling(max(sbs6_d$hi) * 1.05 * 10) / 10
d_breaks <- if (d_ymax <= 0.6) c(0, 0.25, 0.5) else c(0, 0.4, 0.8)  # fit the 0-0.9 range
stopifnot(max(d_breaks) < d_ymax)
n_labels <- sbs6_d %>% group_by(tissue) %>% summarise(n = sum(mut_counts), .groups = 'drop') %>%
  mutate(label = paste0('n = ', n))

panel_d <- ggplot(sbs6_d, aes(x = pyrsub, y = prop, fill = pyrsub)) +
  geom_col() +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.3, linewidth = 0.4) +
  geom_text(data = n_labels, aes(x = Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = 1.05, vjust = 1.3, size = AXIS_PT / .pt) +
  scale_fill_manual(values = sub_colors) +
  facet_grid2(tissue ~ ., strip = strip_themed(
    background_y = elem_list_rect(fill = d_colors[d_levels]),
    text_y = elem_list_text(colour = strip_text_colors[d_levels],
                            size = rep(AXIS_PT, length(d_levels))))) +
  scale_y_continuous(limits = c(0, d_ymax), breaks = d_breaks, labels = d_breaks,
                     expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = 'Proportion of SNVs') +
  theme_paper(base_size = AXIS_PT) +
  theme(legend.position = 'none',
        axis.text = element_text(size = AXIS_PT),
        axis.title = element_text(size = AXIS_PT),
        panel.spacing.y = unit(8, 'pt'))

# ---- E: cosine on the 6-class rates + AMSD on per-sample counts ----
rate_vec <- function(t) sbs6_tissue %>% filter(tissue == t) %>% arrange(pyrsub) %>% pull(rate)
unit_of <- function(t) {
  d <- sbs6_sample %>% filter(tissue == t) %>%
    select(sample, pyrsub, mut_counts) %>% pivot_wider(names_from = pyrsub, values_from = mut_counts)
  as.matrix(select(d, all_of(sub_levels))) %>% `rownames<-`(d$sample)
}
set.seed(42)
pair_stats <- map_dfr(combn(tissue_levels, 2, simplify = FALSE), function(pr) {
  tibble(t1 = pr[1], t2 = pr[2], cos_sim = cosine_sim(rate_vec(pr[1]), rate_vec(pr[2])),
         p = amsd(unit_of(pr[1]), unit_of(pr[2]), mean_or_sum = 'sum', n_sim = 1000, seed = 42)$p)
}) %>% mutate(p_adj = p.adjust(p, method = 'BH'),
              stars = case_when(p_adj < 0.001 ~ '***', p_adj < 0.01 ~ '**', p_adj < 0.05 ~ '*', TRUE ~ 'ns'))
print(pair_stats, width = Inf)
print(sbs6_tissue %>% select(tissue, pyrsub, mut_counts, rate), n = 24)
write_csv(pair_stats, snakemake@output$csv)

plot_df <- bind_rows(pair_stats %>% transmute(x = t1, y = t2, cos_sim),
                     tibble(x = tissue_levels, y = tissue_levels, cos_sim = 1)) %>%
  mutate(x = factor(x, levels = tissue_levels), y = factor(y, levels = tissue_levels),
         cos_sim = pmin(pmax(cos_sim, 0), 1),
         text_colour = if_else(cos_sim > 0.6, 'black', 'white'))
panel_e <- ggplot(plot_df, aes(x = x, y = y, fill = cos_sim)) +
  geom_tile(colour = 'white') +
  geom_text(aes(label = sprintf('%.2f', cos_sim), colour = text_colour), size = 4, fontface = 'bold') +
  scale_fill_viridis_c(limits = c(0, 1), name = 'Cosine\nsimilarity') +
  scale_colour_identity() +
  scale_x_discrete(drop = FALSE) + scale_y_discrete(limits = rev(tissue_levels), drop = FALSE) +
  coord_fixed() + labs(x = NULL, y = NULL) +
  theme_paper(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = 'inside', legend.position.inside = c(0.85, 0.75))

# ---- proportion heatmap: tissue (columns) x substitution class (rows); cell =
# class count / that tissue's total SNV count (sum-to-1 within each tissue
# column): tissues left to right in D's order (seed,
# pollen, leaf, root), classes top to bottom C>A ... T>G.
prop_df <- sbs6_tissue %>%
  group_by(tissue) %>%
  mutate(prop = mut_counts / sum(mut_counts)) %>%
  ungroup() %>%
  mutate(text_colour = if_else(prop > 0.26, 'black', 'white'))
print(prop_df %>% select(tissue, pyrsub, mut_counts, prop), n = 24)

panel_prop <- ggplot(prop_df, aes(x = tissue, y = pyrsub, fill = prop)) +
  geom_tile(colour = 'white') +
  geom_text(aes(label = sprintf('%.2f', prop), colour = text_colour), size = 10 / .pt, fontface = 'bold') +
  scale_fill_viridis_c(limits = c(0, NA), name = 'Proportion') +
  scale_colour_identity() +
  scale_x_discrete(limits = tissue_levels) +
  scale_y_discrete(limits = rev(sub_levels)) +
  coord_fixed() +
  labs(x = NULL, y = NULL) +
  theme_paper(base_size = 10) +
  theme(axis.line = element_blank(), axis.ticks = element_blank())

ggsave(snakemake@output$png_d, panel_d, width = D_WIDTH, height = D_HEIGHT, dpi = 300)
ggsave(snakemake@output$png_e, panel_e, width = 5.5, height = 5, dpi = 300)
saveRDS(panel_d, snakemake@output$rds_d)
saveRDS(panel_e, snakemake@output$rds_e)
ggsave(snakemake@output$png_prop, panel_prop, width = 3.5, height = 3.8, dpi = 300)
saveRDS(panel_prop, snakemake@output$rds_prop)
