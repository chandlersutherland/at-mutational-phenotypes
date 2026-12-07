suppressMessages({
  library(tidyverse)
})

source(file.path(snakemake@scriptdir, 'palette.R'))

# Figure 5 companion: autoimmune-line version of Figure 4's
# repair_duplex_molecule_cdf.R, same construction and style, with genotypes
# WT, dnd1, snc1-1, snc2-1d, uni-1D/+ (sites counted per library, so the two
# libraries of snc1-1 plant 6-2 each contribute their own sites).
# Figure 4 header follows.

# ECDF of the number of duplex molecules
# calling each mutation (= PASS rows for that site in the sample's uncollapsed
# nuclear *_snv.vcf / *_indel.vcf; see reference_dupcaller_repeated_rows
# memory -- repeated rows are separate duplex molecules), one line per
# genotype (WT Col-0 26 leaf SD, atm, csa, msh2), faceted SNV | Indel. Same
# construction and style as Figure 2's duplex-bundle ECDF
# (fig2_tissue_read_vaf_cdf.R p_ac_cdf): unweighted fraction of sites within
# each genotype, log2 x, 10pt text; the color key is the per-facet stats text block
# (bottom-right), not a legend. Nuclear
# Chr1-5 only. The cross-tissue germline/recurrent exclusions used in Figure 2
# need multi-tissue plants and are not applied here.

# Significance: per type, each mutant vs WT on the fraction of sites called by > 1 duplex
# molecule, plants as replicates (snc1-1 6-2's two libraries summed): quasibinomial GLM (qp_rate_helpers.R
# qb_prop_test; shared dispersion floored at 1, Wald t), BH across the 4 mutants per type. Drawn as a star next
# to each mutant's line in its color (nothing when ns); the genotype-name block is the color key.
# Inputs: $snv_vcf_all, $indel_vcf_all (uncollapsed nuclear VCFs), $sample_meta.
# Outputs: $png, $pdf, $rds, $tsv (one row per site per sample), $stats_tsv.

AXIS_PT         <- 10
nuclear_chroms  <- paste0('Chr', 1:5)
GENOTYPE_LEVELS <- c('Col-0 26', 'dnd1', 'snc1-1', 'snc2-1d', 'uni-1D/+')
# optional params$mutants = subset (Fig 5 without uni-1D/+)
if (!is.null(snakemake@params$mutants)) { stopifnot(all(snakemake@params$mutants %in% GENOTYPE_LEVELS)); GENOTYPE_LEVELS <- c('Col-0 26', snakemake@params$mutants) }

sample_meta <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) %>%
  mutate(genotype = str_trim(genotype),
         plant    = paste(genotype, planting_id, plant_id, sep = '_')) %>%
  select(sample_id, genotype, plant)

count_molecules <- function(path, mut_type) {
  lines <- read_lines(path)
  lines <- lines[!str_starts(lines, '#')]
  f <- str_split_fixed(lines, '\t', 8)
  tibble(sample_id = basename(dirname(path)), chrom = f[, 1], pos = as.integer(f[, 2]),
         ref = f[, 4], alt = f[, 5], filter = f[, 7]) %>%
    filter(filter == 'PASS', chrom %in% nuclear_chroms) %>%
    count(sample_id, chrom, pos, ref, alt, name = 'n_molecules') %>%
    mutate(type = mut_type)
}

sites <- bind_rows(
  map_dfr(snakemake@input$snv_vcf_all,   count_molecules, mut_type = 'SNV'),
  map_dfr(snakemake@input$indel_vcf_all, count_molecules, mut_type = 'Indel')
) %>%
  left_join(sample_meta, by = 'sample_id') %>%
  mutate(genotype = factor(genotype, levels = GENOTYPE_LEVELS),
         type     = factor(type, levels = c('SNV', 'Indel')))
stopifnot(!anyNA(sites$genotype))

print(sites %>% group_by(type, genotype) %>%
        summarise(n_sites = n(), n_samples = n_distinct(sample_id),
                  frac_1 = mean(n_molecules == 1), median = median(n_molecules),
                  max = max(n_molecules), .groups = 'drop'), width = Inf)
write_tsv(sites %>% select(-plant), snakemake@output$tsv)

# --- multi-molecule fraction vs WT (see header) ---
control <- GENOTYPE_LEVELS[1]
mutants <- GENOTYPE_LEVELS[-1]

per_plant <- sites %>%
  group_by(type, genotype, plant) %>%
  summarise(n_multi = sum(n_molecules > 1), n_sites = n(), .groups = 'drop')

# CDF comparisons use a plant-aware proportion test (qp_rate_helpers.R qb_prop_test):
# per type, fraction of sites called by > 1 duplex molecule per plant, one quasibinomial GLM over WT + the 4
# mutants (one row per plant), Pearson dispersion shared and floored at 1, Wald t on the log odds ratio; a
# genotype with fraction 0 or 1 -> Fisher's exact on pooled counts; BH across the 4 mutants per type. No depth
# covariate.
source(file.path(snakemake@scriptdir, 'qp_rate_helpers.R'))
vs_wt_stats <- function(t) {
  d <- per_plant %>% filter(type == t) %>% mutate(genotype = as.character(genotype))
  r <- qb_prop_test(d, 'genotype', setNames(map(mutants, ~ c(.x, control)), mutants))
  n_pl <- d %>% count(genotype, name = 'n_plants')
  r %>% transmute(type = t, genotype = test,
                  n_plants = n_pl$n_plants[match(test, n_pl$genotype)], n_sites = total_test, frac_multi = frac_test,
                  wt_n_plants = n_pl$n_plants[n_pl$genotype == control], wt_n_sites = total_ref, wt_frac_multi = frac_ref,
                  odds_ratio, or_lower = ci_low, or_upper = ci_high, dispersion, df, test = method, p) %>%
    mutate(p_adj = p.adjust(p, method = 'BH'),
           sig = case_when(is.na(p_adj) ~ 'ns', p_adj < 0.001 ~ '***', p_adj < 0.01 ~ '**',
                           p_adj < 0.05 ~ '*', TRUE ~ 'ns'))
}
stats <- map_dfr(c('SNV', 'Indel'), vs_wt_stats)
print(stats %>% select(type, genotype, n_plants, n_sites, frac_multi, wt_frac_multi, odds_ratio, or_lower, or_upper, test, p_adj, sig), width = Inf)
write_tsv(stats, snakemake@output$stats_tsv)

# per-facet colour key in the bottom-right corner, one genotype name per line in its colour (no legend, no
# header). Labels are pre-parsed strings -> parse = TRUE. Lines stack upward from y = 0.04, right-aligned at x = Inf.
# significance = a star next to each mutant's line in its colour (nothing when ns), placed on
# the line's segment between 1 and 2 molecules (qp_rate_helpers.R cdf_star_df); was ": <stars>" after the name
# under a "vs WT (>1 molecule):" header.
genotype_label <- c('Col-0 26' = '"WT"', 'dnd1' = 'italic("dnd1")', 'snc1-1' = 'italic("snc1-1")',
                    'snc2-1d' = 'italic("snc2-1d")', 'uni-1D/+' = 'italic("uni-1D")*"/+"')
LINE_STEP <- 0.075
key_lab <- expand_grid(type = factor(c('SNV', 'Indel'), levels = c('SNV', 'Indel')),
                       genotype = factor(GENOTYPE_LEVELS, levels = GENOTYPE_LEVELS)) %>%
  mutate(label = genotype_label[as.character(genotype)],
         y     = 0.04 + LINE_STEP * (length(GENOTYPE_LEVELS) - as.integer(genotype)))
star_lab <- sites %>% filter(genotype != control) %>% group_by(type, genotype) %>%
  summarise(y = mean(n_molecules == 1), .groups = 'drop') %>%
  left_join(stats %>% transmute(type = factor(type, levels = c('SNV', 'Indel')),
                                genotype = factor(genotype, levels = GENOTYPE_LEVELS), stars = sig),
            by = c('type', 'genotype')) %>%
  mutate(slot = as.integer(genotype) - 1L) %>%
  cdf_star_df()
# Fig 4D: stars right of the curves' rise at 1 molecule and vertically central (were on the
# 1-2 molecule plateau, overlapping the lines); one row per significant mutant, in genotype order, centred on y = 0.4
# later: stars around (3 molecules, 0.75), staggered -- last genotype (uni-1D/+) on top,
# each next one lower and to the left (dnd1 below-left of uni-1D/+), centred on y = 0.75
STAR_X <- 3
STAR_Y <- 0.75
STAR_STEP <- 0.07      # vertical step (fraction of mutations)
STAR_XSTEP <- 0.25     # horizontal step (log2 units)
star_lab <- star_lab %>% group_by(type) %>% arrange(desc(genotype), .by_group = TRUE) %>%
  mutate(x = STAR_X * 2^(-STAR_XSTEP * (row_number() - 1)),
         y = STAR_Y + STAR_STEP * ((n() + 1) / 2 - row_number())) %>% ungroup()
# params$star_pos (was moved in figure5_composite.R): 'type|genotype|x|y' strings placing single stars
# next to their lines (x in molecules, y in fraction), e.g. the Indel stars of uni-1D/+ and snc2-1d
for (sp in unlist(snakemake@params$star_pos)) {
  v <- strsplit(sp, '|', fixed = TRUE)[[1]]
  k <- as.character(star_lab$type) == v[1] & as.character(star_lab$genotype) == v[2]
  star_lab$x[k] <- as.numeric(v[3]); star_lab$y[k] <- as.numeric(v[4])
}
# params$key_type: draw the genotype key in that facet only (default: every facet)
if (!is.null(snakemake@params$key_type)) key_lab <- key_lab %>% filter(type == snakemake@params$key_type)

# optional single-type panels -- SNV stays in main Fig 5D, Indel moves to Supp Fig 5
cdf_plot <- function(types) {
ggplot(sites %>% filter(type %in% types), aes(x = n_molecules, color = genotype)) +
  stat_ecdf(geom = 'step', linewidth = 0.5) +  # 0.8 -> 0.5, the line weight of Fig 4 B/C/F
  geom_text(data = key_lab %>% filter(type %in% types), aes(x = Inf, y = y, label = label, color = genotype), parse = TRUE,
            hjust = 1.02, vjust = 0, size = AXIS_PT / .pt, show.legend = FALSE, inherit.aes = FALSE) +
  geom_text(data = star_lab %>% filter(type %in% types), aes(x = x, y = y, label = stars, color = genotype),
            hjust = 0.5, vjust = 0.5, size = (AXIS_PT + 2) / .pt, show.legend = FALSE, inherit.aes = FALSE) +
  facet_wrap(~ type, nrow = 1) +
  scale_color_manual(values = repair_genotype_colors[GENOTYPE_LEVELS], guide = 'none') +
  scale_x_continuous(trans = 'log2', breaks = 2^(0:6)) +
  labs(x = 'No. of duplex bundles', y = 'Cumulative fraction of mutations') +
  theme_paper(base_size = AXIS_PT) +
  theme(axis.text = element_text(size = AXIS_PT), axis.title = element_text(size = AXIS_PT),
        strip.text = element_text(size = AXIS_PT))
}
p <- cdf_plot(c('SNV', 'Indel'))
for (t in c('SNV', 'Indel')) {
  key <- tolower(t)
  if (!is.null(snakemake@output[[paste0('rds_', key)]])) {
    pt <- cdf_plot(t)
    saveRDS(pt, snakemake@output[[paste0('rds_', key)]])
    ggsave(snakemake@output[[paste0('png_', key)]], pt, width = 4, height = 3.5, dpi = 300)
    ggsave(snakemake@output[[paste0('pdf_', key)]], pt, width = 4, height = 3.5, device = cairo_pdf)
  }
}

ggsave(snakemake@output$png, p, width = 7.5, height = 3.5, dpi = 300)
ggsave(snakemake@output$pdf, p, width = 7.5, height = 3.5, device = cairo_pdf)
saveRDS(p, snakemake@output$rds)
