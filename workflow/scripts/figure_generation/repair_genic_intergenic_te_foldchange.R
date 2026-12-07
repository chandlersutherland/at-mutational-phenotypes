library(tidyverse)

source(file.path(snakemake@scriptdir, 'palette.R'))  # repair_genotype_colors, theme_paper
source(file.path(snakemake@scriptdir, 'fig3_rate_helpers.R'))  # use_unique_sites

# Figure 4 candidate panel: fold change in SNV rate vs. genome
# average for genic / intergenic / TE regions, WT (Col-0 26 leaf SD) and the
# DNA-repair knockouts (atm, csa, msh2). Same calculation and style as Figure
# 2C / 3A (genic_intergenic_te_burden_wt_tissue_foldchange.R) with genotype in
# place of tissue as the dodged/filled sub-group:
#   - nuclear strat (nn_vcf_mask_compartment/nuclear) region re-estimates,
#     numerators swapped to unique PASS sites (use_unique_sites)
#   - per sample, E_sr = N_s * d_sr / D_s (count expected at the sample's own
#     genome-average rate, genic+intergenic+TE treated as a partition)
#   - n_mut ~ 0 + region:genotype + offset(log(E)), quasipoisson; exp(coef) =
#     fold change, 95% Wald CI from the dispersion-scaled SE (one dispersion
#     shared across cells), t-test of log FC = 0, BH across 3 regions x 4
#     genotypes
# Inputs: $burden_files, $unique_counts, $sample_meta. Outputs: $png, $pdf,
# $rds, $tsv.
# stars now compare each mutant to WT in the same region (ratio of the two cells'
# exp(coef) from the same fit; cells are independent no-intercept coefficients, so SE = sqrt(se1^2 + se2^2),
# t-test on the residual df, BH over 3 regions x 3 mutants). WT's own test vs 1 stays in the TSV (p_adj/sig)
# but is not drawn. Small genotype legend on top of the panel.

control         <- 'Col-0 26'
GENOTYPE_LEVELS <- c(control, 'atm', 'csa', 'msh2')
GENOTYPE_LABELS <- c('Col-0 26' = 'WT', atm = 'atm', csa = 'csa1', msh2 = 'msh2')
FILL_COLORS     <- repair_genotype_colors
# reused for Supp Fig 5 (autoimmune, relative to WT like Fig 4F). Optional params:
# genotypes (mutants, in order), label_expr (named plotmath legend labels), colors (named fills, incl. control).
if (!is.null(snakemake@params$genotypes)) {
  GENOTYPE_LEVELS <- c(control, snakemake@params$genotypes)
  if (!is.null(snakemake@params$colors)) FILL_COLORS <- unlist(snakemake@params$colors)
}

REGION_LEVELS <- c('Genic', 'Intergenic', 'TE')
REGION_LABELS <- c(genic = 'Genic', intergenic = 'Intergenic', TE = 'TE')

sample_meta <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) %>%
  mutate(genotype = str_trim(genotype)) %>%
  select(sample_id, genotype)

read_region_burden <- function(path) {
  sample_id <- basename(dirname(path))
  region <- str_match(basename(path), '_sbs_burden_re_estimate_(genic|intergenic|TE)\\.txt$')[, 2]
  kv <- read_tsv(path, col_names = c('key', 'value'), show_col_types = FALSE)
  tibble(
    sample_id    = sample_id,
    region       = region,
    burden       = as.numeric(kv$value[kv$key == 'Uncorrected burden']),
    n_mut        = as.numeric(kv$value[kv$key == 'Uncorrected mutation number']),
    duplex_bases = as.numeric(kv$value[kv$key == 'duplex bases'])
  )
}

# Supp Fig 4B: optional observed/expected mode, as in the tissue panel
# (genic_intergenic_te_burden_wt_tissue_foldchange.R). When snakemake@input$oe_table is given
# (workflow/scripts/strategy_region_oe.py), expected = sum over 32 trinucleotide contexts of the library's
# genome-wide context rate x the region's callable bases in that context; observed = unique PASS SNV sites
# in the region. Same quasi-Poisson model with that expected count as the offset.
oe_mode <- !is.null(snakemake@input$oe_table)
if (oe_mode) {
model_df <- read_tsv(snakemake@input$oe_table, show_col_types = FALSE) %>%
  transmute(sample_id, region, n_mut = observed, expected) %>%
  left_join(sample_meta, by = 'sample_id') %>%
  mutate(cell = factor(paste(region, genotype, sep = ':')))
stopifnot(all(model_df$genotype %in% GENOTYPE_LEVELS), n_distinct(model_df$sample_id) == nrow(model_df) / 3)
} else {
region_df <- map_dfr(snakemake@input$burden_files, read_region_burden) %>%
  left_join(sample_meta, by = 'sample_id') %>%
  mutate(bed_name = region) %>%
  use_unique_sites(snakemake@input$unique_counts) %>%
  select(-bed_name)

stopifnot(all(region_df$genotype %in% GENOTYPE_LEVELS))

# --- quasi-Poisson fold change vs. each sample's genome average ----------

model_df <- region_df %>%
  group_by(sample_id) %>%
  mutate(expected = sum(n_mut) * duplex_bases / sum(duplex_bases)) %>%
  ungroup() %>%
  mutate(cell = factor(paste(region, genotype, sep = ':')))
}

# one unit per plant, as in the burden panels -- libraries of one individual (col_0_1-8's
# fmol series) are pooled by summing observed and expected counts per region (PASS sites are unique per plant
# in the plant-unique strategies, so no site is counted twice). Was: one unit per library.
plant_of <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) %>% select(sample_id, plant = individual)
model_df <- model_df %>%
  left_join(plant_of, by = 'sample_id') %>%
  group_by(plant, genotype, region) %>%
  summarise(n_libraries = n(), n_mut = sum(n_mut), expected = sum(expected), .groups = 'drop') %>%
  mutate(cell = factor(paste(region, genotype, sep = ':')))
stopifnot(!anyNA(model_df$plant))

# standard figure rate test (qp_rate_helpers.R). Bars: each region x genotype cell vs 1
# (vs_one; one Pearson dispersion shared by all cells, floored at 1, Wald t, t-based CI). Stars (mutant vs WT
# within region): same model, contrast cell(region:mutant) - cell(region:WT), dispersion per
# params$rate_dispersion (strategy config). Was: unfloored quasi-Poisson, z-based CIs.
source(file.path(snakemake@scriptdir, 'qp_rate_helpers.R'))
RATE_DISP <- if (is.null(snakemake@params$rate_dispersion)) 'shared' else snakemake@params$rate_dispersion
res1 <- qp_rate_test(model_df, 'cell', count = 'n_mut', exposure = 'expected', vs_one = TRUE)
mutants_present <- setdiff(intersect(GENOTYPE_LEVELS, unique(as.character(model_df$genotype))), control)
vs_pairs <- unlist(map(unique(model_df$region), function(r)
  setNames(map(mutants_present, ~ c(paste(r, .x, sep = ':'), paste(r, control, sep = ':'))),
           paste(r, mutants_present, sep = ':'))), recursive = FALSE)
res2 <- qp_rate_test(model_df, 'cell', vs_pairs, count = 'n_mut', exposure = 'expected', dispersion = RATE_DISP)
cat(sprintf('quasi-Poisson dispersion = %.2f (used %.2f)\n', res1$dispersion[1], res1$dispersion_used[1]))

plot_df <- res1 %>%
  transmute(cell = test, fold_change = rate_ratio, ci_low, ci_high, p, dispersion, method) %>%
  separate(cell, into = c('region', 'genotype'), sep = ':') %>%
  left_join(
    model_df %>% group_by(region, genotype) %>%
      summarise(k = sum(n_mut), expected = sum(expected), n_samples = n(), .groups = 'drop'),
    by = c('region', 'genotype')
  ) %>%
  mutate(
    p_adj = p.adjust(p, method = 'BH'),
    sig   = case_when(p_adj < 0.001 ~ '***', p_adj < 0.01 ~ '**', p_adj < 0.05 ~ '*', TRUE ~ 'ns')
  )

# mutant vs WT within region
wt_cells <- plot_df %>% filter(genotype == control) %>% transmute(region, wt_fold_change = fold_change)
vs <- res2 %>% transmute(cell = test, ratio_vs_wt = rate_ratio, ratio_vs_wt_ci_low = ci_low,
                         ratio_vs_wt_ci_high = ci_high, p_vs_wt = p, method_vs_wt = method) %>%
  separate(cell, into = c('region', 'genotype'), sep = ':')
plot_df <- plot_df %>% left_join(wt_cells, by = 'region') %>% left_join(vs, by = c('region', 'genotype'))
plot_df$p_adj_vs_wt <- NA_real_
mut_rows <- plot_df$genotype != control
plot_df$p_adj_vs_wt[mut_rows] <- p.adjust(plot_df$p_vs_wt[mut_rows], method = 'BH')
plot_df <- plot_df %>%
  mutate(sig_vs_wt = case_when(is.na(p_adj_vs_wt) ~ NA_character_, p_adj_vs_wt < 0.001 ~ '***',
                               p_adj_vs_wt < 0.01 ~ '**', p_adj_vs_wt < 0.05 ~ '*', TRUE ~ 'ns'))

print(plot_df %>% select(region, genotype, k, fold_change, ci_low, ci_high, sig, ratio_vs_wt,
                         ratio_vs_wt_ci_low, ratio_vs_wt_ci_high, p_adj_vs_wt, sig_vs_wt), n = Inf, width = Inf)
write_tsv(plot_df, snakemake@output$tsv)

plot_df <- plot_df %>%
  mutate(
    region   = factor(REGION_LABELS[region], levels = REGION_LEVELS),
    genotype = factor(genotype, levels = GENOTYPE_LEVELS)
  )

# --- per-bar significance labels (stars only, beyond the CI end) ---------

n_geno <- length(GENOTYPE_LEVELS)
geno_offset <- setNames((seq_len(n_geno) - (n_geno + 1) / 2) * (0.75 / n_geno), GENOTYPE_LEVELS)

# params$star_test (repair figure): 'vs_one' = stars from each cell's O/E vs 1 (BH across all
# cells, column sig); default 'vs_wt' = mutant vs WT within region (sig_vs_wt)
STAR_TEST <- if (is.null(snakemake@params$star_test)) 'vs_wt' else snakemake@params$star_test
stopifnot(STAR_TEST %in% c('vs_wt', 'vs_one'))
label_df <- plot_df %>%
  mutate(sig = if (STAR_TEST == 'vs_one') sig else sig_vs_wt) %>%
  filter(!is.na(sig), sig != 'ns') %>%
  mutate(
    x       = match(as.character(region), REGION_LEVELS) + geno_offset[as.character(genotype)],
    y_label = if_else(fold_change >= 1, ci_high * 1.12, ci_low / 1.12)
  )

# legend labels pre-parsed (italic mutants), not a closure over globals
legend_labels <- if (is.null(snakemake@params$label_expr))
  parse(text = c('"WT"', sprintf('italic("%s")', GENOTYPE_LABELS[GENOTYPE_LEVELS[-1]]))) else
  parse(text = c('"WT"', unlist(snakemake@params$label_expr)[GENOTYPE_LEVELS[-1]]))

p <- ggplot(plot_df, aes(x = region, y = fold_change, fill = genotype)) +
  geom_hline(yintercept = 1, linewidth = 0.3, color = 'grey40') +
  geom_crossbar(
    aes(ymin = 1, ymax = fold_change),
    position = position_dodge(width = 0.75), width = 0.65,
    color = 'black', linewidth = 0.3, middle.linewidth = 0
  ) +
  geom_errorbar(
    aes(ymin = ci_low, ymax = ci_high),
    position = position_dodge(width = 0.75), width = 0.25, linewidth = 0.4
  ) +
  geom_text(
    data = label_df, aes(x = x, y = y_label, label = sig),
    inherit.aes = FALSE, size = 10 / .pt  # 10 pt minimum
  ) +
  scale_y_continuous(trans = 'log2', breaks = c(0.25, 0.5, 1, 2, 4), labels = c('0.25', '0.5', '1', '2', '4')) +
  scale_fill_manual(values = FILL_COLORS[GENOTYPE_LEVELS], labels = legend_labels,
                    name = NULL) +
  theme_paper(base_size = 10) +
  # small genotype key above the panel
  theme(legend.text.align = 0, legend.position = 'top', legend.direction = 'horizontal',
        legend.key.size = unit(0.4, 'cm'), legend.text = element_text(size = 10),
        axis.text = element_text(size = 10), axis.title = element_text(size = 10),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.1, 'cm')) +
  xlab('') +
  ylab(if (oe_mode) 'Observed / expected SNVs' else 'Fold change in SNV rate vs genome average')

ggsave(snakemake@output$png, plot = p, width = 10, height = 6.5, dpi = 300)
ggsave(snakemake@output$pdf, plot = p, width = 10, height = 6.5, device = cairo_pdf)
saveRDS(p, snakemake@output$rds)
