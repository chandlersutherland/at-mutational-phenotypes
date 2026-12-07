library(tidyverse)

source(file.path(snakemake@scriptdir, 'palette.R'))  # tissue_colors_fig2, theme_paper
source(file.path(snakemake@scriptdir, 'fig3_rate_helpers.R'))  # use_unique_sites

# Figure 2C: bar plot of FOLD CHANGE relative to each TISSUE's own average whole-genome burden, for WT (Col-0 26)
# genic / intergenic / TE regions.
#   - y-axis is fold change vs. the tissue's genome-average burden, not raw
#     burden -- bars are drawn from the fold-change=1 baseline rather than
#     from 0, so enrichment/depletion reads as bar direction.
#   - denominator is the TISSUE's pooled rate over genic+intergenic+TE
#     combined (see below), not each sample's own genome burden and not a
#     single cross-tissue genome average.
#   - region (Genic > Intergenic > TE, fixed order) is the x-axis; tissue is
#     the dodged/filled sub-group (palette.R tissue_colors_fig2, as the rest of Fig 2).
#   - replicates are combined in a quasi-Poisson model (see below) -- no
#     per-sample points/boxplots; bars carry overdispersion-adjusted 95% CIs.
#   - significance is tested per bar against the genome average, not
#     pairwise between bars -- see below.
#   - only the 4 LD tissues (leaf, pollen, root, seed).

# --- fold change, CI and significance ------------------------------------
# Genic + intergenic + TE mutation counts sum (near-)exactly to each sample's
# whole-genome count (see unique-site note below) and
# their duplex bases to within ~3% of the whole-genome figure, so the three
# regions are treated as a partition of the assessed nuclear genome (Chr1-5,
# nuclear strat).

# Per sample s and region r, the count expected at that sample's own genome-
# average rate is E_sr = N_s * d_sr / D_s (N_s = sample total over the three
# regions, d_sr = region duplex bases, D_s = sum over regions). Fold change is
# modelled as
#   n_mut ~ 0 + region:tissue + offset(log(E)), quasipoisson,
# so exp(coef) = fold change vs. genome average for that region x tissue,
# with a 95% Wald CI from the dispersion-scaled SE (one dispersion shared
# across all cells, estimated from between-sample spread) and a t-test of
# log fold change = 0, BH across 3 regions x 4 tissues (dispersion floored at 1 and t-based CI, via
# qp_rate_helpers.R; O/E mode uses the same test).

RESULTS_DIR_PATTERN <- 'nn_vcf_mask_compartment/nuclear'

TISSUE_LEVELS <- c('leaf', 'pollen', 'root', 'seed')
TISSUE_LABELS <- c(leaf = 'leaf', pollen = 'pollen', root = 'root', seed = 'seed')  # lowercase, as the other Fig 2 panels

REGIONS       <- c('genic', 'intergenic', 'TE')
REGION_LEVELS <- c('Genic', 'Intergenic', 'TE')
REGION_LABELS <- c(genic = 'Genic', intergenic = 'Intergenic', TE = 'TE')

# libraries = the rule's rate set (the libraries of $burden_files: Fig 2 FIG_TIS11, KVKCS005A out),
# tissue from the sample sheet ($sample_meta)
rate_set <- unique(basename(dirname(unlist(snakemake@input$burden_files))))
SAMPLE_TISSUE <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) %>%
  filter(sample_id %in% rate_set) %>% { setNames(.$tissue, .$sample_id) }
stopifnot(length(SAMPLE_TISSUE) == length(rate_set), all(SAMPLE_TISSUE %in% TISSUE_LEVELS))

# --- region-level burden (from snakemake@input$burden_files) -------------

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

# optional observed/expected mode. When snakemake@input$oe_table is given
# (workflow/scripts/strategy_region_oe.py), expected = sum over 32 trinucleotide contexts of the
# library's genome-wide context rate x the region's callable bases in that context, so the bars show
# whether a region is more or less mutated than its sequence composition predicts. Tested with the
# standard quasi-Poisson rate test below (expected as offset).
oe_mode <- !is.null(snakemake@input$oe_table)
if (oe_mode) {
model_df <- read_tsv(snakemake@input$oe_table, show_col_types = FALSE) %>%
  transmute(sample_id, region, n_mut = observed, expected, callable_bp, tissue = SAMPLE_TISSUE[sample_id]) %>%
  filter(!is.na(tissue)) %>%
  mutate(cell = factor(paste(region, tissue, sep = ':')))
}

if (!oe_mode) {
region_df <- map_dfr(snakemake@input$burden_files, read_region_burden) %>%
  mutate(tissue = SAMPLE_TISSUE[sample_id])

# unique mutated sites, not mutant molecules (see use_unique_sites()
# in fig3_rate_helpers.R). A site overlapping two region BEDs (gene inside a TE)
# is counted in both, so region counts can exceed the sample's unique total by
# 1-2 sites -- the partition below is near-exact rather than exact.
region_df <- region_df %>%
  mutate(bed_name = region) %>%
  use_unique_sites(snakemake@input$unique_counts) %>%
  select(-bed_name)

# expected at each sample's own genome-average rate
model_df <- region_df %>%
  group_by(sample_id) %>%
  mutate(expected = sum(n_mut) * duplex_bases / sum(duplex_bases)) %>%
  ungroup() %>%
  mutate(cell = factor(paste(region, tissue, sep = ':')))
}

# one test for both modes = the standard figure rate test (qp_rate_helpers.R, vs_one):
# n_mut ~ 0 + cell + offset(log(expected)), quasi-Poisson, one Pearson dispersion shared by all cells and floored
# at 1 (cells of one library are not independent groups, so always shared), Wald t on log O/E = 0 with t-based
# 95% CI; a cell with 0 sites -> exact Poisson vs its expected count; BH across the 12 cells.
source(file.path(snakemake@scriptdir, 'qp_rate_helpers.R'))
res <- qp_rate_test(model_df, 'cell', count = 'n_mut', exposure = 'expected', vs_one = TRUE)
plot_df <- res %>%
  transmute(cell = test, fold_change = rate_ratio, ci_low, ci_high, p, dispersion, dispersion_used, df, method) %>%
  separate(cell, into = c('region', 'tissue'), sep = ':') %>%
  left_join(
    model_df %>% group_by(region, tissue) %>%
      summarise(k = sum(n_mut), expected = sum(expected), n_samples = n(), .groups = 'drop'),
    by = c('region', 'tissue')
  ) %>%
  mutate(
    p_adj = p.adjust(p, method = 'BH'),
    sig   = case_when(p_adj < 0.001 ~ '***', p_adj < 0.01 ~ '**', p_adj < 0.05 ~ '*', TRUE ~ 'ns')
  )

print(plot_df, n = Inf, width = Inf)
write_tsv(plot_df, snakemake@output$tsv)

plot_df <- plot_df %>%
  mutate(
    region = factor(REGION_LABELS[region], levels = REGION_LEVELS),
    tissue = factor(tissue, levels = TISSUE_LEVELS)
  )

# --- per-bar significance labels (stars only, above/below the bar tip) ---

n_tissue <- length(TISSUE_LEVELS)
tissue_offset <- setNames(
  (seq_len(n_tissue) - (n_tissue + 1) / 2) * (0.75 / n_tissue),
  TISSUE_LEVELS
)

# stars sit just beyond the CI end on the side the bar points to; y is on a
# log2 scale so enrichment and depletion are symmetric around 1
label_df <- plot_df %>%
  filter(sig != 'ns') %>%
  mutate(
    x       = match(as.character(region), REGION_LEVELS) + tissue_offset[as.character(tissue)],
    y_label = if_else(fold_change >= 1, ci_high * 1.12, ci_low / 1.12)
  )

p <- ggplot(plot_df, aes(x = region, y = fold_change, fill = tissue)) +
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
    inherit.aes = FALSE, size = 8 / .pt
  ) +
  scale_y_continuous(trans = 'log2', breaks = c(0.25, 0.5, 1, 2, 4), labels = c('0.25', '0.5', '1', '2', '4')) +
  scale_fill_manual(values = tissue_colors_fig2, labels = TISSUE_LABELS, name = 'Tissue') +  # Fig 2 leaf green
  theme_paper(base_size = 10) +
  xlab('') +
  ylab(if (oe_mode) 'Observed / expected SNVs' else 'Fold change in SNV rate vs genome average')

ggsave(snakemake@output$png, plot = p, width = 10, height = 6.5, dpi = 300)
ggsave(snakemake@output$pdf, plot = p, width = 10, height = 6.5, device = cairo_pdf)
# saved for eventual Figure 3 patchwork composite formation, same convention
# as figure1_composite_v2.R / tissue_composite_v2.R's panel .rds files
saveRDS(p, snakemake@output$rds)
