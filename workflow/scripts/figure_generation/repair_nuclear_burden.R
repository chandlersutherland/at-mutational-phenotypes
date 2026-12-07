suppressMessages({
  library(tidyverse)
  library(ggsignif)
})

source(file.path(snakemake@scriptdir, 'palette.R'))

# Figure 4 A-D: nuclear SNV / indel burden for the DNA-repair
# knockouts (atm, csa, msh2) vs. the Col-0 26 leaf SD reference, replacing
# all_genotype_burden.R's whole-genome all-7-genotype panels once Figure 4
# was refocused on DNA repair (autoimmune lines -> Figure 5). Styled after
# the Figure 1/2 burden panels (fig2_tissue_burden.R): nuclear-compartment
# DupCaller files (nn_vcf_mask_compartment/nuclear, Chr1-5 only), uncorrected
# burden scaled to x10^-8 on a linear 0-based axis, 10pt text, jittered
# per-plant pointrange + median crossbar, quasi-Poisson rate-ratio Wald test
# with BH correction, brackets only for significant comparisons.

# msh2 is ~25x every other genotype, so each mutation type gets two panels:
# WT/atm/csa1 (A, C) and WT/msh2 (B, D). A and C share one y range, B and D
# another, so the SNV and indel panels can be read against each other.

# Colors: WT = day_length_colors['SD'] (these are the same 3 Col-0 26 leaf SD
# plants as Figure 1's SD group); mutants keep genotype_colors.
# Inputs: $sbs_burden, $indel_burden, $sample_meta.
# Outputs: $rds (named list of the 4 leaf plots), $png_*, $stats_tsv.
AXIS_PT <- 10
MIN_PT  <- 10

control        <- 'Col-0 26'
main_genotypes <- c(control, 'atm', 'csa')
msh2_genotypes <- c(control, 'msh2')
mutants        <- c('atm', 'csa', 'msh2')

repair_colors <- repair_genotype_colors[c(control, mutants)]

# pre-parsed expressions, not a label function closing over a global: a
# closure doesn't survive saveRDS()/readRDS() into figure4_composite.R
genotype_labels <- c('Col-0 26' = '"WT"', 'atm' = 'italic("atm")',
                     'csa' = 'italic("csa1")', 'msh2' = 'italic("msh2")')

sample_meta <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) %>%
  mutate(genotype = str_trim(genotype)) %>%
  select(sample_id, genotype)

read_kv_wide <- function(path) {
  kv <- read_tsv(path, col_names = c('key', 'value'), show_col_types = FALSE)
  as_tibble(setNames(as.list(kv$value), kv$key)) %>%
    mutate(sample_id = basename(dirname(path)))
}

burden_raw <- left_join(
    map_dfr(snakemake@input$sbs_burden, read_kv_wide),
    map_dfr(snakemake@input$indel_burden, read_kv_wide),
    by = 'sample_id', suffix = c(' snv', ' indel')) %>%  # only shared key: 'Duplex coverage'
  left_join(sample_meta, by = 'sample_id') %>%
  mutate(genotype = factor(genotype, levels = c(control, mutants)))

stopifnot(!any(is.na(burden_raw$genotype)))

snv_df <- burden_raw %>%
  transmute(sample_id, genotype,
            burden = `Uncorrected burden`,
            lower  = `Uncorrected burden 95% lower`,
            upper  = `Uncorrected burden 95% upper`,
            n_mut  = `Uncorrected mutation number`,
            duplex_bases = `Duplex coverage snv`)  # exposure = duplex coverage, not n / burden

indel_df <- burden_raw %>%
  transmute(sample_id, genotype,
            burden = `Indel burden`,
            lower  = `Indel burden 95% lower`,
            upper  = `Indel burden 95% upper`,
            n_mut  = `Indel number`,
            duplex_bases = `Duplex coverage indel`)

# one row per plant: col_0_1-8's libraries pooled
source(file.path(snakemake@scriptdir, 'repair_pool_helpers.R'))
snv_df   <- pool_plants(snv_df, snakemake@input$sample_meta)
indel_df <- pool_plants(indel_df, snakemake@input$sample_meta)

# --- rate ratio vs. WT: standard figure rate test (qp_rate_helpers.R), BH across the 3 mutants per type ---

source(file.path(snakemake@scriptdir, 'qp_rate_helpers.R'))
RATE_DISP <- if (is.null(snakemake@params$rate_dispersion)) 'shared' else snakemake@params$rate_dispersion

genotype_dispersion <- function(d) {
  lambda_hat <- sum(d$n_mut) / sum(d$exposure)
  expected   <- lambda_hat * d$exposure
  dfree      <- nrow(d) - 1
  if (dfree > 0) max(1, sum((d$n_mut - expected)^2 / expected) / dfree) else 1
}

vs_wt_stats <- function(df, type) {
  df_exposure <- df  # exposure = pooled duplex coverage (pool_plants)
  ctrl     <- df_exposure %>% filter(genotype == control)
  phi_ctrl <- genotype_dispersion(ctrl)
  # standard figure rate test (qp_rate_helpers.R): one quasi-Poisson GLM over WT + all mutants
  # (one row per plant), dispersion per params$rate_dispersion (strategy config), Wald t; zero-count genotype ->
  # pooled exact Poisson. phi / wt_phi columns = each genotype's own Pearson dispersion (information only).
  res <- qp_rate_test(df_exposure, 'genotype', setNames(map(mutants, ~ c(.x, control)), mutants),
                      exposure = 'exposure', dispersion = RATE_DISP)
  map_dfr(mutants, function(g) {
    d   <- df_exposure %>% filter(genotype == g)
    r   <- res[res$test == g, ]
    phi <- genotype_dispersion(d)
    tibble(type = type, genotype = g, n_samples = nrow(d), n_mut = sum(d$n_mut),
           rate = sum(d$n_mut) / sum(d$exposure), phi = phi,
           wt_n_samples = nrow(ctrl), wt_n_mut = sum(ctrl$n_mut),
           wt_rate = sum(ctrl$n_mut) / sum(ctrl$exposure), wt_phi = phi_ctrl,
           rate_ratio = r$rate_ratio, rr_lower = r$ci_low, rr_upper = r$ci_high,
           test = r$method, df = r$df, p = r$p)
  }) %>%
    mutate(p_adj = p.adjust(p, method = 'BH'),
           sig   = case_when(p_adj < 0.001 ~ '***', p_adj < 0.01 ~ '**',
                             p_adj < 0.05 ~ '*', TRUE ~ 'ns'))
}

stats <- bind_rows(vs_wt_stats(snv_df, 'SNV'), vs_wt_stats(indel_df, 'Indel'))
print(stats %>% select(type, genotype, rate_ratio, rr_lower, rr_upper, p_adj, sig))
write_tsv(stats, snakemake@output$stats_tsv)

# --- panels ---

rescale <- function(df) df %>% mutate(across(c(burden, lower, upper), ~ .x * 1e8))
snv_df   <- rescale(snv_df)
indel_df <- rescale(indel_df)

# shared y range per panel pair (A/C, B/D): highest CI across both mutation
# types sets the bracket step; the top is the tallest bracket stack either
# panel of the pair actually draws (+ label room), not a fixed multiple
# (was top * 1.384 -- dead space above 1-bracket panels)
BRACKET_FRAC <- 0.12  # was 0.09; '*, 2.2x' labels sit above the line, need more room
LABEL_FRAC   <- 0.10  # bracket label height above the line, as a fraction of top
pair_ylim <- function(genotypes) {
  both <- bind_rows(snv_df %>% mutate(type = 'SNV'), indel_df %>% mutate(type = 'Indel')) %>%
    filter(genotype %in% genotypes)
  top <- max(both$upper)
  step <- top * BRACKET_FRAC
  need <- both %>% group_by(type) %>% summarise(upper = max(upper), .groups = 'drop') %>%
    left_join(stats %>% filter(genotype %in% genotypes, sig != 'ns') %>% count(type, name = 'n_sig'), by = 'type') %>%
    mutate(n_sig = coalesce(n_sig, 0L),
           y_need = if_else(n_sig > 0, upper + step * (n_sig - 0.5) + top * LABEL_FRAC, upper))
  list(top = top, y_max = max(need$y_need))
}
ylim_main <- pair_ylim(main_genotypes)
ylim_msh2 <- pair_ylim(msh2_genotypes)

burden_plot <- function(df, genotypes, type, y_lab, ylim) {
  plot_df <- df %>% filter(genotype %in% genotypes)
  sig_tbl <- stats %>% filter(type == !!type, genotype %in% genotypes, sig != 'ns')
  p <- ggplot(plot_df, aes(x = genotype, y = burden, color = genotype)) +
    geom_pointrange(aes(ymin = lower, ymax = upper),
                    position = position_jitter(width = 0.1, height = 0, seed = 42)) +
    stat_summary(aes(group = genotype), fun = median, geom = 'crossbar',
                 width = 0.4, fatten = 1)
  if (nrow(sig_tbl) > 0) {
    # narrowest span lowest, stacked just above this panel's own highest CI
    # (step from the shared pair range, so spacing matches between A and C)
    # bracket label = stars + pooled rate ratio vs WT, e.g. "*, 2.2x"
    sig_tbl <- sig_tbl %>%
      mutate(span  = match(genotype, genotypes) - 1,
             label = paste0(sig, ', ', if_else(rate_ratio < 10, sprintf('%.1f', rate_ratio),
                                               sprintf('%.0f', rate_ratio)), 'x')) %>%
      arrange(span)
    step <- ylim$top * BRACKET_FRAC
    p <- p + geom_signif(comparisons = map(sig_tbl$genotype, ~ c(control, .x)),
                         annotations = sig_tbl$label,
                         y_position = max(plot_df$upper) + step * (seq_len(nrow(sig_tbl)) - 0.5),
                         color = 'black', tip_length = 0.01, vjust = -0.3,
                         textsize = MIN_PT / .pt)
  }
  p +
    theme_paper(base_size = AXIS_PT) +
    scale_color_manual(values = repair_colors) +
    scale_x_discrete(limits = genotypes, labels = parse(text = genotype_labels[genotypes])) +
    scale_y_continuous(limits = c(0, ylim$y_max), breaks = scales::breaks_pretty(n = 4),
                       expand = expansion(mult = c(0.02, 0.02))) +
    xlab(NULL) +
    ylab(y_lab) +
    theme(
      legend.position = 'none',
      axis.title      = element_text(size = AXIS_PT),
      axis.text       = element_text(size = AXIS_PT)
    )
}

snv_lab   <- expression('SNVs per bp (x10' ^ -8 * ')')
indel_lab <- expression('Indels per bp (x10' ^ -8 * ')')

panels <- list(
  snv_main   = burden_plot(snv_df,   main_genotypes, 'SNV',   snv_lab,   ylim_main),
  snv_msh2   = burden_plot(snv_df,   msh2_genotypes, 'SNV',   snv_lab,   ylim_msh2),
  indel_main = burden_plot(indel_df, main_genotypes, 'Indel', indel_lab, ylim_main),
  indel_msh2 = burden_plot(indel_df, msh2_genotypes, 'Indel', indel_lab, ylim_msh2)
)

saveRDS(panels, snakemake@output$rds)
ggsave(snakemake@output$png_snv_main,   panels$snv_main,   width = 2.6, height = 3.4, dpi = 300)
ggsave(snakemake@output$png_snv_msh2,   panels$snv_msh2,   width = 2.0, height = 3.4, dpi = 300)
ggsave(snakemake@output$png_indel_main, panels$indel_main, width = 2.6, height = 3.4, dpi = 300)
ggsave(snakemake@output$png_indel_msh2, panels$indel_msh2, width = 2.0, height = 3.4, dpi = 300)
