suppressMessages({
  library(tidyverse)
  library(ggsignif)
})

source(file.path(snakemake@scriptdir, 'palette.R'))

# Figure 5 A-B: nuclear SNV / indel burden for the autoimmune
# lines (dnd1, snc1-1, snc2-1d, uni-1D/+) vs. the Col-0 26 leaf SD reference,
# the Figure 5 counterpart of repair_nuclear_burden.R (Figure 4 A-D) and
# styled identically: nuclear-compartment DupCaller files
# (nn_vcf_mask_compartment/nuclear, Chr1-5 only), uncorrected burden scaled
# to x10^-8 on a linear 0-based axis, 10pt text, jittered per-plant
# pointrange + median crossbar, quasi-Poisson rate-ratio Wald test vs. WT
# with BH correction (across the 4 mutants per type), brackets only for
# significant comparisons, labelled with the rate ratio vs WT ("1.31x *"). No genotype is ~25x WT here (unlike msh2), so
# one panel per mutation type; A and B share one y range.

# Libraries of the same plant (snc1-1 6-2 = KVKCS003A + KVKCS004D) are pooled
# to one plant-level point: mutation counts and duplex bases ('Duplex coverage')
# summed, 95% CI = exact Poisson on the summed count. Plant identity comes
# from sample_meta's planting_id/plant_id + genotype (the `individual` column
# is spelled inconsistently between batches).

# Colors: repair_genotype_colors (WT = day_length_colors['SD'], same 3 Col-0
# 26 leaf SD plants as Figures 1 and 4; mutants keep genotype_colors).
# Inputs: $sbs_burden, $indel_burden, $sample_meta.
# Outputs: $rds (named list: snv, indel), $png_snv, $png_indel, $stats_tsv.
AXIS_PT <- 10
MIN_PT  <- 10

control   <- 'Col-0 26'
mutants   <- c('dnd1', 'snc1-1', 'snc2-1d', 'uni-1D/+')
# optional params$genotype_order sets the x order (Fig 5: ascending pooled SNV rate)
if (!is.null(snakemake@params$genotype_order)) {
  # a subset is allowed (Fig 5 without uni-1D/+); BH then runs over the genotypes given
  stopifnot(all(snakemake@params$genotype_order %in% mutants))
  mutants <- snakemake@params$genotype_order
}
genotypes <- c(control, mutants)

panel_colors <- repair_genotype_colors[genotypes]

# pre-parsed expressions, not a label function closing over a global: a
# closure doesn't survive saveRDS()/readRDS() into figure5_composite.R
genotype_labels <- c('Col-0 26' = '"WT"', 'dnd1' = 'italic("dnd1")',
                     'snc1-1' = 'italic("snc1-1")', 'snc2-1d' = 'italic("snc2-1d")',
                     'uni-1D/+' = 'italic("uni-1D")*"/+"')

sample_meta <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) %>%
  mutate(genotype = str_trim(genotype),
         plant    = paste(genotype, planting_id, plant_id, sep = '_')) %>%
  select(sample_id, genotype, plant)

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
  mutate(genotype = factor(genotype, levels = genotypes))

stopifnot(!any(is.na(burden_raw$genotype)))

# per library -> per plant: sum counts and exposures; a single-library plant
# keeps DupCaller's own CI, a pooled one gets the exact Poisson CI
to_plant <- function(df) {
  df %>%
    mutate(exposure = duplex_bases) %>%  # duplex coverage, not n / burden
    group_by(plant, genotype) %>%
    summarise(sample_id = paste(sample_id, collapse = '+'),
              n_lib = n(), n_mut = sum(n_mut), exposure = sum(exposure),
              lower = if (n() == 1) lower else NA_real_,
              upper = if (n() == 1) upper else NA_real_,
              .groups = 'drop') %>%
    mutate(burden = n_mut / exposure,
           lower  = if_else(n_lib > 1, qchisq(0.025, 2 * n_mut) / 2 / exposure, lower),
           upper  = if_else(n_lib > 1, qchisq(0.975, 2 * (n_mut + 1)) / 2 / exposure, upper))
}

snv_lib <- burden_raw %>%
  transmute(sample_id, plant, genotype,
            burden = `Uncorrected burden`,
            lower  = `Uncorrected burden 95% lower`,
            upper  = `Uncorrected burden 95% upper`,
            n_mut  = `Uncorrected mutation number`,
            duplex_bases = `Duplex coverage snv`)  # exposure = duplex coverage, not n / burden

indel_lib <- burden_raw %>%
  transmute(sample_id, plant, genotype,
            burden = `Indel burden`,
            lower  = `Indel burden 95% lower`,
            upper  = `Indel burden 95% upper`,
            n_mut  = `Indel number`,
            duplex_bases = `Duplex coverage indel`)

pooled_libs <- bind_rows(snv_lib %>% mutate(type = 'SNV'), indel_lib %>% mutate(type = 'Indel')) %>%
  group_by(type, plant) %>% filter(n() > 1) %>% ungroup()
if (nrow(pooled_libs) > 0) {
  cat('Libraries pooled per plant:\n')
  print(pooled_libs %>% select(type, plant, sample_id, n_mut, burden))
}

snv_df   <- to_plant(snv_lib)
indel_df <- to_plant(indel_lib)

# --- rate ratio vs. WT: standard figure rate test (qp_rate_helpers.R), BH across the 4 mutants per type ---

source(file.path(snakemake@scriptdir, 'qp_rate_helpers.R'))
RATE_DISP <- if (is.null(snakemake@params$rate_dispersion)) 'shared' else snakemake@params$rate_dispersion

genotype_dispersion <- function(d) {
  lambda_hat <- sum(d$n_mut) / sum(d$exposure)
  expected   <- lambda_hat * d$exposure
  dfree      <- nrow(d) - 1
  if (dfree > 0) max(1, sum((d$n_mut - expected)^2 / expected) / dfree) else 1
}

vs_wt_stats <- function(df, type) {
  ctrl     <- df %>% filter(genotype == control)
  phi_ctrl <- genotype_dispersion(ctrl)
  # standard figure rate test (qp_rate_helpers.R): one quasi-Poisson GLM over WT + all mutants
  # (one row per plant), dispersion per params$rate_dispersion (strategy config), Wald t; zero-count genotype ->
  # pooled exact Poisson. phi / wt_phi columns = each genotype's own Pearson dispersion (information only).
  res <- qp_rate_test(df, 'genotype', setNames(map(mutants, ~ c(.x, control)), mutants),
                      exposure = 'exposure', dispersion = RATE_DISP)
  map_dfr(mutants, function(g) {
    d   <- df %>% filter(genotype == g)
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
print(stats %>% select(type, genotype, n_samples, n_mut, rate_ratio, rr_lower, rr_upper, p_adj, sig))
write_tsv(stats, snakemake@output$stats_tsv)

# --- panels ---

rescale <- function(df) df %>% mutate(across(c(burden, lower, upper), ~ .x * 1e8))
snv_df   <- rescale(snv_df)
indel_df <- rescale(indel_df)

# shared y range for A/B: highest CI across both mutation types sets the
# bracket step; the top is the tallest bracket stack either panel actually
# draws (+ label room), not fixed room for 4 brackets (was
# top * (1 + 0.09 * 4.2) -- dead space above 1-2 bracket panels)
BRACKET_FRAC <- 0.09
LABEL_FRAC   <- 0.09  # bracket label height above the line, as a fraction of top
top   <- max(bind_rows(snv_df, indel_df)$upper)
y_need <- function(df, type) {
  n_sig <- sum(stats$type == type & stats$sig != 'ns')
  if (n_sig == 0) return(max(df$upper))
  max(df$upper) + top * BRACKET_FRAC * (n_sig - 0.5) + top * LABEL_FRAC
}
ylim  <- list(top = top, y_max = max(y_need(snv_df, 'SNV'), y_need(indel_df, 'Indel')))
# each panel gets its own y range, and each bracket sits just above the highest CI
# within its own span (WT..mutant), stacked so it clears the bracket below -- not all above the panel's
# overall maximum. Reported order check: mutants should be in ascending pooled SNV rate.
snv_rate_order <- stats %>% filter(type == 'SNV') %>% arrange(rate) %>% pull(genotype)
if (!identical(as.character(snv_rate_order), mutants)) message('note: genotype order differs from ascending SNV rate: ',
                                                               paste(snv_rate_order, collapse = ' < '))

burden_plot <- function(df, type, y_lab, y_top = NULL) {
  sig_tbl <- stats %>% filter(type == !!type, sig != 'ns')
  # no median crossbar; fixed, evenly spaced offsets per plant (as Figure 1)
  df <- df %>% group_by(genotype) %>%
    mutate(x_pos = match(as.character(genotype), genotypes) +
             (rank(plant, ties.method = 'first') - (n() + 1) / 2) * 0.15) %>% ungroup()
  p <- ggplot(df, aes(x = genotype, y = burden, color = genotype)) +
    geom_pointrange(aes(x = x_pos, ymin = lower, ymax = upper), size = 0.25, linewidth = 0.5)  # = Fig 4F (was set in the composite)
  if (nrow(sig_tbl) > 0) {
    # narrowest span lowest; each bracket just above the highest CI inside its span, and at least one
    # step above the previous bracket
    sig_tbl <- sig_tbl %>% mutate(span = match(genotype, genotypes) - 1) %>% arrange(span)
    panel_top <- max(df$upper)
    step <- panel_top * BRACKET_FRAC
    span_max <- map_dbl(sig_tbl$span, function(k) max(df$upper[match(as.character(df$genotype), genotypes) <= k + 1]))
    y_pos <- numeric(nrow(sig_tbl))
    for (i in seq_along(y_pos)) y_pos[i] <- max(span_max[i] + step * 0.4, if (i > 1) y_pos[i - 1] + step else -Inf)
    y_max_panel <- max(panel_top, max(y_pos) + panel_top * LABEL_FRAC)
    p <- p + geom_signif(comparisons = map(sig_tbl$genotype, ~ c(control, .x)),
                         # fold change (rate ratio vs WT) + stars
                         annotations = fc_label(sig_tbl$rate_ratio, sig_tbl$sig),  # standard '<FC>x, <stars>'
                         y_position = y_pos,
                         color = 'black', tip_length = 0.01, vjust = -0.2,
                         textsize = MIN_PT / .pt)
  }
  if (nrow(sig_tbl) == 0) y_max_panel <- max(df$upper)
  if (!is.null(y_top)) y_max_panel <- max(y_max_panel, y_top)   # shared_y
  p +
    theme_paper(base_size = AXIS_PT) +
    scale_color_manual(values = panel_colors) +
    scale_x_discrete(limits = genotypes, labels = parse(text = genotype_labels[genotypes])) +
    scale_y_continuous(limits = c(0, y_max_panel), breaks = scales::breaks_pretty(n = 4),
                       expand = expansion(mult = c(0.02, 0.02))) +
    xlab(NULL) +
    ylab(y_lab) +
    theme(
      legend.position = 'none',
      axis.title      = element_text(size = AXIS_PT),
      axis.text       = element_text(size = AXIS_PT),
      axis.text.x     = element_text(angle = 45, hjust = 1, vjust = 1)  # was set in the composite
    )
}

snv_lab   <- expression('SNVs per bp (x10' ^ -8 * ')')
indel_lab <- expression('Indels per bp (x10' ^ -8 * ')')

panels <- list(
  snv   = burden_plot(snv_df,   'SNV',   snv_lab),
  indel = burden_plot(indel_df, 'Indel', indel_lab)
)
# Fig 5: optional params$shared_y = TRUE puts both panels on one y range -- the larger of
# the two panels' own tops (each including its bracket stack); brackets keep their own positions
if (isTRUE(snakemake@params$shared_y)) {
  y_top_of <- function(p) ggplot_build(p)$layout$panel_scales_y[[1]]$limits[2]
  shared_top <- max(y_top_of(panels$snv), y_top_of(panels$indel))
  panels <- list(snv   = burden_plot(snv_df,   'SNV',   snv_lab,   y_top = shared_top),
                 indel = burden_plot(indel_df, 'Indel', indel_lab, y_top = shared_top))
}

# Fig 4C: optional params$indel_y_max -- indel panel on its own 0..indel_y_max axis (overrides
# shared_y for the indel panel; the panel's own top is used if it is higher)
if (!is.null(snakemake@params$indel_y_max)) {
  panels$indel <- burden_plot(indel_df, 'Indel', indel_lab, y_top = snakemake@params$indel_y_max)
}

saveRDS(panels, snakemake@output$rds)
ggsave(snakemake@output$png_snv,   panels$snv,   width = 3.8, height = 3.4, dpi = 300)
ggsave(snakemake@output$png_indel, panels$indel, width = 3.8, height = 3.4, dpi = 300)
