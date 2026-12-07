suppressMessages({
  library(tidyverse)
})

source(file.path(snakemake@scriptdir, 'palette.R'))

# Figure 2 / Supp Fig 3 panels: ECDF of
# READ VAF (FORMAT AC / DP, the read-level pileup of non-duplicate reads --
# NOT duplex bundles) for every tissue's mutations, one line per tissue, plus
# a grey line for the mutations shared across tissues (stat_ecdf step lines).

# Tissue lines: the strategy's calls (maxaf = 0.35) -- each Col-0 LD 15-x
#   tissue sample's nuclear *_snv_pass.vcf / *_indel_pass.vcf, the same calls behind the Figure 2 burden panels.
#   Nuclear Chr1-5, one row per site
#   per sample (rows of a site share identical FORMAT counts). KVKCS005A
#   (QC-failed 15-1 pollen) excluded. Sites also removed with the same rules as
#   fig2_E_read_vaf.R's candidate set: germline-like (called in all 4 tissues
#   of a plant, read VAF > 0.8 in all) and recurrent across >= 2 plants.
#   Faceted SNV | indel.
# Grey line: panel E's shared mutations, read VAF of every called tile in
#   fig2_E_read_vaf_tiles_all.tsv (one value per site per called tissue, all
#   shared candidates; KVKCS005A tiles kept). Shared sites include --rescue rows, so some exceed the tissue
#   lines' 0.35 ceiling.

# Additional versions, same call set:
#  - *_weighted (cumulative burden): y = cumulative number of
#    calls with x <= value, divided by the tissue's TOTAL nuclear duplex
#    coverage (sum over its samples; duplex bp = 'Uncorrected mutation number'
#    / 'Uncorrected burden' from _sbs_burden.txt for SNVs, 'Indel number' /
#    'Indel burden' from _indel_burden.txt for indels). Each tissue's curve
#    ends at its site-level burden (mutations per bp). Shared line: shared
#    called tiles divided by the summed coverage of all included samples.
#  - *_duplex_ac: same cumulative-burden y, x = duplex AC = number of duplex
#    bundles calling the site = number of PASS rows for that site in the
#    sample's uncollapsed nuclear *_snv.vcf / *_indel.vcf (the *_pass.vcf
#    files keep one row per site). Shared line: n_bundles from the panel E
#    tiles table (PASS rows in the maxaf = 1 VCF).
# Inputs: $snv_vcf, $indel_vcf (collapsed PASS), $snv_vcf_all, $indel_vcf_all
#   (uncollapsed), $sbs_burden, $indel_burden, $sample_meta, $cross_tissue,
#   $read_vaf_tiles.
# Outputs: $png, $pdf, $rds, $tsv, $png_w, $pdf_w, $rds_w, $png_ac, $pdf_ac, $rds_ac,
#   $png_ac_cdf, $pdf_ac_cdf, $rds_ac_cdf (duplex AC ECDF, fraction), $stats_ac_cdf (its shared vs tissue tests).

AXIS_PT     <- 10
qc_excluded <- 'KVKCS005A'  # pollen outlier (rate sets only)
tissue_levels <- c('seed', 'pollen', 'leaf', 'root')
nuclear_chroms <- paste0('Chr', 1:5)

sample_meta <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) %>%
  filter(str_detect(individual, 'Col-0 LD 15'), genotype == 'Col-0 26', day_length == 'LD',
         tissue %in% tissue_levels, !sample_id %in% qc_excluded) %>%
  transmute(sample_id, tissue, individual = str_replace_all(individual, ' ', '_'))

read_pass <- function(path, mut_type) {
  lines <- read_lines(path)
  lines <- lines[!str_starts(lines, '#')]
  if (length(lines) == 0) return(tibble())
  f <- str_split_fixed(lines, '\t', 11)
  fmt_keys <- str_split(f[, 9], ':')
  fmt_vals <- str_split(f[, 10], ':')
  ac_dp <- map2_dfr(fmt_keys, fmt_vals, ~ tibble(ac = as.numeric(.y[.x == 'AC']),
                                                  dp = as.numeric(.y[.x == 'DP'])))
  tibble(sample_id = basename(dirname(path)), chrom = f[, 1], pos = as.integer(f[, 2]),
         ref = f[, 4], alt = f[, 5], filter = f[, 7], type = mut_type) %>%
    bind_cols(ac_dp) %>%
    filter(filter == 'PASS', chrom %in% nuclear_chroms) %>%
    distinct(sample_id, chrom, pos, ref, alt, .keep_all = TRUE)
}

keep_sample <- function(paths) keep(paths, ~ basename(dirname(.x)) %in% sample_meta$sample_id)
calls <- bind_rows(
  map_dfr(keep_sample(snakemake@input$snv_vcf),   read_pass, mut_type = 'SNV'),
  map_dfr(keep_sample(snakemake@input$indel_vcf), read_pass, mut_type = 'indel')
) %>%
  inner_join(sample_meta, by = 'sample_id') %>%
  mutate(read_vaf = if_else(dp > 0, ac / dp, NA_real_))
stopifnot(n_distinct(calls$sample_id) == nrow(sample_meta))

# duplex AC: PASS rows per site in the uncollapsed VCFs
count_bundles <- function(path) {
  lines <- read_lines(path)
  lines <- lines[!str_starts(lines, '#')]
  f <- str_split_fixed(lines, '\t', 8)
  tibble(sample_id = basename(dirname(path)), chrom = f[, 1], pos = as.integer(f[, 2]),
         ref = f[, 4], alt = f[, 5], filter = f[, 7]) %>%
    filter(filter == 'PASS') %>%
    count(sample_id, chrom, pos, ref, alt, name = 'duplex_ac')
}
bundles <- map_dfr(keep_sample(c(snakemake@input$snv_vcf_all, snakemake@input$indel_vcf_all)), count_bundles)
calls <- calls %>% left_join(bundles, by = c('sample_id', 'chrom', 'pos', 'ref', 'alt'))
stopifnot(!anyNA(calls$duplex_ac))

# per-sample nuclear duplex coverage (bp) per mutation type, from the burden files
read_cov <- function(path, n_key, b_key, mut_type) {
  kv <- read_tsv(path, col_names = c('key', 'value'), show_col_types = FALSE)
  tibble(sample_id = basename(dirname(path)), type = mut_type,
         duplex_bp = as.numeric(kv$value[kv$key == n_key]) / as.numeric(kv$value[kv$key == b_key]))
}
coverage <- bind_rows(
  map_dfr(keep_sample(snakemake@input$sbs_burden),   read_cov, 'Uncorrected mutation number', 'Uncorrected burden', 'SNV'),
  map_dfr(keep_sample(snakemake@input$indel_burden), read_cov, 'Indel number', 'Indel burden', 'indel')
)
print(coverage %>% left_join(sample_meta, by = 'sample_id') %>% arrange(type, tissue))
# same, over every input sample (incl. KVKCS005A) for the shared line's weights
coverage_all <- bind_rows(
  map_dfr(snakemake@input$sbs_burden,   read_cov, 'Uncorrected mutation number', 'Uncorrected burden', 'SNV'),
  map_dfr(snakemake@input$indel_burden, read_cov, 'Indel number', 'Indel burden', 'indel')
)
calls <- calls %>% left_join(coverage, by = c('sample_id', 'type'))
stopifnot(!anyNA(calls$duplex_bp))

# cross-tissue exclusions and the shared line are optional -- skipped when no
# cross_tissue / read_vaf_tiles input is given (DupCaller v5 post-hoc version: -maf 0.35 and the
# recurrence filter already remove germline-like and cross-plant recurrent sites; shared sites with
# VAF > 0.35 are missing, so no shared line)
has_shared <- !is.null(snakemake@input$cross_tissue) && !is.null(snakemake@input$read_vaf_tiles)
if (has_shared) {
cross_tissue <- map_dfr(snakemake@input$cross_tissue, function(f) {
  d <- read_tsv(f, show_col_types = FALSE, col_types = cols(ref = 'c', alt = 'c', .default = col_guess()))  # 'T' alone parses as logical
  # cross-tissue tables (figure_tables/cross_tissue_muts.py) carry an 'individual' column
  if (!'individual' %in% names(d)) d <- d %>% mutate(individual = str_remove(basename(f), '_cross_tissue_muts\\.tsv$'))
  d
})
germline_muts <- cross_tissue %>%
  group_by(individual, chrom, pos, ref, alt) %>%
  filter(n_tissues == 4, all(vaf > 0.8)) %>%
  ungroup() %>% distinct(individual, chrom, pos, ref, alt)
cross_individual_recurrent <- cross_tissue %>%
  distinct(individual, chrom, pos, ref, alt) %>%
  group_by(chrom, pos, ref, alt) %>%
  filter(n_distinct(individual) >= 2) %>%
  ungroup() %>% distinct(chrom, pos, ref, alt)

n_before <- nrow(calls)
calls <- calls %>%
  anti_join(germline_muts, by = c('individual', 'chrom', 'pos', 'ref', 'alt')) %>%
  anti_join(cross_individual_recurrent, by = c('chrom', 'pos', 'ref', 'alt'))
cat(sprintf('tissue calls: %d -> %d after germline/recurrent exclusion; NA read VAF (DP 0): %d\n',
            n_before, nrow(calls), sum(is.na(calls$read_vaf))))
}

# shared line: every called tile of ALL shared candidates (fig2_E_read_vaf.R's
# tiles_all, no duplex-coverage floor), KVKCS005A INCLUDED -- cross-tissue sharing is independent evidence that a call is real,
# so the QC exclusion applied to the per-tissue lines does not apply here
shared <- if (!has_shared) tibble() else read_tsv(snakemake@input$read_vaf_tiles, show_col_types = FALSE) %>%
  mutate(type = if_else(type == 'SNV', 'SNV', 'indel')) %>%
  left_join(coverage_all, by = c('sample_id', 'type')) %>%
  transmute(group = 'shared', type, read_vaf, duplex_ac = n_bundles, duplex_bp)
if (has_shared) stopifnot(!anyNA(shared$duplex_bp), !anyNA(shared$duplex_ac))

cdf_df <- bind_rows(
  calls %>% transmute(group = tissue, type, read_vaf, duplex_ac, duplex_bp),
  shared
) %>% filter(!is.na(read_vaf)) %>%
  mutate(w = 1 / duplex_bp)

group_levels <- c(tissue_levels, if (has_shared) 'shared')
cdf_df <- cdf_df %>% mutate(group = factor(group, levels = group_levels),
                            type  = factor(if_else(type == 'SNV', 'SNV', 'Indel'), levels = c('SNV', 'Indel')))
# per-facet n, listed bottom-right in each facet in the line colours
n_df <- cdf_df %>% count(type, group) %>%
  group_by(type) %>% arrange(group, .by_group = TRUE) %>%
  mutate(label = paste0('n = ', n), y = 0.05 + 0.08 * (n() - row_number())) %>% ungroup()
wmedian <- function(x, w) { o <- order(x); x[o][which(cumsum(w[o]) / sum(w) >= 0.5)[1]] }
print(cdf_df %>% group_by(type, group) %>%
        summarise(n = n(), median_vaf = median(read_vaf), w_median_vaf = wmedian(read_vaf, w),
                  frac_ac1 = mean(duplex_ac == 1), w_frac_ac1 = sum(w * (duplex_ac == 1)) / sum(w),
                  max_ac = max(duplex_ac), .groups = 'drop'), width = Inf)

write_tsv(calls %>% select(individual, tissue, sample_id, chrom, pos, ref, alt, type, ac, dp, read_vaf,
                           duplex_ac, duplex_bp),
          snakemake@output$tsv)

group_colors <- c(tissue_colors_fig2[tissue_levels], shared = 'grey55')

p <- ggplot(cdf_df, aes(x = read_vaf, color = group)) +
  stat_ecdf(geom = 'step', linewidth = 0.8) +
  geom_text(data = n_df, aes(x = Inf, y = y, label = label, color = group),
            hjust = 1.1, size = AXIS_PT / .pt, show.legend = FALSE) +
  facet_wrap(~ type, nrow = 1) +
  scale_color_manual(values = group_colors, name = NULL) +
  labs(x = 'Read VAF (AC / DP)', y = 'Cumulative fraction of mutations') +
  theme_paper(base_size = AXIS_PT) +
  theme(axis.text = element_text(size = AXIS_PT), axis.title = element_text(size = AXIS_PT),
        legend.text = element_text(size = AXIS_PT), strip.text = element_text(size = AXIS_PT))

ggsave(snakemake@output$png, p, width = 7.5, height = 3.5, dpi = 300)
ggsave(snakemake@output$pdf, p, width = 7.5, height = 3.5, device = cairo_pdf)
saveRDS(p, snakemake@output$rds)

# ---- cumulative burden (mutations per duplex bp) vs read VAF / duplex AC ----
tissue_bp <- calls %>% distinct(tissue, sample_id, type, duplex_bp) %>%
  group_by(tissue, type) %>% summarise(total_bp = sum(duplex_bp), .groups = 'drop') %>%
  mutate(type = factor(if_else(type == 'SNV', 'SNV', 'Indel'), levels = c('SNV', 'Indel')))
denom <- bind_rows(
  tissue_bp %>% transmute(group = tissue, type, total_bp),
  # shared denominator includes KVKCS005A, whose shared tiles are kept
  if (has_shared) coverage_all %>% group_by(type) %>% summarise(total_bp = sum(duplex_bp), .groups = 'drop') %>% mutate(group = 'shared')
) %>% mutate(group = factor(group, levels = group_levels))
print(denom)

cum_burden <- function(xvar) {
  cdf_df %>% select(group, type, x = all_of(xvar)) %>%
    count(group, type, x, name = 'n') %>%
    left_join(denom, by = c('group', 'type')) %>%
    arrange(group, type, x) %>%
    group_by(group, type) %>%
    mutate(cum = cumsum(n) / total_bp) %>%
    # start each step line at (min x, 0)
    group_modify(~ bind_rows(tibble(x = min(.x$x), cum = 0), .x)) %>%
    ungroup()
}

end_df <- function(cb) cb %>% group_by(type, group) %>% summarise(burden = max(cum), .groups = 'drop')
burden_plot <- function(cb, x_lab, x_scale) {
  ggplot(cb, aes(x = x, y = cum, color = group)) +
    geom_step(linewidth = 0.8) +
    facet_wrap(~ type, nrow = 1) +
    scale_color_manual(values = group_colors, name = NULL) +
    x_scale +
    scale_y_continuous(labels = scales::label_number(scale = 1e8)) +
    labs(x = x_lab, y = expression(paste('Cumulative mutations per bp (x10'^-8, ')'))) +
    theme_paper(base_size = AXIS_PT) +
    theme(axis.text = element_text(size = AXIS_PT), axis.title = element_text(size = AXIS_PT),
          legend.text = element_text(size = AXIS_PT), strip.text = element_text(size = AXIS_PT))
}

cb_vaf <- cum_burden('read_vaf')
print(end_df(cb_vaf) %>% mutate(burden = signif(burden, 3)))
p_w <- burden_plot(cb_vaf, 'Read VAF (AC / DP)', scale_x_continuous())
ggsave(snakemake@output$png_w, p_w, width = 7.5, height = 3.5, dpi = 300)
ggsave(snakemake@output$pdf_w, p_w, width = 7.5, height = 3.5, device = cairo_pdf)
saveRDS(p_w, snakemake@output$rds_w)

# log2 x: one shared SNV site has 58 bundles while ~90% of tissue calls have 1
# extend every line flat to the facet's max AC: tissues whose calls are all
# AC = 1 (seed/leaf indels) are otherwise a vertical segment hidden at x = 1
cb_ac <- cum_burden('duplex_ac') %>%
  group_by(type) %>% mutate(x_max = max(x)) %>%
  group_by(group, type) %>%
  group_modify(~ bind_rows(.x, tibble(x = .x$x_max[1], cum = max(.x$cum)))) %>%
  ungroup()
p_ac <- burden_plot(cb_ac, 'Duplex AC (duplex bundles calling the mutation)',
                    scale_x_continuous(trans = 'log2', breaks = 2^(0:6)))
# ---- duplex AC ECDF (fraction within each group, unweighted),
# no n = labels, legend inside the bottom-right of the Indel panel
# Significance, as Fig 1B / 5D: per type, SHARED vs everything else (all tissue calls pooled)
# on the fraction of calls supported by > 1 duplex bundle, plants as the unit (each plant contributes one
# shared row = its shared called tiles, and one tissue row = its tissue libraries' calls summed): quasibinomial
# GLM (qp_rate_helpers.R qb_prop_test; Pearson dispersion floored at 1, Wald t), BH across SNV and indel. No depth
# covariate. Drawn as a star next to the shared line in its colour (nothing when ns); results in $stats_ac_cdf.
# Skipped (empty TSV, no star) when the strategy has no shared line. (Same day, briefly: each tissue vs leaf.)
source(file.path(snakemake@scriptdir, 'qp_rate_helpers.R'))
ac_stats <- tibble()
if (has_shared) {
  shared_tiles <- read_tsv(snakemake@input$read_vaf_tiles, show_col_types = FALSE) %>%
    filter(!is.na(read_vaf)) %>%
    transmute(individual, type = if_else(type == 'SNV', 'SNV', 'Indel'), duplex_ac = n_bundles, group = 'shared')
  per_plant <- bind_rows(
    calls %>% filter(!is.na(read_vaf)) %>%
      transmute(individual, type = if_else(type == 'SNV', 'SNV', 'Indel'), duplex_ac, group = 'tissue'),
    shared_tiles
  ) %>% group_by(type, group, individual) %>%
    summarise(n_multi = sum(duplex_ac > 1), n_sites = n(), .groups = 'drop')
  ac_stats <- per_plant %>% group_by(type) %>% group_modify(function(d, key) {
    qb_prop_test(d, 'group', list(c('shared', 'tissue'))) %>%
      mutate(n_plants_shared = sum(d$group == 'shared'), n_plants_tissue = sum(d$group == 'tissue'))
  }) %>% ungroup() %>%
    mutate(p_adj = p.adjust(p, 'BH'),
           stars = case_when(is.na(p_adj) ~ 'ns', p_adj < 0.001 ~ '***', p_adj < 0.01 ~ '**', p_adj < 0.05 ~ '*', TRUE ~ 'ns'))
  print(ac_stats %>% select(type, test, ref, n_plants_shared, n_plants_tissue, total_test, total_ref, frac_test, frac_ref,
                            odds_ratio, ci_low, ci_high, dispersion, df, method, p_adj, stars), width = Inf)
}
write_tsv(ac_stats, snakemake@output$stats_ac_cdf)
ac_star_lab <- if (nrow(ac_stats) == 0) tibble(type = factor(), group = factor(), x = numeric(), y = numeric(), stars = character()) else
  cdf_df %>% filter(group == 'shared') %>% group_by(type, group) %>%
  summarise(y = mean(duplex_ac == 1), .groups = 'drop') %>%
  left_join(ac_stats %>% transmute(type = factor(type, levels = c('SNV', 'Indel')), stars), by = 'type') %>%
  mutate(slot = 2L) %>%
  cdf_star_df()

p_ac_cdf <- ggplot(cdf_df, aes(x = duplex_ac, color = group)) +
  stat_ecdf(geom = 'step', linewidth = 0.8) +
  geom_text(data = ac_star_lab, aes(x = x, y = y, label = stars, color = group), inherit.aes = FALSE,
            vjust = 0.2, size = (AXIS_PT + 2) / .pt, show.legend = FALSE) +
  facet_wrap(~ type, nrow = 1) +
  scale_color_manual(values = group_colors, name = NULL) +
  scale_x_continuous(trans = 'log2', breaks = 2^(0:6)) +
  labs(x = 'No. of duplex bundles', y = 'Cumulative fraction of mutations') +
  theme_paper(base_size = AXIS_PT) +
  theme(axis.text = element_text(size = AXIS_PT), axis.title = element_text(size = AXIS_PT),
        legend.text = element_text(size = AXIS_PT), strip.text = element_text(size = AXIS_PT),
        # inside coordinates span the whole facet area, so (1, 0) = bottom-right of the right (Indel) panel
        legend.position = 'inside', legend.position.inside = c(0.98, 0.04),
        legend.justification = c(1, 0), legend.background = element_blank())
ggsave(snakemake@output$png_ac_cdf, p_ac_cdf, width = 7.5, height = 3.5, dpi = 300)
ggsave(snakemake@output$pdf_ac_cdf, p_ac_cdf, width = 7.5, height = 3.5, device = cairo_pdf)
saveRDS(p_ac_cdf, snakemake@output$rds_ac_cdf)

ggsave(snakemake@output$png_ac, p_ac, width = 7.5, height = 3.5, dpi = 300)
ggsave(snakemake@output$pdf_ac, p_ac, width = 7.5, height = 3.5, device = cairo_pdf)
saveRDS(p_ac, snakemake@output$rds_ac)
