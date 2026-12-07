# Supplementary Figure S2 for one DupCaller strategy (rule fig_s2_calibration, workflow/rules/figures.smk):
#   A Picard library size vs fmol input (zero-intercept linear + saturating Michaelis-Menten fit)
#   B DupCaller pass-filter duplicate rate vs efficiency (calibration series coloured, other libraries grey)
#   C / D SNV / indel burden vs fmol input
# Numerator =
# unique sites per library whose FILTER is PASS or plant_dup in the strategy's strat VCFs (all titration libraries are
# one plant, col_0_1-8, so the per-plant 'count once' rule is undone here: a site counts in every library calling it;
# the strategy's recurrence filter, if any, is kept). Denominator = the strat's 'Duplex coverage'. Exact Poisson 95% CI;
# trend = quasi-Poisson log2(fmol) slope with log(coverage) offset.
suppressMessages({library(tidyverse); library(patchwork)})
source(file.path(snakemake@scriptdir, 'palette.R'))
fmol <- unlist(snakemake@params[['fmol']])
sids <- names(fmol)
I <- snakemake@input; O <- snakemake@output

called_sites <- function(f) {
  read_tsv(f, comment = '#', col_names = FALSE, col_types = cols(.default = 'c'), show_col_types = FALSE) %>%
    filter(X7 %in% c('PASS', 'plant_dup')) %>% distinct(X1, X2, X4, X5) %>% nrow()
}
kv <- function(f) { x <- read_tsv(f, col_names = c('k', 'v'), col_types = 'cc'); setNames(x$v, trimws(x$k)) }
df <- map_dfr(seq_along(sids), function(i) {
  sb <- kv(I$sbs_burden[i]); ib <- kv(I$indel_burden[i])
  tibble(sample_id = sids[i], type = c('SNV', 'Indel'),
         n = c(called_sites(I$snv_vcf[i]), called_sites(I$indel_vcf[i])),
         cov = as.numeric(c(sb[['Duplex coverage']], ib[['Duplex coverage']])))
}) %>%
  mutate(burden = n / cov, lower = qchisq(0.025, 2 * n) / 2 / cov, upper = qchisq(0.975, 2 * n + 2) / 2 / cov,
         fmol = fmol[sample_id], fmol_f = factor(as.character(fmol), levels = names(calibration_fmol_colors)),
         type = factor(type, c('SNV', 'Indel')))
write_tsv(df, O$tsv)
# standard figure rate test (qp_rate_helpers.R qp_trend): quasi-Poisson GLM
# n ~ log2(fmol) + offset(log(cov)), Pearson dispersion floored at 1, Wald t on the residual df (was z), t-based CI
source(file.path(snakemake@scriptdir, 'qp_rate_helpers.R'))
trend <- df %>% mutate(lf = log2(fmol)) %>% group_by(type) %>% group_modify(function(d, k) {
  r <- qp_trend(d, 'lf', count = 'n', exposure = 'cov')
  tibble(n_libs = nrow(d), ratio_per_doubling = r$rate_ratio, lo = r$ci_low, hi = r$ci_high,
         dispersion = r$dispersion, df = r$df, p = r$p)
}) %>% ungroup() %>%
  mutate(stars = case_when(p < 0.001 ~ '***', p < 0.01 ~ '**', p < 0.05 ~ '*', TRUE ~ 'ns'))
write_tsv(trend, O$trend_tsv)
panel <- function(t) {
  d <- filter(df, type == t)
  ggplot(d, aes(fmol, burden * 1e8)) +
    geom_errorbar(aes(ymin = lower * 1e8, ymax = upper * 1e8), width = 0, color = 'grey50') +
    geom_point(aes(color = fmol_f), size = 3) +
    scale_color_manual(values = calibration_fmol_colors, name = 'fmol input', drop = FALSE) +
    scale_x_continuous(name = 'fmol input', breaks = c(0, 0.5, 1, 1.5, 2)) +
    scale_y_continuous(name = bquote(.(t) ~ 'per bp (x10' ^ -8 * ')'), expand = expansion(mult = c(0, 0.05))) +
    expand_limits(x = 0, y = 0) +
    theme_paper(base_size = 10) + theme(axis.text = element_text(size = 10))
}
lib <- map_dfr(seq_along(sids), function(i)
  tibble(sample_id = sids[i], lib_size = read_tsv(I$mkdp[i], skip = 6, n_max = 1, show_col_types = FALSE)$ESTIMATED_LIBRARY_SIZE)) %>%
  mutate(fmol = fmol[sample_id], fmol_f = factor(as.character(fmol), levels = names(calibration_fmol_colors)))
lin_fit <- lm(lib_size ~ 0 + fmol, data = lib)
sat_fit <- nls(lib_size ~ Lmax * fmol / (K + fmol), data = lib, start = list(Lmax = max(lib$lib_size) * 1.5, K = 0.5))
r2 <- function(fit) 1 - sum((lib$lib_size - fitted(fit))^2) / sum((lib$lib_size - mean(lib$lib_size))^2)
sc <- coef(sat_fit)
lbl_lin <- sprintf('linear (R² = %.2f)', r2(lin_fit))
lbl_sat <- sprintf('saturating (R² = %.2f)\nLmax = %.0f M, K = %.2f fmol', r2(sat_fit), sc[['Lmax']] / 1e6, sc[['K']])
fs <- seq(0, max(lib$fmol), length.out = 200)
fit_lines <- bind_rows(tibble(fmol = fs, lib_size = coef(lin_fit)[[1]] * fs, model = lbl_lin),
                       tibble(fmol = fs, lib_size = predict(sat_fit, newdata = tibble(fmol = fs)), model = lbl_sat)) %>%
  mutate(model = factor(model, c(lbl_lin, lbl_sat)))
write_tsv(lib, O$libsize_tsv)
pA <- ggplot(lib, aes(fmol, lib_size / 1e6)) +
  geom_line(data = fit_lines, aes(linetype = model), color = 'grey40') +
  geom_point(aes(color = fmol_f), size = 3) +
  scale_color_manual(values = calibration_fmol_colors, name = 'fmol input', drop = FALSE) +
  scale_linetype_manual(values = setNames(c('dashed', 'solid'), c(lbl_lin, lbl_sat)), name = NULL) +
  scale_x_continuous(name = 'fmol input', breaks = c(0, 0.5, 1, 1.5, 2)) +
  scale_y_continuous(name = 'Picard library size (millions)', expand = expansion(mult = c(0, 0.05))) +
  expand_limits(x = 0, y = 0) +
  guides(color = guide_legend(order = 1), linetype = guide_legend(order = 2, ncol = 1)) +
  theme_paper(base_size = 10) + theme(axis.text = element_text(size = 10))
eff_of <- function(f) { v <- kv(f); tibble(dup_rate = as.numeric(v[['Pass-filter Duplication Rate']]),
                                           efficiency = as.numeric(v[['Efficiency']])) }
eff <- map_dfr(seq_along(sids), function(i) eff_of(I$stats[i]) %>% mutate(sample_id = sids[i], .before = 1)) %>%
  mutate(fmol = fmol[sample_id], fmol_f = factor(as.character(fmol), levels = names(calibration_fmol_colors)))
eff_bg <- map_dfr(I$stats_other, function(f) eff_of(f) %>% mutate(sample_id = basename(dirname(f)), .before = 1))
write_tsv(eff, O$eff_tsv)
write_tsv(eff_bg, O$eff_other_tsv)
pB <- ggplot(eff, aes(dup_rate, efficiency)) +
  geom_point(data = eff_bg, aes(shape = 'Other e20 libraries'), color = 'grey70', size = 2) +
  scale_shape_manual(values = c('Other e20 libraries' = 16), name = NULL,
                     guide = guide_legend(order = 3, override.aes = list(color = 'grey70', size = 2))) +
  geom_point(aes(color = fmol_f), size = 3) +
  scale_color_manual(values = calibration_fmol_colors, name = 'fmol input', drop = FALSE) +
  scale_x_continuous(name = 'Duplicate rate', limits = c(0.4, 1)) +
  scale_y_continuous(name = 'Efficiency (duplex bp / sequenced bp)', limits = c(0, NA),
                     expand = expansion(mult = c(0, 0.05))) +
  theme_paper(base_size = 10) + theme(axis.text = element_text(size = 10))
# supplementary standard -- PAPER_PT text, SUPP_WIDTH (palette.R paper_text / save_supp)
p <- (paper_text((pA | pB) / (panel('SNV') | panel('Indel'))) + plot_layout(guides = 'collect') +
        plot_annotation(tag_levels = 'A')) & theme(plot.tag = element_text(size = FIG_TAG_PT, face = 'bold'))
save_supp(p, O$png, O$pdf, height = 6.6)
saveRDS(p, O$rds)
