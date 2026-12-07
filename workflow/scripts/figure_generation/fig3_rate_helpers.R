# Shared helpers for the Figure 3 per-bp rate panels (B, C, D, F): read
# dup_re_estimate_bed outputs ({sample_id}_sbs_burden_re_estimate_{bed_name}.txt,
# nuclear strat only) and pool them sum-then-rate with an exact Poisson CI.

# Pooled CI is the same exact formula dup_re_estimate_bed / DupCaller use per
# sample (qchisq(0.025, 2k)/2, qchisq(0.975, 2(k+1))/2, low = 0 at k = 0),
# applied to the summed count over the summed duplex bases. It reflects Poisson
# counting noise only, not between-sample overdispersion.

read_reestimate <- function(path) {
  kv <- readr::read_tsv(path, col_names = c('key', 'value'), show_col_types = FALSE)
  tibble::tibble(
    sample_id    = basename(dirname(path)),
    bed_name     = stringr::str_match(basename(path), '_sbs_burden_re_estimate_(.+)\\.txt$')[, 2],
    n_mut        = as.numeric(kv$value[kv$key == 'Uncorrected mutation number']),
    duplex_bases = as.numeric(kv$value[kv$key == 'duplex bases']),
    # per-sample uncorrected burden + exact Poisson 95% CI as written by
    # dup_re_estimate_bed (same formula as DupCaller's poisson_confint())
    burden       = as.numeric(kv$value[kv$key == 'Uncorrected burden']),
    burden_lb    = as.numeric(kv$value[kv$key == 'Uncorrected burden 95% lower']),
    burden_ub    = as.numeric(kv$value[kv$key == 'Uncorrected burden 95% upper'])
  )
}

# Swap re-estimate numerators (DupCaller rows = mutant duplex MOLECULES; one
# site can carry several) for UNIQUE-SITE counts: `path` is a TSV
# of sample_id, bed_name, n_unique -- PASS sites from {s}_snv_pass.vcf (one row
# per site) intersected with data/regions/{bed_name}.bed.gz. Denominators
# (duplex bases) are unchanged; per-sample burden and its exact Poisson 95% CI
# are recomputed with DupCaller's poisson_confint() formula.
use_unique_sites <- function(df, path) {
  uniq <- readr::read_tsv(path, show_col_types = FALSE)
  out <- dplyr::left_join(df, uniq, by = c('sample_id', 'bed_name'))
  stopifnot(!anyNA(out$n_unique))
  out |>
    dplyr::mutate(
      n_mut_molecules = n_mut,
      n_mut     = n_unique,
      burden    = n_mut / duplex_bases,
      burden_lb = dplyr::if_else(n_mut == 0, 0, qchisq(0.025, 2 * n_mut) / 2) / duplex_bases,
      burden_ub = qchisq(0.975, 2 * (n_mut + 1)) / 2 / duplex_bases
    ) |>
    dplyr::select(-n_unique)
}

pool_rate <- function(df, ...) {
  df |>
    dplyr::group_by(...) |>
    dplyr::summarise(n_mut = sum(n_mut), duplex_bases = sum(duplex_bases),
                     n_samples = dplyr::n(), .groups = 'drop') |>
    dplyr::mutate(
      rate    = n_mut / duplex_bases,
      ci_low  = dplyr::if_else(n_mut == 0, 0, qchisq(0.025, 2 * n_mut) / 2) / duplex_bases,
      ci_high = qchisq(0.975, 2 * (n_mut + 1)) / 2 / duplex_bases,
      # pre-scaled plotting columns (aes() must not reference RATE_SCALE, see below)
      rate_e8 = rate * RATE_SCALE, ci_low_e8 = ci_low * RATE_SCALE, ci_high_e8 = ci_high * RATE_SCALE
    )
}

# Quasi-Poisson rate per category, adjusted for tissue (replaces the
# pooled exact Poisson CI, which assumed one shared rate across samples --
# Pearson dispersion was ~5 for panel B and ~3 for panel C). Per-sample counts:
#   n_mut ~ 0 + category + tissue + offset(log(duplex_bases)), quasipoisson,
# with tissue coded sum-to-zero so each category's exp(coef) is its rate at the
# average (geometric-mean) tissue effect. 95% Wald CI on the log scale from the
# dispersion-scaled SE. Rate ratios vs. the reference category (t-test on the
# quasi-Poisson coefficient, BH across comparisons) come from the same model
# refit with treatment coding. A single tissue level drops the tissue term.
# standardized with qp_rate_helpers.R -- Pearson dispersion floored at 1 (SEs never below
# Poisson; within-sample category contrasts, so always the shared dispersion) and t quantiles on the residual df
# for the CIs (the p values were already t tests).
.qp_floor <- function(fit) {
  phi <- summary(fit)$dispersion
  df <- fit$df.residual
  scale <- if (df >= 1 && is.finite(phi)) sqrt(max(1, phi) / phi) else 1
  list(scale = scale, df = if (df >= 1 && is.finite(phi)) df else Inf, phi = phi)
}
.qp_t <- function(est, se, df) {
  q <- if (is.finite(df)) qt(0.975, df) else qnorm(0.975)
  p <- if (is.finite(df)) 2 * pt(-abs(est / se), df) else 2 * pnorm(-abs(est / se))
  list(q = q, p = p)
}
quasi_rates <- function(df, category_col, reference, levels) {
  df <- df |>
    dplyr::mutate(category = factor(.data[[category_col]], levels = levels),
                  tissue   = factor(tissue))
  tissue_term <- if (nlevels(df$tissue) > 1) ' + tissue' else ''
  if (nlevels(df$tissue) > 1) contrasts(df$tissue) <- contr.sum(nlevels(df$tissue))
  m_rate <- glm(as.formula(paste0('n_mut ~ 0 + category', tissue_term, ' + offset(log(duplex_bases))')),
                family = quasipoisson(), data = df)
  co <- summary(m_rate)$coefficients[paste0('category', levels), , drop = FALSE]
  fl <- .qp_floor(m_rate)
  se <- co[, 2] * fl$scale
  q <- .qp_t(co[, 1], se, fl$df)$q
  rates <- tibble::tibble(
    category = factor(levels, levels = levels),
    n_mut        = as.numeric(tapply(df$n_mut, df$category, sum)[levels]),
    duplex_bases = as.numeric(tapply(df$duplex_bases, df$category, sum)[levels]),
    rate    = exp(co[, 1]),
    ci_low  = exp(co[, 1] - q * se),
    ci_high = exp(co[, 1] + q * se),
    dispersion = fl$phi,
    dispersion_used = max(1, fl$phi)
  ) |>
    dplyr::mutate(rate_e8 = rate * RATE_SCALE, ci_low_e8 = ci_low * RATE_SCALE, ci_high_e8 = ci_high * RATE_SCALE)

  df$category <- relevel(df$category, reference)
  m_rr <- glm(as.formula(paste0('n_mut ~ category', tissue_term, ' + offset(log(duplex_bases))')),
              family = quasipoisson(), data = df)
  cr <- summary(m_rr)$coefficients
  cr <- cr[startsWith(rownames(cr), 'category'), , drop = FALSE]
  fr <- .qp_floor(m_rr)
  se_rr <- cr[, 2] * fr$scale
  tt <- .qp_t(cr[, 1], se_rr, fr$df)
  rr <- tibble::tibble(
    category   = factor(sub('^category', '', rownames(cr)), levels = levels),
    rate_ratio = exp(cr[, 1]),
    rr_ci_low  = exp(cr[, 1] - tt$q * se_rr),
    rr_ci_high = exp(cr[, 1] + tt$q * se_rr),
    p_raw      = tt$p
  ) |>
    dplyr::mutate(p_adj = p.adjust(p_raw, method = 'BH'))
  dplyr::left_join(rates, rr, by = 'category')
}

# poisson.test of each category's pooled rate against a reference category's,
# BH-corrected across the comparisons made
rate_vs_reference <- function(pooled, category_col, reference) {
  ref <- pooled[pooled[[category_col]] == reference, ]
  pooled[pooled[[category_col]] != reference, ] |>
    dplyr::rowwise() |>
    dplyr::mutate(
      rate_ratio = n_mut / duplex_bases / (ref$n_mut / ref$duplex_bases),
      p_raw      = poisson.test(c(n_mut, ref$n_mut), c(duplex_bases, ref$duplex_bases))$p.value
    ) |>
    dplyr::ungroup() |>
    dplyr::mutate(p_adj = p.adjust(p_raw, method = 'BH'), label = p_stars(p_adj))
}

p_stars <- function(p) {
  dplyr::case_when(p < 0.001 ~ '***', p < 0.01 ~ '**', p < 0.05 ~ '*', TRUE ~ 'ns')
}

# SNV/bp axis in units of 1e-8 (labels are plain numbers; the unit goes in the
# axis title). Plot from pool_rate()'s *_e8 columns: an aes() that references
# RATE_SCALE fails after saveRDS()/readRDS() into the patchwork composite.
RATE_SCALE <- 1e8
RATE_LAB   <- expression('SNVs per bp ('*10^-8*')')
