suppressMessages({
  library(tidyverse)
  library(ggsignif)
})

source(file.path(snakemake@scriptdir, 'palette.R'))

# Figure 2 B (SNV) and C (indel) nuclear burden by tissue as standalone
# panels, so figure2_composite_v3.R can combine them as native
# ggplot objects via rds/patchwork. The body below is copied verbatim from
# tissue_composite_v2.R (lines 60-212: data loading, quasi-Poisson pairwise
# tests, explicit bracket heights, 10pt font policy) -- same numbers and
# stars as the v2 composite's B/C.
# Inputs: $sbs_burden, $indel_burden (nuclear-compartment DupCaller burden
# files, _fig2_tissue_nuclear_burden_inputs), $sample_meta.
# Outputs: $rds_snv, $rds_indel, $png_snv, $png_indel.
# also $ma_burden (Weng 2019 Col-0 MA lines, ma_lines.smk
# ma_burden_dupcaller) -> per-generation reference line + 95% CI band on both
# panels, and $ma_tsv (MA estimates + each tissue vs MA rate-ratio test).
AXIS_PT <- 10
MIN_PT  <- 10

tissue_order <- c('pollen', 'seed', 'root', 'leaf')
# KVKCS005A excluded from rate estimates only (kept for shared/cross-tissue calling): significant within-group outlier,
# 6.0x SNV / 11x indel burden vs other pollen libs (Grubbs P = 0.03 / 0.008; NB LOO Bonferroni P = 0.007 / 0.005; v5_pon2_recur).
qc_excluded  <- 'KVKCS005A'
tissue_conditions <- c('Col-0 26_leaf_LD', 'Col-0 26_root_LD',
                       'Col-0 26_pollen_LD', 'Col-0 26_seed_LD')

sample_meta <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) %>%
  mutate(condition = paste(genotype, tissue, day_length, sep = '_'))

# SNV/indel burden (B, C) = DupCaller's own per-sample nuclear files (<s>_sbs_burden.txt and
# _indel_burden.txt) -- same source as Figure 1C, so the same plants carry the same numbers in both figures.
# Column names below are DupCaller's own, so the code after this
# block is unchanged.
read_kv_wide <- function(path) {
  kv <- read_tsv(path, col_names = c('key', 'value'), show_col_types = FALSE)
  as_tibble(setNames(as.list(kv$value), kv$key)) %>%
    mutate(sample_id = basename(dirname(path)))
}

burden_raw <- left_join(
    map_dfr(snakemake@input$sbs_burden, read_kv_wide),
    map_dfr(snakemake@input$indel_burden, read_kv_wide),
    by = 'sample_id') %>%
  left_join(sample_meta, by = 'sample_id') %>%
  filter(condition %in% tissue_conditions, !sample_id %in% qc_excluded)

snv_df <- burden_raw %>%
  transmute(individual, tissue = factor(tissue, levels = tissue_order),
            burden = `Uncorrected burden`,
            lower  = `Uncorrected burden 95% lower`,
            upper  = `Uncorrected burden 95% upper`,
            n_mut  = `Uncorrected mutation number`)

indel_df <- burden_raw %>%
  transmute(individual, tissue = factor(tissue, levels = tissue_order),
            burden = `Indel burden`,
            lower  = `Indel burden 95% lower`,
            upper  = `Indel burden 95% upper`,
            n_mut  = `Indel number`)

pairs <- combn(tissue_order, 2, simplify = FALSE)

# MA-line reference (Weng et al. 2019 Col-0, generation 25, DupCaller-
# accessible region): pooled rate = sum(count) / sum(callable bp x
# generations), quasi-Poisson 95% CI. Restricted to lines with >= 40 Mb
# SNV-callable bp: across all 107 lines per-line count falls as callable bp
# rises (Poisson dispersion 35), i.e. low-coverage lines carry excess calls
# and inflate the pooled rate (8.4e-9 all lines vs 5.6e-9 >= 40 Mb, where
# pooled ~ median). Indel callable bp isn't a column of the MA table, so it
# is recovered from the indel upper CI (defined even when n = 0).
MA_MIN_CALLABLE <- 40e6
ma_raw <- read_tsv(snakemake@input$ma_burden, show_col_types = FALSE) %>%
  mutate(across(c(n_snvs, n_indels), ~ replace_na(.x, 0)),
         indel_callable_bp = (qchisq(0.975, 2 * (n_indels + 1)) / 2) /
                             indel_upper_uncorrected / generation) %>%
  filter(callable_bp >= MA_MIN_CALLABLE)

ma_pooled <- function(n, bp, generation) {
  d   <- tibble(n_mut = n, exposure = bp * generation)
  fit <- glm(n_mut ~ 1 + offset(log(exposure)), family = quasipoisson, data = d)
  se  <- sqrt(vcov(fit)[1, 1])
  tibble(rate = exp(coef(fit)[[1]]), lower = exp(coef(fit)[[1]] - 1.96 * se),
         upper = exp(coef(fit)[[1]] + 1.96 * se), phi = summary(fit)$dispersion,
         n_mut = sum(n), exposure = sum(d$exposure), n_lines = nrow(d))
}
ma_snv   <- ma_pooled(ma_raw$n_snvs,   ma_raw$callable_bp,       ma_raw$generation)
ma_indel <- ma_pooled(ma_raw$n_indels, ma_raw$indel_callable_bp, ma_raw$generation)

# scale burden/lower/upper by 1e8 so the y axis reads in plain "x10^-8" units
# rather than
# scientific notation
rescale <- function(df) df %>% mutate(across(c(burden, lower, upper), ~ .x * 1e8))

# brackets from the standard figure rate test (qp_rate_helpers.R): one quasi-Poisson GLM over
# the 4 tissues (one row per library), n_mut ~ tissue + offset(log(exposure)), dispersion per
# params$rate_dispersion (strategy config; shared = Pearson phi floored at 1), Wald t; BH across the 6 pairs.
source(file.path(snakemake@scriptdir, 'qp_rate_helpers.R'))
RATE_DISP <- if (is.null(snakemake@params$rate_dispersion)) 'shared' else snakemake@params$rate_dispersion
signif_labels <- function(df, pairs) {
  df_exposure <- df %>% mutate(exposure = n_mut / burden)
  res <- qp_rate_test(df_exposure, 'tissue', map(pairs, ~ c(.x[2], .x[1])), exposure = 'exposure',
                      dispersion = RATE_DISP)
  print(res, width = Inf)
  p <- res$p
  p_adj <- p.adjust(p, method = 'BH')
  stars <- case_when(p_adj < 0.001 ~ '***', p_adj < 0.01 ~ '**', p_adj < 0.05 ~ '*', TRUE ~ 'ns')
  # pooled rate ratio, right tissue / left tissue of the pair in tissue_order (show fold change)
  rr <- map_dbl(pairs, function(pair) {
    r <- map_dbl(pair, function(t) { d <- df_exposure %>% filter(tissue == t); sum(d$n_mut) / sum(d$exposure) })
    r[2] / r[1]
  })
  tibble(stars = stars, rr = rr, p_adj = p_adj)
}

# Only significant comparisons are drawn; with none left no bracket layer is added.
# y range fitted to the data and each bracket labelled
# '<fold change>x <stars>'. Brackets stack above the highest CI, narrowest span first,
# BRACKET_STEP (fraction of the data range) apart.
BRACKET_STEP <- 0.09  # fraction of the max CI
BRACKET_GAP  <- 0.04  # gap between a bracket and the highest CI under it (fraction of the max CI)
LABEL_ROOM   <- 0.14  # headroom above the top bracket for its label
# ma_label_left: draw 'MA line estimate' above the band at the left edge (indel panel: the leaf points sit
# under the default right-hand spot)
tissue_rate_plot <- function(df, y_lab, ma, ma_label_left = FALSE) {
  sig    <- signif_labels(df, pairs)
  keep   <- sig$stars != 'ns'
  sig_pairs  <- pairs[keep]
  sig_labels <- fc_label(sig$rr[keep], sig$stars[keep])  # '<FC>x, <stars>' as in Fig 1C
  print(tibble(pair = map_chr(pairs, paste, collapse = '-'), fold_change = sig$rr, p_adj = sig$p_adj, stars = sig$stars))
  span <- map_int(sig_pairs, function(pr) abs(diff(match(pr, tissue_order))))
  ord  <- order(span)
  plot_df <- rescale(df) %>% group_by(tissue) %>%
    mutate(x_pos = match(as.character(tissue), tissue_order) +
             (rank(individual, ties.method = 'first') - (n() + 1) / 2) * 0.15) %>% ungroup()
  # MA reference band/line drawn first so it sits under the points and CIs
  p <- ggplot(plot_df, aes(x = tissue, y = burden, color = tissue)) +
    annotate('rect', xmin = -Inf, xmax = Inf, ymin = ma$lower * 1e8, ymax = ma$upper * 1e8,
             fill = 'grey85', alpha = 0.6) +
    geom_hline(yintercept = ma$rate * 1e8, linetype = 'dotted', colour = 'grey40', linewidth = 0.6) +
    (if (ma_label_left) annotate('text', x = 0.55, y = ma$upper * 1e8, label = 'MA line\nestimate', lineheight = 0.9,
                                 vjust = -0.5, hjust = 0, size = MIN_PT / .pt, colour = 'grey40')
     else annotate('text', x = length(tissue_order) + 0.45, y = ma$lower * 1e8, label = 'MA line estimate',
                   vjust = 1.4, hjust = 1, size = MIN_PT / .pt, colour = 'grey40')) +
    # no median crossbar; fixed, evenly spaced offsets per sample (as Figure 1)
    geom_pointrange(aes(x = x_pos, ymin = lower, ymax = upper))
  # brackets snug to the data -- each sits BRACKET_GAP above the highest CI among the tissues
  # it spans and BRACKET_STEP above any narrower bracket it overlaps,
  # and the y axis ends LABEL_ROOM above the top bracket
  top   <- max(plot_df$upper, ma$upper * 1e8)
  y_pos <- numeric(0)
  if (length(sig_pairs) > 0) {
    xs <- map(sig_pairs[ord], ~ sort(match(.x, tissue_order)))
    for (i in seq_along(xs)) {
      span_max <- max(plot_df$upper[match(as.character(plot_df$tissue), tissue_order) %in% seq(xs[[i]][1], xs[[i]][2])])
      y <- span_max + BRACKET_GAP * top
      for (j in seq_len(i - 1)) if (xs[[j]][1] <= xs[[i]][2] && xs[[i]][1] <= xs[[j]][2]) y <- max(y, y_pos[j] + BRACKET_STEP * top)
      y_pos[i] <- y
    }
    p <- p + geom_signif(comparisons = sig_pairs[ord], annotations = sig_labels[ord],
                         y_position = y_pos, color = 'black', tip_length = 0.01, vjust = 0,  # label above the bar

                         textsize = MIN_PT / .pt)
  }
  p +
    theme_paper(base_size = AXIS_PT) +
    scale_color_manual(values = tissue_colors_fig2) +
    # explicit discrete x: the MA band/label layers come first with numeric x
    scale_x_discrete(limits = tissue_order) +
    scale_y_continuous(limits = c(0, max(top * 1.05, y_pos + LABEL_ROOM * top)),
                       breaks = scales::breaks_pretty(4), expand = expansion(mult = c(0.02, 0))) +
    xlab('') +
    ylab(y_lab) +
    theme(
      legend.position = 'none',
      axis.title      = element_text(size = AXIS_PT),
      axis.text       = element_text(size = AXIS_PT)
    )
}

burden_plot <- tissue_rate_plot(snv_df, expression('SNVs per bp (x10' ^ -8 * ')'), ma_snv)
indel_plot  <- tissue_rate_plot(indel_df, expression('Indels per bp (x10' ^ -8 * ')'), ma_indel, ma_label_left = TRUE)

# each tissue vs the MA per-generation rate.
# the standard figure rate test (qp_rate_helpers.R), as the tissue-pair brackets: one quasi-
# Poisson GLM per type over the 4 tissues (one row per library, exposure = n / burden as for the brackets) plus the
# MA lines (one row per line, exposure = callable bp x generations; same >= 40 Mb lines as the band), n ~ group +
# offset(log(exposure)), dispersion per params$rate_dispersion, Wald t; each tissue vs MA, BH across the 4 tissues
# within each type. Was: each tissue's own Pearson phi + the pooled MA fit's phi, z test.
tissue_vs_ma <- function(df, ma, ma_n, ma_exposure, type) {
  units <- bind_rows(
    df %>% transmute(group = as.character(tissue), n_mut, exposure = n_mut / burden),
    tibble(group = 'MA', n_mut = ma_n, exposure = ma_exposure))
  units$group <- factor(units$group, levels = c('MA', tissue_order))
  res <- qp_rate_test(units, 'group', map(tissue_order, ~ c(.x, 'MA')), exposure = 'exposure', dispersion = RATE_DISP)
  map_dfr(tissue_order, function(t) {
    d1 <- units %>% filter(group == t)
    r  <- res[res$test == t, ]
    tibble(type = type, tissue = t, n_samples = nrow(d1), n_mut = sum(d1$n_mut),
           tissue_rate = sum(d1$n_mut) / sum(d1$exposure),
           ma_rate = ma$rate, ma_lower = ma$lower, ma_upper = ma$upper, ma_n_lines = ma$n_lines,
           rate_ratio = r$rate_ratio, rr_lower = r$ci_low, rr_upper = r$ci_high,
           test = r$method, dispersion = r$dispersion, dispersion_used = r$dispersion_used, df = r$df, p = r$p)
  }) %>% mutate(p_adj = p.adjust(p, method = 'BH'))
}
write_tsv(bind_rows(
            tissue_vs_ma(snv_df, ma_snv, ma_raw$n_snvs, ma_raw$callable_bp * ma_raw$generation, 'SNV'),
            tissue_vs_ma(indel_df, ma_indel, ma_raw$n_indels, ma_raw$indel_callable_bp * ma_raw$generation, 'Indel')),
          snakemake@output$ma_tsv)

saveRDS(burden_plot, snakemake@output$rds_snv)
saveRDS(indel_plot,  snakemake@output$rds_indel)
ggsave(snakemake@output$png_snv,   burden_plot, width = 3, height = 3.4, dpi = 300)
ggsave(snakemake@output$png_indel, indel_plot,  width = 3, height = 3.4, dpi = 300)
