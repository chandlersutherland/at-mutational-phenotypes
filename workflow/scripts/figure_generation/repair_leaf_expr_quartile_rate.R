suppressMessages(library(tidyverse))

source(file.path(snakemake@scriptdir, 'palette.R'))        # repair_genotype_colors, theme_paper
source(file.path(snakemake@scriptdir, 'qp_rate_helpers.R'))  # qp_rate_test, qp_group_rates

# Fig 3G (repair) / Fig 4F (autoimmune): SNV rate in genes not expressed vs genes in each expression quartile, per
# genotype. Classes: rule expression_classes (WT expression atlas; the class set is params$class_prefix, e.g. shoot).
# Counts: unique PASS SNV sites and duplex bases per class (rule fig4/fig5_shoot_expr_counts).
# One unit per plant (libraries pooled per plant, as the other panels).
# Rate per genotype x class: qp_group_rates (standard quasi-Poisson, shared Pearson dispersion floored at 1, t CI).
# Test: per genotype, rate trend across the five ordered
# classes, not expressed included as the lowest step (score not = 0, Q1..Q4 = 1..4): qp_trend (quasi-Poisson GLM,
# n ~ score + offset(log duplex bases), one row per plant x class, Pearson dispersion floored at 1, Wald t); estimate
# = rate ratio per class step. BH across the 4 genotypes. Written to the tsv only (not drawn).
# Optional (report variant): $all_tissue_counts = a gene-class counts table with the atlas
#   'constitutive' class ('All tissue': TPM >= 1 in >= 90% of the 54 tissues, the SAM and all 14 rosette
#   leaves). Drawn as a sixth category after a divider; it overlaps the quartiles, so it is NOT in the trend. Its own
#   test: all tissue vs not expressed per genotype (qp_rate_test, same dispersion), BH across genotypes; stars above
#   the point.
# Inputs: $class_counts, $sample_meta[, $all_tissue_counts]. Outputs: $png, $pdf, $rds, $tsv.

AXIS_PT <- 10
CONTROL <- 'Col-0 26'
GENOS   <- c(CONTROL, 'atm', 'csa', 'msh2')
KEY_LABELS <- c('"WT"', 'italic("atm")', 'italic("csa1")', 'italic("msh2")')
# also autoimmune Fig 4F -- optional params$genotypes (control first) + params$genotype_labels (plotmath)
if (!is.null(snakemake@params$genotypes)) {
  GENOS <- unlist(snakemake@params$genotypes); KEY_LABELS <- unlist(snakemake@params$genotype_labels)
  stopifnot(GENOS[1] == CONTROL, length(KEY_LABELS) == length(GENOS))
}
# Fig 4F: params$trend_lines (default TRUE) -- FALSE drops the cross-quartile lines;
# params$vs_control (default FALSE) -- TRUE tests each mutant vs WT within each class (qp_rate_test, one quasi-Poisson
# GLM per class over all genotypes, dispersion params$rate_dispersion, Wald t; zero-count -> pooled exact Poisson),
# BH across all class x mutant tests; stars (BH < 0.05) drawn above the mutant's CI.
TREND_LINES <- if (is.null(snakemake@params$trend_lines)) TRUE else isTRUE(snakemake@params$trend_lines)
VS_CONTROL  <- isTRUE(snakemake@params$vs_control)
# params$y_scale (Fig 4F: 'linear'): 'log' (default, Fig 3G) or 'linear' (y from 0, no log ticks)
Y_LOG <- is.null(snakemake@params$y_scale) || snakemake@params$y_scale == 'log'
# params$class_prefix: 'leaf' (default; leaf_expr_quantile_classes.py), 'shoot' (rule
# expression_classes: 23 shoot tissues, not = TPM < 1 in all, Q1-Q4 = quartiles of mean shoot TPM) or 'atlas'
# (atlas_expr_quantile_classes.py: not = never_shoot, Q1-Q4 = quartiles of the other genes' mean TPM over 54 tissues)
PREFIX <- if (is.null(snakemake@params$class_prefix)) 'leaf' else snakemake@params$class_prefix
CLASS_LEVELS <- paste0(PREFIX, c('_not', '_q1', '_q2', '_q3', '_q4'))
CLASS_LABELS <- setNames(c('Not\nexpressed', 'Q1', 'Q2', 'Q3', 'Q4'), CLASS_LEVELS)
X_TITLE <- c(leaf = 'Leaf expression quartile', atlas = 'Expression Quartile',
             shoot = 'Expression Quartile')[[PREFIX]]  # shoot = 23 shoot tissues
RATE_DISP <- if (is.null(snakemake@params$rate_dispersion)) 'shared' else snakemake@params$rate_dispersion

meta <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) %>%
  transmute(sample_id, genotype = str_trim(genotype), plant = individual)
ALL_TISSUE <- !is.null(snakemake@input$all_tissue_counts)
raw <- read_tsv(snakemake@input$class_counts, show_col_types = FALSE) %>% filter(bed_name %in% CLASS_LEVELS)
if (ALL_TISSUE) {
  raw <- bind_rows(raw, read_tsv(snakemake@input$all_tissue_counts, show_col_types = FALSE) %>%
                     filter(bed_name == 'constitutive'))
  CLASS_LEVELS <- c(CLASS_LEVELS, 'constitutive')
  CLASS_LABELS <- c(CLASS_LABELS, constitutive = 'All\ntissue')
}
cls <- raw %>%
  left_join(meta, by = 'sample_id') %>%
  group_by(plant, genotype, expr_class = bed_name) %>%
  summarise(n_libraries = n(), n_mut = sum(n_unique), duplex_bases = sum(duplex_bases), .groups = 'drop') %>%
  mutate(genotype = factor(genotype, levels = GENOS), expr_class = factor(expr_class, levels = CLASS_LEVELS))
stopifnot(!anyNA(cls$genotype), !anyNA(cls$plant), n_distinct(cls$expr_class) == length(CLASS_LEVELS))

rates <- cls %>% group_by(expr_class) %>%
  group_modify(~ qp_group_rates(.x, 'genotype') %>% transmute(genotype = group, rate, lo = ci_low, hi = ci_high)) %>%
  ungroup()

tests <- cls %>% filter(expr_class != 'constitutive') %>% mutate(expr_class = droplevels(expr_class)) %>% mutate(score = as.integer(expr_class) - 1L) %>%
  group_by(genotype) %>%
  group_modify(~ qp_trend(.x, 'score') %>%
                 transmute(n_snv = n, rate_ratio_per_step = rate_ratio, ci_low, ci_high, method, dispersion,
                           dispersion_used, df, p)) %>%
  ungroup() %>%
  mutate(test = 'trend not expressed (0), Q1-Q4 (1-4)', p_adj = p.adjust(p, method = 'BH'),  # BH across genotypes
         sig = case_when(p_adj < 0.001 ~ '***', p_adj < 0.01 ~ '**', p_adj < 0.05 ~ '*', TRUE ~ 'ns'))
print(tests %>% mutate(across(c(rate_ratio_per_step, ci_low, ci_high, dispersion), ~ signif(.x, 3)),
                       across(c(p, p_adj), ~ signif(.x, 2))), n = Inf, width = Inf)
all_tests <- NULL
if (ALL_TISSUE) {
  all_tests <- cls %>% filter(expr_class %in% c(CLASS_LEVELS[1], 'constitutive')) %>% mutate(expr_class = as.character(expr_class)) %>%
    group_by(genotype) %>%
    group_modify(~ qp_rate_test(.x, 'expr_class', list(c('constitutive', CLASS_LEVELS[1])), dispersion = RATE_DISP) %>%
                   transmute(rate_ratio = rate_ratio, ci_low, ci_high, df, p)) %>%
    ungroup() %>%
    mutate(expr_class = 'constitutive', p_adj = p.adjust(p, method = 'BH'),
           sig = case_when(p_adj < 0.001 ~ '***', p_adj < 0.01 ~ '**', p_adj < 0.05 ~ '*', TRUE ~ 'ns'))
  print(all_tests %>% mutate(across(c(rate_ratio, ci_low, ci_high), ~ signif(.x, 3)), across(c(p, p_adj), ~ signif(.x, 2))),
        width = Inf)
}
vs_tests <- NULL
if (VS_CONTROL) {
  muts <- setdiff(GENOS, CONTROL)
  vs_tests <- cls %>% filter(expr_class != 'constitutive') %>% group_by(expr_class) %>%
    group_modify(~ qp_rate_test(.x, 'genotype', setNames(map(muts, function(m) c(m, CONTROL)), muts),
                                dispersion = RATE_DISP) %>%
                   transmute(genotype = test, vs_wt_rate_ratio = rate_ratio, vs_wt_ci_low = ci_low,
                             vs_wt_ci_high = ci_high, vs_wt_p = p, vs_wt_method = method)) %>%
    ungroup() %>%
    mutate(expr_class = as.character(expr_class), vs_wt_p_adj = p.adjust(vs_wt_p, method = 'BH'),
           vs_wt_sig = case_when(vs_wt_p_adj < 0.001 ~ '***', vs_wt_p_adj < 0.01 ~ '**', vs_wt_p_adj < 0.05 ~ '*',
                                 TRUE ~ 'ns'))
  print(vs_tests %>% mutate(across(c(vs_wt_rate_ratio, vs_wt_ci_low, vs_wt_ci_high), ~ signif(.x, 3)),
                            across(c(vs_wt_p, vs_wt_p_adj), ~ signif(.x, 2))), n = Inf, width = Inf)
}
out_tsv <- rates %>% mutate(genotype = as.character(genotype)) %>%
  left_join(tests %>% mutate(genotype = as.character(genotype)) %>%
              rename_with(~ paste0('trend_', .x), -genotype), by = 'genotype')
if (ALL_TISSUE) out_tsv <- out_tsv %>%
  left_join(all_tests %>% transmute(genotype = as.character(genotype), expr_class,
                                    vs_not_rate_ratio = rate_ratio, vs_not_ci_low = ci_low, vs_not_ci_high = ci_high,
                                    vs_not_p = p, vs_not_p_adj = p_adj, vs_not_sig = sig),
            by = c('genotype', 'expr_class'))
if (VS_CONTROL) out_tsv <- out_tsv %>%
  mutate(expr_class = as.character(expr_class)) %>% left_join(vs_tests, by = c('genotype', 'expr_class'))
write_tsv(out_tsv, snakemake@output$tsv)

# colour key: genotype names only (per-step ratio + stars removed; the trend test is in the tsv)
key_labels <- KEY_LABELS

# params$dodge_width (Fig 4F: 0.55, dots closer together); default 0.75 (Fig 3G)
# Fig 3G: params$stagger = {class: {genotype: extra x offset}} spreads crowded dots in one class
# (Q2 atm / csa1). Dodge computed by hand on a numeric x (same positions as position_dodge) so offsets can be added.
DODGE_W <- if (is.null(snakemake@params$dodge_width)) 0.75 else snakemake@params$dodge_width
STAGGER <- snakemake@params$stagger
stagger_off <- function(cls, gen) mapply(function(c, g) {
  o <- STAGGER[[c]][[g]]; if (is.null(o)) 0 else o }, cls, gen, USE.NAMES = FALSE)
dodge <- position_identity()
plot_df <- rates %>%
  mutate(genotype = factor(genotype, levels = GENOS), expr_class = factor(expr_class, levels = CLASS_LEVELS),
         rate_e8 = rate * 1e8, lo_e8 = lo * 1e8, hi_e8 = hi * 1e8,
         x_pos = as.integer(expr_class) + (as.integer(genotype) - (length(GENOS) + 1) / 2) * DODGE_W / length(GENOS))
if (!is.null(STAGGER)) plot_df <- plot_df %>%
  mutate(x_pos = x_pos + stagger_off(sub(paste0('^', PREFIX, '_'), '', as.character(expr_class)), as.character(genotype)))
if (ALL_TISSUE) plot_df <- plot_df %>%
  left_join(all_tests %>% transmute(genotype, expr_class = factor(expr_class, levels = CLASS_LEVELS), sig),
            by = c('genotype', 'expr_class')) %>%
  mutate(star = if_else(is.na(sig) | sig == 'ns', '', sig), star_y = hi_e8 * 1.12)
if (VS_CONTROL) vs_star_df <- plot_df %>%
  left_join(vs_tests %>% transmute(genotype = factor(genotype, levels = GENOS),
                                   expr_class = factor(expr_class, levels = CLASS_LEVELS), vs_wt_sig),
            by = c('genotype', 'expr_class')) %>%
  mutate(star = if_else(is.na(vs_wt_sig) | vs_wt_sig == 'ns', '', vs_wt_sig), star_y = hi_e8 * 1.05)
p <- ggplot(plot_df, aes(x = x_pos, y = rate_e8, colour = genotype, group = genotype)) +
  { if (TREND_LINES) geom_line(data = plot_df %>% filter(expr_class != 'constitutive'), position = dodge, linewidth = 0.3, alpha = 0.6) } +
  { if (VS_CONTROL) geom_text(data = vs_star_df, aes(y = star_y, label = star), position = dodge, colour = 'black',
                              vjust = 0, size = AXIS_PT / .pt, show.legend = FALSE) } +
  geom_pointrange(aes(ymin = lo_e8, ymax = hi_e8), position = dodge, size = 0.25, linewidth = 0.5) +
  { if (ALL_TISSUE) list(
      geom_vline(xintercept = 5.5, linetype = 'dashed', linewidth = 0.3, colour = 'grey50'),
      geom_text(aes(y = star_y, label = star), position = dodge, colour = 'black', angle = 90, hjust = 0, vjust = 0.75,
                size = AXIS_PT / .pt, show.legend = FALSE)) } +
  scale_colour_manual(values = repair_genotype_colors[GENOS], labels = parse(text = key_labels), name = NULL) +
  scale_x_continuous(breaks = seq_along(CLASS_LEVELS), labels = unname(CLASS_LABELS), limits = c(0.4, length(CLASS_LEVELS) + 0.6),
                     expand = expansion(0)) +  # = the discrete scale's range
  { if (Y_LOG) list(
      scale_y_log10(breaks = c(0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100), labels = scales::label_number(drop0trailing = TRUE),
                    expand = expansion(mult = c(0.04, 0.12))),
      annotation_logticks(sides = 'l', linewidth = 0.3, short = unit(0.05, 'cm'), mid = unit(0.1, 'cm'), long = unit(0.15, 'cm')))
    else scale_y_continuous(labels = scales::label_number(drop0trailing = TRUE), limits = c(0, NA),
                            expand = expansion(mult = c(0, 0.08))) } +
  labs(x = if (ALL_TISSUE) paste0(X_TITLE, '  |  atlas') else X_TITLE,
       y = if (Y_LOG) expression('SNVs per bp (' * 10^-8 * ', log scale)') else expression('SNVs per bp (' * 10^-8 * ')')) +
  theme_paper(base_size = AXIS_PT) +
  theme(axis.text = element_text(size = AXIS_PT), axis.title = element_text(size = AXIS_PT),
        legend.position = 'top', legend.direction = 'horizontal', legend.text.align = 0,
        legend.key.size = unit(0.4, 'cm'), legend.text = element_text(size = AXIS_PT),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.1, 'cm'))

# params$centred_x_title (Fig 3G + 4F): the x title centred under Q1-Q4, at params$x_title_pt
# (default 8). Theme-based (hjust over the discrete range [0.4, n + 0.6]), below the two-line tick labels.
if (isTRUE(snakemake@params$centred_x_title) && !ALL_TISSUE) {
  xt_pt <- if (is.null(snakemake@params$x_title_pt)) 8 else snakemake@params$x_title_pt
  n_cls <- length(CLASS_LABELS)
  p <- p + theme(axis.title.x = element_text(size = xt_pt, hjust = ((n_cls + 2) / 2 - 0.4) / (n_cls + 0.2),
                                             margin = margin(t = 2)))
}

ggsave(snakemake@output$png, p, width = 4.6, height = 4.2, dpi = 300)
ggsave(snakemake@output$pdf, p, width = 4.6, height = 4.2, device = cairo_pdf)
saveRDS(p, snakemake@output$rds)
