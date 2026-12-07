# Supp Fig 3E: WT SNV rate per tissue-matched expression class, per tissue, right of the
# shared-mutation heatmap. Col-0 LD 15-x tissues only (Fig 2 rate set).
#   Classes: tissue_matched_expr_classes.py -- per tissue from its matching atlas samples (leaf = 14 adult rosette
#     leaves, root = adult root, pollen = stage-15 pollen, seed = embryo st 6-10 + dry seed); not = TPM < 1 in every
#     matched sample, Q1-Q4 = quartiles of the other genes' mean matched TPM.
#   Counts: strategy_gene_class_counts.py, each library on its own tissue's 5 classes (one input table per tissue).
#   Rate per class: qp_group_rates over the tissues (quasi-Poisson, shared dispersion floored at 1, t CI);
#   unit = plant x tissue (libraries pooled). Test: per tissue, qp_trend over the 5 ordered classes (not = 0,
#   Q1..Q4 = 1..4), BH across tissues; result in $tsv (no legend).
#   Linear y (as Fig 4F); a zero-count class (pollen Q1) is an open point at 0 with its exact upper bound.
# Inputs: $class_counts (list), $sample_meta. Params: tissues (order). Dispersion: qp_rate_helpers' shared Pearson dispersion floored at 1. Outputs: $png, $pdf, $rds, $tsv.
suppressMessages(library(tidyverse))
source(file.path(snakemake@scriptdir, 'palette.R'))
source(file.path(snakemake@scriptdir, 'qp_rate_helpers.R'))

AXIS_PT <- 10
TISSUES <- unlist(snakemake@params$tissues)
CLASS_LEVELS <- c('not', 'q1', 'q2', 'q3', 'q4')
CLASS_LABELS <- setNames(c('Not\nexpressed', 'Q1', 'Q2', 'Q3', 'Q4'), CLASS_LEVELS)
sig_of <- function(p) case_when(p < 0.001 ~ '***', p < 0.01 ~ '**', p < 0.05 ~ '*', TRUE ~ 'ns')

meta <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) %>%
  transmute(sample_id, plant = individual, tissue)
raw <- map_dfr(unlist(snakemake@input$class_counts), read_tsv, show_col_types = FALSE) %>%
  left_join(meta, by = 'sample_id') %>%
  separate(bed_name, c('class_tissue', 'expr_class'), sep = '_')
stopifnot(all(raw$class_tissue == raw$tissue), setequal(unique(raw$tissue), TISSUES))

cls <- raw %>%
  group_by(group = tissue, plant, expr_class) %>%
  summarise(n_mut = sum(n_unique), duplex_bases = sum(duplex_bases), .groups = 'drop') %>%
  mutate(group = factor(group, levels = TISSUES), expr_class = factor(expr_class, levels = CLASS_LEVELS))

rates <- cls %>% group_by(expr_class) %>%
  group_modify(~ qp_group_rates(.x, 'group') %>%
                 transmute(tissue = group, n_snv = n, duplex_bases = exposure, rate, lo = ci_low, hi = ci_high)) %>%
  ungroup()
tests <- cls %>% mutate(score = as.integer(expr_class) - 1L) %>% group_by(group) %>%
  group_modify(~ qp_trend(.x, 'score') %>%
                 transmute(n_snv = n, rate_ratio_per_step = rate_ratio, ci_low, ci_high, method, dispersion, df, p)) %>%
  ungroup() %>%
  mutate(test = 'trend not expressed (0), Q1-Q4 (1-4)', p_adj = p.adjust(p, method = 'BH'), sig = sig_of(p_adj)) %>%
  dplyr::rename(tissue = group)
print(rates %>% mutate(across(c(rate, lo, hi), ~ signif(.x * 1e8, 3))), n = Inf, width = Inf)
print(tests, width = Inf)
write_tsv(rates %>% mutate(tissue = as.character(tissue)) %>%
            left_join(tests %>% mutate(tissue = as.character(tissue)) %>% rename_with(~ paste0('trend_', .x), -tissue),
                      by = 'tissue'),
          snakemake@output$tsv)

key_labels <- tests %>% mutate(lab = sprintf('%s (%.2fx, %s)', tissue, rate_ratio_per_step, sig)) %>%
  { setNames(.$lab, as.character(.$tissue)) }
dodge <- position_dodge(width = 0.7)
plot_df <- rates %>% mutate(tissue = factor(tissue, levels = TISSUES), zero = n_snv == 0,
                            rate_e8 = rate * 1e8, lo_e8 = if_else(zero, 0, lo * 1e8), hi_e8 = hi * 1e8)
p <- ggplot(plot_df, aes(x = expr_class, y = rate_e8, colour = tissue, group = tissue)) +
  geom_linerange(aes(ymin = lo_e8, ymax = hi_e8), position = dodge, linewidth = 0.5) +
  geom_point(aes(shape = zero), position = dodge, size = 1.4, fill = 'white', show.legend = FALSE) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 21)) +
  scale_colour_manual(values = tissue_colors_fig2[TISSUES], labels = key_labels[TISSUES], name = 'Trend (BH):') +
  scale_x_discrete(labels = CLASS_LABELS) +
  scale_y_continuous(labels = scales::label_number(drop0trailing = TRUE), limits = c(0, NA),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(x = 'Expression Quartile',  # '(matched tissue)' dropped (overlapped 'Not expressed'); say it in the caption
        y = expression('SNVs per bp (' * 10^-8 * ')')) +
  theme_paper(base_size = AXIS_PT) +
  # no legend (tissue colours as panel C; trend test in $tsv); x title centred under Q1-Q4 on the
  # line of 'expressed', as Fig 3G / 4F (hjust over the discrete range [0.4, n + 0.6] + negative top margin)
  theme(axis.text = element_text(size = AXIS_PT), axis.title = element_text(size = AXIS_PT),
        axis.title.x = element_text(size = 8, hjust = ((length(CLASS_LEVELS) + 2) / 2 - 0.4) / (length(CLASS_LEVELS) + 0.2),
                                    margin = margin(t = -0.85 * 8)),  # 8 pt = composite text size
        legend.position = 'none')

ggsave(snakemake@output$png, p, width = 5.5, height = 3.5, dpi = 300)
ggsave(snakemake@output$pdf, p, width = 5.5, height = 3.5, device = cairo_pdf)
saveRDS(p, snakemake@output$rds)
