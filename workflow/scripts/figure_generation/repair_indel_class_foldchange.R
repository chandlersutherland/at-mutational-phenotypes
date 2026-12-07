suppressMessages(library(tidyverse))

source(file.path(snakemake@scriptdir, 'palette.R'))

# Figure 4 candidate panel: indel rate fold change vs WT per indel
# class, for each repair mutant. Replaces the "excess over WT" framing
# (repair_indel_excess_by_class.R), which goes negative and needs a significant
# total excess to be meaningful.
# Input: $tsv = per-genotype pooled class counts and duplex bp written by
# repair_indel_excess_by_class.R (fragment-end-filtered nuclear indels).
# Fold change = (n / bp) / (n_wt / bp_wt). CI and p: see the test block below (standard quasi-Poisson rate test
# on per-plant counts).
# Classes where WT has 0 indels have no finite fold change and are dropped
# (only 'T ins (no T run)': WT 0, atm 0, csa1 0, msh2 4); BH is over the rest.
# Outputs: $png, $pdf, $rds, $tsv.
# optional params$plot_mutants limits the drawn genotypes (Fig 4D = msh2 only);
# the TSV covers all three mutants; BH is within each genotype.

# reused for Fig 5E (snc1-1 vs WT). Optional params: mutants (genotypes kept, BH over
# them), labels (named), colors (named fill), width/height. Defaults = Fig 4 repair set.
AXIS_PT  <- 10
MUTANTS  <- if (is.null(snakemake@params$mutants)) c('atm', 'csa', 'msh2') else snakemake@params$mutants
MUT_LAB  <- if (is.null(snakemake@params$labels)) c(atm = 'atm', csa = 'csa1', msh2 = 'msh2') else unlist(snakemake@params$labels)
FILL     <- if (is.null(snakemake@params$colors)) repair_genotype_colors else unlist(snakemake@params$colors)
CLASS_LEVELS <- c('T del (T run)', 'T ins (T run)', 'C del', 'C ins',
                  '>1 bp del (repeat)', '>1 bp ins (repeat)', 'MH del')

ex <- read_tsv(snakemake@input$tsv, show_col_types = FALSE) %>%
  # plotted classes only: 'T ins (no T run)' stays out (it had no WT sites in production; v5 WT has 1)
  filter(genotype %in% MUTANTS, n_wt > 0, class %in% CLASS_LEVELS)
stopifnot(setequal(unique(ex$class), CLASS_LEVELS))

# with $plant_tsv (per-plant class counts + bp from the excess script) the test is the standard
# figure rate test (qp_rate_helpers.R): per class, one quasi-Poisson GLM over WT + the mutants (one row per plant),
# dispersion per params$rate_dispersion (strategy config), Wald t with t-based CI; a genotype with 0 indels in the
# class -> pooled exact Poisson. Without $plant_tsv: the pooled exact Poisson test.
CONTROL <- 'Col-0 26'
RATE_DISP <- if (is.null(snakemake@params$rate_dispersion)) 'shared' else snakemake@params$rate_dispersion
if (!is.null(snakemake@input$plant_tsv)) {
  source(file.path(snakemake@scriptdir, 'qp_rate_helpers.R'))
  plants <- read_tsv(snakemake@input$plant_tsv, show_col_types = FALSE) %>%
    filter(genotype %in% c(CONTROL, MUTANTS), class %in% CLASS_LEVELS) %>%
    mutate(genotype = factor(genotype, levels = c(CONTROL, MUTANTS)))
  tests <- plants %>% group_by(class) %>%
    group_modify(function(d, key) {
      muts <- intersect(MUTANTS, ex$genotype[ex$class == key$class])
      r <- qp_rate_test(d, 'genotype', setNames(map(muts, ~ c(.x, CONTROL)), muts), count = 'n', exposure = 'bp',
                        dispersion = RATE_DISP)
      tibble(genotype = r$test, fold_change = r$rate_ratio, ci_low = r$ci_low, ci_high = r$ci_high, p = r$p,
             test = r$method, df = r$df)
    }) %>% ungroup()
  fc <- ex %>% select(genotype, class, n, n_wt, n_plants, bp, bp_wt) %>%
    left_join(tests, by = c('genotype', 'class'))
} else {
  fc <- ex %>%
    rowwise() %>%
    mutate(pt = list(poisson.test(c(n, n_wt), c(bp, bp_wt))),
           fold_change = n / bp / (n_wt / bp_wt),
           ci_low  = pt$conf.int[1],
           ci_high = pt$conf.int[2],
           p       = pt$p.value,
           test    = 'exact Poisson (pooled)') %>%
    ungroup() %>%
    select(genotype, class, n, n_wt, n_plants, bp, bp_wt, fold_change, ci_low, ci_high, p, test)
}
# BH within each genotype (its classes), so a panel drawing one mutant (Fig 4D msh2) is
# corrected over that mutant's comparisons only; was BH over every mutant x class row in the table
fc <- fc %>%
  group_by(genotype) %>% mutate(p_adj = p.adjust(p, method = 'BH')) %>% ungroup() %>%
  mutate(
         stars = case_when(p_adj < 0.001 ~ '***', p_adj < 0.01 ~ '**', p_adj < 0.05 ~ '*', TRUE ~ ''),
         class = factor(class, levels = CLASS_LEVELS),
         genotype = factor(genotype, levels = MUTANTS)) %>%
  arrange(genotype, class)

print(fc %>% select(genotype, class, n, n_wt, fold_change, ci_low, ci_high, p_adj, stars) %>%
        mutate(across(c(fold_change, ci_low, ci_high), ~ signif(.x, 3)), p_adj = signif(p_adj, 2)),
      n = Inf, width = Inf)
write_tsv(fc, snakemake@output$tsv)

# n = 0 in the mutant -> fold change 0, can't sit on a log axis (was a bar to the axis
# floor, which stretched the axis to 0.01): no bar, a '0' label left of 1 and the upper CI from 1
PLOT_MUT <- if (is.null(snakemake@params$plot_mutants)) MUTANTS else snakemake@params$plot_mutants
plot_df <- fc %>% filter(genotype %in% PLOT_MUT) %>%
  mutate(zero = n == 0,
         y = if_else(zero, 1, fold_change),
         ci_low_plot = if_else(zero, 1, ci_low))
# horizontal layout: classes down the y axis via coord_flip, first class on
# top, genotypes top-to-bottom in legend order (reverse dodge); one genotype -> wider bars, no dodge offset
dodge <- position_dodge(width = if (length(PLOT_MUT) == 1) 0.7 else 0.6, reverse = TRUE)
plot_df <- plot_df %>% mutate(class = factor(class, levels = rev(CLASS_LEVELS)))
zero_df <- plot_df %>% filter(zero)  # plain data frame (an inline data function doesn't survive the composite)

# bar + CI: bars run from 1 (no change) to the fold change on
# the log axis, as in the Fig 2C/3A region fold-change panels
p <- ggplot(plot_df, aes(x = class, y = y, fill = genotype)) +
  geom_hline(yintercept = 1, linewidth = 0.3, colour = 'grey40') +
  geom_crossbar(aes(ymin = 1, ymax = y), position = dodge, width = 0.6,
                colour = 'black', linewidth = 0.2, middle.linewidth = 0) +
  geom_errorbar(aes(ymin = ci_low_plot, ymax = ci_high), position = dodge,
                width = 0.25, linewidth = 0.35) +
  geom_text(data = zero_df, aes(x = class, y = 0.85, label = '0', group = genotype), position = dodge,
            inherit.aes = FALSE,
            hjust = 1, size = (AXIS_PT - 1) / .pt, show.legend = FALSE) +
  geom_text(aes(y = ci_high * 1.2, label = stars, group = genotype), position = dodge,
            hjust = 0, vjust = 0.75, size = AXIS_PT / .pt, show.legend = FALSE) +
  scale_fill_manual(values = FILL[MUTANTS], labels = MUT_LAB[MUTANTS], name = NULL) +
  scale_y_log10(breaks = 10^(-2:3), labels = c('0.01', '0.1', '1', '10', '100', '1000'),
                expand = expansion(mult = c(0.02, 0.1))) +
  coord_flip() +
  annotation_logticks(sides = 'b', linewidth = 0.3, short = unit(0.05, 'cm'),
                      mid = unit(0.1, 'cm'), long = unit(0.15, 'cm')) +
  xlab(NULL) +
  ylab('Indel rate fold change vs WT (log scale)') +
  theme_paper(base_size = AXIS_PT) +
  theme(axis.text = element_text(size = AXIS_PT), axis.title = element_text(size = AXIS_PT),
        legend.text = element_text(face = 'italic', size = AXIS_PT),
        # no legend in the composite: panel A is the genotype legend
        legend.position = 'none')

W <- if (is.null(snakemake@params$width)) 4.4 else snakemake@params$width
H <- if (is.null(snakemake@params$height)) 4 else snakemake@params$height
ggsave(snakemake@output$png, p, width = W, height = H, dpi = 300)
ggsave(snakemake@output$pdf, p, width = W, height = H, device = cairo_pdf)
saveRDS(p, snakemake@output$rds)
