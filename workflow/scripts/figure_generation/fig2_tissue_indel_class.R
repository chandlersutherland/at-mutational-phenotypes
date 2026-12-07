if (!is.null(snakemake@input$bsgenome_lib)) .libPaths(c(dirname(snakemake@input$bsgenome_lib), .libPaths()))  # forged TAIR10 BSgenome (rule bsgenome_tair10)
suppressMessages({
  # Bioconductor first so tidyverse's verbs win (see repair_indel_excess_by_class.R)
  library(MutationalPatterns)
  library(BSgenome.Athaliana.TAIR.TAIR10)
  library(tidyverse)
})

source(file.path(snakemake@scriptdir, 'palette.R'))
source(file.path(snakemake@scriptdir, 'qp_rate_helpers.R'))

# Relative indel contribution by tissue: Fig 1D's style (col0_leaf_sd_vs_ld_indel_class.R:
# ID83 contexts collapsed into the Fig 4D classes, horizontal dodged bars of class count / tissue total) for the
# four Col-0 LD 15-x tissues of Figure 2. Calls = the Fig 2 B/C rate set: nuclear *_indel_pass.vcf of every
# FIG_TIS11 library (KVKCS005A excluded).

# Test (plant-aware, as the other proportion tests): per class, one row per library
# (success = indels of that class, total = the library's indels),
#   glm(cbind(class, total - class) ~ tissue, family = quasibinomial), Pearson dispersion floored at 1,
# overall tissue effect by F test (anova vs intercept-only, residual df); BH across classes -> star next to the
# class (nothing when ns). Pairwise tissue contrasts (qb_prop_test, Wald t, shared dispersion; Fisher's exact on
# pooled counts when a tissue's fraction is 0 or 1) BH within class, written to $pairwise_tsv for every class.
# A class absent from every library is dropped. Also reported (TSV + console): overall spectrum
# heterogeneity across tissues on pooled counts (Fisher's exact, simulated p, B = 1e5) -- calls pooled over
# plants, so descriptive only. No depth covariate.
# Inputs: $indel, $sample_meta. Params: $samples (sample_id -> tissue, optional). Outputs: $png, $pdf, $rds,
#   $tsv (per tissue x class + global test), $pairwise_tsv.

AXIS_PT <- 10
TISSUE_LEVELS <- c('seed', 'pollen', 'leaf', 'root')  # Supp Fig 3 A/B order (SBS96, ID83)
QC_EXCLUDED <- 'KVKCS005A'
CLASS_LEVELS <- c('T del (T run)', 'T ins (T run)', 'T ins (no T run)', 'C del', 'C ins',
                  '>1 bp del (repeat)', '>1 bp ins (repeat)', 'MH del')

id83_class <- function(x) case_when(
  x == 'T_insertion_0'           ~ 'T ins (no T run)',
  str_detect(x, '^T_deletion')   ~ 'T del (T run)',
  str_detect(x, '^T_insertion')  ~ 'T ins (T run)',
  str_detect(x, '^C_deletion')   ~ 'C del',
  str_detect(x, '^C_insertion')  ~ 'C ins',
  str_detect(x, 'microhomology') ~ 'MH del',
  str_detect(x, 'bp_deletion')   ~ '>1 bp del (repeat)',
  str_detect(x, 'bp_insertion')  ~ '>1 bp ins (repeat)'
)

libs <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) %>%
  filter(str_trim(genotype) == 'Col-0 26', day_length == 'LD', str_detect(individual, 'Col-0 LD 15'),
         tissue %in% TISSUE_LEVELS, !sample_id %in% QC_EXCLUDED, seq_id != '20240809_Col_0_pilot') %>%
  select(sample_id, individual, tissue)

files <- keep(snakemake@input$indel, ~ basename(dirname(.x)) %in% libs$sample_id)
stopifnot(length(files) == nrow(libs))
vcf_paths <- setNames(files, basename(dirname(files)))
# a library with no indels cannot be read as GRanges; it contributes total 0 and drops out of the GLM
n_rows <- map_int(vcf_paths, ~ sum(!str_starts(read_lines(.x), '#')))
ref_genome <- BSgenome.Athaliana.TAIR.TAIR10
grl <- read_vcfs_as_granges(vcf_paths[n_rows > 0], names(vcf_paths)[n_rows > 0], ref_genome,
                            type = 'indel', change_seqnames = FALSE, group = 'none')
counts <- count_indel_contexts(get_indel_context(grl, ref_genome))

per_lib <- as.data.frame(counts) %>%
  rownames_to_column('category') %>%
  pivot_longer(-category, names_to = 'sample_id', values_to = 'n') %>%
  mutate(class = id83_class(category)) %>%
  group_by(sample_id, class) %>% summarise(n = sum(n), .groups = 'drop') %>%
  complete(sample_id = libs$sample_id, class = CLASS_LEVELS, fill = list(n = 0)) %>%
  left_join(libs, by = 'sample_id') %>%
  group_by(sample_id) %>% mutate(total = sum(n)) %>% ungroup()
stopifnot(!anyNA(per_lib$class), !anyNA(per_lib$tissue))
keep_classes <- per_lib %>% group_by(class) %>% filter(sum(n) > 0) %>% pull(class) %>% unique()
per_lib <- per_lib %>% filter(class %in% keep_classes, total > 0)
print(per_lib %>% distinct(tissue, sample_id, total) %>% arrange(factor(tissue, TISSUE_LEVELS)))

# --- per-class overall tissue effect: quasibinomial F test (dispersion floored at 1) ---
global_test <- function(d) {
  d <- d %>% mutate(tissue = factor(tissue, levels = TISSUE_LEVELS))
  S <- tapply(d$n, d$tissue, sum); Tt <- tapply(d$total, d$tissue, sum)
  fit1 <- glm(cbind(n, total - n) ~ tissue, family = quasibinomial(), data = d)
  fit0 <- glm(cbind(n, total - n) ~ 1, family = quasibinomial(), data = d)
  phi_raw <- sum(residuals(fit1, type = 'pearson')^2) / fit1$df.residual
  phi <- max(1, phi_raw)
  dev_diff <- fit0$deviance - fit1$deviance; df1 <- fit0$df.residual - fit1$df.residual
  boundary <- any(S == 0 | S == Tt)  # a tissue at fraction 0/1: deviance still valid, Wald SEs not
  tibble(n_class = sum(d$n), n_total = sum(d$total), dispersion = phi_raw, dispersion_used = phi,
         df1 = df1, df2 = fit1$df.residual, F = (dev_diff / df1) / phi,
         p = pf((dev_diff / df1) / phi, df1, fit1$df.residual, lower.tail = FALSE),
         tissue_at_boundary = boundary)
}
global <- per_lib %>% group_by(class) %>% group_modify(~ global_test(.x)) %>% ungroup() %>%
  mutate(p_adj = p.adjust(p, 'BH'),
         stars = case_when(p_adj < 0.001 ~ '***', p_adj < 0.01 ~ '**', p_adj < 0.05 ~ '*', TRUE ~ 'ns'))

pairwise <- per_lib %>% group_by(class) %>% group_modify(function(d, key) {
  qb_prop_test(d, 'tissue', combn(TISSUE_LEVELS, 2, simplify = FALSE), success = 'n', total = 'total')
}) %>% ungroup() %>%
  group_by(class) %>% mutate(p_adj = p.adjust(p, 'BH')) %>% ungroup() %>%
  mutate(stars = case_when(is.na(p_adj) ~ 'ns', p_adj < 0.001 ~ '***', p_adj < 0.01 ~ '**', p_adj < 0.05 ~ '*', TRUE ~ 'ns'))

# --- overall spectrum heterogeneity on pooled counts (descriptive) ---
pooled <- per_lib %>% group_by(tissue, class) %>% summarise(n = sum(n), .groups = 'drop')
tab <- xtabs(n ~ class + tissue, data = pooled)
set.seed(1)
spec_p <- fisher.test(tab, simulate.p.value = TRUE, B = 1e5)$p.value
cat(sprintf('\noverall spectrum (pooled counts, Fisher simulated): p = %.3g\n', spec_p))

by_tis <- pooled %>% group_by(tissue) %>% mutate(total = sum(n), prop = n / total) %>% ungroup()
out <- by_tis %>%
  left_join(global %>% select(class, F, df1, df2, dispersion, dispersion_used, tissue_at_boundary, p, p_adj, stars),
            by = 'class') %>%
  mutate(spectrum_fisher_sim_p = spec_p,
         class = factor(class, levels = CLASS_LEVELS), tissue = factor(tissue, levels = TISSUE_LEVELS)) %>%
  arrange(class, tissue)
cat('\n==== per-class overall tissue effect (quasibinomial F, BH across classes) ====\n')
print(global, width = Inf)
cat('\n==== pairwise (BH within class), adjusted p < 0.1 ====\n')
print(pairwise %>% filter(p_adj < 0.1) %>% select(class, test, ref, frac_test, frac_ref, odds_ratio, method, p, p_adj, stars),
      width = Inf)
write_tsv(out, snakemake@output$tsv)
write_tsv(pairwise, snakemake@output$pairwise_tsv)

# --- plot: Fig 1D style, horizontal bars, classes top to bottom, tissues in TISSUE_LEVELS order ---
dodge <- position_dodge(width = 0.8, reverse = TRUE)
plot_df <- out %>% mutate(class = factor(class, levels = rev(intersect(CLASS_LEVELS, keep_classes))))
star_df <- plot_df %>% group_by(class) %>%
  summarise(y = max(prop), stars = if_else(dplyr::first(stars) == "ns", "", dplyr::first(stars)), .groups = 'drop')
n_lab <- plot_df %>% distinct(tissue, total) %>% arrange(tissue) %>%
  mutate(lab = paste0(tissue, ' (n = ', total, ')'))

p <- ggplot(plot_df, aes(x = class, y = prop, fill = tissue)) +
  geom_col(position = dodge, width = 0.8, colour = 'black', linewidth = 0.2) +
  geom_text(data = star_df, aes(x = class, y = y, label = stars), inherit.aes = FALSE,
            hjust = -0.2, vjust = 0.75, size = AXIS_PT / .pt) +
  scale_fill_manual(values = tissue_colors_fig2[TISSUE_LEVELS],
                    labels = setNames(n_lab$lab, as.character(n_lab$tissue)), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  coord_flip() +
  labs(x = NULL, y = 'Relative indel contribution') +
  theme_paper(base_size = AXIS_PT) +
  theme(axis.text = element_text(size = AXIS_PT), axis.title = element_text(size = AXIS_PT),
        legend.text = element_text(size = AXIS_PT),
        # Supp Fig 3C: legend right of the panel, small keys (inside it covered the bars)
        legend.position = 'right', legend.key.size = unit(0.3, 'cm'), legend.background = element_blank())

ggsave(snakemake@output$png, p, width = 4, height = 4.5, dpi = 300)
ggsave(snakemake@output$pdf, p, width = 4, height = 4.5, device = cairo_pdf)
saveRDS(p, snakemake@output$rds)
