if (!is.null(snakemake@input$bsgenome_lib)) .libPaths(c(dirname(snakemake@input$bsgenome_lib), .libPaths()))  # forged TAIR10 BSgenome (rule bsgenome_tair10)
suppressMessages({
  # Bioconductor first so tidyverse's verbs win (see repair_burden_spectra.R)
  library(MutationalPatterns)
  library(BSgenome.Athaliana.TAIR.TAIR10)
  library(tidyverse)
})

source(file.path(snakemake@scriptdir, 'palette.R'))

# Figure 4 candidate panel: where the atm / csa indel-rate excess
# over WT comes from. Each sample's nuclear *_indel_pass.vcf (one row per
# site) is classified into the COSMIC ID83 categories (MutationalPatterns),
# collapsed into 8 classes, pooled per genotype, and divided by the
# genotype's summed indel duplex bp ('Indel number' / 'Indel burden' from
# *_indel_burden.txt). Bars = mutant rate - WT rate per class (x10^-8 per bp),
# with a 95% Wald CI on the rate difference (Poisson variance n / bp^2 on
# each side). T_insertion_0 (a T inserted where there is no adjacent T run)
# is split out from the homopolymer T insertions.
# One facet per genotype (csa1, atm, msh2; free y --
# msh2's excess is ~25x the others'). Stars: Wald z = excess / se, BH across
# all 3 genotypes x 8 classes, drawn beyond the CI end of significant bars.
# Inputs: $indel_vcf, $indel_burden, $sample_meta. Outputs: $png, $pdf, $rds, $tsv.

AXIS_PT  <- 10
CONTROL  <- 'Col-0 26'
MUTANTS  <- c('csa', 'atm', 'msh2')  # facet order, top to bottom
# Plotted genotypes: snakemake@params$plot_mutants (default all 3);
# stats/TSV (incl. BH across all 3 x 8) always cover every mutant
PLOT_MUTANTS <- snakemake@params$plot_mutants
if (is.null(PLOT_MUTANTS)) PLOT_MUTANTS <- MUTANTS
stopifnot(all(PLOT_MUTANTS %in% MUTANTS))
# facet strips, parsed by label_parsed (plain strings, nothing closes over globals after readRDS())
MUT_STRIP <- c(csa = 'italic("csa1")', atm = 'italic("atm")', msh2 = 'italic("msh2")')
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

sample_meta <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) %>%
  mutate(genotype = str_trim(genotype)) %>%
  select(sample_id, genotype)
geno_map <- setNames(sample_meta$genotype, sample_meta$sample_id)

vcf_paths <- setNames(snakemake@input$indel_vcf, basename(dirname(snakemake@input$indel_vcf)))
stopifnot(all(geno_map[names(vcf_paths)] %in% c(CONTROL, MUTANTS)))

indel_bp <- map_dfr(snakemake@input$indel_burden, function(path) {
  kv <- read_tsv(path, col_names = c('key', 'value'), show_col_types = FALSE)
  tibble(sample_id = basename(dirname(path)),
         bp = as.numeric(kv$value[kv$key == 'Duplex coverage']))  # duplex coverage, not n / burden
})
stopifnot(setequal(indel_bp$sample_id, names(vcf_paths)))

ref_genome <- BSgenome.Athaliana.TAIR.TAIR10
grl <- read_vcfs_as_granges(vcf_paths, names(vcf_paths), ref_genome,
                            type = 'indel', change_seqnames = FALSE, group = 'none')
counts <- count_indel_contexts(get_indel_context(grl, ref_genome))

class_counts <- as.data.frame(counts) %>%
  rownames_to_column('category') %>%
  pivot_longer(-category, names_to = 'sample_id', values_to = 'n') %>%
  mutate(class = id83_class(category), genotype = geno_map[sample_id])
stopifnot(!anyNA(class_counts$class))

geno_bp <- indel_bp %>% mutate(genotype = geno_map[sample_id]) %>%
  group_by(genotype) %>% summarise(bp = sum(bp), n_plants = n(), .groups = 'drop')

rates <- class_counts %>%
  group_by(genotype, class) %>% summarise(n = sum(n), .groups = 'drop') %>%
  left_join(geno_bp, by = 'genotype') %>%
  mutate(rate = n / bp)

wt <- rates %>% filter(genotype == CONTROL) %>% select(class, n_wt = n, bp_wt = bp, rate_wt = rate)
excess <- rates %>%
  filter(genotype %in% MUTANTS) %>%
  left_join(wt, by = 'class') %>%
  mutate(excess  = rate - rate_wt,
         se      = sqrt(n / bp^2 + n_wt / bp_wt^2),
         ci_low  = excess - 1.96 * se,
         ci_high = excess + 1.96 * se,
         p       = 2 * pnorm(-abs(excess / se))) %>%
  group_by(genotype) %>%
  mutate(share_of_excess = excess / sum(excess)) %>%
  ungroup() %>%
  mutate(class = factor(class, levels = CLASS_LEVELS),
         genotype = factor(genotype, levels = MUTANTS)) %>%
  arrange(genotype, class) %>%
  mutate(p_adj = p.adjust(p, method = 'BH'),
         stars = case_when(p_adj < 0.001 ~ '***', p_adj < 0.01 ~ '**', p_adj < 0.05 ~ '*', TRUE ~ ''))

print(excess %>% select(genotype, class, n, n_wt, rate, rate_wt, excess, ci_low, ci_high, share_of_excess, p_adj, stars) %>%
        mutate(across(c(rate, rate_wt, excess, ci_low, ci_high), ~ signif(.x * 1e8, 3)),
               share_of_excess = round(share_of_excess, 3)), n = Inf, width = Inf)
write_tsv(excess, snakemake@output$tsv)
# per-plant class counts + indel bp for the standard figure rate test in
# repair_indel_class_foldchange.R (qp_rate_helpers.R); plant = sample sheet individual
if (!is.null(snakemake@output$plant_tsv)) {
  plant_of <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) %>% select(sample_id, plant = individual)
  plant_bp <- indel_bp %>% left_join(plant_of, by = 'sample_id') %>% group_by(plant) %>% summarise(bp = sum(bp), .groups = 'drop')
  class_counts %>% left_join(plant_of, by = 'sample_id') %>%
    group_by(genotype, plant, class) %>% summarise(n = sum(n), .groups = 'drop') %>%
    left_join(plant_bp, by = 'plant') %>%
    write_tsv(snakemake@output$plant_tsv)
}

plot_df <- excess %>% filter(genotype %in% PLOT_MUTANTS) %>%
  mutate(across(c(excess, ci_low, ci_high), ~ .x * 1e8),
                              facet = factor(MUT_STRIP[as.character(genotype)], levels = MUT_STRIP[PLOT_MUTANTS]),
                              star_y = if_else(excess >= 0, ci_high, ci_low),
                              star_vjust = if_else(excess >= 0, -0.2, 1.2))
# invisible points so each facet's y range leaves room for its stars
pad_df <- plot_df %>% group_by(facet) %>%
  summarise(hi = max(ci_high), lo = min(ci_low), .groups = 'drop') %>%
  mutate(span = hi - lo) %>%
  reframe(facet, excess = c(hi + 0.15 * span, lo - 0.08 * span), .by = facet) %>%
  mutate(class = factor(CLASS_LEVELS[1], levels = CLASS_LEVELS))

p <- ggplot(plot_df, aes(x = class, y = excess, fill = genotype)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = 'grey40') +
  geom_blank(data = pad_df, aes(x = class, y = excess), inherit.aes = FALSE) +
  geom_col(width = 0.75, colour = 'black', linewidth = 0.2) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.25, linewidth = 0.4) +
  geom_text(aes(y = star_y, label = stars, vjust = star_vjust), size = AXIS_PT / .pt) +
  # genotype title inside each facet, top-right (replaces the strip)
  geom_text(data = distinct(plot_df, facet), aes(x = Inf, y = Inf, label = facet), parse = TRUE,
            hjust = 1.05, vjust = 1.3, size = AXIS_PT / .pt, inherit.aes = FALSE) +
  facet_wrap(~ facet, ncol = 1, scales = 'free_y', labeller = label_parsed) +
  scale_fill_manual(values = repair_genotype_colors[PLOT_MUTANTS], guide = 'none') +
  xlab('') +
  ylab(expression('Excess indels per bp vs WT (x10' ^ -8 * ')')) +
  theme_paper(base_size = AXIS_PT) +
  theme(axis.text = element_text(size = AXIS_PT), axis.title = element_text(size = AXIS_PT),
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text = element_blank(), strip.background = element_blank())

plot_h <- 1.2 + 1.8 * length(PLOT_MUTANTS)
ggsave(snakemake@output$png, p, width = 5, height = plot_h, dpi = 300)
ggsave(snakemake@output$pdf, p, width = 5, height = plot_h, device = cairo_pdf)
saveRDS(p, snakemake@output$rds)
