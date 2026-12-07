suppressMessages({ library(tidyverse); library(ggh4x) })
source(file.path(snakemake@scriptdir, 'palette.R'))
source(file.path(snakemake@scriptdir, 'strip_lines.R'))
source(file.path(snakemake@scriptdir, 'qp_rate_helpers.R'))
source(file.path(snakemake@scriptdir, 'genotype_class_rate_panel.R'))

# Paper Fig 4E (replaces the SBS96 mutant - WT panel, which moves to Supp Fig 5): SNV rate per
# substitution class (SBS6), WT + autoimmune mutants, Fig 2D style (genotype_class_rate_panel.R). Per plant, SNVs
# and duplex opportunity summed over the 16 trinucleotide contexts of each class (trinuc_mut_counts.csv; count_sub =
# per-substitution opportunity, as in sbs96_delta_vs_wt.R). Test + stars: genotype_class_rate_panel.R.
# Inputs: $tri, $sample_meta. Params: control, mutants, labels (named plotmath), rate_dispersion.
# Outputs: $png, $pdf, $rds, $tsv.
control <- snakemake@params$control
mutants <- snakemake@params$mutants
labels  <- unlist(snakemake@params$labels)
RATE_DISP <- if (is.null(snakemake@params$rate_dispersion)) 'shared' else snakemake@params$rate_dispersion
lv <- c(control, mutants)

meta <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) %>%
  mutate(genotype = str_trim(genotype), plant = paste(genotype, planting_id, plant_id, sep = '_')) %>%
  select(sample_id, genotype, plant)
tri <- map_dfr(snakemake@input$tri, read_csv, show_col_types = FALSE) %>%
  left_join(meta, by = c('sample' = 'sample_id')) %>% filter(genotype %in% lv)
stopifnot(!anyNA(tri$genotype), 'count_sub' %in% names(tri), all(lv %in% tri$genotype))
# every library must report all 96 context x substitution pairs, else its class opportunity is undercounted
stopifnot(all(tri %>% filter(!is.na(pyrsub)) %>% distinct(sample, pyrcontext, pyrsub) %>% count(sample) %>%
                pull(n) == 96))

plant6 <- tri %>% filter(!is.na(pyrsub)) %>%
  distinct(sample, plant, genotype, pyrcontext, pyrsub, count_sub) %>%
  group_by(genotype, plant, class = pyrsub) %>% summarise(exposure = sum(count_sub), .groups = 'drop') %>%
  left_join(tri %>% filter(!is.na(pyrsub)) %>% count(genotype, plant, class = pyrsub, wt = mut_counts, name = 'n_mut'),
            by = c('genotype', 'plant', 'class')) %>%
  mutate(n_mut = coalesce(n_mut, 0))

d <- class_rate_stats(plant6, control, mutants, names(sub_colors), RATE_DISP)
print(d %>% filter(genotype != control) %>% select(class, genotype, n, n_ctrl, rate_ratio, p, p_adj, sig), n = Inf)
write_tsv(d %>% select(-star), snakemake@output$tsv)

row_lab <- c(setNames('"WT"', control), labels[mutants])
p <- class_rate_plot(d, sub_colors, repair_genotype_colors[lv], row_lab,
                     expression('SNVs per bp (x' * 10^-8 * ')'), y_breaks = c(0, 1, 2))
saveRDS(p, snakemake@output$rds)
ggsave(snakemake@output$png, p, width = 3.6, height = 4.4, dpi = 300)
ggsave(snakemake@output$pdf, p, width = 3.6, height = 4.4, device = cairo_pdf)
