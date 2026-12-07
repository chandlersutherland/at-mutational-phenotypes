if (!is.null(snakemake@input$bsgenome_lib)) .libPaths(c(dirname(snakemake@input$bsgenome_lib), .libPaths()))  # forged TAIR10 BSgenome (rule bsgenome_tair10)
suppressMessages({
  # Bioconductor first so tidyverse's verbs win (see repair_indel_excess_by_class.R)
  library(MutationalPatterns)
  library(BSgenome.Athaliana.TAIR.TAIR10)
  library(tidyverse)
})

source(file.path(snakemake@scriptdir, 'palette.R'))

# Figure 1 panel F: simplified indel spectrum, SD vs LD,
# replacing the indel size spectrum (col0_leaf_sd_vs_ld_indel_size.R). Indels
# are put into ID83 contexts (MutationalPatterns) and collapsed into the Fig 4D
# classes (repair_indel_excess_by_class.R's id83_class()). Same 7 plants as the
# rest of Figure 1 (every library; col_0_1-8 = its 7 libraries pooled) and the same
# nuclear PASS calls as the old panel F (nn_vcf_mask_compartment, not the
# fragment-end-filtered set Fig 4 uses).
# Bars = relative contribution (class count / day length's total indels).
# Stars = per-class Fisher exact test (class vs all other indels, SD vs LD),
# BH across classes. Calls are pooled over plants, so plant-to-plant
# overdispersion is not modelled.
# Inputs: $indel, $sample_meta. Outputs: $png, $pdf, $rds, $tsv.

AXIS_PT <- 10
excluded_individuals <- character(0)  # col_0_1-9 (KVKCS002B) added back (was excluded for oxidative damage)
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

representatives <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) %>%
  filter(genotype == 'Col-0 26', tissue == 'leaf', day_length %in% c('SD', 'LD'),
         !individual %in% excluded_individuals) %>%
  select(sample_id, individual, day_length)
# every library of each plant (col_0_1-8's 7 libraries included), same set as the
# other Figure 1 panels; counts summed per day length. Was one representative library per plant.
stopifnot(n_distinct(representatives$individual) == 7)

files <- keep(snakemake@input$indel, ~ basename(dirname(.x)) %in% representatives$sample_id)
stopifnot(length(files) == nrow(representatives))
vcf_paths <- setNames(files, basename(dirname(files)))

ref_genome <- BSgenome.Athaliana.TAIR.TAIR10
grl <- read_vcfs_as_granges(vcf_paths, names(vcf_paths), ref_genome,
                            type = 'indel', change_seqnames = FALSE, group = 'none')
counts <- count_indel_contexts(get_indel_context(grl, ref_genome))

class_counts <- as.data.frame(counts) %>%
  rownames_to_column('category') %>%
  pivot_longer(-category, names_to = 'sample_id', values_to = 'n') %>%
  mutate(class = id83_class(category)) %>%
  left_join(representatives, by = 'sample_id')
stopifnot(!anyNA(class_counts$class), !anyNA(class_counts$day_length))

by_dl <- class_counts %>%
  group_by(day_length, class) %>% summarise(n = sum(n), .groups = 'drop') %>%
  group_by(day_length) %>% mutate(total = sum(n), prop = n / total) %>% ungroup()

# drop classes with no indels in either day length
keep_classes <- by_dl %>% group_by(class) %>% filter(sum(n) > 0) %>% pull(class) %>% unique()
by_dl <- by_dl %>% filter(class %in% keep_classes)

tests <- by_dl %>%
  select(day_length, class, n, total) %>%
  pivot_wider(names_from = day_length, values_from = c(n, total)) %>%
  rowwise() %>%
  mutate(test = list(fisher.test(matrix(c(n_SD, total_SD - n_SD, n_LD, total_LD - n_LD), 2))),
         odds_ratio_SD_vs_LD = unname(test$estimate),
         p = test$p.value) %>%
  ungroup() %>% select(-test) %>%
  mutate(p_adj = p.adjust(p, method = 'BH'),
         stars = case_when(p_adj < 0.001 ~ '***', p_adj < 0.01 ~ '**', p_adj < 0.05 ~ '*', TRUE ~ ''))

out <- by_dl %>% left_join(tests %>% select(class, odds_ratio_SD_vs_LD, p, p_adj, stars), by = 'class') %>%
  mutate(class = factor(class, levels = CLASS_LEVELS)) %>% arrange(class, day_length)
print(out, n = Inf, width = Inf)
write_tsv(out, snakemake@output$tsv)

# horizontal bars, classes top to bottom in CLASS_LEVELS order, SD above LD
dodge <- position_dodge(width = 0.75, reverse = TRUE)
plot_df <- out %>% mutate(class = factor(class, levels = rev(intersect(CLASS_LEVELS, keep_classes))),
                          day_length = factor(day_length, levels = c('SD', 'LD')))
star_df <- plot_df %>% group_by(class) %>%
  summarise(y = max(prop), stars = first(stars), .groups = 'drop')
n_lab <- plot_df %>% distinct(day_length, total) %>% arrange(day_length) %>%
  mutate(lab = paste0(day_length, ' (n = ', total, ')'))

p <- ggplot(plot_df, aes(x = class, y = prop, fill = day_length)) +
  geom_col(position = dodge, width = 0.75, colour = 'black', linewidth = 0.2) +
  geom_text(data = star_df, aes(x = class, y = y, label = stars), inherit.aes = FALSE,
            hjust = -0.2, vjust = 0.75, size = AXIS_PT / .pt) +
  scale_fill_manual(values = day_length_colors[c('SD', 'LD')],
                    labels = setNames(n_lab$lab, n_lab$day_length), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  coord_flip() +
  labs(x = NULL, y = 'Relative indel contribution') +
  theme_paper(base_size = AXIS_PT) +
  theme(axis.text = element_text(size = AXIS_PT), axis.title = element_text(size = AXIS_PT),
        legend.text = element_text(size = AXIS_PT),
        legend.position = 'inside', legend.position.inside = c(0.98, 0.02),
        legend.justification = c(1, 0), legend.background = element_blank())

ggsave(snakemake@output$png, p, width = 4, height = 4, dpi = 300)
ggsave(snakemake@output$pdf, p, width = 4, height = 4, device = cairo_pdf)
saveRDS(p, snakemake@output$rds)
