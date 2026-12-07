library(tidyverse)
source(file.path(snakemake@scriptdir, 'palette.R'))
source(file.path(snakemake@scriptdir, 'strip_lines.R'))

# Supplementary Figure 3A: SBS96 absolute rate per tissue, Col-0 26 LD leaf/root/pollen/seed.
# Standalone copy of panel D of tissue_composite_v2.R (fig2_sbs96_tissue_facet.png, which was written as a
# png only); this version also saves the ggplot rds for the patchwork composite. Per-sample nuclear-compartment
# trinuc_mut_counts.csv: mut_counts and covered-trinucleotide opportunity summed per tissue, then divided.
# KVKCS005A (QC-failed pollen) is excluded upstream (_fig2_tissue_nuclear_burden_inputs).

tissue_order <- c('seed', 'pollen', 'leaf', 'root')
TEXT_PT <- 10
TICK_PT <- 9

sample_meta <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) %>% select(sample_id, tissue)

nucs <- c('A', 'C', 'G', 'T')
all_possible <- expand.grid(one = nucs, two = c('C', 'T'), three = nucs, stringsAsFactors = FALSE) %>%
  mutate(pyrcontext = paste0(one, two, three)) %>%
  crossing(sub_to = nucs) %>%
  filter(sub_to != two) %>%
  transmute(pyrcontext, pyrsub = paste0(two, '>', sub_to))

tri_raw <- map_dfr(snakemake@input$tri, read_csv, show_col_types = FALSE) %>%
  left_join(sample_meta, by = c('sample' = 'sample_id')) %>%
  filter(tissue %in% tissue_order)
stopifnot(!'KVKCS005A' %in% tri_raw$sample)

tissue_counts <- tri_raw %>% filter(!is.na(pyrsub)) %>%
  group_by(tissue, pyrcontext, pyrsub) %>% summarise(mut_counts = sum(mut_counts), .groups = 'drop')
tissue_opportunity <- tri_raw %>% distinct(sample, tissue, pyrcontext, count) %>%
  group_by(tissue, pyrcontext) %>% summarise(count = sum(count), .groups = 'drop')

sbs96_long <- crossing(tissue = tissue_order, all_possible) %>%
  left_join(tissue_counts, by = c('tissue', 'pyrcontext', 'pyrsub')) %>%
  left_join(tissue_opportunity, by = c('tissue', 'pyrcontext')) %>%
  mutate(mut_counts = coalesce(mut_counts, 0), rate = mut_counts / count * 1e8,
         sub = pyrsub, context = pyrcontext, tissue = factor(tissue, levels = tissue_order))

n_labels <- sbs96_long %>% group_by(tissue) %>%
  summarise(n_total = sum(mut_counts), .groups = 'drop') %>%
  mutate(sub = 'T>G', label = paste0('n = ', n_total))

# strip-line facet style of the other SBS96 / ID83 panels (strip_lines.R) -- substitution-colour
# line under each column label, tissue-colour line left of each row label; no strip boxes
p <- ggplot(sbs96_long, aes(x = context, y = rate, fill = sub)) +
  geom_col() +
  geom_text(data = n_labels, aes(x = Inf, y = Inf, label = label),
            inherit.aes = FALSE, hjust = 1.05, vjust = 1.3, size = TEXT_PT / .pt) +
  strip_line_layer(GeomColLine, data.frame(tissue = factor(tissue_order[1], levels = tissue_order),
                                           sub = names(sub_colors), col = unname(sub_colors))) +
  strip_line_layer(GeomRowLine, data.frame(tissue = factor(tissue_order, levels = tissue_order), sub = 'T>G',
                                           col = unname(tissue_colors_fig2[tissue_order]))) +
  scale_fill_manual(values = sub_colors) +
  facet_grid(tissue ~ sub, scales = 'free_x', space = 'free_x') +
  coord_cartesian(clip = 'off') +
  theme_paper(base_size = TEXT_PT) +
  ylab(expression('SNVs per bp (x10' ^ -8 * ')')) +
  xlab(NULL) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = TICK_PT),
        axis.ticks.x = element_blank(), panel.spacing.x = unit(3, 'pt'),
        strip.background = element_blank(),
        strip.text.x = element_text(size = TEXT_PT, margin = margin(t = 1, b = 5)),
        strip.text.y = element_text(size = TEXT_PT, angle = -90, hjust = 0.5, margin = margin(l = 5)),
        legend.position = 'none')

ggsave(snakemake@output$png, plot = p, width = 10.75, height = 5.2, dpi = 300)
ggsave(snakemake@output$pdf, plot = p, width = 10.75, height = 5.2, device = cairo_pdf)
saveRDS(p, snakemake@output$rds)
