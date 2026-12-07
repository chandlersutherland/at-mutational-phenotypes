suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(readr); library(patchwork) })

source(file.path(snakemake@scriptdir, 'palette.R'))

# Supp Fig 5B: duplex depth over the UNI gene itself (AT1G61180, TAIR10 Chr1:22551271-22554684),
# not the whole Ws-4 introgression block (that version: uni_block_duplex_coverage.R). Per uni-1D/+ plant, Ws-4-tagged
# molecules (haplotype-split side B, lifted to TAIR10) vs WT = mean of KVKCS002A/B/C (same sequencing batch).
# uni track = the final strategy's reference-B duplex depth (both haplotypes, lifted to TAIR10;
# bins from rule fig5_uni_cov_bins), no longer the Ws-4-tagged molecules of the retired haplotype-split run.
# 20 bp bins, SNV duplex depth, x = position along the gene; gene model (UTR / exon / intron, CC / NB-ARC / LRR from
# $domains_bed, Fig 5G style) beneath on the same axis.
# Inputs: $bins (figure_tables/uni_gene_duplex_coverage_bins.py), $sample_meta, $gtf, $domains_bed.
# Outputs: $png, $pdf, $rds (a patchwork).
AXIS_PT <- 10
meta <- read.csv(snakemake@input$sample_meta, colClasses = 'character', check.names = FALSE)
plant <- setNames(sub('^uni1d_', '', meta$individual), meta$sample_id)

# ---- UNI gene model ----
GENE <- 'AT1G61180'
gtf <- read_tsv(snakemake@input$gtf, comment = '#', col_names = FALSE, show_col_types = FALSE,
                col_types = cols(.default = 'c')) |>
  filter(X1 == 'Chr1', grepl(sprintf('transcript_id "%s.1"', GENE), X9, fixed = TRUE)) |>
  transmute(type = X3, start = as.integer(X4), end = as.integer(X5))
g0 <- min(gtf$start[gtf$type == 'exon']); g1 <- max(gtf$end[gtf$type == 'exon'])
rel <- function(x) x - g0
exons <- gtf |> filter(type == 'exon') |> transmute(xmin = rel(start), xmax = rel(end + 1L))
cds   <- gtf |> filter(type == 'CDS')  |> transmute(xmin = rel(start), xmax = rel(end + 1L))
dom <- read_tsv(snakemake@input$domains_bed, col_names = c('chrom', 'start0', 'end', 'gene', 'domain', 'strand',
                                                           'class', 'aa_start', 'aa_end'), show_col_types = FALSE) |>
  filter(gene == GENE) |> transmute(domain, xmin = rel(start0 + 1L), xmax = rel(end + 1L))
dom_cols <- nlr_domain_colors[c('CC', 'NB-ARC', 'LRR')]  # palette.R
dom$domain <- factor(dom$domain, names(dom_cols))
GLEN <- g1 - g0 + 1
UNI_COORD <- sprintf('%s-%s', format(g0, big.mark = ','), format(g1, big.mark = ','))  # coordinates in the title


d <- read_tsv(snakemake@input$bins, show_col_types = FALSE) |> mutate(x = bin_mid + 1 - g0)
wt <- d |> filter(track == 'WT total') |> group_by(x) |> summarise(depth = mean(depth), .groups = 'drop')
uni <- d |> filter(track == 'uni-1D/+') |> mutate(plant = plant[sample_id])
wt <- tidyr::crossing(wt, plant = unique(uni$plant)) |> mutate(track = 'WT (mean of 3)')
TRACK_COL <- c('uni-1D/+' = genotype_colors[['uni-1D/+']], 'WT (mean of 3)' = repair_genotype_colors[['Col-0 26']])
all <- bind_rows(uni, wt) |> mutate(track = factor(track, names(TRACK_COL)),
                                    plant = factor(plant, sort(unique(uni$plant))))

p_cov <- ggplot(all, aes(x, depth, colour = track)) +
  geom_step(direction = 'mid', linewidth = 0.4) +
  facet_wrap(~plant, ncol = 1, labeller = as_labeller(function(x) paste0('plant ', x))) +
  scale_colour_manual(values = TRACK_COL, name = NULL) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(limits = c(0, GLEN), expand = c(0, 0)) +
  labs(x = NULL, y = 'Duplex depth', title = bquote(italic('uni-1D') * '/+' ~ '-' ~ italic('UNI') ~ '(AT1G61180, Chr1:' * .(UNI_COORD) * ')')) +
  theme_paper(base_size = AXIS_PT) +
  theme(axis.text = element_text(size = AXIS_PT - 1), axis.title = element_text(size = AXIS_PT),
        axis.text.x = element_blank(),
        strip.background = element_blank(), strip.text = element_text(size = AXIS_PT, hjust = 0),
        plot.title = element_text(size = AXIS_PT, colour = genotype_colors[['uni-1D/+']], hjust = 0,
                                  margin = margin(0, 0, 2, 14)),
        legend.position = 'top', legend.text = element_text(size = AXIS_PT),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.1, 'cm'))

gm <- ggplot() +
  # annotate() evaluates GLEN now; aes() kept a reference that broke when the saved panel is redrawn elsewhere
  annotate('segment', x = 0, xend = GLEN, y = 0, yend = 0, colour = 'grey45', linewidth = 0.35) +
  geom_rect(data = exons, aes(xmin = xmin, xmax = xmax, ymin = -0.12, ymax = 0.12), fill = 'grey80', colour = 'grey45', linewidth = 0.2) +
  geom_rect(data = cds,   aes(xmin = xmin, xmax = xmax, ymin = -0.25, ymax = 0.25), fill = 'white', colour = NA) +
  geom_rect(data = dom,   aes(xmin = xmin, xmax = xmax, ymin = -0.25, ymax = 0.25, fill = domain), colour = NA) +
  geom_rect(data = cds,   aes(xmin = xmin, xmax = xmax, ymin = -0.25, ymax = 0.25), fill = NA, colour = 'grey30', linewidth = 0.3) +
  scale_fill_manual(values = dom_cols, name = NULL, drop = FALSE) +
  scale_x_continuous(labels = scales::comma, limits = c(0, GLEN), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-0.3, 0.3)) +
  labs(x = quote(italic('UNI') ~ 'position (bp)'), y = NULL) +
  theme_paper(base_size = AXIS_PT) +
  theme(axis.line.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.x = element_text(size = AXIS_PT - 1), axis.title = element_text(size = AXIS_PT),
        legend.position = 'bottom', legend.text = element_text(size = AXIS_PT), legend.key.size = unit(0.3, 'cm'),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.1, 'cm'))

p <- (p_cov / gm) + plot_layout(heights = c(1, 0.13), guides = 'keep')

ggsave(snakemake@output$png, p, width = 6, height = 5, dpi = 300)
ggsave(snakemake@output$pdf, p, width = 6, height = 5, device = cairo_pdf)
saveRDS(p, snakemake@output$rds)
