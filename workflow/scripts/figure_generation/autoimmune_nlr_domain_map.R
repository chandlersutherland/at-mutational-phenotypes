suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(readr) })

source(file.path(snakemake@scriptdir, 'palette.R'))

# Figure 5F: NLR gene models with TIR / NB-ARC / LRR domains and the two uni-1D/+
# NLR mutations (no NLR mutations in dnd1, snc1-1 or snc2-1d).
# Inputs:
#   $nlr_tsv     per-library NLR hits (figure_tables/scan_nlr_mutations.sh on the strategy's nuclear VCFs)
#   $domains_bed Col-0 NLR domains (build_col0_nlr_domain_annotation.R; BED 0-based, aa cols 8-9)
#   $gtf         Araport11 GTF (gene model = .1 transcript)
#   $sample_meta sample_file.csv
# params: genotype (default 'uni-1D/+'), common_name (named, optional; none published for these loci)
# x axis = transcript-oriented position (bp from mRNA 5' end, introns included), per gene.
# Labels: reference (+) strand alleles as in the VCF ("TG del", "T>C").
AXIS_PT <- 10
GENO <- if (is.null(snakemake@params$genotype)) 'uni-1D/+' else snakemake@params$genotype
common_name <- if (is.null(snakemake@params$common_name)) character(0) else unlist(snakemake@params$common_name)

meta <- read.csv(snakemake@input$sample_meta, colClasses = 'character', check.names = FALSE)
libs <- meta$sample_id[trimws(meta$genotype) == GENO]
muts <- read_tsv(snakemake@input$nlr_tsv, show_col_types = FALSE) |> filter(sample_id %in% libs)
genes <- unique(muts$gene)
stopifnot(length(genes) > 0)

g <- read_tsv(snakemake@input$gtf, col_names = FALSE, comment = '#', show_col_types = FALSE,
              col_types = cols(.default = 'c')) |>
  filter(X3 %in% c('exon', 'CDS', 'mRNA'),
         grepl(paste0('transcript_id "(', paste(genes, collapse = '|'), ')\\.1"'), X9)) |>
  transmute(gene = sub('.*transcript_id "([^.]+)\\.1".*', '\\1', X9), feature = X3,
            start = as.integer(X4), end = as.integer(X5), strand = X7)
tx <- g |> filter(feature == 'mRNA') |> select(gene, tx_start = start, tx_end = end, strand)
to_tx <- function(pos, gene_id) {
  t <- tx[match(gene_id, tx$gene), ]
  ifelse(t$strand == '+', pos - t$tx_start + 1, t$tx_end - pos + 1)
}
orient <- function(df) df |> mutate(a = to_tx(start, gene), b = to_tx(end, gene), xmin = pmin(a, b), xmax = pmax(a, b))
exons <- g |> filter(feature == 'exon') |> orient()
cds   <- g |> filter(feature == 'CDS')  |> orient()
dom <- read_tsv(snakemake@input$domains_bed, show_col_types = FALSE,
                col_names = c('chrom', 'start0', 'end', 'gene', 'domain', 'strand', 'class', 'aa_start', 'aa_end')) |>
  filter(gene %in% genes) |> mutate(start = start0 + 1L) |> orient()

muts <- muts |> rowwise() |>
  mutate(is_del = nchar(ref) > nchar(alt),
         # deletion: VCF POS is the anchor base; first deleted base in transcript order depends on strand
         aff = if (is_del) { if (tx$strand[tx$gene == gene] == '+') pos + 1L else pos + nchar(ref) - 1L } else pos,
         x = to_tx(aff, gene),
         short = if (is_del) paste0(substring(ref, 2), ' del')
                 else if (nchar(alt) > nchar(ref)) paste0(substring(alt, 2), ' ins') else paste0(ref, '>', alt)) |>
  ungroup()

lab_of <- function(id) ifelse(id %in% names(common_name) & !is.na(common_name[id]),
                              sprintf('%s (%s)', common_name[id], id), id)
lvl <- lab_of(sort(genes))
fac <- function(df) df |> mutate(lab = factor(lab_of(gene), lvl))
exons <- fac(exons); cds <- fac(cds); dom <- fac(dom); muts <- fac(muts)
introns <- exons |> group_by(lab) |> summarise(xmin = min(xmin), xmax = max(xmax))

dom_cols <- nlr_domain_colors[c('TIR', 'NB-ARC', 'LRR')]  # palette.R
dom$domain <- factor(dom$domain, names(dom_cols))
# UTR (exon outside the CDS, thin grey box) and intron (line) added to the legend
fill_cols <- c(dom_cols, UTR = 'grey80')
geno_lab <- if (GENO == 'uni-1D/+') quote(italic('uni-1D') * '/+') else bquote(italic(.(GENO)))

p <- ggplot() +
  geom_segment(data = introns, aes(x = xmin, xend = xmax, y = 0, yend = 0, linetype = 'Intron'), colour = 'grey45', linewidth = 0.35) +
  geom_rect(data = exons, aes(xmin = xmin, xmax = xmax, ymin = -0.12, ymax = 0.12, fill = 'UTR'), colour = 'grey45', linewidth = 0.2) +
  geom_rect(data = cds,   aes(xmin = xmin, xmax = xmax, ymin = -0.25, ymax = 0.25), fill = 'white', colour = NA) +
  geom_rect(data = dom,   aes(xmin = xmin, xmax = xmax, ymin = -0.25, ymax = 0.25, fill = domain), colour = NA) +
  geom_rect(data = cds,   aes(xmin = xmin, xmax = xmax, ymin = -0.25, ymax = 0.25), fill = NA, colour = 'grey30', linewidth = 0.3) +
  geom_point(data = muts, aes(x = x, y = 0.37), shape = 25, size = 2, fill = 'black', colour = 'black') +
  geom_text(data = muts, aes(x = x, y = 0.5, label = short), size = (AXIS_PT - 1) / .pt, vjust = 0) +
  scale_fill_manual(values = fill_cols, breaks = names(fill_cols), name = NULL, drop = FALSE) +
  scale_linetype_manual(values = c(Intron = 'solid'), name = NULL) +
  guides(fill = guide_legend(order = 1, nrow = 1, override.aes = list(colour = NA)), linetype = guide_legend(order = 2)) +
  scale_x_continuous(labels = scales::comma, expand = expansion(mult = c(0.02, 0.04))) +
  # later: less space between the gene models and above/below them -- y range trimmed to the
  # models + mutation labels with no padding, small facet spacing (G's height in Fig 4 set in figure5_composite.R)
  scale_y_continuous(limits = c(-0.27, 0.75), expand = expansion(0)) +
  # gene ID below each gene's position axis (was above the model)
  facet_wrap(~lab, ncol = 1, scales = 'free_x', strip.position = 'bottom') +
  labs(x = NULL, y = NULL, title = geno_lab) +  # 'Position' title removed
  theme_paper(base_size = AXIS_PT) +
  theme(axis.line.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.x = element_text(size = AXIS_PT - 1), axis.title = element_text(size = AXIS_PT),
        strip.background = element_blank(), strip.placement = 'outside',
        strip.text = element_text(size = AXIS_PT, hjust = 0.5, margin = margin(1, 0, 2, 0)),
        panel.spacing.y = unit(4, 'pt'),
        plot.title = element_text(size = AXIS_PT, colour = genotype_colors[[GENO]], hjust = 0, margin = margin(0, 0, 0, 14)),
        legend.position = 'bottom', legend.text = element_text(size = AXIS_PT),  # legend under the models
        legend.box = 'horizontal', legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(4, 'pt'),
        legend.key.size = unit(0.35, 'cm'))

# was set in figure5_composite.R: y range trimmed to just above the mutation triangles by a coord
# zoom (scale limits would drop the mutation labels, which draw above the panel with clipping off)
p <- suppressMessages(p + coord_cartesian(ylim = c(-0.27, 0.45), expand = FALSE, clip = 'off'))

ggsave(snakemake@output$png, p, width = 5.5, height = 2.6, dpi = 300)
ggsave(snakemake@output$pdf, p, width = 5.5, height = 2.6, device = cairo_pdf)
saveRDS(p, snakemake@output$rds)
