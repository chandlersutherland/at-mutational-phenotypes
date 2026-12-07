library(tidyverse)
library(data.table)
library(Rsamtools)

source(file.path(snakemake@scriptdir, 'palette.R'))

# Supp Fig 1A: genome-wide mean duplex-consensus coverage of one library (KVKCS002A), Chr1-5 + ChrC / ChrM, in
# bin_size bins along each chromosome. Bin value = sum(coverage) / bin width, so the coverage BED's implicit zeros
# at unlisted positions are counted.

# ChrC/ChrM are multi-copy per cell (plastid/mitochondrial genomes), so
# their duplex-consensus coverage is expected to be orders of magnitude
# higher than the single-copy nuclear chromosomes -- facet scales are
# 'free' (not 'free_x') so the organelle panels don't compress the nuclear
# ones down to a flat line.
bin_size <- snakemake@params$bin_size
# params$chroms: chromosomes to draw (nuclear from $coverage, ChrC/ChrM from $coverage_organelle)
all_chroms <- if (is.null(snakemake@params$chroms)) c('Chr1', 'Chr2', 'Chr3', 'Chr4', 'Chr5', 'ChrC', 'ChrM') else
  unlist(snakemake@params$chroms)

chrom_sizes <- fread(snakemake@input$ref_fai, header = FALSE,
                      col.names = c('chrom', 'len', 'V3', 'V4', 'V5')) %>%
  filter(chrom %in% all_chroms)

tbx <- TabixFile(snakemake@input$coverage)
# optional input coverage_organelle = DupCaller raw coverage BEDs (chrom, start, end, A, T, C, G, ...)
# of the organelle strategies; SNV depth = (A+T+C+G)/3 as rule strategy_coverage_bed. A chromosome is read from the
# first of these files that indexes it, else from $coverage (2-column strategy BED: snv_cov, indel_cov).
org_files <- if (is.null(snakemake@input$coverage_organelle)) character(0) else unlist(snakemake@input$coverage_organelle)
org_tbx <- lapply(org_files, TabixFile)
org_of <- function(chrom) {
  for (t in org_tbx) if (chrom %in% seqnamesTabix(t)) return(t)
  NULL
}

# ChrC (154kb)/ChrM (367kb) are far smaller than bin_size (100kb) would
# resolve well (2-4 bins total) -- each chromosome instead gets whichever is
# finer of bin_size or chrom_len/30, so every facet has ~30+ bins regardless
# of chromosome length.
bin_chrom <- function(chrom, chrom_len) {
  this_bin_size <- min(bin_size, chrom_len %/% 30)
  ot <- org_of(chrom)
  lines <- scanTabix(if (is.null(ot)) tbx else ot, param = GRanges(chrom, IRanges(1, chrom_len)))[[1]]
  if (is.null(ot)) {
    cov <- fread(text = lines, header = FALSE, col.names = c('chrom', 'start', 'end', 'snv_cov', 'indel_cov'))
  } else {
    raw <- fread(text = lines, header = FALSE, select = 1:7)
    cov <- raw[, .(chrom = V1, start = V2, end = V3, snv_cov = (V4 + V5 + V6 + V7) / 3)]
  }
  n_bins <- ceiling(chrom_len / this_bin_size)
  cov[, bin := start %/% this_bin_size]
  binned <- cov[, .(cov_sum = sum(as.numeric(snv_cov))), by = bin]
  all_bins <- data.table(bin = 0:(n_bins - 1))
  binned <- merge(all_bins, binned, by = 'bin', all.x = TRUE)
  binned[is.na(cov_sum), cov_sum := 0]
  binned[, bin_width := pmin(this_bin_size, chrom_len - bin * this_bin_size)]
  binned[, mean_cov := cov_sum / bin_width]
  binned[, pos_mb := (bin * this_bin_size + bin_width / 2) / 1e6]
  binned[, chrom := chrom]
  as_tibble(binned)
}

genome_binned <- map2_dfr(chrom_sizes$chrom, chrom_sizes$len, bin_chrom) %>%
  mutate(chrom = factor(chrom, levels = all_chroms))

# genome-wide mean line is nuclear-only (ChrC/ChrM's much higher copy-number
# coverage would otherwise pull a single shared mean far above what's
# meaningful for either group) -- drawn only on the nuclear facets.
nuclear_mean <- genome_binned %>% filter(chrom %in% c('Chr1', 'Chr2', 'Chr3', 'Chr4', 'Chr5')) %>%
  pull(mean_cov) %>% mean()
mean_line_df <- tibble(chrom = factor(c('Chr1', 'Chr2', 'Chr3', 'Chr4', 'Chr5'), levels = all_chroms),
                        yint = nuclear_mean)

p <- ggplot(genome_binned, aes(x = pos_mb, y = mean_cov)) +
  geom_area(fill = '#f28e8e', alpha = 0.8) +
  geom_hline(data = mean_line_df, aes(yintercept = yint), linetype = 'dashed', color = 'grey30', linewidth = 0.4) +
  facet_wrap(~ chrom, nrow = 1, scales = 'free') +
  labs(x = 'Position (Mb)', y = 'Mean duplex-consensus coverage') +
  theme_paper(base_size = 14) +
  theme(
    panel.spacing     = unit(0.5, 'lines'),
    strip.background  = element_blank()
  )

ggsave(snakemake@output$png, plot = p, width = 18, height = 3.5, dpi = 300)
ggsave(snakemake@output$pdf, plot = p, width = 18, height = 3.5, device = cairo_pdf)
saveRDS(p, snakemake@output$rds)
