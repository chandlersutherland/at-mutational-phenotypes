library(tidyverse)
library(data.table)
library(Rsamtools)

source(file.path(snakemake@scriptdir, 'palette.R'))

# Genome-wide duplex-consensus coverage, Chr1-5: same binned data as fig1_genome_coverage.R, summarised as a violin +
# boxplot per chromosome -- the coverage distribution (bulk vs. the low-coverage pericentromeric tail) at a glance.
# Bin value = sum(coverage) / bin width (see fig1_genome_coverage.R).
bin_size <- snakemake@params$bin_size
nuclear_chroms <- c('Chr1', 'Chr2', 'Chr3', 'Chr4', 'Chr5')

chrom_sizes <- fread(snakemake@input$ref_fai, header = FALSE,
                      col.names = c('chrom', 'len', 'V3', 'V4', 'V5')) %>%
  filter(chrom %in% nuclear_chroms)

tbx <- TabixFile(snakemake@input$coverage)

bin_chrom <- function(chrom, chrom_len) {
  lines <- scanTabix(tbx, param = GRanges(chrom, IRanges(1, chrom_len)))[[1]]
  cov <- fread(text = lines, header = FALSE,
               col.names = c('chrom', 'start', 'end', 'snv_cov', 'indel_cov'))
  n_bins <- ceiling(chrom_len / bin_size)
  cov[, bin := start %/% bin_size]
  binned <- cov[, .(cov_sum = sum(as.numeric(snv_cov))), by = bin]
  all_bins <- data.table(bin = 0:(n_bins - 1))
  binned <- merge(all_bins, binned, by = 'bin', all.x = TRUE)
  binned[is.na(cov_sum), cov_sum := 0]
  binned[, bin_width := pmin(bin_size, chrom_len - bin * bin_size)]
  binned[, mean_cov := cov_sum / bin_width]
  binned[, chrom := chrom]
  as_tibble(binned)
}

genome_binned <- map2_dfr(chrom_sizes$chrom, chrom_sizes$len, bin_chrom) %>%
  mutate(chrom = factor(chrom, levels = nuclear_chroms))

genome_mean <- mean(genome_binned$mean_cov)

p <- ggplot(genome_binned, aes(x = chrom, y = mean_cov)) +
  # pale blue
  geom_violin(fill = '#ADD8E6', color = 'black', linewidth = 0.3, alpha = 0.8, scale = 'width') +
  geom_boxplot(width = 0.12, fill = 'white', outlier.shape = NA, linewidth = 0.3) +
  geom_hline(yintercept = genome_mean, linetype = 'dashed', color = 'grey30', linewidth = 0.4) +
  labs(x = NULL, y = 'Mean duplex-consensus coverage') +
  theme_paper(base_size = 14)

ggsave(snakemake@output$png, plot = p, width = 7, height = 5, dpi = 300)
ggsave(snakemake@output$pdf, plot = p, width = 7, height = 5, device = cairo_pdf)
saveRDS(p, snakemake@output$rds)
