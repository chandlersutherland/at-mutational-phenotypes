library(GenomicRanges)
library(IRanges)
library(Rsamtools)
library(tidyverse)
library(ggh4x)
library(patchwork)
# Bioconductor packages load before tidyverse (masking; see tissue_composite_v2.R).

# Figure 2F / Supp Fig 3C: heatmap of the mutations shared across tissues of one plant. One column per shared site,
# one row per tissue. Called tile colour = READ VAF = FORMAT AC / FORMAT DP (read-level pileup) of that tissue's call,
# as carried into the cross-tissue tables (figure_tables/cross_tissue_muts.py; one row per site). A called tile with
# DP = 0 gets NA (drawn grey50). Not-called tile = grey (duplex coverage > 5, column 4 of the sample's
# *_coverage.bed.gz) or white (<= 5 / no record). Columns grouped in blocks, ordered by mean read VAF (descending),
# ties by fewer grey tiles.
# Inputs: snakemake@input$cross_tissue (one tsv per plant), $sample_meta (sample_file.csv);
# outputs: $png, $rds, $tsv; params$dupcaller_root (DupCaller results dir).

source(file.path(snakemake@scriptdir, 'palette.R'))

AXIS_PT  <- 10
F_WIDTH  <- 10.75
F_HEIGHT <- 2.45
BUNDLE_CAP <- 4L
ct_tissue_order <- c('seed', 'pollen', 'leaf', 'root')
qc_excluded <- 'KVKCS005A'
# dupcaller results root: params$dupcaller_root when wired in figures.smk (the
# per-sample VCF/coverage files it reads are declared as inputs there);
# input$dupcaller_root kept as a fallback for the local mock runner
# params$keep_low_coverage = TRUE (Supp Fig 3C): duplex-bundles layout -- every shared candidate
# kept, called tiles coloured whatever their duplex coverage, not-called tiles grey (coverage > 5) or white
# (<= 5); no column removal. Default FALSE = the Figure 2 panel F layout below.
keep_low_cov <- isTRUE(snakemake@params$keep_low_coverage)
# DupCaller v5 strats: params$vcf_subdir = per-sample VCF/coverage directory under dupcaller_root/{seq_id}
# (default nn_vcf_mask_vaf1); params$called_filters = FILTER values that count as a call in a tissue (default PASS;
# v5 strats with the per-plant unique filter: PASS + plant_dup). cross_tissue tables may carry an 'individual' column.
# A coverage BED with > 5 columns (DupCaller v5: A,T,C,G + 16 indel columns) gives duplex depth (A+T+C+G)/3.
vcf_subdir <- if (!is.null(snakemake@params$vcf_subdir)) snakemake@params$vcf_subdir else 'nn_vcf_mask_vaf1'
called_filters <- if (!is.null(snakemake@params$called_filters)) snakemake@params$called_filters else 'PASS'
dc_root <- if (!is.null(snakemake@params$dupcaller_root)) snakemake@params$dupcaller_root else snakemake@input$dupcaller_root

sample_meta <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) |>
  filter(str_detect(individual, 'Col-0 LD 15'), genotype == 'Col-0 26', day_length == 'LD',
         tissue %in% ct_tissue_order) |>
  mutate(individual = str_replace_all(individual, ' ', '_'))
# KVKCS005A (15-1 pollen) is a QC-failed library; it is flagged below rather than silently dropped
stopifnot(qc_excluded %in% sample_meta$sample_id)

# ---- candidate set: identical logic to tissue_composite_v2.R ----------------
cross_tissue <- map_dfr(snakemake@input$cross_tissue, function(f) {
  individual <- basename(f) |> str_remove('_cross_tissue_muts\\.tsv$')
  d <- read_tsv(f, show_col_types = FALSE, col_types = cols(ref = 'c', alt = 'c', .default = col_guess()))  # 'T' alone parses as logical
  if (!'individual' %in% names(d)) d <- d |> mutate(individual = individual)
  d
}) |>
  mutate(tissues = str_split(tissues, ','), n_tissues = as.integer(n_tissues))

germline_muts <- cross_tissue |>
  group_by(individual, chrom, pos, ref, alt) |>
  filter(n_tissues == 4, all(vaf > 0.8)) |>
  distinct(individual, chrom, pos, ref, alt)
cross_individual_recurrent <- cross_tissue |>
  distinct(individual, chrom, pos, ref, alt) |>
  group_by(chrom, pos, ref, alt) |>
  filter(n_distinct(individual) >= 2) |>
  ungroup() |> distinct(chrom, pos, ref, alt)
somatic_muts <- cross_tissue |>
  anti_join(germline_muts, by = c('individual', 'chrom', 'pos', 'ref', 'alt')) |>
  anti_join(cross_individual_recurrent, by = c('chrom', 'pos', 'ref', 'alt'))

cand <- somatic_muts |>
  mutate(mut_label = paste0(sub('Chr', '', chrom), ':', pos, ' ', ref, '>', alt)) |>
  distinct(individual, chrom, pos, ref, alt, type, mut_label, tissues)
stopifnot(!anyDuplicated(cand$mut_label))
# read-level AC/DP per (mutation, called tissue), from cross_tissue_muts.tsv
read_counts <- somatic_muts |>
  distinct(individual, chrom, pos, ref, alt, type, tissue, ac, dp)
stopifnot(!anyDuplicated(select(read_counts, individual, chrom, pos, ref, alt, type, tissue)))
type_lookup <- cand |> distinct(mut_label, type) |>
  mutate(type = factor(if_else(type == 'snv', 'SNV', 'indel'), levels = c('SNV', 'indel')))

# ---- per-sample VCF row counts (PASS only, matching how calls were defined) --
read_vcf_counts <- function(path) {
  if (!file.exists(path)) stop('missing VCF: ', path)
  v <- read_tsv(path, comment = '#', col_names = FALSE, col_types = cols(.default = 'c'),
                show_col_types = FALSE)
  v |> transmute(chrom = X1, pos = as.integer(X2), ref = X4, alt = X5, filt = X7) |>
    group_by(chrom, pos, ref, alt) |>
    summarise(n_bundles = sum(filt %in% called_filters), n_rows_all = n(), .groups = 'drop')
}
sample_counts <- pmap_dfr(sample_meta, function(seq_id, sample_id, individual, tissue, ...) {
  d <- file.path(dc_root, seq_id, vcf_subdir, sample_id)
  bind_rows(snv = read_vcf_counts(file.path(d, paste0(sample_id, '_snv.vcf'))),
            indel = read_vcf_counts(file.path(d, paste0(sample_id, '_indel.vcf'))),
            .id = 'type') |>
    mutate(individual = individual, tissue = tissue, sample_id = sample_id,
           cov_path = file.path(d, paste0(sample_id, '_coverage.bed.gz')))
})

query_depth <- function(cov_path, chrom, pos) {
  if (is.na(cov_path) || !file.exists(cov_path)) return(NA_integer_)
  gr   <- GRanges(seqnames = chrom, ranges = IRanges(start = pos, width = 1L))
  hits <- scanTabix(TabixFile(cov_path), param = gr)[[1]]
  if (length(hits) == 0L) return(0L)
  x <- strsplit(hits[1L], '\t')[[1L]]
  if (length(x) > 5L) return(as.integer(round(sum(as.numeric(x[4:7])) / 3)))
  as.integer(x[4L])
}

# ---- per-tile table: every candidate x every tissue --------------------------
tiles <- cand |>
  mutate(called_tissues = tissues) |>
  crossing(tissue = ct_tissue_order) |>
  left_join(sample_meta |> select(individual, tissue, sample_id), by = c('individual', 'tissue')) |>
  mutate(called = map2_lgl(tissue, called_tissues, ~ .x %in% .y)) |>
  left_join(sample_counts |> select(individual, tissue, sample_id, chrom, pos, ref, alt, type,
                                    n_bundles, n_rows_all, cov_path),
            by = c('individual', 'tissue', 'sample_id', 'chrom', 'pos', 'ref', 'alt', 'type')) |>
  left_join(read_counts, by = c('individual', 'chrom', 'pos', 'ref', 'alt', 'type', 'tissue'))
# coverage lookup is needed for not-called tiles only
cov_paths <- sample_counts |> distinct(sample_id, cov_path)
tiles <- tiles |>
  select(-cov_path) |> left_join(cov_paths, by = 'sample_id') |>
  mutate(duplex_coverage = pmap_int(list(cov_path, chrom, pos), query_depth),  # looked up for called tiles too
         n_bundles = if_else(called, coalesce(n_bundles, 0L), NA_integer_),
         n_rows_all = if_else(called, coalesce(n_rows_all, 0L), NA_integer_),
         # duplex coverage floor of 5 on EVERY tile, from the
         # coverage BED: a called tile needs coverage > 5, otherwise it is white
         status = case_when(keep_low_cov & called ~ 'called',
                            called & !is.na(duplex_coverage) & duplex_coverage > 5 ~ 'called',
                            !called & !is.na(duplex_coverage) & duplex_coverage > 5 ~ 'grey',
                            TRUE ~ 'white'),
         read_vaf = if_else(status == 'called' & !is.na(dp) & dp > 0, ac / dp, NA_real_),
         qc_sample = sample_id == qc_excluded)
n_cand_before <- n_distinct(tiles$mut_label)
# every called tile of every shared candidate, BEFORE the duplex-coverage floor
# and column removal below -- the input for panel E's 'shared' CDF line
# (use all shared candidates, KVKCS005A included). n_bundles
# = PASS rows in that tissue's nn_vcf_mask_vaf1 VCF (0 if none).
tiles |>
  filter(called) |>
  left_join(type_lookup |> dplyr::rename(type_label = type), by = 'mut_label') |>
  transmute(mutation = mut_label, type = as.character(type_label), individual, tissue,
            n_bundles, duplex_coverage, read_ac = ac, read_dp = dp,
            read_vaf = if_else(!is.na(dp) & dp > 0, ac / dp, NA_real_),
            sample_id, qc_flagged_sample = qc_sample) |>
  write_tsv(snakemake@output$tsv_all)
# a mutation left with < 2 called tiles is no longer 'shared': dropped
tiles <- tiles |> group_by(mut_label) |> filter(sum(status == 'called') >= 2) |> ungroup()
# columns with no coverage (any tile white, i.e. duplex coverage <= 5 in some
# tissue) are removed
n_after_shared <- n_distinct(tiles$mut_label)
if (!keep_low_cov) tiles <- tiles |> group_by(mut_label) |> filter(!any(status == 'white')) |> ungroup()
cat('columns after >=2 called:', n_after_shared, '; after removing columns with any no-coverage tile:', n_distinct(tiles$mut_label), '\n')
cat('candidates before / after coverage floor:', n_cand_before, '/', n_distinct(tiles$mut_label), '\n')

# ---- ordering: pattern blocks, mean bundles desc, ties by fewer grey ---------
pattern_df <- tiles |> filter(status == 'called') |> group_by(mut_label) |>
  summarise(pattern = paste(sort(tissue), collapse = ','), .groups = 'drop')
order_df <- tiles |> group_by(mut_label) |>
  summarise(mean_bundles = mean(read_vaf, na.rm = TRUE), n_grey = sum(status == 'grey'),
            .groups = 'drop') |>
  arrange(desc(mean_bundles), n_grey)
pattern_levels <- order_df |> left_join(pattern_df, by = 'mut_label') |>
  group_by(pattern) |>
  summarise(n_t = str_count(pattern[1], ',') + 1, pm = mean(mean_bundles), .groups = 'drop') |>
  arrange(desc(n_t), desc(pm)) |> pull(pattern)

plot_df <- tiles |> left_join(pattern_df, by = 'mut_label') |>
  mutate(tissue = factor(tissue, levels = ct_tissue_order),
         mut_label = factor(mut_label, levels = order_df$mut_label),
         pattern = factor(pattern, levels = pattern_levels),
         bundle_cat = factor(if_else(n_bundles >= BUNDLE_CAP, paste0(BUNDLE_CAP, '+'),
                                     as.character(n_bundles)),
                             levels = c(as.character(seq_len(BUNDLE_CAP - 1)), paste0(BUNDLE_CAP, '+'))))
# called tiles with no usable duplex coverage cannot get a VAF; draw them with a
# neutral outline-only tile and report the count
cat('called tiles with NA read VAF (no cross-tissue row or DP 0):', sum(plot_df$status == 'called' & is.na(plot_df$read_vaf)), '\n')
cat('called tiles with read DP <= 5:', sum(plot_df$status == 'called' & !is.na(plot_df$dp) & plot_df$dp <= 5), '\n')
# marker y precomputed as a column (not length(ct_tissue_order) inside aes())
# so the saved rds has no closure over a script global and renders when
# readRDS()'d into figure2_composite_v3.R
type_df <- plot_df |> distinct(mut_label, pattern) |> left_join(type_lookup, by = 'mut_label') |>
  mutate(marker_y = length(ct_tissue_order) + 0.8)

panel_e_vaf <- ggplot(plot_df, aes(x = mut_label, y = tissue)) +
  geom_tile(data = filter(plot_df, status == 'grey'),  fill = 'grey80', colour = 'grey90') +
  geom_tile(data = filter(plot_df, status == 'white'), fill = 'white',  colour = 'grey90') +
  geom_tile(data = filter(plot_df, status == 'called'), aes(fill = read_vaf), colour = 'grey90') +
  scale_fill_viridis_c(option = 'plasma', limits = c(0, 1), na.value = 'grey50', name = 'Read VAF') +
  geom_point(data = type_df, aes(x = mut_label, y = marker_y, shape = type),
             size = 1.3, colour = 'black') +
  scale_shape_manual(values = c(SNV = 16, indel = 1), name = NULL) +  # indel open circle
  # panel (and so the y axis line) ends exactly at the top of the seed row (tiles
  # span +/-0.5); the SNV/indel markers sit just above it, outside the panel,
  # drawn via clip = 'off' into the plot margin
  scale_y_discrete(limits = rev, expand = expansion(add = c(0.6, 0.5))) +
  # the markers' y (4.8) would otherwise stretch the y scale/axis line, so the
  # panel range is pinned to the tile extent (0.4 to top of the seed row = 4.5)
  coord_cartesian(ylim = c(0.4, 4.5), expand = FALSE, clip = 'off') +
  guides(fill = guide_colourbar(direction = 'horizontal', title.position = 'left', title.vjust = 0.8, order = 1,
           theme = theme(legend.key.width = unit(1.5, 'in'), legend.key.height = unit(0.12, 'in'))),
         shape = guide_legend(order = 2)) +
  facet_grid(~ pattern, scales = 'free_x', space = 'free_x') +
  labs(x = if (keep_low_cov) 'Mutations shared across tissues (grey = absent, duplex coverage > 5; white = coverage \u2264 5)'
           else 'Mutations shared across tissues (duplex coverage > 5 in every tissue; grey = absent)',
       y = NULL) +
  theme_paper(base_size = AXIS_PT) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = AXIS_PT), axis.title.x = element_text(size = AXIS_PT),
        legend.position = 'bottom', legend.box = 'horizontal', legend.justification = 'right',
        legend.box.spacing = unit(2, 'pt'), legend.margin = margin(0, 12, 0, 0),
        legend.title = element_text(size = AXIS_PT), legend.text = element_text(size = AXIS_PT),
        plot.margin = margin(t = 14, r = 5.5, b = 5.5, l = 5.5),
        panel.grid = element_blank(), panel.spacing.x = unit(4, 'pt'),
        strip.background = element_blank(), strip.text = element_blank())

ggsave(snakemake@output$png, plot = panel_e_vaf, width = F_WIDTH, height = F_HEIGHT, dpi = 300)
saveRDS(panel_e_vaf, snakemake@output$rds)
plot_df |>
  transmute(mutation = as.character(mut_label), type = as.character(type_lookup$type[match(mut_label, type_lookup$mut_label)]),
            individual, tissue = as.character(tissue), status, n_bundles, n_rows_all_filters = n_rows_all,
            duplex_coverage, read_ac = ac, read_dp = dp, read_vaf, sample_id, qc_flagged_sample = qc_sample, pattern = as.character(pattern)) |>
  write_tsv(snakemake@output$tsv)

cat('columns:', n_distinct(plot_df$mut_label), '\n')
print(count(plot_df, status))
print(plot_df |> filter(status == 'called') |>
        count(type = type_lookup$type[match(mut_label, type_lookup$mut_label)], bundle_cat) |>
        pivot_wider(names_from = bundle_cat, values_from = n, values_fill = 0))
cat('called tiles with 0 PASS rows:\n')
print(plot_df |> filter(status == 'called', n_bundles == 0) |>
        count(tissue, qc_sample))
cat('called tiles with PASS rows 0 but any-filter rows >0:', sum(plot_df$status == 'called' & plot_df$n_bundles == 0 & plot_df$n_rows_all > 0, na.rm = TRUE), '\n')
cat('called tiles in QC-flagged sample:', sum(plot_df$status == 'called' & plot_df$qc_sample), '\n')
cat('candidates by individual/type:\n'); print(count(cand, individual, type))
