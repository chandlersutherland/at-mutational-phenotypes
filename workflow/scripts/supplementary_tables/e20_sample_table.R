# Supplementary table: every sequenced e20 library/plant, with sequencing and DupCaller duplex statistics.
# Snakemake rule fig_table_s1 (workflow/rules/tables.smk).
# Sources
#   sample metadata      config/sample_file.csv
#   read pairs sequenced R1 records of each library's FASTQ (rule fastq_read_pairs)
#   library size         UMI-aware Picard MarkDuplicates (--DUPLEX_UMI) results/dupcaller/{seq_id}/{sid}.mkdp_metrics.dup.txt
#   DupCaller stats      v5 call-time PoN-masked run (final calls), results/dupcaller_v5_ponmask_own/{seq_id}/{sid}/{sid}_stats.txt
#                        (the call set the final figures are built on)
suppressMessages({library(tidyverse); library(openxlsx)})
out <- snakemake@output[['tsv']]
dupcaller_dir <- snakemake@params[['dupcaller_dir']]  # the strategy's DupCaller calls dir

# genome size for mean duplex depth (whole TAIR10 incl. organelles, matching DupCaller's whole-genome base count)
genome_bp <- sum(read_tsv(snakemake@input[['fai']], col_names = FALSE, show_col_types = FALSE)$X2)

samples <- read_csv('config/sample_file.csv', show_col_types = FALSE, col_types = cols(.default = 'c')) %>%
  mutate(across(everything(), str_trim))

# ---- read pairs sequenced ----
# one file per library (rule fastq_read_pairs: R1 records of the library's FASTQ), results/qc/read_pairs/{seq_id}/{sid}.txt
reads <- tibble(path = snakemake@input[['read_pairs']]) %>%
  transmute(seq_id = basename(dirname(path)), sample_id = str_remove(basename(path), '\\.txt$'),
            read_pairs = map_dbl(path, ~ as.numeric(readLines(.x, n = 1))))

# ---- Picard (UMI-aware) estimated library size ----
picard_size <- function(path) {
  if (!file.exists(path)) return(NA_real_)
  l <- readLines(path); i <- grep('^LIBRARY', l)
  v <- setNames(strsplit(l[i + 1], '\t')[[1]], strsplit(l[i], '\t')[[1]])
  as.numeric(v[['ESTIMATED_LIBRARY_SIZE']])
}

# ---- DupCaller stats ----
dup_keys <- c(read_families = 'Number of Read Families', pass_reads = 'Number of Pass-filter Reads',
              duplex_families = 'Number of Effective Read Families', dup_rate = 'Pass-filter Duplication Rate',
              efficiency = 'Efficiency', duplex_bp = 'SBS Base Coverage', indel_duplex_bp = 'Indel Base Coverage',
              sbs_fdr = 'Total SBS FDR', indel_fdr = 'Total Indel FDR')
dup_stats <- function(path) {
  if (!file.exists(path)) return(setNames(rep(NA_real_, length(dup_keys)), names(dup_keys)))
  s <- read_tsv(path, col_names = c('k', 'v'), show_col_types = FALSE, col_types = 'cc') %>%
    mutate(k = str_trim(k), v = suppressWarnings(as.numeric(str_trim(v))))
  v <- setNames(s$v, s$k)[dup_keys]
  setNames(unname(v), names(dup_keys))
}

# ---- labels ----
# sequencing batches numbered in run order
batch_ids <- sort(unique(samples$seq_id))
batch_label <- setNames(seq_along(batch_ids), batch_ids)
library_label <- c(Nanoseq = 'NanoSeq', Nanoseq_vCAS = 'NanoSeq (vCAS)', matched_normal = 'Standard WGS (matched normal)')
provider_label <- c(qb3 = 'QB3 Genomics (UC Berkeley)', novogene = 'Novogene')

tab <- samples %>%
  mutate(genotype = str_remove(genotype, ' 26$'),
         plant = sprintf('%s %s-%s', genotype, planting_id, plant_id),
         stats = sprintf('%s/%s/%s/%s_stats.txt', dupcaller_dir, seq_id, sample_id, sample_id),
         mkdp = sprintf('results/dupcaller/%s/%s.mkdp_metrics.dup.txt', seq_id, sample_id),
         is_normal = library_type == 'matched_normal') %>%
  left_join(reads, by = c('seq_id', 'sample_id')) %>%
  mutate(d = map(stats, dup_stats),
         library_size = if_else(is_normal, NA_real_, map_dbl(mkdp, picard_size))) %>%
  unnest_wider(d) %>%
  mutate(depth = duplex_bp / genome_bp,
         note = case_when(is_normal ~ 'Matched normal for pilot plant; not a duplex library',
                          seq_id == '20240809_Col_0_pilot' ~ 'Pilot (shallow sequencing); DupCaller error/coverage estimation not run',
                          sample_id == 'KVKCS005A' ~ 'Failed QC; excluded from analyses',
                          seq_id == '20250210_Col_0_calibration' ~ 'Same plant, DNA input titration series',
                          TRUE ~ '')) %>%
  arrange(seq_id != '20240809_Col_0_pilot', seq_id, sample_id) %>%
  transmute(
    `Library ID` = sample_id,
    `Plant ID` = plant,
    Genotype = genotype,
    Tissue = str_to_sentence(tissue),
    Photoperiod = recode(day_length, SD = 'Short day', LD = 'Long day'),
    `Light source` = recode(light, LED = 'LED', fluorescent = 'Fluorescent'),
    `Sequencing batch` = batch_label[seq_id],
    `Sequencing date` = as.character(as.Date(str_sub(seq_id, 1, 8), '%Y%m%d')),
    `Sequencing provider` = provider_label[seq_provider],
    `Library type` = library_label[library_type],
    `DNA input (fmol)` = if_else(is_normal, NA_real_, as.numeric(fmol_input)),
    `Read pairs sequenced` = read_pairs,
    `Estimated library size (unique molecules)` = library_size,
    `Pass-filter reads` = pass_reads,
    `Read families` = read_families,
    `Duplex read families` = duplex_families,
    `Duplicate rate` = round(dup_rate, 3),
    `Duplex efficiency` = round(efficiency, 4),
    `Duplex bases (SBS)` = round(duplex_bp),
    `Duplex bases (indel)` = round(indel_duplex_bp),
    `Mean duplex depth (x)` = round(depth, 1),
    `Estimated SBS FDR` = signif(sbs_fdr, 3),
    `Estimated indel FDR` = signif(indel_fdr, 3),
    Note = note)

stopifnot(!anyDuplicated(tab$`Library ID`), all(!is.na(tab$`Read pairs sequenced`)))
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
write_tsv(tab, out, na = '')

# ---- formatted xlsx with column descriptions ----
legend <- tribble(
  ~Column, ~Description,
  'Library ID', 'Sequencing library identifier.',
  'Plant ID', 'Individual plant (genotype planting-plant). Libraries sharing a Plant ID were made from the same plant.',
  'Genotype', 'Arabidopsis thaliana genotype (Col-0 background unless noted).',
  'Tissue', 'Tissue from which DNA was extracted.',
  'Photoperiod', 'Short day or long day growth conditions.',
  'Light source', 'Growth-chamber light source.',
  'Sequencing batch', 'Sequencing run, numbered in chronological order.',
  'Sequencing date', 'Date of sequencing run.',
  'Sequencing provider', 'Sequencing facility.',
  'Library type', 'Library preparation method.',
  'DNA input (fmol)', 'Amount of library loaded for amplification (fmol), quantified by qPCR.',
  'Read pairs sequenced', 'Read pairs in the library FASTQ files (R1 records).',
  'Estimated library size (unique molecules)', 'Picard MarkDuplicates (UMI-aware, --DUPLEX_UMI) estimate of unique molecules in the library.',
  'Pass-filter reads', 'Reads passing DupCaller alignment filters.',
  'Read families', 'DupCaller read families (reads sharing the same UMI and fragment ends).',
  'Duplex read families', 'Read families with reads from both strands that pass DupCaller family-size thresholds (DupCaller "effective read families").',
  'Duplicate rate', 'DupCaller pass-filter duplication rate (1 - read families / pass-filter reads).',
  'Duplex efficiency', 'DupCaller efficiency: duplex bases obtained per sequenced base.',
  'Duplex bases (SBS)', 'Genome positions callable for single-base substitutions, summed over duplex families (DupCaller SBS base coverage, whole genome incl. organelles).',
  'Duplex bases (indel)', 'As above for indels (DupCaller indel base coverage).',
  'Mean duplex depth (x)', sprintf('Duplex bases (SBS) / TAIR10 genome size (%s bp).', format(genome_bp, big.mark = ',')),
  'Estimated SBS FDR', 'DupCaller estimated false discovery rate for SBS calls (blank where not estimated).',
  'Estimated indel FDR', 'DupCaller estimated false discovery rate for indel calls (blank where not estimated).',
  'Note', 'Library-specific notes.')

wb <- createWorkbook()
addWorksheet(wb, 'Libraries')
writeData(wb, 'Libraries', tab, keepNA = FALSE, headerStyle = createStyle(textDecoration = 'bold', wrapText = TRUE, border = 'bottom'))
int_cols <- match(c('Read pairs sequenced', 'Estimated library size (unique molecules)', 'Pass-filter reads', 'Read families',
                    'Duplex read families', 'Duplex bases (SBS)', 'Duplex bases (indel)'), names(tab))
addStyle(wb, 'Libraries', createStyle(numFmt = '#,##0'), rows = 2:(nrow(tab) + 1), cols = int_cols, gridExpand = TRUE)
addStyle(wb, 'Libraries', createStyle(numFmt = '0.000'), rows = 2:(nrow(tab) + 1),
         cols = match(c('Duplicate rate'), names(tab)), gridExpand = TRUE)
addStyle(wb, 'Libraries', createStyle(numFmt = '0.0'), rows = 2:(nrow(tab) + 1),
         cols = match('Mean duplex depth (x)', names(tab)), gridExpand = TRUE)
setColWidths(wb, 'Libraries', cols = seq_along(tab), widths = 'auto')
freezePane(wb, 'Libraries', firstRow = TRUE, firstCol = TRUE)
addWorksheet(wb, 'Column descriptions')
writeData(wb, 'Column descriptions', legend, headerStyle = createStyle(textDecoration = 'bold'))
setColWidths(wb, 'Column descriptions', cols = 1:2, widths = c(42, 120))
saveWorkbook(wb, sub('\\.tsv$', '.xlsx', out), overwrite = TRUE)

message(nrow(tab), ' libraries (', n_distinct(tab$`Plant ID`), ' plants) written to ', out, ' and .xlsx')
