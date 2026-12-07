# List of PASS somatic mutations in defense / immune-pathway genes, WT leaf SD + autoimmune lines.
# Call set: the strategy given by STRAT (uni-1D/+ calls in TAIR10 coordinates).
# Libraries: WT leaf SD = Col-0 26 short-day leaf KVKCS001A-G (plant col_0_1-8, 7 libs) + KVKCS002A/B/C;
#   autoimmune = dnd1 (003D-F), snc1-1 (003A-C + 004D, plant 6-2 sequenced twice), snc2-1d (003G-I), uni-1D/+ (002G-I).
# Gene sets (a gene can be in several; all memberships listed):
#   NLR            132 Col-0 NLRs (resources/nlr/all_NLR.bed; hv/non-hv) + class (TNL/CNL/RNL, col0_nlr_class.tsv)
#   PRR            curated pattern-recognition receptors + co-receptors / adaptors (list below)
#   PR gene        curated pathogenesis-related marker genes (list below)
#   GO terms       org.At.tair.db GOALL (propagated, any evidence): defense response GO:0006952, immune system process
#                  GO:0002376, systemic acquired resistance GO:0009627, response to salicylic acid GO:0009751,
#                  response to jasmonic acid GO:0009753, response to chitin GO:0010200, response to molecule of
#                  bacterial origin GO:0002237  (GO 'response to' terms stand in for immune-induced transcription)
# One row per distinct site x library x gene. n_molecules = PASS rows at the site in the full DupCaller VCF.
# Consequence on the representative isoform (rule gene_annotation: rep_tx_features.rds).
# Outputs (prefix PRE):
#   _list.tsv (full list), _gene_sets.tsv (gene_id, set), _counts.tsv (distinct sites per group x set), _counts.png/.pdf
# Snakemake rule fig_table_defense_sets.
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(readr); library(ggplot2)
  library(GenomicRanges); library(VariantAnnotation); library(GenomicFeatures); library(txdbmaker)
  library(Rsamtools); library(org.At.tair.db)
})
# env STRAT / PRE override (strategy figure pipeline); defaults = the v5hap run
STRAT <- Sys.getenv('STRAT', 'v5_ponown_hap_recurmask_uniqplant')
PRE <- Sys.getenv('PRE', 'output/reports/defense_pathway_mutations')
# annotation paths come from the rule (env vars, declared inputs)
GENES_BED <- Sys.getenv('GENES_BED', 'output/reports/go_enrichment_data/pc_genes_nuclear_sorted.bed')
FEATURES <- Sys.getenv('FEATURES', 'output/reports/mutated_genes_consequences_data/rep_tx_features.rds')
NLR_BED <- Sys.getenv('NLR_BED', 'resources/nlr/all_NLR.bed')
NLR_CLASS <- Sys.getenv('NLR_CLASS', 'resources/nlr/col0_nlr_class.tsv')
FASTA <- Sys.getenv('FASTA', 'data/Athaliana_447_TAIR10.fa')
AUTOIMMUNE <- c('dnd1', 'snc1-1', 'snc2-1d', 'uni-1D/+')
GROUPS <- c('WT leaf SD', AUTOIMMUNE)

meta <- read.csv('config/sample_file.csv', colClasses = 'character', check.names = FALSE) |>
  mutate(genotype = trimws(genotype))
wt_ids <- c(sprintf('KVKCS001%s', LETTERS[1:7]), 'KVKCS002A', 'KVKCS002B', 'KVKCS002C')
samples <- meta |>
  filter(sample_id %in% wt_ids | (genotype %in% AUTOIMMUNE & tissue == 'leaf' & grepl('^KVKCS00[234]', sample_id))) |>
  transmute(sample_id, plant = individual, group = ifelse(sample_id %in% wt_ids, 'WT leaf SD', genotype))
stopifnot(nrow(samples) == 23, setequal(unique(samples$group), GROUPS))

vcf_path <- function(sid, suf) {
  x <- Sys.glob(sprintf('results/dupcaller/*/%s/nuclear/%s/%s_%s', STRAT, sid, sid, suf)); stopifnot(length(x) == 1); x
}
read_rows <- function(f) {
  x <- data.table::fread(cmd = sprintf("awk -F'\\t' '!/^#/ && $7 == \"PASS\" {print $1\"\\t\"$2\"\\t\"$4\"\\t\"$5}' %s", f),
                         header = FALSE, col.names = c('chrom', 'pos', 'ref', 'alt'),
                         colClasses = c('character', 'integer', 'character', 'character'))
  # zero PASS rows -> fread returns a column-less NULL table
  if (ncol(x) == 0) return(tibble(chrom = character(), pos = integer(), ref = character(), alt = character()))
  as_tibble(x)
}
muts <- pmap_dfr(samples, function(sample_id, plant, group) {
  map_dfr(c(SNV = 'snv', indel = 'indel'), function(ty) {
    sites <- read_rows(vcf_path(sample_id, paste0(ty, '_pass.vcf'))) |> distinct()
    mol <- read_rows(vcf_path(sample_id, paste0(ty, '.vcf'))) |> dplyr::count(chrom, pos, ref, alt, name = 'n_molecules')
    sites |> left_join(mol, by = c('chrom', 'pos', 'ref', 'alt'))
  }, .id = 'type') |> mutate(sample_id = sample_id, plant = plant, group = group)
}) |> filter(chrom %in% paste0('Chr', 1:5)) |> mutate(end = pos + pmax(nchar(ref), 1L) - 1L)

## ---- gene sets ----
genes <- read_tsv(GENES_BED,
                  col_names = c('chrom', 'start0', 'end', 'gene_id', 'score', 'strand'), show_col_types = FALSE)
nlr <- read_tsv(NLR_BED, skip = 1,
                col_names = c('chrom', 'start', 'end', 'name', 'strand'), show_col_types = FALSE) |>
  mutate(gene_id = sub('_[01]$', '', name), hv = endsWith(name, '_1')) |>
  left_join(read_tsv(NLR_CLASS, show_col_types = FALSE) |>
              dplyr::select(gene_id, nlr_class), by = 'gene_id')
stopifnot(nrow(nlr) == 132)
PRR <- c(FLS2 = 'AT5G46330', EFR = 'AT5G20480', CERK1 = 'AT3G21630', LYK4 = 'AT2G23770', LYK5 = 'AT2G33580',
         LYM1 = 'AT1G21880', LYM3 = 'AT1G77630', PEPR1 = 'AT1G73080', PEPR2 = 'AT1G17750', RLP23 = 'AT2G32680',
         RLP30 = 'AT3G05360', RLP42 = 'AT3G25020', `ReMAX/RLP1` = 'AT1G07390', `LORE/SD1-29` = 'AT1G61380',
         `DORN1/LecRK-I.9` = 'AT5G60300', WAK1 = 'AT1G21250', MIK2 = 'AT4G08850', `XPS1` = 'AT5G59670',
         BAK1 = 'AT4G33430', BKK1 = 'AT2G13790', SOBIR1 = 'AT2G31880', BIK1 = 'AT2G39660', PBL1 = 'AT3G55450')
PR <- c(PR1 = 'AT2G14610', `PR2/BGL2` = 'AT3G57260', `PR3/CHI-B` = 'AT3G12500', `PR4/HEL` = 'AT3G04720',
        PR5 = 'AT1G75040', `PDF1.2a (PR12)` = 'AT5G44420', `PDF1.2b` = 'AT2G26020', `PDF1.2c` = 'AT5G44430')
GO <- c('defense response' = 'GO:0006952', 'immune system process' = 'GO:0002376',
        'systemic acquired resistance' = 'GO:0009627', 'response to salicylic acid' = 'GO:0009751',
        'response to jasmonic acid' = 'GO:0009753', 'response to chitin' = 'GO:0010200',
        'response to molecule of bacterial origin' = 'GO:0002237')
go_sets <- map(GO, function(id) suppressMessages(AnnotationDbi::select(org.At.tair.db, keys = id, columns = 'TAIR',
                                                                      keytype = 'GOALL'))$TAIR |> unique())
sets <- c(list(NLR = nlr$gene_id, PRR = unname(PRR), `PR gene` = unname(PR)), go_sets) |>
  map(~ intersect(.x, genes$gene_id))
stopifnot(length(sets$PRR) == length(PRR), length(sets$`PR gene`) == length(PR))
SET_LEVELS <- names(sets)
membership <- imap_dfr(sets, ~ tibble(gene_id = .x, set = .y))
write_tsv(membership, paste0(PRE, '_gene_sets.tsv'))  # read by defense_pathway_mutations_depth.py
sym <- suppressMessages(AnnotationDbi::select(org.At.tair.db, keys = unique(membership$gene_id),
                                              columns = 'SYMBOL', keytype = 'TAIR')) |>
  group_by(gene_id = TAIR) |> summarise(symbol = paste(unique(na.omit(SYMBOL))[seq_len(min(3, n_distinct(na.omit(SYMBOL))))], collapse = '/'))
curated <- c(setNames(names(PRR), PRR), setNames(names(PR), PR))

## ---- overlap ----
g_gr <- GRanges(genes$chrom, IRanges(genes$start0 + 1, genes$end), gene_id = genes$gene_id)
m_gr <- GRanges(muts$chrom, IRanges(muts$pos, muts$end))
h <- findOverlaps(m_gr, g_gr)
hits <- muts[queryHits(h), ] |> mutate(gene_id = g_gr$gene_id[subjectHits(h)]) |>
  filter(gene_id %in% membership$gene_id)

## ---- consequence on the representative isoform ----
feat <- readRDS(FEATURES)
txdb <- suppressWarnings(makeTxDbFromGRanges(feat))
fa <- FaFile(FASTA)
cds_by_g <- cdsBy(txdb, 'gene'); ex_by_g <- exonsBy(txdb, 'gene')
locate <- function(chrom, pos, end, gid) {
  r <- GRanges(chrom, IRanges(pos, end))
  if (gid %in% names(cds_by_g) && overlapsAny(r, cds_by_g[[gid]])) return('CDS')
  if (gid %in% names(ex_by_g) && overlapsAny(r, ex_by_g[[gid]])) return('UTR')
  'intron'
}
hits <- hits |> mutate(region = pmap_chr(list(chrom, pos, end, gene_id), locate))
snv_cds <- hits |> filter(type == 'SNV', region == 'CDS') |> distinct(chrom, pos, ref, alt, gene_id)
pc <- if (nrow(snv_cds)) {
  vr <- GRanges(snv_cds$chrom, IRanges(snv_cds$pos, width = 1))
  out <- predictCoding(vr, txdb, fa, DNAStringSet(snv_cds$alt))
  tibble(i = out$QUERYID, gene_id = out$GENEID, consequence = as.character(out$CONSEQUENCE),
         aa = paste0(as.character(out$REFAA), unlist(lapply(out$PROTEINLOC, `[`, 1)), as.character(out$VARAA))) |>
    filter(gene_id == snv_cds$gene_id[i]) |> distinct(i, .keep_all = TRUE) |>
    mutate(chrom = snv_cds$chrom[i], pos = snv_cds$pos[i], ref = snv_cds$ref[i], alt = snv_cds$alt[i]) |>
    dplyr::select(-i)
} else tibble()
hits <- hits |> left_join(pc, by = c('chrom', 'pos', 'ref', 'alt', 'gene_id')) |>
  mutate(consequence = case_when(
           region != 'CDS' ~ region,
           type == 'SNV' ~ recode(consequence, nonsynonymous = 'missense'),
           (nchar(alt) - nchar(ref)) %% 3 != 0 ~ 'frameshift',
           TRUE ~ 'inframe indel'),
         aa = ifelse(type == 'SNV' & region == 'CDS', aa, NA))

out <- hits |>
  left_join(membership |> mutate(set = factor(set, SET_LEVELS)) |> arrange(set) |>
              group_by(gene_id) |> summarise(sets = paste(set, collapse = '; '), .groups = 'drop'), by = 'gene_id') |>
  left_join(sym, by = 'gene_id') |>
  left_join(nlr |> transmute(gene_id, nlr_class, hvNLR = hv), by = 'gene_id') |>
  mutate(symbol = coalesce(ifelse(gene_id %in% names(curated), curated[gene_id], NA), na_if(symbol, '')),
         group = factor(group, GROUPS)) |>
  transmute(group, plant, sample_id, type, chrom, pos, ref, alt, n_molecules, gene_id, symbol, nlr_class, hvNLR,
            region, consequence, aa_change = aa, sets) |>
  arrange(group, plant, chrom, pos)
write_tsv(out, paste0(PRE, '_list.tsv'), na = '')

## ---- counts per group x set (distinct sites; a site in several sets counts in each) ----
counts <- out |> distinct(group, type, chrom, pos, ref, alt, gene_id) |>
  inner_join(membership, by = 'gene_id', relationship = 'many-to-many') |>
  distinct(group, type, chrom, pos, ref, alt, set) |>
  dplyr::count(group, set, type, name = 'n_sites') |>
  complete(group, set = SET_LEVELS, type = c('SNV', 'indel'), fill = list(n_sites = 0L)) |>
  mutate(set = factor(set, SET_LEVELS), type = factor(type, c('SNV', 'indel')))
write_tsv(counts, paste0(PRE, '_counts.tsv'))

source('workflow/scripts/figure_generation/palette.R')
gcols <- c('WT leaf SD' = repair_genotype_colors[['Col-0 26']], genotype_colors[AUTOIMMUNE])
p <- ggplot(counts, aes(group, n_sites, fill = group)) +
  geom_col(width = 0.7) + geom_text(aes(label = n_sites), vjust = -0.3, size = 2.8) +
  facet_grid(type ~ set, labeller = labeller(set = label_wrap_gen(14))) +
  scale_fill_manual(values = gcols, guide = 'none') +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = 'Distinct mutated sites', title = sprintf('Defense / immune-pathway gene mutations (%s)', STRAT)) +
  theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1, face = 'italic'))
ggsave(paste0(PRE, '_counts.png'), p, width = 12, height = 4.5, dpi = 300)
ggsave(paste0(PRE, '_counts.pdf'), p, width = 12, height = 4.5)

cat('libraries:', nrow(samples), '| rows:', nrow(out), '| distinct sites:',
    nrow(distinct(out, group, chrom, pos, ref, alt)), '\n')
cat('set sizes:', paste(names(sets), lengths(sets), sep = '=', collapse = ', '), '\n')
print(dplyr::count(out, group, type))
