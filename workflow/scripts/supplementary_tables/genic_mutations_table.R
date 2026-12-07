# Supplementary Table 2: every PASS somatic mutation inside an Araport11 protein-coding gene, all 43 libraries,
# final strategy (uni-1D/+ calls in TAIR10 coordinates). One row per library x site x gene, with the predicted
# effect on the gene's representative isoform, plus NLR class and defense / immune gene-set columns.
# Snakemake rule fig_table_s2.
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(readr); library(openxlsx)
  library(GenomicRanges); library(VariantAnnotation); library(GenomicFeatures); library(txdbmaker)
  library(Rsamtools); library(Biostrings)
})
STRAT <- 'v5_ponown_hap_recurmask_uniqplant'
smk <- exists('snakemake')
calls <- function(suf) {
  if (smk) return(unlist(snakemake@input[[suf]]))
  Sys.glob(sprintf('results/dupcaller/*/%s/nuclear/KVKCS*/KVKCS*_%s.vcf', STRAT, suf))
}
inp <- function(name, default) if (smk) snakemake@input[[name]] else default
SAMPLES <- inp('samples', 'output/supplementary_tables/supp_table_e20_samples.tsv')
GENES <- inp('genes_bed', 'output/reports/go_enrichment_data/pc_genes_nuclear_sorted.bed')
FEATURES <- inp('features', 'output/reports/mutated_genes_consequences_data/rep_tx_features.rds')
FASTA <- inp('fasta', 'data/Athaliana_447_TAIR10.fa')
GENE_SETS <- inp('gene_sets', 'output/reports/defense_pathway_mutations_gene_sets.tsv')
NLR_BED <- inp('nlr_bed', 'resources/nlr/all_NLR.bed')
NLR_CLASS <- inp('nlr_class', 'output/reports/autoimmune_defense_nlr_gsea_data/col0_nlr_class.tsv')
OUT <- if (smk) snakemake@output[['tsv']] else 'output/supplementary_tables/supp_table_2_genic_mutations.tsv'
OUT_XLSX <- if (smk) snakemake@output[['xlsx']] else sub('\\.tsv$', '.xlsx', OUT)

GENO <- c('Col-0', 'atm', 'csa', 'msh2', 'dnd1', 'snc1-1', 'snc2-1d', 'uni-1D/+')
EFFECTS <- c('Nonsense', 'Frameshift', 'Start-lost', 'Stop-lost', 'Missense', 'In-frame indel', 'Silent',
             'Splice site', "5' UTR", "3' UTR", 'Intronic')
SET_LEVELS <- c('NLR', 'PRR', 'PR gene', 'defense response', 'immune system process', 'systemic acquired resistance',
                'response to salicylic acid', 'response to jasmonic acid', 'response to chitin',
                'response to molecule of bacterial origin')

## ---- calls ----
read_rows <- function(f) {
  x <- data.table::fread(cmd = sprintf("awk -F'\\t' '!/^#/ && $7 == \"PASS\" {print $1\"\\t\"$2\"\\t\"$4\"\\t\"$5}' %s", f),
                         header = FALSE, col.names = c('chrom', 'pos', 'ref', 'alt'),
                         colClasses = c('character', 'integer', 'character', 'character'))
  as_tibble(x)
}
sid_of <- function(paths) basename(dirname(paths))
files <- map(c(snv_pass = 'snv_pass', snv = 'snv', indel_pass = 'indel_pass', indel = 'indel'),
             ~ setNames(calls(.x), sid_of(calls(.x))))
ids <- names(files$snv_pass)
stopifnot(length(ids) == 43, !anyDuplicated(ids), all(map_lgl(files, ~ setequal(names(.x), ids))))
lib_meta <- read_tsv(SAMPLES, col_types = cols(.default = 'c')) |>
  transmute(sample_id = `Library ID`, plant = `Plant ID`, genotype = Genotype, tissue = Tissue,
            photoperiod = Photoperiod)
stopifnot(all(ids %in% lib_meta$sample_id))
muts <- map_dfr(ids, function(s) {
  map_dfr(c(SNV = 'snv', indel = 'indel'), function(ty) {
    sites <- read_rows(files[[paste0(ty, '_pass')]][[s]]) |> distinct()
    mol <- read_rows(files[[ty]][[s]]) |> dplyr::count(chrom, pos, ref, alt, name = 'n_molecules')
    sites |> left_join(mol, by = c('chrom', 'pos', 'ref', 'alt'))
  }, .id = 'type') |> mutate(sample_id = s)
}) |> filter(chrom %in% paste0('Chr', 1:5)) |>
  mutate(end = pos + pmax(nchar(ref), 1L) - 1L) |>
  left_join(lib_meta, by = 'sample_id')
stopifnot(!anyNA(muts$n_molecules), all(muts$genotype %in% GENO))

## ---- genic overlap (whole protein-coding gene span, incl. indel anchor base) ----
genes <- read_tsv(GENES, col_names = c('chrom', 'start0', 'end', 'gene_id', 'score', 'strand'), show_col_types = FALSE)
g_gr <- GRanges(genes$chrom, IRanges(genes$start0 + 1, genes$end), gene_id = genes$gene_id)
h <- findOverlaps(GRanges(muts$chrom, IRanges(muts$pos, muts$end)), g_gr)
genic <- muts[queryHits(h), ] |> mutate(gene_id = g_gr$gene_id[subjectHits(h)])

## ---- region on the representative isoform: CDS > splice site (first / last 2 intronic bp) > UTR > intron ----
feat <- readRDS(FEATURES)
txdb <- suppressWarnings(makeTxDbFromGRanges(feat))
fa <- FaFile(FASTA)
tx2g <- AnnotationDbi::select(txdb, keys = AnnotationDbi::keys(txdb, 'TXID'), columns = c('TXID', 'GENEID'),
                              keytype = 'TXID')
stopifnot(!anyDuplicated(tx2g$GENEID), all(genic$gene_id %in% tx2g$GENEID))
flat_by_gene <- function(grl) { x <- unlist(grl); x$gene_id <- names(x); names(x) <- NULL; x }
cds_g <- flat_by_gene(cdsBy(txdb, 'gene'))
exon_g <- flat_by_gene(exonsBy(txdb, 'gene'))
introns <- intronsByTranscript(txdb)
intr_g <- unlist(introns)
intr_g$gene_id <- tx2g$GENEID[match(as.integer(rep(names(introns), lengths(introns))), tx2g$TXID)]
names(intr_g) <- NULL
splice_g <- c(resize(intr_g, pmin(2L, width(intr_g)), fix = 'start'), resize(intr_g, pmin(2L, width(intr_g)), fix = 'end'))
in_class <- function(cls_gr) {  # mutation span overlaps this class within its own gene
  ov <- findOverlaps(GRanges(genic$chrom, IRanges(genic$pos, genic$end)), cls_gr)
  hit <- queryHits(ov)[genic$gene_id[queryHits(ov)] == cls_gr$gene_id[subjectHits(ov)]]
  seq_len(nrow(genic)) %in% hit
}
cds_rng <- as_tibble(cds_g) |> group_by(gene_id) |>
  summarise(cds_start = min(start), cds_end = max(end), strand = as.character(strand[1]))
genic <- genic |>
  mutate(in_cds = in_class(cds_g), in_splice = in_class(splice_g), in_exon = in_class(exon_g)) |>
  left_join(cds_rng, by = 'gene_id') |>
  mutate(region = case_when(in_cds ~ 'CDS', in_splice ~ 'Splice site', in_exon ~ 'UTR', TRUE ~ 'Intron'))

## ---- coding consequence ----
snv_cds <- genic |> filter(type == 'SNV', region == 'CDS') |> distinct(chrom, pos, ref, alt, gene_id)
pc <- predictCoding(GRanges(snv_cds$chrom, IRanges(snv_cds$pos, width = 1)), txdb, fa, DNAStringSet(snv_cds$alt))
pc_tab <- tibble(i = pc$QUERYID, gene_id = pc$GENEID, csq = as.character(pc$CONSEQUENCE),
                 refaa = as.character(pc$REFAA), varaa = as.character(pc$VARAA),
                 aapos = vapply(pc$PROTEINLOC, `[`, integer(1), 1)) |>
  filter(gene_id == snv_cds$gene_id[i]) |> distinct(i, .keep_all = TRUE) |>
  mutate(chrom = snv_cds$chrom[i], pos = snv_cds$pos[i], ref = snv_cds$ref[i], alt = snv_cds$alt[i]) |>
  dplyr::select(-i)
stopifnot(nrow(pc_tab) == nrow(snv_cds))
genic <- genic |> left_join(pc_tab, by = c('chrom', 'pos', 'ref', 'alt', 'gene_id')) |>
  mutate(effect = case_when(
           region == 'Splice site' ~ 'Splice site',
           region == 'Intron' ~ 'Intronic',
           region == 'UTR' & ((strand == '+' & pos < cds_start) | (strand == '-' & pos > cds_end)) ~ "5' UTR",
           region == 'UTR' ~ "3' UTR",
           type == 'indel' & abs(nchar(alt) - nchar(ref)) %% 3 != 0 ~ 'Frameshift',
           type == 'indel' ~ 'In-frame indel',
           csq == 'synonymous' ~ 'Silent',
           csq == 'nonsense' ~ 'Nonsense',
           csq == 'nonsynonymous' & refaa == '*' ~ 'Stop-lost',
           csq == 'nonsynonymous' & aapos == 1 & refaa == 'M' ~ 'Start-lost',
           csq == 'nonsynonymous' ~ 'Missense',
           TRUE ~ NA_character_),
         aa_change = ifelse(type == 'SNV' & region == 'CDS', paste0(refaa, aapos, varaa), NA))
stopifnot(!anyNA(genic$effect))

## ---- gene annotation: symbol, NLR class, defense / immune sets ----
sym <- suppressMessages(AnnotationDbi::select(org.At.tair.db::org.At.tair.db, keys = unique(genic$gene_id),
                                              columns = 'SYMBOL', keytype = 'TAIR')) |>
  group_by(gene_id = TAIR) |>
  summarise(symbol = paste(head(unique(na.omit(SYMBOL)), 3), collapse = '/'), .groups = 'drop')
nlr <- read_tsv(NLR_BED, skip = 1, col_names = c('chrom', 'start', 'end', 'name', 'strand'), show_col_types = FALSE) |>
  transmute(gene_id = sub('_[01]$', '', name), hv = endsWith(name, '_1')) |>
  left_join(read_tsv(NLR_CLASS, show_col_types = FALSE) |> dplyr::select(gene_id, nlr_class), by = 'gene_id') |>
  transmute(gene_id, nlr = paste0(nlr_class, ifelse(hv, ' (hvNLR)', '')))
stopifnot(nrow(nlr) == 132)
sets <- read_tsv(GENE_SETS, show_col_types = FALSE)
stopifnot(all(sets$set %in% SET_LEVELS))
sets <- sets |> mutate(set = factor(set, SET_LEVELS)) |> arrange(set) |>
  group_by(gene_id) |> summarise(sets = paste(set, collapse = '; '), .groups = 'drop')

mut_label <- function(type, ref, alt) case_when(
  type == 'SNV' ~ paste0(ref, '>', alt),
  nchar(ref) > nchar(alt) ~ paste0('del ', substring(ref, 2)),
  TRUE ~ paste0('ins ', substring(alt, 2)))
tab <- genic |> left_join(sym, by = 'gene_id') |> left_join(nlr, by = 'gene_id') |> left_join(sets, by = 'gene_id') |>
  mutate(genotype = factor(genotype, GENO), effect = factor(effect, EFFECTS),
         cls = case_when(type == 'SNV' ~ 'SNV', nchar(ref) > nchar(alt) ~ 'Deletion', TRUE ~ 'Insertion'),
         region = recode(region, CDS = 'Coding sequence')) |>
  arrange(genotype, plant, sample_id, chrom, pos) |>
  transmute(Genotype = genotype, `Plant ID` = plant, `Library ID` = sample_id, Tissue = tissue,
            Photoperiod = photoperiod, `Gene (AGI)` = gene_id, `Gene symbol` = replace_na(symbol, ''),
            Chromosome = chrom, `Position (TAIR10)` = pos, `Reference allele` = ref, `Alternate allele` = alt,
            Mutation = mut_label(type, ref, alt), `Mutation type` = cls, `Gene region` = region,
            `Predicted effect` = effect, `Amino acid change` = replace_na(aa_change, ''),
            `NLR class` = replace_na(nlr, ''), `Defense / immune category` = replace_na(sets, ''),
            `Duplex molecules` = n_molecules)
write_tsv(tab, OUT, na = '')

legend <- tribble(
  ~Column, ~Description,
  'Genotype', 'Arabidopsis thaliana genotype (all libraries in Supplementary Table 1 with final calls).',
  'Plant ID', 'Individual plant, as in Supplementary Table 1.',
  'Library ID', 'Sequencing library in which the mutation was called (Supplementary Table 1).',
  'Tissue', 'Tissue of the library.',
  'Photoperiod', 'Growth photoperiod of the plant.',
  'Gene (AGI)', 'Araport11 protein-coding gene whose span (UTRs + introns + exons) contains the mutation. A mutation overlapping two genes is listed once per gene.',
  'Gene symbol', 'TAIR gene symbol(s) (org.At.tair.db, up to 3); blank if none.',
  'Chromosome', 'TAIR10 chromosome.',
  'Position (TAIR10)', 'VCF position (1-based). For indels, the base before the inserted / deleted sequence (VCF anchor base).',
  'Reference allele', 'TAIR10 reference allele (VCF REF).',
  'Alternate allele', 'Mutant allele (VCF ALT).',
  'Mutation', 'SNV as reference>alternate base; indels as del / ins followed by the deleted / inserted sequence.',
  'Mutation type', 'SNV, Insertion or Deletion.',
  'Gene region', 'Location on the representative Araport11 isoform (lowest-numbered mRNA with a CDS), in priority order: Coding sequence, Splice site (first or last 2 bp of an intron), UTR, Intron. The indel span includes the VCF anchor base.',
  'Predicted effect', paste('Predicted effect on the representative isoform. Coding SNVs (VariantAnnotation predictCoding): Nonsense (new stop codon),',
                            'Missense (amino-acid change), Silent (synonymous), Start-lost (start Met changed), Stop-lost (stop codon changed to a sense codon).',
                            'Coding indels: Frameshift (length not a multiple of 3) or In-frame indel. Non-coding: Splice site, 5\' UTR, 3\' UTR, Intronic.'),
  'Amino acid change', 'Reference amino acid, protein position, mutant amino acid (* = stop) for coding SNVs.',
  'NLR class', 'For the 132 Col-0 NLR genes: TNL / CNL / RNL; (hvNLR) = highly variable NLR.',
  'Defense / immune category', paste('Defense / immune gene sets the gene belongs to (blank if none): NLR (132 Col-0 NLRs); PRR (curated pattern-recognition receptors and co-receptors);',
                                     'PR gene (curated pathogenesis-related genes); GO biological-process terms incl. descendants (org.At.tair.db):',
                                     'defense response GO:0006952, immune system process GO:0002376, systemic acquired resistance GO:0009627,',
                                     'response to salicylic acid GO:0009751, response to jasmonic acid GO:0009753, response to chitin GO:0010200,',
                                     'response to molecule of bacterial origin GO:0002237.'),
  'Duplex molecules', 'Number of independent duplex molecules supporting the mutation in that library.')
stopifnot(identical(legend$Column, names(tab)))

wb <- createWorkbook()
addWorksheet(wb, 'Mutations')
writeData(wb, 'Mutations', tab, keepNA = FALSE, headerStyle = createStyle(textDecoration = 'bold', wrapText = TRUE, border = 'bottom'))
addStyle(wb, 'Mutations', createStyle(numFmt = '#,##0'), rows = 2:(nrow(tab) + 1),
         cols = match('Position (TAIR10)', names(tab)), gridExpand = TRUE)
addStyle(wb, 'Mutations', createStyle(textDecoration = 'italic'), rows = 2:(nrow(tab) + 1),
         cols = match(c('Genotype', 'Gene symbol'), names(tab)), gridExpand = TRUE, stack = TRUE)
setColWidths(wb, 'Mutations', cols = seq_along(tab), widths = 'auto')
freezePane(wb, 'Mutations', firstRow = TRUE)
addWorksheet(wb, 'Column descriptions')
writeData(wb, 'Column descriptions', legend, headerStyle = createStyle(textDecoration = 'bold'))
setColWidths(wb, 'Column descriptions', cols = 1:2, widths = c(28, 140))
saveWorkbook(wb, OUT_XLSX, overwrite = TRUE)
message(nrow(tab), ' rows (', n_distinct(tab$`Gene (AGI)`), ' genes, ', n_distinct(tab$`Library ID`), ' libraries) written to ',
        OUT, ' and .xlsx')
