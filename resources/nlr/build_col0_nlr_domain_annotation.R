# Col-0 NLR class + domain annotation in genomic coordinates, for autoimmune_defense_nlr_gsea.Rmd.

# Sources (e14 pan-NLRome popgen, filtered to Col-0 = Ecotype "ATHALIANA"):
#   Atha_NLRome_GeneTable.txt : gene -> refined clade (Clade column)
#   nlr_aa_annotation.csv     : per clade majority-vote domain ranges (nbarc, lrr, tir, cc, cds) in codon-alignment
#                               columns of clades/<clade>/popgenome/<clade>.pal2nal.fas (built by
#                               ~/nlr_features/popgen/nlr_annotation.ipynb)
#   panl-nrlome-nlr-domains.tsv : per-protein InterProScan hits; used only for RPW8 (RNL), which the clade table lacks
# Joined on clade name. Alignment columns -> Col-0 residue (count of non-gap codons in that gene's aligned row) ->
# CDS nucleotides -> genome via the Araport11 .1 transcript CDS.

# The notebook looked up alignment columns for Pfam residue (start + 1) and (stop + 1); 1 is subtracted here to undo it.

# Class: TIR in clade -> TNL; else RPW8 in the gene's Pfam hits or a known RNL -> RNL; else CNL (cc_annotated records
# whether a CC was voted for the clade).

# Record of how the shipped files were built; needs the e14 pan-NLRome inputs (directory in env var NLR_POPGEN_DIR),
# not run by the workflow.
suppressPackageStartupMessages({ library(tidyverse); library(Biostrings) })

P   <- Sys.getenv('NLR_POPGEN_DIR', unset = NA); stopifnot(!is.na(P))
OUT <- 'output/reports/autoimmune_defense_nlr_gsea_data'
GTF <- 'data/Araport11_GTF_genes_transposons.current.gtf'
known_rnl <- c(AT1G33560 = 'ADR1', AT4G33300 = 'ADR1-L1', AT5G04720 = 'ADR1-L2',
               AT5G66900 = 'NRG1A', AT5G66910 = 'NRG1B')

col0 <- read_tsv(file.path(P, 'Atha_NLRome_GeneTable.txt'), show_col_types = FALSE) |>
  filter(Ecotype == 'ATHALIANA') |>
  transmute(aln_name = Gene, gene_id = str_match(Gene, '^ATHALIANA_(AT[1-5CM]G\\d{5})_\\d+$')[, 2],
            clade = Clade, hv_genetable = HV) |> distinct()   # AT3G25510 listed twice, identical
stopifnot(!anyNA(col0$gene_id), !anyDuplicated(col0$gene_id))

ann <- read_csv(file.path(P, 'nlr_aa_annotation.csv'), show_col_types = FALSE) |>
  dplyr::select(clade, start, end, domain) |> semi_join(col0, by = 'clade')
stopifnot(all(col0$clade %in% ann$clade))

pf <- read_tsv(file.path(P, 'panl-nrlome-nlr-domains.tsv'), col_names = FALSE, show_col_types = FALSE,
               col_types = cols(.default = 'c')) |>
  filter(str_starts(X1, '6909\\|')) |>
  transmute(gene_id = str_match(X1, '^6909\\|(AT[1-5]G\\d{5})\\.1$')[, 2], desc = X6) |> filter(!is.na(gene_id))
rpw8 <- unique(pf$gene_id[str_detect(pf$desc, 'RPW8')])

class_tab <- col0 |>
  left_join(ann |> group_by(clade) |> summarize(doms = list(unique(domain))), by = 'clade') |>
  mutate(has_tir = map_lgl(doms, ~ 'tir' %in% .x), cc_annotated = map_lgl(doms, ~ 'cc' %in% .x),
         rpw8 = gene_id %in% rpw8,
         nlr_class = case_when(has_tir ~ 'TNL', rpw8 | gene_id %in% names(known_rnl) ~ 'RNL', TRUE ~ 'CNL')) |>
  dplyr::select(gene_id, clade, nlr_class, has_tir, cc_annotated, rpw8, hv_genetable)

## Col-0 aligned rows: codon index (1-based alignment column) -> residue number
aln_row <- function(clade, name) {
  f <- file.path(P, 'clades', clade, 'popgenome', paste0(clade, '.pal2nal.fas'))
  s <- readDNAStringSet(f)
  stopifnot(name %in% names(s))
  x <- as.character(s[[name]])
  codons <- substring(x, seq(1, nchar(x), 3), seq(3, nchar(x), 3))
  list(res_at_col = cumsum(codons != "---"), gap = codons == "---", n_res = sum(codons != '---'), n_col = length(codons),
       prot = as.character(translate(DNAString(gsub('-', '', x)), if.fuzzy.codon = 'X')))
}

## Araport11 .1 CDS segments, in transcript order
gtf <- read_tsv(pipe(sprintf("grep -P '\\tCDS\\t' %s", GTF)), col_names = FALSE, show_col_types = FALSE,
                col_types = 'ccciicccc') |>
  transmute(chrom = X1, start = X4, end = X5, strand = X7,
            tx = str_match(X9, 'transcript_id "([^"]+)"')[, 2]) |>
  filter(tx %in% paste0(col0$gene_id, '.1'))
cds_map <- function(gene) {
  g <- gtf |> filter(tx == paste0(gene, '.1')) |> distinct()
  g <- if (g$strand[1] == '+') arrange(g, start) else arrange(g, desc(end))
  pos <- unlist(pmap(g, function(start, end, strand, ...) if (strand == '+') start:end else end:start))
  nt <- as.character(genome[[g$chrom[1]]][pos])
  if (g$strand[1] == '-') nt <- as.character(complement(DNAString(nt)))
  list(chrom = g$chrom[1], strand = g$strand[1], pos = pos,
       prot = as.character(translate(DNAString(nt), if.fuzzy.codon = 'X')))
}
genome <- readDNAStringSet('data/Athaliana_447_TAIR10.fa'); names(genome) <- sub(' .*', '', names(genome))

## pan-NLRome Col-0 residue -> Araport11 .1 residue. Identical proteins map 1:1; otherwise anchor on 8-mers that
## occur exactly once in both sequences (residues with no anchor stay NA).
res_map <- function(pan, ara, k = 8) {
  pan <- sub('\\*$', '', pan); ara <- sub('\\*$', '', ara)
  if (pan == ara) return(seq_len(nchar(pan)))
  m <- rep(NA_integer_, nchar(pan))
  pk <- substring(pan, 1:(nchar(pan) - k + 1), k:nchar(pan))
  ak <- substring(ara, 1:(nchar(ara) - k + 1), k:nchar(ara))
  ak_u <- ak[!ak %in% ak[duplicated(ak)]]; pk_dup <- pk[duplicated(pk)]
  for (i in which(pk %in% ak_u & !pk %in% pk_dup)) {
    j <- match(pk[i], ak); idx <- i:(i + k - 1); m[idx] <- ifelse(is.na(m[idx]), j:(j + k - 1), m[idx])
  }
  m
}
## residue range -> genomic BED intervals (split at introns)
res_to_bed <- function(cm, r1, r2) {
  nt <- cm$pos[pmax(1, 3 * (r1 - 1) + 1):pmin(length(cm$pos), 3 * r2)]
  nt <- sort(nt); brk <- cumsum(c(1, diff(nt) != 1))
  tibble(chrom = cm$chrom, start0 = as.integer(tapply(nt, brk, min)) - 1L, end = as.integer(tapply(nt, brk, max)))
}

checks <- list(); beds <- list()
for (i in seq_len(nrow(col0))) {
  g <- col0$gene_id[i]; cl <- col0$clade[i]
  ar <- aln_row(cl, col0$aln_name[i]); cm <- cds_map(g)
  rm_ <- res_map(ar$prot, cm$prot)
  checks[[g]] <- tibble(gene_id = g, aln_res = ar$n_res, cds_codons = length(cm$pos) / 3,
                        cds_col = ann$end[ann$clade == cl & ann$domain == 'cds'], aln_cols = ar$n_col,
                        protein_identical = sub('\\*$', '', ar$prot) == sub('\\*$', '', cm$prot),
                        frac_res_mapped = mean(!is.na(rm_)))
  d <- ann |> filter(clade == cl, domain != 'cds')
  for (j in seq_len(nrow(d))) {
    c1 <- d$start[j] - 1; c2 <- d$end[j] - 1             # undo the notebook's +1 residue offset
    c1 <- max(c1, 0); c2 <- max(c2, 0)
    r1 <- ar$res_at_col[c1 + 1] + ar$gap[c1 + 1]; r2 <- ar$res_at_col[c2 + 1]   # 0-based column -> residue (start rounds up past gaps)
    if (is.na(r1) || is.na(r2) || r2 < max(r1, 1)) next
    mapped <- rm_[max(r1, 1):r2]                      # pan residues -> Araport11 residues
    if (all(is.na(mapped))) next
    a1 <- min(mapped, na.rm = TRUE); a2 <- max(mapped, na.rm = TRUE)
    beds[[paste(g, j)]] <- res_to_bed(cm, a1, a2) |>
      mutate(gene_id = g, domain = d$domain[j], res_start = a1, res_end = a2, strand = cm$strand)
  }
}
checks <- bind_rows(checks)
message(sum(checks$protein_identical), '/', nrow(checks), ' pan-NLRome Col-0 proteins identical to Araport11 .1')
print(checks |> filter(!protein_identical))

## Gene models too different to carry domains across (<60% of pan-NLRome residues anchored): drop their domains
## (AT3G25510, AT4G09430, AT1G59620); class is kept.
low_map <- checks$gene_id[checks$frac_res_mapped < 0.6]
message('domains dropped for poorly mapped gene models: ', paste(low_map, collapse = ', '))
dom <- bind_rows(beds) |> filter(!gene_id %in% low_map) |>
  mutate(domain = recode(domain, nbarc = 'NB-ARC', lrr = 'LRR', tir = 'TIR', cc = 'CC')) |>
  left_join(class_tab |> dplyr::select(gene_id, nlr_class), by = 'gene_id') |>
  arrange(chrom, start0)
write_tsv(dom |> dplyr::select(chrom, start0, end, gene_id, domain, strand, nlr_class, res_start, res_end),
          file.path(OUT, 'col0_nlr_domains.bed'), col_names = FALSE)
write_tsv(class_tab |> left_join(checks, by = 'gene_id') |> mutate(domains_dropped = gene_id %in% low_map),
          file.path(OUT, 'col0_nlr_class.tsv'))
## Araport11 .1 CDS of every Col-0 NLR (coding vs intron/UTR for mutations outside domains)
write_tsv(gtf |> distinct() |> transmute(chrom, start0 = start - 1L, end, gene_id = sub('\\.1$', '', tx), strand) |>
            arrange(chrom, start0), file.path(OUT, 'col0_nlr_cds.bed'), col_names = FALSE)
print(count(class_tab, nlr_class)); print(count(distinct(dom, gene_id, domain), domain))
