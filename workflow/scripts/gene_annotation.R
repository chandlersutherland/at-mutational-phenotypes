# Protein-coding gene annotation from Araport11 (Table S2 and the defense gene sets): rule gene_annotation.
#   genes_bed  every protein-coding gene (a gene with a CDS) on Chr1-5: its GTF 'gene' row as BED6 (0-based, score '.'),
#              sorted by chrom, start, end, gene_id
#   features   exon / CDS / transcript GRanges of each gene's representative isoform (lowest .N transcript with a CDS),
#              for VariantAnnotation::predictCoding (makeTxDbFromGRanges in genic_mutations_table.R)
# Inputs: $gtf, $fai.
suppressPackageStartupMessages({ library(rtracklayer); library(GenomicRanges); library(dplyr); library(readr) })
chroms <- paste0('Chr', 1:5)

# 7 lines (all AT5G07230 .1 features) carry GFF3-style attributes containing a tab; rewrite them as GTF
gl <- readLines(snakemake@input$gtf)
bad <- lengths(strsplit(gl, '\t')) != 9
fix <- vapply(strsplit(gl[bad], '\t'), function(f) {
  g <- regmatches(f[9], regexpr('AT[1-5CM]G[0-9]{5}', f[9]))
  paste(c(f[1:8], sprintf('transcript_id "%s.1"; gene_id "%s";', g, g)), collapse = '\t')
}, '')
stopifnot(sum(bad) == 7, all(grepl('AT5G07230', fix)))
gl[bad] <- fix
tmp <- tempfile(fileext = '.gtf'); writeLines(gl, tmp)
gtf <- import(tmp, format = 'gtf')
gtf <- gtf[as.character(seqnames(gtf)) %in% chroms]

# ---- protein-coding gene spans --------------------------------------------------------------------------------------
pc <- unique(gtf$gene_id[gtf$type == 'CDS'])
g <- gtf[gtf$type == 'gene' & gtf$gene_id %in% pc]
bed <- tibble(chrom = as.character(seqnames(g)), start0 = start(g) - 1L, end = end(g), gene_id = g$gene_id,
              score = '.', strand = as.character(strand(g))) |>
  arrange(chrom, start0, end, gene_id)
write_tsv(bed, snakemake@output$genes_bed, col_names = FALSE)

# ---- representative isoform features --------------------------------------------------------------------------------
rep_tx <- tibble(transcript_id = unique(gtf$transcript_id[gtf$type == 'CDS'])) |>
  mutate(gene_id = sub('\\.[0-9]+$', '', transcript_id), iso = as.integer(sub('^.*\\.', '', transcript_id))) |>
  group_by(gene_id) |> slice_min(iso, n = 1, with_ties = FALSE) |> ungroup()
f <- gtf[gtf$type %in% c('exon', 'CDS', 'mRNA') & gtf$transcript_id %in% rep_tx$transcript_id]
f$type <- factor(ifelse(as.character(f$type) == 'mRNA', 'transcript', as.character(f$type)))
seqlevels(f) <- chroms
fai <- read.delim(snakemake@input$fai, header = FALSE)
seqlengths(f) <- fai$V2[match(chroms, fai$V1)]
saveRDS(f, snakemake@output$features)
message(nrow(bed), ' protein-coding genes; ', nrow(rep_tx), ' representative transcripts')
