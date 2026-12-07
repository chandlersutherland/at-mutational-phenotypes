# Forge BSgenome.Athaliana.TAIR.TAIR10 (used by the ID83 / indel-context figure scripts) from the TAIR10 FASTA and
# install it into a workflow-local R library. Bioconductor has no TAIR10 BSgenome for current releases. IUPAC
# ambiguity codes (~470 bases) become N, since 2bit stores only A/C/G/T/N.
# Snakemake: input$fasta; output$pkg (installed package directory); params$lib (R library = its parent).
suppressMessages({library(Biostrings); library(rtracklayer); library(BSgenomeForge)})
lib <- snakemake@params$lib
dir.create(lib, recursive = TRUE, showWarnings = FALSE)

seqs <- readDNAStringSet(snakemake@input$fasta)
names(seqs) <- sub(' .*', '', names(seqs))  # 'Chr1 CHROMOSOME dumped from ADB...' -> 'Chr1'
stopifnot(identical(names(seqs), c(paste0('Chr', 1:5), 'ChrC', 'ChrM')))
seqs <- replaceAmbiguities(seqs)

work <- tempfile('bsgenome_'); dir.create(work)
twobit <- file.path(work, 'TAIR10.2bit')
export.2bit(seqs, twobit)
# The bioconda BSgenomeForge build ships its package template without the empty inst/extdata/ directory, so the
# forge stops when copying the 2bit file into it. Finish that one step here; any other error is re-raised.
pkg_dir <- file.path(work, 'BSgenome.Athaliana.TAIR.TAIR10')
forged <- tryCatch(forgeBSgenomeDataPkgFromTwobitFile(
  twobit, organism = 'Arabidopsis thaliana', provider = 'TAIR', genome = 'TAIR10',
  pkg_maintainer = 'at-mutational-phenotypes <noreply@example.org>', circ_seqs = c('ChrC', 'ChrM'), destdir = work),
  error = function(e) e)
if (inherits(forged, 'error')) {
  if (!grepl('file.copy(twobit_path, to)', conditionMessage(forged), fixed = TRUE) ||
      !file.exists(file.path(pkg_dir, 'DESCRIPTION'))) stop(forged)
  extdata <- file.path(pkg_dir, 'inst', 'extdata')
  dir.create(extdata, recursive = TRUE, showWarnings = FALSE)
  stopifnot(file.copy(twobit, file.path(extdata, 'single_sequences.2bit')))
}
install.packages(pkg_dir, lib = lib, repos = NULL, type = 'source')

suppressMessages(library(BSgenome.Athaliana.TAIR.TAIR10, lib.loc = lib))
g <- BSgenome.Athaliana.TAIR.TAIR10
stopifnot(all(seqlengths(g)[names(seqs)] == width(seqs)))
cat('installed BSgenome.Athaliana.TAIR.TAIR10:', length(seqnames(g)), 'sequences,', sum(seqlengths(g)), 'bp\n')
