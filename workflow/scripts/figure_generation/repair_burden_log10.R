suppressMessages({
  library(tidyverse)
  library(ggsignif)
})

source(file.path(snakemake@scriptdir, 'palette.R'))

# Figure 4A/C alternative: nuclear SNV or indel burden for WT/atm/csa1/msh2
# on one log10 y axis, instead of splitting msh2 (~25x) into its own panel
# (repair_nuclear_burden.R A/B). Same inputs, styling and per-plant
# pointrange + median crossbar; brackets/labels come from that script's
# quasi-Poisson vs-WT stats table, not recomputed here.
# params$type = 'SNV' (default; Fig 4A/B) or 'Indel' (Fig 4C/D).
# Inputs: $burden (DupCaller *_sbs_burden.txt or *_indel_burden.txt),
# $sample_meta, $stats_tsv, optional $burden_other (other type's burden files ->
# shared y range across B/C). Outputs: $rds, $png, $pdf.
AXIS_PT <- 10
MIN_PT  <- 10

control   <- 'Col-0 26'
mutants   <- c('atm', 'csa', 'msh2')
genotypes <- c(control, mutants)

mut_type <- if (is.null(snakemake@params$type)) 'SNV' else snakemake@params$type
other_type <- if (mut_type == 'SNV') 'Indel' else 'SNV'
burden_cols <- function(type) switch(type,
  SNV   = c(burden = 'Uncorrected burden', lower = 'Uncorrected burden 95% lower',
            upper = 'Uncorrected burden 95% upper', n = 'Uncorrected mutation number'),
  Indel = c(burden = 'Indel burden', lower = 'Indel burden 95% lower',
            upper = 'Indel burden 95% upper', n = 'Indel number'))
source(file.path(snakemake@scriptdir, 'repair_pool_helpers.R'))
y_lab <- switch(mut_type,
  SNV   = expression('SNVs per bp (x10' ^ -8 * ', log scale)'),
  Indel = expression('Indels per bp (x10' ^ -8 * ', log scale)'))

genotype_labels <- c('Col-0 26' = '"WT"', 'atm' = 'italic("atm")',
                     'csa' = 'italic("csa1")', 'msh2' = 'italic("msh2")')

sample_meta <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) %>%
  mutate(genotype = str_trim(genotype)) %>%
  select(sample_id, genotype)

read_kv_wide <- function(path) {
  kv <- read_tsv(path, col_names = c('key', 'value'), show_col_types = FALSE)
  as_tibble(setNames(as.list(kv$value), kv$key)) %>%
    mutate(sample_id = basename(dirname(path)))
}

load_burden <- function(paths, type) {
  cols <- burden_cols(type)
  map_dfr(paths, read_kv_wide) %>%
    left_join(sample_meta, by = 'sample_id') %>%
    transmute(sample_id,
              genotype = factor(genotype, levels = genotypes),
              burden = as.numeric(.data[[cols[['burden']]]]),
              n_mut  = as.numeric(.data[[cols[['n']]]]),
              duplex_bases = as.numeric(`Duplex coverage`)) %>%  # exposure = duplex coverage
    # one point per plant: col_0_1-8's libraries pooled
    pool_plants(snakemake@input$sample_meta) %>%
    mutate(across(c(burden, lower, upper), ~ .x * 1e8))
}

stats_all <- read_tsv(snakemake@input$stats_tsv, show_col_types = FALSE)
load_sig <- function(type) {
  stats_all %>%
    # the indel csa1-vs-WT 'ns' bracket is shown (labelled 'ns, <fold change>x');
    # other non-significant comparisons stay hidden
    filter(type == !!type, sig != 'ns') %>%  # no bracket for non-significant comparisons
    mutate(span  = match(genotype, genotypes) - 1,
           label = fc_label(rate_ratio, sig)) %>%  # standard '<FC>x, <stars>' (palette.R)
    arrange(span)
}

# geom_signif's y_position is in transformed (log10) units under scale_y_log10.
# each bracket sits GAP_LOG10
# above the highest CI among the genotypes it spans (WT .. that genotype), and at least STEP_LOG10 above the
# previous bracket (span order).
STEP_LOG10  <- 0.30
GAP_LOG10   <- 0.15
LABEL_LOG10 <- 0.13
bracket_y <- function(df, sig) {
  y <- numeric(nrow(sig)); prev <- -Inf
  for (i in seq_len(nrow(sig))) {
    spanned <- genotypes[seq_len(sig$span[i] + 1)]
    y[i] <- max(log10(max(df$upper[df$genotype %in% spanned])) + GAP_LOG10, prev + STEP_LOG10)
    prev <- y[i]
  }
  y
}
y_range <- function(df, sig) c(min(df$lower) / 1.3,
                               10^(max(c(log10(max(df$upper)), bracket_y(df, sig))) + LABEL_LOG10))

snv_df  <- load_burden(snakemake@input$burden, mut_type)
stopifnot(!any(is.na(snv_df$genotype)), all(snv_df$lower > 0))
sig_tbl <- load_sig(mut_type)
y_pos   <- bracket_y(snv_df, sig_tbl)
y_lims  <- y_range(snv_df, sig_tbl)
# shared y range with the other burden panel (B/C): optional
# input $burden_other = the other mutation type's burden files
if (!is.null(snakemake@input$burden_other) && length(snakemake@input$burden_other) > 0) {
  other_df <- load_burden(snakemake@input$burden_other, other_type)
  o_lims <- y_range(other_df, load_sig(other_type))
  y_lims <- c(min(y_lims[1], o_lims[1]), max(y_lims[2], o_lims[2]))
}
y_min <- y_lims[1]; y_max <- y_lims[2]

# no median crossbar; fixed, evenly spaced offsets per plant (as Figure 1)
snv_df <- snv_df %>% group_by(genotype) %>%
  mutate(x_pos = match(as.character(genotype), genotypes) +
           (rank(sample_id, ties.method = 'first') - (n() + 1) / 2) * 0.15) %>% ungroup()
p <- ggplot(snv_df, aes(x = genotype, y = burden, color = genotype)) +
  geom_pointrange(aes(x = x_pos, ymin = lower, ymax = upper))
if (nrow(sig_tbl) > 0) {
  p <- p + geom_signif(comparisons = map(sig_tbl$genotype, ~ c(control, .x)),
                       annotations = sig_tbl$label, y_position = y_pos,
                       color = 'black', tip_length = 0.01, vjust = -0.3,
                       textsize = MIN_PT / .pt)
}
p <- p +
  theme_paper(base_size = AXIS_PT) +
  scale_color_manual(values = repair_genotype_colors[genotypes]) +
  scale_x_discrete(limits = genotypes, labels = parse(text = genotype_labels[genotypes])) +
  scale_y_log10(limits = c(y_min, y_max),
                breaks = c(0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100),
                labels = scales::label_number(drop0trailing = TRUE),
                expand = expansion(mult = c(0.02, 0.02))) +
  annotation_logticks(sides = 'l', outside = TRUE, short = unit(0.05, 'cm'),
                      mid = unit(0.08, 'cm'), long = unit(0.12, 'cm')) +
  coord_cartesian(clip = 'off') +
  xlab(NULL) +
  ylab(y_lab) +
  theme(
    legend.position = 'none',
    axis.title      = element_text(size = AXIS_PT),
    axis.text       = element_text(size = AXIS_PT)
  )

saveRDS(p, snakemake@output$rds)
ggsave(snakemake@output$png, p, width = 3.0, height = 3.4, dpi = 300)
ggsave(snakemake@output$pdf, p, width = 3.0, height = 3.4)
