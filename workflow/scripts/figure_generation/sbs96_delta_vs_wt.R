suppressMessages({
  library(tidyverse)
})
library(ggh4x)

source(file.path(snakemake@scriptdir, 'palette.R'))  # sub_colors, sub_colors_dark, repair_genotype_colors, theme_paper
source(file.path(snakemake@scriptdir, 'strip_lines.R'))  # GeomColLine / GeomRowLine strip-line facets

# Figure 4E / 5E: "delta" SBS96 spectrum = mutant minus WT per-context SNV rate.
# Per genotype, mut_counts and duplex opportunity are summed over its libraries (trinuc_mut_counts.csv;
# per-substitution opportunity count_sub when present, else the per-context count), THEN divided, as in
# repair_sbs96_rate.R. Delta = mutant rate - WT rate in each of the 96 contexts (x10^-8 per bp); no WT row.
# Row label: "Delta<genotype>, n = X SNVs" (X = the mutant's SNVs summed over its libraries).
# Genotypes in params$own_y get their own y range; all other rows share one.
# Inputs: $tri, $sample_meta. Params: control, mutants, labels (named, plotmath), own_y.
# Outputs: $png, $pdf, $rds, $tsv (per-context rates and deltas), optional $stats_tsv (per-channel test;
# default <tsv stem>_sbs96_vs_wt.tsv).

# star above each SBS96 channel enriched in the mutant. Per channel (context x substitution),
# mutant vs WT rate ratio (mutations / duplex opportunity of that channel), libraries pooled per plant
# (genotype_planting_plant); test = the standard figure rate test (qp_rate_helpers.R). A channel with 0 mutations in one group uses the pooled exact Poisson test.
# BH within each genotype (96 channels).
# Star = BH p < 0.05 AND rate ratio > 1 (enriched); depleted channels get no mark (listed in the TSV).

AXIS_PT <- 10
# final paper style drawn here, not patched in the composites (Fig 3E, Supp Fig 5C): strip-line
# facets (strip_lines.R; substitution-colour line under each column label, genotype-colour line + parsed genotype
# label right of each row), 'n = X SNVs' top right of each row, per-channel stars and optional peak labels.
# params (all optional): text_pt (8), star_pt (6), trinuc_pt (5), peak_pt (6.5);
#   peak_cutoff  named list genotype -> delta cutoff (x1e-8 per bp): label every channel above it
#   named_peaks  list of 'genotype|C>A|CCT' strings: always labelled, leader ending above the bar's stars
#   (label = context > mutated context, mutated base bold). Star and peak layers carry a .keep_size column so the
#   composites' paper_text() leaves their sizes alone.
prm <- snakemake@params
TEXT_PT   <- if (is.null(prm$text_pt)) 8 else prm$text_pt
STAR_PT   <- if (is.null(prm$star_pt)) 6 else prm$star_pt
TRINUC_PT <- if (is.null(prm$trinuc_pt)) 5 else prm$trinuc_pt
PEAK_PT   <- if (is.null(prm$peak_pt)) 6.5 else prm$peak_pt
STAR_GAP <- 0.32  # spacing between stars of one label, in bar (x-unit) widths
control <- snakemake@params$control
mutants <- snakemake@params$mutants
labels  <- unlist(snakemake@params$labels)
own_y   <- if (is.null(snakemake@params$own_y)) character(0) else snakemake@params$own_y
width   <- if (is.null(snakemake@params$width)) 8 else snakemake@params$width
row_h   <- if (is.null(snakemake@params$row_height)) 1.3 else snakemake@params$row_height

sample_meta <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) %>%
  mutate(genotype = str_trim(genotype),
         plant    = paste(genotype, planting_id, plant_id, sep = '_')) %>%
  select(sample_id, genotype, plant)
tri_raw <- map_dfr(snakemake@input$tri, read_csv, show_col_types = FALSE) %>%
  left_join(sample_meta, by = c('sample' = 'sample_id'))
stopifnot(!anyNA(tri_raw$genotype), all(c(control, mutants) %in% tri_raw$genotype))
tri_raw <- tri_raw %>% filter(genotype %in% c(control, mutants))

nucs <- c('A', 'C', 'G', 'T')
all_possible <- expand.grid(one = nucs, two = c('C', 'T'), three = nucs, stringsAsFactors = FALSE) %>%
  mutate(pyrcontext = paste0(one, two, three)) %>%
  crossing(sub_to = nucs) %>% filter(sub_to != two) %>%
  transmute(pyrcontext, pyrsub = paste0(two, '>', sub_to))

by_sub <- 'count_sub' %in% names(tri_raw)
keys <- if (by_sub) c('genotype', 'pyrcontext', 'pyrsub') else c('genotype', 'pyrcontext')
opp <- (if (by_sub) tri_raw %>% distinct(sample, genotype, pyrcontext, pyrsub, count = count_sub)
        else tri_raw %>% distinct(sample, genotype, pyrcontext, count)) %>%
  group_by(across(all_of(keys))) %>% summarise(count = sum(count), .groups = 'drop')
muts <- tri_raw %>% filter(!is.na(pyrsub)) %>%
  count(genotype, pyrcontext, pyrsub, wt = mut_counts, name = 'mut_counts')

rate <- crossing(genotype = c(control, mutants), all_possible) %>%
  left_join(muts, by = c('genotype', 'pyrcontext', 'pyrsub')) %>%
  mutate(mut_counts = coalesce(mut_counts, 0)) %>%
  left_join(opp, by = keys) %>%
  mutate(rate = if_else(count > 0, mut_counts / count, NA_real_))
wt <- rate %>% filter(genotype == control) %>% select(pyrcontext, pyrsub, wt_rate = rate, wt_mut = mut_counts)
delta <- rate %>% filter(genotype != control) %>%
  left_join(wt, by = c('pyrcontext', 'pyrsub')) %>%
  mutate(delta = rate - wt_rate)
write_tsv(delta, snakemake@output$tsv)

# --- per-channel test vs WT (see header) ---
opp_ch <- if (by_sub) { tri_raw %>% distinct(sample, plant, genotype, pyrcontext, pyrsub, count = count_sub)
          } else tri_raw %>% distinct(sample, plant, genotype, pyrcontext, count) %>%
                   inner_join(all_possible, by = 'pyrcontext', relationship = 'many-to-many')
plant_ch <- opp_ch %>%
  group_by(genotype, plant, pyrcontext, pyrsub) %>% summarise(exposure = sum(count), .groups = 'drop') %>%
  left_join(tri_raw %>% filter(!is.na(pyrsub)) %>%
              count(genotype, plant, pyrcontext, pyrsub, wt = mut_counts, name = 'n_mut'),
            by = c('genotype', 'plant', 'pyrcontext', 'pyrsub')) %>%
  mutate(n_mut = coalesce(n_mut, 0))

# plants with zero opportunity for a channel (DupCaller v5 reports some context x substitution pairs as
# uncallable in a library: count_sub = 0, and no mutation can be called there) carry no information and are
# left out of the dispersion; with them in, expected = 0 gives NaN and a missing p
dispersion <- function(d) {
  d <- d[d$exposure > 0, ]
  if (sum(d$n_mut) == 0 || nrow(d) < 2) return(1)
  e <- sum(d$n_mut) / sum(d$exposure) * d$exposure
  max(1, sum((d$n_mut - e)^2 / e) / (nrow(d) - 1))
}
# standard figure rate test (qp_rate_helpers.R) per channel: one quasi-Poisson GLM over WT + all
# mutants (one row per plant, plants with no opportunity for the channel dropped), dispersion per
# params$rate_dispersion (strategy config; shared = Pearson phi floored at 1), Wald t; a genotype with 0 mutations
# in the channel -> pooled exact Poisson; 0 in both -> not tested (p NA, outside BH). phi / wt_phi = each
# genotype's own Pearson dispersion (information only).
source(file.path(snakemake@scriptdir, 'qp_rate_helpers.R'))
RATE_DISP <- if (is.null(snakemake@params$rate_dispersion)) 'shared' else snakemake@params$rate_dispersion
ch_stats <- plant_ch %>%
  mutate(genotype = factor(genotype, levels = c(control, mutants))) %>%
  group_by(pyrcontext, pyrsub) %>%
  group_modify(function(d, key) {
    r <- qp_rate_test(d, 'genotype', setNames(map(mutants, ~ c(.x, control)), mutants),
                      exposure = 'exposure', dispersion = RATE_DISP)
    phis <- d %>% group_by(genotype) %>% summarise(phi = dispersion(pick(everything())), .groups = 'drop')
    tibble(genotype = r$test, n_mut = r$n_test, wt_n_mut = r$n_ref,
           phi = phis$phi[match(r$test, phis$genotype)], wt_phi = phis$phi[phis$genotype == control],
           rate_ratio = r$rate_ratio, rr_lower = r$ci_low, rr_upper = r$ci_high, p = r$p, method = r$method)
  }) %>%
  ungroup() %>%
  relocate(genotype) %>%
  # BH within each genotype (96 tests per mutant); was across all mutants in the panel
  group_by(genotype) %>% mutate(p_adj = p.adjust(p, method = 'BH')) %>% ungroup() %>%
  mutate(
         sig = case_when(p_adj < 0.001 ~ '***', p_adj < 0.01 ~ '**', p_adj < 0.05 ~ '*', TRUE ~ 'ns'),
         enriched = sig != 'ns' & rate_ratio > 1)
cat('Channels significant vs WT (BH < 0.05):\n')
print(ch_stats %>% filter(sig != 'ns') %>% count(genotype, direction = if_else(rate_ratio > 1, 'enriched', 'depleted')))
stats_path <- if (!is.null(snakemake@output$stats_tsv)) snakemake@output$stats_tsv else
  sub('\\.tsv$', '_sbs96_vs_wt.tsv', snakemake@output$tsv)
write_tsv(ch_stats, stats_path)

delta <- delta %>%
  mutate(row = factor(genotype, levels = mutants),
         pyrcontext = factor(pyrcontext, levels = sort(unique(pyrcontext))))
anno <- delta %>% group_by(row) %>% summarise(n = sum(mut_counts), .groups = 'drop') %>%
  mutate(pyrsub = 'T>G', label = paste0('n = ', format(n, big.mark = ',', trim = TRUE), ' SNVs'))
print(anno)
# stars above enriched channels, just over the bar top (or 0 when the delta is negative); star size 8pt
ctx_lv <- levels(delta$pyrcontext)
ctx_by_sub <- split(as.character(delta$pyrcontext), delta$pyrsub) %>% map(~ sort(unique(.x)))
star_df <- delta %>%
  inner_join(ch_stats %>% filter(enriched) %>% select(genotype, pyrcontext, pyrsub, sig),
             by = c('genotype', 'pyrcontext', 'pyrsub')) %>%
  mutate(pyrcontext = factor(as.character(pyrcontext), levels = .env$ctx_lv))
row_top <- delta %>% group_by(row) %>% summarise(top = max(delta, na.rm = TRUE), .groups = 'drop')
star_df <- star_df %>% left_join(row_top, by = 'row') %>%
  mutate(y_star = pmax(delta, 0) + 0.01 * top, n_star = nchar(sig)) %>%
  # horizontal stars with tight spacing -> one '*' per text, centred on the bar and
  # STAR_GAP bar-widths apart (a plain '***' string at 10 pt is wider than the bar)
  uncount(n_star, .id = 'k', .remove = FALSE) %>%
  # position within the facet's own 16 contexts (free x scales), not across all 32
  group_by(pyrsub) %>%
  mutate(x_star = match(as.character(pyrcontext), .env$ctx_by_sub[[pyrsub[1]]]) +
           (k - (n_star + 1) / 2) * STAR_GAP) %>% ungroup()

# shared y range across the non-own_y rows: invisible points at the shared min and max in each row
shared <- setdiff(mutants, own_y)
rng <- range(delta$delta[delta$genotype %in% shared], na.rm = TRUE)
ctx_levels <- levels(delta$pyrcontext)
blank <- crossing(row = factor(shared, levels = mutants), delta = rng) %>%
  mutate(pyrsub = 'C>A', pyrcontext = factor('ACA', levels = ctx_levels))

# ---- peak labels ----
peak_lab <- function(d) d %>% mutate(
  alt = substr(pyrsub, 3, 3), a = substr(pyrcontext, 1, 1), b = substr(pyrcontext, 2, 2), c = substr(pyrcontext, 3, 3),
  lab = sprintf('"%s"*bold("%s")*"%s>%s"*bold("%s")*"%s"', a, b, c, a, alt, c), .keep_size = TRUE)
top_of <- setNames(row_top$top, as.character(row_top$row))
cut <- unlist(prm$peak_cutoff)
peak_df <- if (length(cut)) delta %>% filter(genotype %in% names(cut), delta * 1e8 > cut[genotype]) %>% peak_lab() %>%
  mutate(nudge = 0.18 * top_of[as.character(row)]) else NULL
named <- if (length(prm$named_peaks)) str_split_fixed(unlist(prm$named_peaks), '\\|', 3) else NULL
named_df <- if (!is.null(named)) delta %>%
  inner_join(tibble(genotype = named[, 1], pyrsub = named[, 2], pyrcontext = named[, 3]),
             by = c('genotype', 'pyrsub', 'pyrcontext')) %>% peak_lab() %>%
  mutate(pyrcontext = factor(pyrcontext, levels = ctx_levels)) %>%
  # leader starts above the bar's stars; label at 0.5 x the row's tallest bar above the bar
  mutate(delta = delta + 0.1 * top_of[as.character(row)], nudge = 0.4 * top_of[as.character(row)]) else NULL
if (!is.null(named)) stopifnot(nrow(named_df) == nrow(named))
peaks <- bind_rows(peak_df, named_df)
if (nrow(peaks)) print(peaks %>% transmute(genotype, pyrsub, pyrcontext, delta_e8 = round(delta * 1e8, 1)))
head_df <- if (nrow(peaks)) peaks %>% group_by(row) %>% summarise(delta = 1.12 * max(delta + nudge), .groups = 'drop') %>%
  mutate(pyrsub = 'C>T', pyrcontext = factor('GCG', levels = ctx_levels)) else NULL
repel <- function(d, ...) if (!is.null(d) && nrow(d))
  ggrepel::geom_text_repel(data = d, aes(x = pyrcontext, y = delta, label = lab), parse = TRUE, inherit.aes = FALSE,
                           size = PEAK_PT / .pt, nudge_y = d$nudge, direction = 'both', force = 2, colour = 'black',
                           min.segment.length = 0, segment.size = 0.25, box.padding = 0.15, point.padding = 0.1,
                           max.overlaps = Inf, seed = 1, ...)
star_df$.keep_size <- TRUE
row_labeller <- as_labeller(setNames(unname(labels[mutants]), mutants), label_parsed)

p <- ggplot(delta, aes(x = pyrcontext, y = delta, fill = pyrsub, color = pyrsub)) +
  geom_blank(data = blank, aes(x = pyrcontext, y = delta), inherit.aes = FALSE) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = 'grey40') +
  geom_col(alpha = 0.85, color = NA) +
  geom_col(fill = NA, linewidth = 0.2) +
  # head room for the peak labels -- after the bars: a discrete x scale keeps the order values are first seen in
  { if (!is.null(head_df)) geom_blank(data = head_df, aes(x = pyrcontext, y = delta), inherit.aes = FALSE) } +
  geom_text(data = star_df, aes(x = x_star, y = y_star), label = '*', hjust = 0.5, vjust = 0.2,
            size = STAR_PT / .pt, colour = 'black', inherit.aes = FALSE) +
  geom_text(data = anno, aes(x = Inf, y = Inf, label = label), hjust = 1.02, vjust = 1.2, size = TEXT_PT / .pt,
            colour = 'black', inherit.aes = FALSE) +
  repel(peak_df) + repel(named_df, segment.colour = 'black') +
  strip_line_layer(GeomColLine, data.frame(row = factor(mutants[1], levels = mutants), pyrsub = names(sub_colors),
                                           col = unname(sub_colors))) +
  strip_line_layer(GeomRowLine, data.frame(row = factor(mutants, levels = mutants), pyrsub = 'T>G',
                                           col = unname(repair_genotype_colors[mutants]))) +
  facet_grid2(row ~ pyrsub, scales = 'free', independent = 'none',
              labeller = labeller(row = row_labeller, pyrsub = label_value)) +
  coord_cartesian(clip = 'off') +
  scale_fill_manual(values = sub_colors) +
  scale_color_manual(values = sub_colors_dark) +
  scale_y_continuous(labels = scales::label_number(scale = 1e8), expand = expansion(mult = c(0.05, 0.35))) +
  labs(y = expression('Mutant' ~ '\u2212' ~ 'WT SNVs per bp (x' * 10^-8 * ')'), x = NULL) +
  theme_paper(base_size = TEXT_PT) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = TRINUC_PT),
        axis.text.y = element_text(size = TEXT_PT), axis.title = element_text(size = TEXT_PT),
        strip.background = element_blank(),
        strip.text.x = element_text(size = TEXT_PT, margin = margin(t = 1, b = 5)),
        strip.text.y = element_text(size = TEXT_PT, angle = -90, hjust = 0.5, margin = margin(l = 5)),
        panel.spacing.x = unit(3, 'pt'), legend.position = 'none')

h <- 1 + row_h * length(mutants)
ggsave(snakemake@output$png, plot = p, width = width, height = h, dpi = 300)
ggsave(snakemake@output$pdf, plot = p, width = width, height = h, device = cairo_pdf)
saveRDS(p, snakemake@output$rds)
