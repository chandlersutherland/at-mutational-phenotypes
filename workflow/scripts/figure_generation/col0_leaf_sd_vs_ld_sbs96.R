library(tidyverse)
library(mutspecdist)
library(ggh4x)

source(file.path(snakemake@scriptdir, 'palette.R'))

# Figure 1E: Col-0 leaf SBS96 spectrum, SD vs LD. SD = col_0_1-7/8/9/10, LD = Col-0 LD 15-1/2/3; every library of
# each plant (col_0_1-8 = its 7 fmol-series libraries).
#
# rate = mut_counts / count per day length: raw mutation counts and duplex-covered trinucleotide opportunities are
# summed over the day length's libraries, then divided. Plotted as the per-context rate (mutations per covered base),
# not renormalised to sum to 1: SD and LD differ in total burden as well as in spectrum shape, and a sum-to-1
# renormalisation would hide the burden difference.
#
# Cosine similarity on the two rate vectors, significance by mutspecdist::amsd() on per-plant raw counts
# (mean_or_sum = 'sum'); one comparison, so no multiple-testing correction. Both are printed, not plotted.
excluded_individuals <- character(0)

cosine_sim <- function(a, b) {
  # channels with no duplex opportunity (rate NA; DupCaller v5 can zero C>A in some contexts) are left out
  ok <- !is.na(a) & !is.na(b); a <- a[ok]; b <- b[ok]
  denom <- sqrt(sum(a^2)) * sqrt(sum(b^2))
  if (denom == 0) return(NA_real_)
  sum(a * b) / denom
}

sample_meta <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) %>%
  filter(genotype == 'Col-0 26', tissue == 'leaf', day_length %in% c('SD', 'LD'),
         !individual %in% excluded_individuals) %>%
  select(sample_id, individual, day_length, fmol_input)

# every library of the 7 plants (col_0_1-8's 7 fmol-series libraries included); AMSD units are plants (libraries
# summed per plant)
representatives <- sample_meta %>%
  select(sample_id, individual, day_length)

stopifnot(n_distinct(representatives$individual) == 7)

# Optional e23 add-on (figure1_composite_v2 e20+e23 variant, 2026-10-08):
# when the rule passes e23_sample_meta, the e23 Col-0 leaf plants at
# params$e23_age_days (named per day length, e.g. list(SD = 40, LD = 30);
# one library per plant, no fmol titration) are added as extra
# representatives alongside the 6 e20 plants above. Without it, the panel
# is unchanged.
representatives <- representatives %>% mutate(experiment = 'e20')
if (!is.null(snakemake@input$e23_sample_meta)) {
  e23_age_days <- unlist(snakemake@params$e23_age_days)
  e23_representatives <- read_csv(snakemake@input$e23_sample_meta, show_col_types = FALSE) %>%
    filter(str_trim(genotype) == 'Col-0', tissue == 'leaf', day_length %in% names(e23_age_days)) %>%
    filter(str_detect(individual, paste0(' ', e23_age_days[day_length], ' ', day_length, ' '))) %>%
    distinct(sample_id, individual, day_length) %>%
    mutate(experiment = 'e23')
  stopifnot(nrow(e23_representatives) > 0,
            !any(e23_representatives$sample_id %in% representatives$sample_id))
  representatives <- bind_rows(representatives, e23_representatives)
}

rep_tri_files <- keep(snakemake@input$tri, ~ basename(dirname(.x)) %in% representatives$sample_id)
stopifnot(length(rep_tri_files) == nrow(representatives))

# --- full 96-context scaffold (identical construction to
# col0_sd_leaf_nuclear_sbs96.R, needed because each sample's
# trinuc_mut_counts.csv only has rows for (pyrcontext, pyrsub) pairs it
# actually observed) ---
nucs <- c('A', 'C', 'G', 'T')
all_contexts <- expand.grid(one = nucs, two = c('C', 'T'), three = nucs, stringsAsFactors = FALSE) %>%
  mutate(pyrcontext = paste0(one, two, three))
all_possible <- all_contexts %>%
  crossing(sub_to = nucs) %>%
  filter(sub_to != two) %>%
  transmute(pyrcontext, pyrsub = paste0(two, '>', sub_to))

tri_raw <- map_dfr(rep_tri_files, read_csv, show_col_types = FALSE)

# DupCaller v5 tables carry a per-substitution opportunity (count_sub; C>A gets
# less duplex coverage than C>T/C>G) -- use it as the denominator when present.
# Production tables have one count per context, so behaviour there is unchanged.
by_sub <- 'count_sub' %in% names(tri_raw)
context_counts <- if (by_sub) {
  tri_raw %>% distinct(sample, pyrcontext, pyrsub, count = count_sub)
} else {
  tri_raw %>% distinct(sample, pyrcontext, count)
}
context_counts <- context_counts %>%
  left_join(representatives, by = c('sample' = 'sample_id'))
count_keys <- if (by_sub) c('pyrcontext', 'pyrsub') else 'pyrcontext'

mut_counts_raw <- tri_raw %>%
  filter(!is.na(pyrsub)) %>%
  select(sample, pyrcontext, pyrsub, mut_counts) %>%
  left_join(representatives, by = c('sample' = 'sample_id'))

# --- per-day_length condition spectrum (sum-then-rate, no renormalization) ---

condition_spectrum <- function(dl) {
  mc <- all_possible %>%
    left_join(
      mut_counts_raw %>% filter(day_length == dl) %>%
        count(pyrcontext, pyrsub, wt = mut_counts, name = 'mut_counts'),
      by = c('pyrcontext', 'pyrsub')
    ) %>%
    mutate(mut_counts = coalesce(mut_counts, 0))
  cc <- context_counts %>% filter(day_length == dl) %>%
    group_by(across(all_of(count_keys))) %>% summarise(count = sum(count), .groups = 'drop')
  mc %>%
    left_join(cc, by = count_keys) %>%
    mutate(
      day_length = dl,
      rate       = if_else(count > 0, mut_counts / count, NA_real_)
    )
}

sbs96_counts <- map_dfr(c('SD', 'LD'), condition_spectrum) %>%
  mutate(
    day_length = factor(day_length, levels = c('SD', 'LD')),
    pyrcontext = factor(pyrcontext, levels = sort(unique(pyrcontext)))
  )

# --- unit-level matrix (one row per plant, raw mut_counts summed over the
# plant's libraries, over the 96-context scaffold) for AMSD ---

unit_mat <- representatives %>%
  crossing(all_possible) %>%
  left_join(mut_counts_raw %>% select(sample, pyrcontext, pyrsub, mut_counts),
            by = c('sample_id' = 'sample', 'pyrcontext', 'pyrsub')) %>%
  mutate(mut_counts = coalesce(mut_counts, 0),
         mutation_type = paste(pyrsub, pyrcontext)) %>%
  group_by(individual, mutation_type) %>%
  summarise(mut_counts = sum(mut_counts), .groups = 'drop') %>%
  pivot_wider(names_from = mutation_type, values_from = mut_counts) %>%
  column_to_rownames('individual') %>%
  as.matrix()

sd_units <- representatives %>% filter(day_length == 'SD') %>% distinct(individual) %>% pull(individual)
ld_units <- representatives %>% filter(day_length == 'LD') %>% distinct(individual) %>% pull(individual)

amsd_result <- amsd(unit_mat[sd_units, , drop = FALSE], unit_mat[ld_units, , drop = FALSE],
                     mean_or_sum = 'sum', n_sim = 1000, seed = 42)
amsd_p <- amsd_result$p
amsd_stars <- case_when(amsd_p < 0.001 ~ '***', amsd_p < 0.01 ~ '**', amsd_p < 0.05 ~ '*', TRUE ~ 'ns')

wide_rate <- sbs96_counts %>%
  mutate(mutation_type = paste(pyrsub, pyrcontext)) %>%
  select(mutation_type, day_length, rate) %>%
  pivot_wider(names_from = day_length, values_from = rate)
cos_sim <- cosine_sim(wide_rate$SD, wide_rate$LD)

cat(sprintf('SD vs LD cosine similarity = %.3f, AMSD p = %.4g -> %s\n', cos_sim, amsd_p, amsd_stars))

# --- n plants / n SNVs annotation, per row ---
# n SNVs = the plotted per-context mut_counts summed, i.e. unique,
# duplicate-collapsed SNVs (trinuc_mut_counts.csv matches *_snv_pass.vcf
# record-for-record), not "Uncorrected mutation number" from *_sbs_burden.txt, which counts raw PASS records and
# so would disagree with the bars.
anno_df <- mut_counts_raw %>%
  group_by(day_length) %>%
  summarise(n_snv = sum(mut_counts), n_plants = n_distinct(individual), .groups = 'drop') %>%
  mutate(
    pyrsub = 'T>G',
    label  = paste0('n = ', format(n_snv, big.mark = ','), ' SNVs\n', n_plants, ' plants'),
    y_pos  = max(sbs96_counts$rate, na.rm = TRUE) * 1.05,
    day_length = factor(day_length, levels = c('SD', 'LD'))
  )

# --- plot ---
# cosine similarity / AMSD: console message only (above), not drawn

p <- ggplot(sbs96_counts, aes(x = pyrcontext, y = rate, fill = pyrsub, color = pyrsub)) +
  geom_bar(stat = 'identity', alpha = 0.85, color = NA) +
  geom_bar(stat = 'identity', fill = NA, linewidth = 0.2) +
  geom_text(
    data          = anno_df,
    aes(x = Inf, y = y_pos, label = label),
    hjust         = 1.05,
    vjust         = 1,
    size          = 4,
    color         = 'black',
    inherit.aes   = FALSE
  ) +
  # day_length (row) strips colored SD/LD via day_length_colors (palette.R),
  # matching fig1_burden_by_chromosome.R's SD/LD colouring. Strip text is black on SD's light green and white
  # on LD's dark green.
  facet_grid2(
    day_length ~ pyrsub, scales = 'free_x',
    strip = strip_themed(
      background_y = elem_list_rect(fill = day_length_colors[c('SD', 'LD')]),
      text_y       = elem_list_text(colour = c('black', 'white'), angle = c(0, 0), hjust = c(0, 0))  # per strip; a single value only reached SD
    )
  ) +
  scale_fill_manual(values = sub_colors) +
  scale_color_manual(values = sub_colors_dark) +
  # tick labels in units of 1e-8 (scale = 1e8), matching the "(x10^-8)" title
  scale_y_continuous(labels = scales::label_number(scale = 1e8)) +
  labs(y = expression(paste('Mutations per bp (x10'^-8, ')')), x = '') +
  theme_paper(base_size = 14) +
  theme(
    axis.text.x     = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 9),
    legend.position = 'none'
  )

ggsave(snakemake@output$png, plot = p, width = 16, height = 8, dpi = 300)
ggsave(snakemake@output$pdf, plot = p, width = 16, height = 8, device = cairo_pdf)
saveRDS(p, snakemake@output$rds)
