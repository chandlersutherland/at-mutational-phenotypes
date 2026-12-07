library(ggplot2)

# DEL/INS palette
indel_type_colors <- c('DEL' = '#E69F00', 'INS' = '#9467BD')

# COSMIC-style substitution-class palette (field standard for SBS mutational
# signature plots; matches sbs96_signature_plot.R and every spectra figure)
sub_colors <- c(
  'C>A' = '#4a7fbf',
  'C>G' = 'black',
  'C>T' = '#dc2825',
  'T>A' = 'grey',
  'T>C' = '#98c634',
  'T>G' = '#dfaed3'
)

# Darkened outline variant of a named hex/color-name vector, for SBS96 bar
# plots that draw a solid-fill layer plus a separately-coloured border layer -- factor scales
# RGB channels toward 0 (lower = darker), base R only (no colorspace dep).
darken_colors <- function(colors, factor = 0.6) {
  rgb_vals <- col2rgb(colors) * factor
  setNames(rgb(t(rgb_vals), maxColorValue = 255), names(colors))
}

sub_colors_dark <- darken_colors(sub_colors)

# Day-length palette (Col-0 26 leaf SD-vs-LD comparison panels: SBS96/indel-
# size spectra, chromosome/nuclear burden) -- light green = SD, dark green =
# LD, shared so every SD-vs-LD panel uses the same two values. The SD/LD facet-strip text colours in
# col0_leaf_sd_vs_ld_sbs96.R are hard-coded per strip (black on light SD, white on dark LD) -- flip them if this
# mapping changes.
day_length_colors <- c('SD' = '#A5D6A7', 'LD' = '#2E7D32')

# Tissue palette (Col-0 26 tissue comparison figures)
tissue_colors <- c(
  'pollen' = '#ffc125',
  'leaf'   = '#1f5514',
  'root'   = '#5b2f13',
  'seed'   = '#C4A484'
)

# Figure 2 tissue palette: same as tissue_colors but leaf recolored to the
# Figure 1 LD green (Figure 2's tissues are all LD plants). Kept separate from tissue_colors on purpose: panels that
# also show SD leaf would otherwise draw two greens for leaf.
tissue_colors_fig2 <- replace(tissue_colors, 'leaf', day_length_colors[['LD']])

# Reference-category color for MA line burden shown alongside tissues
ma_line_color <- c('MA Line' = 'grey60')

# COSMIC ID83-style indel-context palette (group.subtype keys), light -> dark
# within each of the 5 canonical groups (1-bp del, 1-bp ins, >1-bp del,
# >1-bp ins, microhomology-mediated del). Used by
# col0_sd_leaf_nuclear_indel_context.R.
id_colors <- c(
  '1-bp del.C'   = '#FDBE6F', '1-bp del.T'   = '#FD8D28',
  '1-bp ins.C'   = '#9ED98E', '1-bp ins.T'   = '#33A02C',
  '>1-bp del.2'  = '#FCB79E', '>1-bp del.3'  = '#F87B58',
  '>1-bp del.4'  = '#E4372B', '>1-bp del.5+' = '#B10E24',
  '>1-bp ins.2'  = '#C7DCF0', '>1-bp ins.3'  = '#89BEDC',
  '>1-bp ins.4'  = '#4A97C9', '>1-bp ins.5+' = '#1C5FA0',
  'Microh..2'    = '#D6D0E3', 'Microh..3'    = '#B3A2CB',
  'Microh..4'    = '#8A6BAF', 'Microh..5+'   = '#5F3E96'
)

# Genotype palette, positions drawn from the full 8-slot ggplot default hue
# wheel (scales::hue_pal()(8)), one fixed slot per genotype, so any subset of genotypes stays visually consistent
# across figures.
genotype_colors <- c(
  'Col-0 26' = '#F8766D',
  'msh2'     = '#CD9600',
  'dnd1'     = '#7CAE00',
  'snc1-1'   = '#00BE67',
  'snc2-1d'  = '#00BFC4',
  'uni-1D/+' = '#00A9FF',
  'atm'      = '#C77CFF',
  'csa'      = '#FF61CC'
)

# Figure 3 (DNA repair) palette: genotype_colors with WT recoloured to the
# Figure 1 SD light green -- Figure 3's WT reference is the same 3 Col-0 26
# leaf SD plants as Figure 1's SD group.
repair_genotype_colors <- replace(genotype_colors, 'Col-0 26', day_length_colors[['SD']])

# Col-0 fmol-titration calibration series (20250210_Col_0_calibration,
# KVKCS001A-F, 2 -> 0.0625 fmol input): one viridis colour per fmol level.
# The six levels are evenly spaced in log2, so these are the colours scale_color_viridis_c(trans = 'log2') gives.
# Keyed by the fmol
# value as a character string (as.character(fmol_input)).
calibration_fmol_colors <- setNames(
  scales::viridis_pal()(6),
  c('0.0625', '0.125', '0.25', '0.5', '1', '2')
)

# e20 sequencing batches (config/sample_file.csv seq_id), used where libraries
# from every batch are shown together (library size vs burden, UMI collision).
# 'calibration' = 20250210_Col_0_calibration. Qualitative ColorBrewer Dark2,
# kept off the viridis palette above so batch and fmol are never confused.
e20_batch_colors <- c(
  'calibration'            = '#1B9E77',
  '20250625_genotype_test' = '#D95F02',
  '20251210_autoimmune'    = '#7570B3',
  '20260127_repair'        = '#E7298A',
  '20260328_tissues'       = '#66A61E'
)
# short legend labels for e20_batch_colors (same order)
e20_batch_labels <- c('Calibration', 'Genotype test', 'Autoimmune', 'Repair', 'Tissues')

# Deterministic COSMIC ID (indel) signature palette, keyed by signature
# NAME rather than order-of-appearance in any one genotype's fit -- so every
# figure that calls this with the same set of candidate signature names
# (e.g. rownames(MutationalPatterns::get_known_signatures(muttype='indel')))
# gets the identical color for the identical signature, regardless of which
# subset happens to be active in that figure's own fit. Standard qualitative
# ColorBrewer ("Paired"), extended via colorRampPalette if there are more
# signatures than the palette's max of 12. Used by repair_cosmic_id.R
# (Figure 4) and autoimmune_cosmic_id.R (Figure 5).
id_signature_palette <- function(all_sig_names) {
  all_sig_names <- sort(all_sig_names)
  n <- length(all_sig_names)
  brewer_base <- RColorBrewer::brewer.pal(max(3, min(n, 12)), 'Paired')
  cols <- if (n > 12) colorRampPalette(brewer_base)(n) else brewer_base[seq_len(n)]
  setNames(cols, all_sig_names)
}

theme_paper <- function(base_size = 14) {
  theme_classic(base_size = base_size)
}

# Squarified treemap layout (Bruls, Huizing & van Wijk 1999) on the unit
# square -- ggmosaic/treemapify are both unusable here (ggmosaic's
# geom_mosaic() errors on unused arguments in make_title() even on a
# trivial 3-category example against the installed ggplot2 4.0.3;
# treemapify isn't installed), so this hand-rolls the standard squarify
# algorithm rather than a 1-D proportional-width bar. `sizes` must already
# sum to 1 and be sorted descending. Shared by cosmic_sbs_wt.R and
# cosmic_indel_wt.R (COSMIC SBS/ID signature-contribution mosaics).
squarify <- function(sizes) {
  layout_row <- function(row, x, y, dx, dy) {
    width <- sum(row) / dy
    tibble(dx = width, dy = row / width, x = x, y = y + lag(cumsum(row / width), default = 0))
  }
  layout_col <- function(row, x, y, dx, dy) {
    height <- sum(row) / dx
    tibble(dx = row / height, dy = height, y = y, x = x + lag(cumsum(row / height), default = 0))
  }
  layout   <- function(row, x, y, dx, dy) if (dx >= dy) layout_row(row, x, y, dx, dy) else layout_col(row, x, y, dx, dy)
  worst    <- function(row, x, y, dx, dy) {
    r <- layout(row, x, y, dx, dy)
    max(pmax(r$dx / r$dy, r$dy / r$dx))
  }
  leftover <- function(row, x, y, dx, dy) {
    if (dx >= dy) {
      width <- sum(row) / dy
      list(x = x + width, y = y, dx = dx - width, dy = dy)
    } else {
      height <- sum(row) / dx
      list(x = x, y = y + height, dx = dx, dy = dy - height)
    }
  }
  squarify_rec <- function(sizes, x, y, dx, dy) {
    if (length(sizes) == 1) return(layout(sizes, x, y, dx, dy))
    i <- 1
    while (i < length(sizes) &&
           worst(sizes[1:i], x, y, dx, dy) >= worst(sizes[1:(i + 1)], x, y, dx, dy)) {
      i <- i + 1
    }
    current <- sizes[1:i]
    rest <- sizes[(i + 1):length(sizes)]
    lo <- leftover(current, x, y, dx, dy)
    bind_rows(layout(current, x, y, dx, dy), squarify_rec(rest, lo$x, lo$y, lo$dx, lo$dy))
  }
  squarify_rec(sizes, 0, 0, 1, 1)
}

# panel-letter (tag) size for every paper composite (same size across figures, = Fig 1's 10pt)
FIG_TAG_PT <- 10

# Fold-change + significance label used on every rate bracket (one format, '<FC>x, <stars>'):
# one decimal below 10x, whole number from 10x (e.g. '1.2x, **', '55x, ***').
fc_label <- function(rate_ratio, sig) {
  paste0(ifelse(rate_ratio < 10, sprintf('%.1f', rate_ratio), sprintf('%.0f', rate_ratio)), 'x, ', sig)
}

# NLR protein domain colours (one definition for Fig 4G and Supp Fig 5B gene models; Okabe-Ito)
nlr_domain_colors <- c(TIR = '#E69F00', CC = '#CC79A7', `NB-ARC` = '#0072B2', LRR = '#009E73')

# ---- paper text sizing (one font size per figure; main figures 8 pt, supplementary the same) ----
PAPER_PT    <- 8    # every text element and in-panel label
PAPER_STAR_PT <- 10 # significance-star text layers (label aes 'star' / 'stars'): an 8 pt '*' is tiny
SUPP_WIDTH  <- 8    # inches, every supplementary figure (as the main composites)
SUPP_TICK_PT <- 5   # SBS96 trinucleotide tick labels at 8 in
# paper_text(p): sets every text layer (geom_text / label_repel / geom_signif) to `pt` (star layers to star_pt) and
# every explicitly sized theme text element to `pt`, except the element names in `keep`; recurses into patchworks.
# Text layers whose data has a `.keep_size` column keep the size the panel script gave them.
# wrap_elements() panels are grobs -- call paper_text() on the plot before wrapping it.
paper_text <- function(p, pt = PAPER_PT, star_pt = PAPER_STAR_PT, keep = character(0)) {
  if (inherits(p, 'patchwork'))
    p$patches$plots <- lapply(p$patches$plots, paper_text, pt = pt, star_pt = star_pt, keep = keep)
  if (!inherits(p, 'ggplot')) return(p)
  is_star <- function(l) !is.null(l$mapping$label) && rlang::as_label(l$mapping$label) %in% c('star', 'stars', 'sig')
  for (i in seq_along(p$layers)) {
    g <- p$layers[[i]]$geom
    d <- p$layers[[i]]$data
    if (is.data.frame(d) && '.keep_size' %in% names(d)) next  # panel-set size (e.g. SBS96 per-channel stars)
    if (inherits(g, 'GeomText') || inherits(g, 'GeomTextRepel') || inherits(g, 'GeomLabel'))
      p$layers[[i]]$aes_params$size <- (if (is_star(p$layers[[i]])) star_pt else pt) / ggplot2::.pt
    if (inherits(g, 'GeomSignif')) p$layers[[i]]$aes_params$textsize <- pt / ggplot2::.pt
  }
  for (nm in setdiff(names(p$theme), keep))
    if (inherits(p$theme[[nm]], 'element_text') && !is.null(p$theme[[nm]]$size)) p$theme[[nm]]$size <- pt
  # base elements set to pt, except ones the panel blanked (theme_void photo panels: re-adding axis.text drew axes)
  base <- c('text', 'axis.text', 'axis.title', 'strip.text', 'legend.text', 'legend.title', 'plot.title')
  base <- base[!vapply(base, function(nm) inherits(p$theme[[nm]], 'element_blank'), logical(1))]
  p + do.call(ggplot2::theme, setNames(lapply(base, function(nm) ggplot2::element_text(size = pt)), base))
}
# save_supp(): every supplementary composite at SUPP_WIDTH, png 300 dpi + cairo pdf
save_supp <- function(p, png, pdf, height) {
  ggplot2::ggsave(png, p, width = SUPP_WIDTH, height = height, dpi = 300, limitsize = FALSE)
  ggplot2::ggsave(pdf, p, width = SUPP_WIDTH, height = height, device = grDevices::cairo_pdf, limitsize = FALSE)
}
