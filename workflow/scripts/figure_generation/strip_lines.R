# Facet-label style for the paper composites (first used in Fig 1E):
#   row (y) strips    -> no box; a thin vertical line in the group colour just right of the panel, black text to its right
#   column (x) strips -> no box; a thin horizontal line in the group colour just above the panel, under the label
# ggh4x::element_part_rect would give one-sided strip borders, but it is not an S7 element and ggplot2 4.x
# rejects it, so the lines are drawn by these two geoms (outside the panel: the plot needs coord clip = 'off').
# Also blank the strip backgrounds (theme(strip.background = element_blank())) or their fill hides the lines.
STRIP_LINE_LWD <- 1.2  # mm
STRIP_LINE_GAP <- 2    # pt between the panel edge and the line

GeomRowLine <- ggplot2::ggproto('GeomRowLine', ggplot2::Geom, required_aes = 'colour',
  draw_panel = function(data, panel_params, coord) {
    x <- grid::unit(1, 'npc') + grid::unit(STRIP_LINE_GAP, 'pt')
    grid::segmentsGrob(x0 = x, x1 = x, y0 = grid::unit(0, 'npc'), y1 = grid::unit(1, 'npc'),
                       gp = grid::gpar(col = data$colour[1], lwd = STRIP_LINE_LWD * ggplot2::.pt, lineend = 'butt'))
  })

GeomColLine <- ggplot2::ggproto('GeomColLine', ggplot2::Geom, required_aes = 'colour',
  draw_panel = function(data, panel_params, coord) {
    y <- grid::unit(1, 'npc') + grid::unit(STRIP_LINE_GAP, 'pt')
    grid::segmentsGrob(x0 = grid::unit(0, 'npc'), x1 = grid::unit(1, 'npc'), y0 = y, y1 = y,
                       gp = grid::gpar(col = data$colour[1], lwd = STRIP_LINE_LWD * ggplot2::.pt, lineend = 'butt'))
  })

# data: one row per panel that gets a line, with the facet variable(s) and a `col` column
strip_line_layer <- function(geom, data) {
  ggplot2::layer(geom = geom, stat = 'identity', position = 'identity', data = data,
                 mapping = ggplot2::aes(colour = I(col)), inherit.aes = FALSE, params = list(),
                 show.legend = FALSE)
}
