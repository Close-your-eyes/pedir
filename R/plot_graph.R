#' Plot a pedigree layout
#'
#' Draw straight pedigree edges, vertex points, and individual labels
#' using the supplied coordinates. Couple labels are omitted.
#'
#' @param lay_df A ggraph layout with named vertices and numeric `x` and
#'   `y` coordinates, such as the result of [optimize_pedigree_layout()].
#'   If a `size` column is present it is used directly as point size;
#'   otherwise individuals use size 0.5 and couples use size 0.
#' @param label_size Numeric text size for individual labels.
#' @param label_colour Colour of individual labels.
#' @param label_nudge_y Vertical label offset in layout units.
#' @param repel Logical. Repel labels from one another.
#'
#' @details The plot uses an equal coordinate aspect ratio so that
#' optimized edge geometry is preserved. The layout guarantees vertex
#' spacing, not text-label spacing; label repulsion may move labels.
#' @return A ggraph/ggplot object, which can be further customized with
#'   ggplot2 layers, scales, and themes.
#' @importFrom rlang .data
#' @export
#'
#' @examples
#' family <- data.frame(id = "C", mother = "A", father = "B")
#' graph <- make_graph(family)$graph
#' layout <- optimize_pedigree_layout(graph, n_orders = 5)
#' plot_graph(layout, label_colour = "black")
plot_graph <- function(lay_df,
                       label_size = 3,
                       label_colour = "red",
                       label_nudge_y = -0.05,
                       repel = TRUE) {

    if (!inherits(lay_df, "layout_ggraph") ||
        !all(c("name", "x", "y") %in% names(lay_df))) {
        stop("lay_df must be a named ggraph layout.", call. = FALSE)
    }

    is_couple <- grepl("_", lay_df$name, fixed = TRUE)
    if (!"size" %in% names(lay_df)) lay_df$size <- ifelse(is_couple, 0, 0.5)
    labels <- lay_df[!is_couple, , drop = FALSE]

    ggraph::ggraph(lay_df) +
        ggraph::geom_edge_link() +
        ggraph::geom_node_point(ggplot2::aes(size = .data$size), show.legend = FALSE, stroke = 0) +
        ggraph::geom_node_text(
            data = labels, mapping = ggplot2::aes(label = .data$name),
            nudge_y = label_nudge_y, repel = repel,
            size = label_size, colour = label_colour)
}
