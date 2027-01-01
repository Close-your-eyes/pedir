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
#' @param geom_edge_link_args Named list of options passed to
#'   `ggraph::geom_edge_link()`, for example `list(edge_width = 0.5)`.
#' @param geom_node_point_args Named list of options passed to
#'   `ggraph::geom_node_point()`, overriding its default size mapping,
#'   legend and stroke settings.
#' @param geom_node_text_args Named list of options passed to
#'   `ggraph::geom_node_text()`. These options take precedence over the
#'   direct label arguments and the default individual-only label data.
#'   Used when `label_geom = "text"`.
#' @param label_geom Character string selecting the individual label geom:
#'   `"text"` (the default) uses `ggraph::geom_node_text()`;
#'   `"label"` uses `ggraph::geom_node_label()` for boxed labels.
#' @param geom_node_label_args Named list of options passed to
#'   `ggraph::geom_node_label()` when `label_geom = "label"`, for example
#'   `list(fill = "white", colour = "black")`. These options take
#'   precedence over the direct label arguments and default label data.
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
#' graph <- make_graph(family, use_genderize = FALSE)$graph
#' layout <- optimize_pedigree_layout(graph, n_orders = 5)
#' plot_graph(layout, label_colour = "black")
#' plot_graph(layout, label_geom = "label",
#'            geom_node_label_args = list(fill = "white"))
plot_graph <- function(lay_df,
                       label_size = 3,
                       label_colour = "red",
                       label_nudge_y = -0.05,
                       repel = TRUE,
                       geom_edge_link_args = list(),
                       geom_node_point_args = list(),
                       geom_node_text_args = list(),
                       label_geom = c("text", "label"),
                       geom_node_label_args = list()) {

    if (!inherits(lay_df, "layout_ggraph") ||
        !all(c("name", "x", "y") %in% names(lay_df))) {
        stop("lay_df must be a named ggraph layout.", call. = FALSE)
    }

    label_geom <- match.arg(label_geom)

    is_couple <- grepl("_", lay_df$name, fixed = TRUE)
    if (!"size" %in% names(lay_df)) lay_df$size <- ifelse(is_couple, 0, 0.5)
    labels <- lay_df[!is_couple, , drop = FALSE]

    geom_edge_link_args <- validate_subfunction_args(
        geom_edge_link_args, "geom_edge_link_args", ggraph::geom_edge_link
    )
    geom_node_point_args <- validate_subfunction_args(
        geom_node_point_args, "geom_node_point_args", ggraph::geom_node_point
    )
    geom_node_text_args <- validate_subfunction_args(
        geom_node_text_args, "geom_node_text_args", ggraph::geom_node_text
    )
    geom_node_label_args <- validate_subfunction_args(
        geom_node_label_args, "geom_node_label_args", ggraph::geom_node_label
    )
    geom_node_point_args <- overlay_subfunction_args(
        list(mapping = ggplot2::aes(size = .data$size),
             show.legend = FALSE, stroke = 0),
        geom_node_point_args
    )
    label_defaults <- list(data = labels, mapping = ggplot2::aes(label = .data$name),
                           nudge_y = label_nudge_y, repel = repel,
                           size = label_size, colour = label_colour)
    if (label_geom == "label") {
        label_fun <- ggraph::geom_node_label
        label_args <- overlay_subfunction_args(label_defaults, geom_node_label_args)
    } else {
        label_fun <- ggraph::geom_node_text
        label_args <- overlay_subfunction_args(label_defaults, geom_node_text_args)
    }

    ggraph::ggraph(lay_df) +
        do.call(ggraph::geom_edge_link, geom_edge_link_args) +
        do.call(ggraph::geom_node_point, geom_node_point_args) +
        do.call(label_fun, label_args)
}
