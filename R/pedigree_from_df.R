#' Construct, lay out and plot a pedigree
#'
#' Build a pedigree graph from parent-child records, compute a
#' generation-aligned layout and create a ggraph plot in one step.
#'
#' @inheritParams make_graph
#' @param make_graph_args Named list of options passed to [make_graph()],
#'   for example `list(couple_height = 0, edge_size_ind = 2)`.
#' @param optimize_pedigree_layout_args Named list of options passed to
#'   [optimize_pedigree_layout()], for example
#'   `list(node_spacing = 1.5, n_orders = 100)`. The wrapper retains
#'   its default of 500 order attempts unless overridden.
#' @param plot_graph_args Named list of options passed to [plot_graph()],
#'   for example `list(label_colour = "black")`.
#' @param ... Additional named arguments for backward compatibility.
#'   Names are routed to the corresponding sub-function. Prefer the
#'   explicit argument lists; list values take precedence over matching
#'   legacy named arguments.
#'
#' @details
#' The data frame, graph and layout are supplied to the respective
#' sub-functions internally and cannot be replaced in the argument lists.
#' Nested lists are passed through to the sub-functions, allowing their
#' own options to be configured without expanding this function's signature.
#'
#' @return A named list with four elements:
#'   - `data`: the two-column directed edge list.
#'   - `graph`: the directed igraph graph, with vertex attributes.
#'   - `layout`: the optimized ggraph layout.
#'   - `plot`: a ggraph/ggplot object.
#' @seealso [make_graph()], [optimize_pedigree_layout()], [plot_graph()]
#' @export
#'
#' @examples
#' family <- data.frame(
#'   id = c("C", "D", "E"),
#'   mother = c("A", "A", "C"),
#'   father = c("B", "B", "F")
#' )
#' pedigree <- pedigree_from_df(
#'   family,
#'   make_graph_args = list(couple_height = 0.25, use_genderize = FALSE),
#'   optimize_pedigree_layout_args = list(n_orders = 5),
#'   plot_graph_args = list(label_colour = "black")
#' )
#' pedigree$layout
#' pedigree$plot
pedigree_from_df <- function(df,
                             make_graph_args = list(),
                             optimize_pedigree_layout_args = list(),
                             plot_graph_args = list(),
                             ...) {
    make_graph_args <- validate_subfunction_args(
        make_graph_args, "make_graph_args", make_graph, reserved = "df"
    )
    optimize_pedigree_layout_args <- validate_subfunction_args(
        optimize_pedigree_layout_args, "optimize_pedigree_layout_args",
        optimize_pedigree_layout, reserved = "graph"
    )
    plot_graph_args <- validate_subfunction_args(
        plot_graph_args, "plot_graph_args", plot_graph, reserved = "lay_df"
    )

    # Keep older named calls working while the list interface avoids
    # duplicating the sub-functions' individual parameters here.
    legacy <- validate_subfunction_args(list(...), "...")
    destinations <- list(
        make_graph = setdiff(names(formals(make_graph)), "df"),
        optimize = setdiff(names(formals(optimize_pedigree_layout)), "graph"),
        plot = setdiff(names(formals(plot_graph)), "lay_df")
    )
    old <- list(make_graph = list(), optimize = list(), plot = list())
    for (nm in names(legacy)) {
        matches <- names(destinations)[vapply(destinations, function(x) nm %in% x,
                                              logical(1))]
        if (length(matches) != 1L) {
            stop("Unknown or ambiguous legacy argument: ", nm,
                 ". Use the corresponding sub-function argument list.",
                 call. = FALSE)
        }
        old[[matches]][nm] <- legacy[nm]
    }

    make_graph_args <- overlay_subfunction_args(old$make_graph, make_graph_args)
    optimize_pedigree_layout_args <- overlay_subfunction_args(
        overlay_subfunction_args(list(n_orders = 500L), old$optimize),
        optimize_pedigree_layout_args
    )
    plot_graph_args <- overlay_subfunction_args(old$plot, plot_graph_args)

    graph_lst <- do.call(make_graph, c(list(df = df), make_graph_args))
    lay_df <- do.call(optimize_pedigree_layout,
                      c(list(graph = graph_lst$graph), optimize_pedigree_layout_args))
    plot <- do.call(plot_graph, c(list(lay_df = lay_df), plot_graph_args))
    list(data = graph_lst$data, graph = graph_lst$graph, layout = lay_df, plot = plot)
}
