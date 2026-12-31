#' Construct, lay out and plot a pedigree
#'
#' Build a pedigree graph from parent-child records, compute a
#' generation-aligned layout and create a ggraph plot in one step.
#'
#' @inheritParams make_graph
#' @inheritParams optimize_pedigree_layout
#' @param ... Additional arguments passed to [plot_graph()], such as
#'   `label_size`, `label_colour` and `repel`.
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
#' pedigree <- pedigree_from_df(family, n_orders = 5)
#' pedigree$layout
#' pedigree$plot
pedigree_from_df <- function(df,
                             edge_size_couple = 0,
                             edge_size_ind = 0.5,
                             node_spacing = 1,
                             spouse_spacing = node_spacing,
                             n_orders = 500L,
                             seed = 1L,
                             ...) {
    graph_lst <- make_graph(df, edge_size_couple, edge_size_ind)
    lay_df <- optimize_pedigree_layout(
        graph_lst$graph,
        node_spacing = node_spacing,
        spouse_spacing = spouse_spacing,
        n_orders = n_orders,
        seed = seed
    )
    list(data = graph_lst$data, graph = graph_lst$graph, layout = lay_df,
         plot = plot_graph(lay_df, ...))
}
