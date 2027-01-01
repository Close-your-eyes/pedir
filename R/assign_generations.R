#' Assign generations to pedigree vertices
#'
#' Derive genealogical generations from a directed pedigree edge list.
#' The graph contains both individuals and intermediate couple nodes.
#'
#' @param edges A data frame with character-coercible columns `from` and
#'   `to`. Each edge must connect an individual to a couple, or a couple
#'   to a child. Couple names contain an underscore (`_`); individual
#'   names must not contain underscores.
#' @param intermediate Logical. If `TRUE` (the default), position couple
#'   nodes using `couple_height`. Otherwise, couple nodes share their
#'   members' generation regardless of `couple_height`.
#' @param include_couples Logical. Include couple nodes in the result.
#'   Defaults to the value of `intermediate`.
#' @param couple_height Numeric value between 0 and 1 inclusive.
#'   The position of a couple node relative to its parents' generation,
#'   when `intermediate = TRUE`. At 0, a couple is at the same height as
#'   its parents; at 0.5 (the default), it is halfway between generations;
#'   at 1, it is at its children's generation.
#'
#' @details
#' Generation differences are propagated along edges in both directions,
#' so spouses always share the same integer generation even when their
#' ancestors occur at different depths in the input. The oldest
#' individual in each connected component is assigned generation 1.
#' Independent components have no inferred generation offset relative to
#' each other. Inconsistent generation paths cause an error.
#' Couple height is a display offset applied after determining integer
#' generations, so changing it does not change individual generations.
#'
#' @return A tibble with columns `name` (vertex name) and `generation`
#'   (numeric generation), sorted by generation and name. An empty edge
#'   list returns an empty tibble.
#' @seealso [make_graph()], [optimize_pedigree_layout()]
#' @export
#'
#' @examples
#' edges <- data.frame(
#'   from = c("A", "B", "A_B"),
#'   to = c("A_B", "A_B", "C")
#' )
#' assign_generations(edges)
#' assign_generations(edges, intermediate = TRUE, couple_height = 0.25)
#' assign_generations(edges, couple_height = 0)
assign_generations <- function(edges,
                               intermediate = TRUE,
                               include_couples = intermediate,
                               couple_height = 0.5) {
    if (!is.data.frame(edges) || !all(c("from", "to") %in% names(edges))) {
        stop("edges must be a data frame with from and to columns.", call. = FALSE)
    }
    if (!is.logical(intermediate) || length(intermediate) != 1L ||
        is.na(intermediate) || !is.logical(include_couples) ||
        length(include_couples) != 1L || is.na(include_couples)) {
        stop("intermediate and include_couples must be TRUE or FALSE.", call. = FALSE)
    }
    if (!is.numeric(couple_height) || length(couple_height) != 1L ||
        !is.finite(couple_height) || couple_height < 0 || couple_height > 1) {
        stop("couple_height must be a finite number between 0 and 1.",
             call. = FALSE)
    }
    from <- as.character(edges$from)
    to <- as.character(edges$to)
    if (anyNA(from) || anyNA(to) || any(!nzchar(trimws(c(from, to))))) {
        stop("Edge endpoints must be non-missing, non-empty names.", call. = FALSE)
    }
    from_couple <- grepl("_", from, fixed = TRUE)
    to_couple <- grepl("_", to, fixed = TRUE)
    if (any(from_couple == to_couple)) {
        stop("Each edge must connect an individual and a couple.", call. = FALSE)
    }

    nodes <- unique(c(from, to))
    generation <- stats::setNames(rep(NA_integer_, length(nodes)), nodes)
    if (!length(nodes)) {
        return(tibble::tibble(name = character(), generation = integer()))
    }

    # Solve integer genealogical generations first. Apply the display
    # offset to couple nodes only after traversing the entire graph, so
    # arbitrary decimal offsets cannot cause floating-point conflicts.
    delta <- ifelse(from_couple, 1L, 0L)
    arc_from <- c(from, to)
    arc_to <- c(to, from)
    arc_delta <- c(delta, -delta)
    outgoing <- split(seq_along(arc_from), arc_from)

    for (root in nodes) {
        if (!is.na(generation[[root]])) next

        generation[[root]] <- 0L
        queue <- root
        k <- 1L
        while (k <= length(queue)) {
            u <- queue[k]
            for (i in outgoing[[u]]) {
                v <- arc_to[i]
                candidate <- generation[[u]] + arc_delta[i]
                if (is.na(generation[[v]])) {
                    generation[[v]] <- candidate
                    queue <- c(queue, v)
                } else if (generation[[v]] != candidate) {
                    stop("Conflicting generation assignment: ", u, " -> ", v,
                         call. = FALSE)
                }
            }
            k <- k + 1L
        }

        # Normalize relative to the oldest individual, not a couple node.
        individuals <- queue[!grepl("_", queue, fixed = TRUE)]
        generation[queue] <- generation[queue] -
            min(generation[individuals]) + 1L
    }

    is_couple <- grepl("_", nodes, fixed = TRUE)
    if (intermediate) {
        generation[is_couple] <- generation[is_couple] + couple_height
    }

    keep <- include_couples | !is_couple
    result <- tibble::tibble(name = nodes[keep],
                             generation = unname(generation[keep]))
    result[order(result$generation, result$name), , drop = FALSE]
}
