#' Build a pedigree graph from parent-child records
#'
#' Represent each individual as a vertex and each pair of parents as an
#' intermediate couple vertex. Directed edges run from the two parents
#' to their couple vertex, and from that vertex to each of their children.
#'
#' @param df A nonempty data frame with columns `id`, `mother`, and
#'   `father`. Each row identifies an individual and their parents by
#'   unique, character-coercible identifiers. Optional column `sex`
#'   provides sex metadata. Additional columns are ignored.
#' @param edge_size_couple Nonnegative numeric point size for couple
#'   vertices (named for compatibility with the earlier interface).
#'   Defaults to 0, making couple vertices invisible in the plot.
#' @param edge_size_ind Nonnegative numeric point size for individuals.
#'
#' @details
#' Identifiers are trimmed and must be nonempty and contain no underscores;
#' underscores are reserved for couple names formed as `mother_father`.
#' Parent values of `NA`, an empty string, or `0` mean unknown. Rows with
#' two unknown parents represent founders. A row with exactly one unknown
#' parent is not supported. Repeated identical relationships are deduplicated.
#' Each child may have only one distinct recorded parent pair.
#'
#' The optional `sex` column accepts 1, M, male (male), 2, F, female
#' (female), or missing/0/U/unknown/not specified (unknown), ignoring case.
#' Explicit metadata takes precedence over parent roles. For individuals
#' without explicit metadata, an unambiguous mother or father role
#' supplies female or male, respectively; other individuals and couple
#' vertices have missing sex. No name-based sex inference is performed.
#'
#' @return A named list containing `data` (a tibble with columns `from`
#'   and `to`), `graph` (a directed igraph graph), and `generations`
#'   (a tibble of all vertex names and generations, including founders).
#'   The graph has vertex attributes `name`, `gen`, `size`, `sex`,
#'   and `is_couple`.
#' @seealso [assign_generations()], [pedigree_from_df()]
#' @export
#'
#' @examples
#' family <- data.frame(
#'   id = c("C", "D", "A"),
#'   mother = c("A", "A", NA),
#'   father = c("B", "B", NA),
#'   sex = c(2, 1, 2)
#' )
#' pedigree <- make_graph(family)
#' pedigree$data
#' pedigree$generations
make_graph <- function(df,
                       edge_size_couple = 0,
                       edge_size_ind = 0.5) {
    if (!is.data.frame(df) || !all(c("id", "mother", "father") %in% names(df)) ||
        nrow(df) == 0L) {
        stop("df must be a nonempty data frame with id, mother and father columns.",
             call. = FALSE)
    }
    valid_size <- function(x) is.numeric(x) && length(x) == 1L &&
        is.finite(x) && x >= 0
    if (!valid_size(edge_size_couple) || !valid_size(edge_size_ind)) {
        stop("Vertex sizes must be nonnegative finite numbers.", call. = FALSE)
    }
    clean <- function(x) {
        x <- trimws(as.character(x))
        x[is.na(x) | x %in% c("", "0")] <- NA_character_
        x
    }
    id <- clean(df$id)
    mother <- clean(df$mother)
    father <- clean(df$father)
    if (anyNA(id)) stop("All id values must be non-missing and nonempty.", call. = FALSE)
    if (any(grepl("_", c(id, mother, father), fixed = TRUE), na.rm = TRUE)) {
        stop("Individual identifiers may not contain underscores.", call. = FALSE)
    }
    if (any(xor(is.na(mother), is.na(father)))) {
        stop("Each record must specify both parents or neither.", call. = FALSE)
    }

    related <- !is.na(mother)
    rel <- unique(data.frame(id = id[related], mother = mother[related],
                             father = father[related], stringsAsFactors = FALSE))
    if (any(rel$mother == rel$father) ||
        any(rel$id == rel$mother | rel$id == rel$father)) {
        stop("Parents must be distinct and cannot be their own child.", call. = FALSE)
    }
    if (anyDuplicated(rel$id)) {
        stop("A child has more than one distinct recorded parent pair.", call. = FALSE)
    }

    # Create two spouse-to-couple edges per unique parent pair, plus
    # one couple-to-child edge for each child.
    pairs <- unique(rel[c("mother", "father")])
    couple_names <- if (nrow(pairs)) paste(pairs$mother, pairs$father, sep = "_") else character()
    child_couples <- if (nrow(rel)) paste(rel$mother, rel$father, sep = "_") else character()
    edges <- tibble::tibble(
        from = c(as.vector(rbind(pairs$mother, pairs$father)), child_couples),
        to = c(rep(couple_names, each = 2L), rel$id)
    )

    # Include explicitly listed founders even if they have no edges.
    persons <- unique(c(id, mother[!is.na(mother)], father[!is.na(father)]))
    vertex_names <- unique(c(edges$from, edges$to, persons))
    graph <- igraph::graph_from_data_frame(
        edges, directed = TRUE, vertices = data.frame(name = vertex_names)
    )
    gens <- assign_generations(edges, intermediate = TRUE)
    isolated <- setdiff(vertex_names, gens$name)
    if (length(isolated)) {
        gens <- rbind(gens, tibble::tibble(name = isolated,
                                           generation = rep(1, length(isolated))))
    }
    gens <- gens[order(gens$generation, gens$name), , drop = FALSE]
    gen <- gens$generation[match(vertex_names, gens$name)]

    # Sex is data, not a prediction from a person's name.
    sex <- stats::setNames(rep(NA_character_, length(vertex_names)), vertex_names)
    maternal <- unique(rel$mother)
    paternal <- unique(rel$father)
    sex[setdiff(maternal, paternal)] <- "female"
    sex[setdiff(paternal, maternal)] <- "male"
    if ("sex" %in% names(df)) {
        s <- tolower(trimws(as.character(df$sex)))
        values <- rep(NA_character_, length(s))
        values[s %in% c("1", "m", "male")] <- "male"
        values[s %in% c("2", "f", "female")] <- "female"
        unknown <- is.na(s) | s %in% c("", "0", "u", "unknown", "not specified", "na")
        if (any(is.na(values) & !unknown)) {
            stop("Unrecognized sex value; see ?make_graph for supported codes.",
                 call. = FALSE)
        }
        provided <- !is.na(values)
        explicit <- unique(data.frame(id = id[provided], sex = values[provided]))
        if (anyDuplicated(explicit$id)) {
            stop("Conflicting explicit sex values for an individual.", call. = FALSE)
        }
        sex[explicit$id] <- explicit$sex
    }

    is_couple <- vertex_names %in% couple_names
    graph <- igraph::set_vertex_attr(graph, "gen", value = gen)
    graph <- igraph::set_vertex_attr(graph, "is_couple", value = is_couple)
    graph <- igraph::set_vertex_attr(
        graph, "size", value = ifelse(is_couple, edge_size_couple, edge_size_ind)
    )
    graph <- igraph::set_vertex_attr(graph, "sex", value = unname(sex))
    list(data = edges, graph = graph, generations = gens)
}
