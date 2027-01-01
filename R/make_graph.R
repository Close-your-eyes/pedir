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
#' @param couple_height Numeric value between 0 and 1 inclusive.
#'   A couple's vertical position relative to its parents' generation:
#'   0 is the parents' height, 0.5 is halfway to the children, and 1 is
#'   the children's height. Defaults to 0.1.
#' @param assign_generations_args Named list of options passed to
#'   [assign_generations()]. Defaults to intermediate generations with
#'   couple nodes included. Supplied options override these defaults,
#'   including the direct `couple_height` argument. `edges` is supplied
#'   internally and `include_couples` must be `TRUE`.
#' @param infer_from_names Logical. If `TRUE` (the default), use
#'   name-based estimators on the first names of individuals whose sex
#'   is not available from the input or an unambiguous parent role.
#'   If `FALSE`, leave these sex values missing.
#' @param gender_args Named list of options passed to `gender::gender()`,
#'   such as `list(method = "ssa", years = c(1932, 2012))`.
#'   The names to classify are supplied internally.
#' @param use_genderize Logical. If `TRUE` (the default), use
#'   `genderizeR::genderizeAPI()` for individuals still unresolved after
#'   `gender::gender()`. Requires internet access and sends unresolved first
#'   names (not full individual identifiers) to genderize.io. Set to
#'   `FALSE` to disable the API fallback. Ignored if
#'   `infer_from_names = FALSE`.
#' @param genderizeAPI_args Named list of options passed to
#'   `genderizeR::genderizeAPI()`, for example `list(country = "DE")`
#'   or `list(apikey = Sys.getenv("GENDERIZE_API_KEY"))`. The `x`
#'   argument containing the lookup names is supplied internally.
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
#' Explicit metadata takes precedence over parent roles and name-based
#' estimates. For individuals without explicit metadata, an unambiguous
#' mother or father role supplies female or male, respectively. If
#' `infer_from_names = TRUE`, the first names of remaining individuals
#' are passed to `gender::gender()`, using its default local SSA data
#' unless a different method is specified in `gender_args`.
#' The complete first name is looked up first. If unrecognized, a
#' hyphenated first name is split into its components; non-letter
#' characters are removed from the fallback lookup keys, retaining
#' Unicode letters. A fallback estimate is used only when at least
#' one component is recognized and the recognized components agree.
#' The original individual identifier is never changed.
#'
#' If enabled, the API fallback uses the same complete-name and component
#' lookup strategy. Unique unresolved first names are queried in batches
#' of at most ten, without a probability cutoff. If the optional genderizeR
#' package is unavailable or a request fails, a warning is issued and any
#' still unresolved values stay missing. API use may require an API key
#' and is subject to the service's quotas.
#'
#' Name-based classifications are estimates, not verified sex data. Names
#' with no usable prediction after both steps remain missing. The optional
#' gender and genderdata packages are required for the default local
#' estimator; the API fallback can still run when they are unavailable.
#' Couple vertices always have missing sex. The `sex_source` attribute
#' records `"explicit"`, `"parent_role"`, `"gender_name"`
#' (`gender::gender()`), or `"genderize_api"` (API fallback).
#'
#' @return A named list containing `data` (a tibble with columns `from`
#'   and `to`), `graph` (a directed igraph graph), and `generations`
#'   (a tibble of all vertex names and generations, including founders).
#'   The graph has vertex attributes `name`, `gen`, `size`, `sex`,
#'   `sex_source`, and `is_couple`.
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
                       edge_size_ind = 0.5,
                       couple_height = 0.1,
                       assign_generations_args = list(),
                       infer_from_names = TRUE,
                       gender_args = list(),
                       use_genderize = TRUE,
                       genderizeAPI_args = list()) {
    if (!is.data.frame(df) || !all(c("id", "mother", "father") %in% names(df)) ||
        nrow(df) == 0L) {
        stop("df must be a nonempty data frame with id, mother and father columns.",
             call. = FALSE)
    }
    if (!is.logical(infer_from_names) || length(infer_from_names) != 1L ||
        is.na(infer_from_names)) {
        stop("infer_from_names must be TRUE or FALSE.", call. = FALSE)
    }
    gender_args <- validate_subfunction_args(
        gender_args, "gender_args", reserved = "names",
        allowed = c("years", "method", "countries")
    )
    if (!is.logical(use_genderize) || length(use_genderize) != 1L ||
        is.na(use_genderize)) {
        stop("use_genderize must be TRUE or FALSE.", call. = FALSE)
    }
    genderizeAPI_args <- validate_subfunction_args(
        genderizeAPI_args, "genderizeAPI_args", reserved = "x",
        allowed = c("country", "language", "apikey", "ssl.verifypeer")
    )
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
    assign_generations_args <- validate_subfunction_args(
        assign_generations_args, "assign_generations_args",
        assign_generations, reserved = "edges"
    )
    assign_generations_args <- overlay_subfunction_args(
        list(intermediate = TRUE, include_couples = TRUE,
             couple_height = couple_height),
        assign_generations_args
    )
    if (!isTRUE(assign_generations_args$include_couples)) {
        stop("assign_generations_args$include_couples must be TRUE for make_graph().",
             call. = FALSE)
    }
    gens <- do.call(assign_generations, c(list(edges = edges), assign_generations_args))
    isolated <- setdiff(vertex_names, gens$name)
    if (length(isolated)) {
        gens <- rbind(gens, tibble::tibble(name = isolated,
                                           generation = rep(1, length(isolated))))
    }
    gens <- gens[order(gens$generation, gens$name), , drop = FALSE]
    gen <- gens$generation[match(vertex_names, gens$name)]

    # Preserve the source of each sex value, so inferred classifications can
    # be distinguished from explicit metadata.
    sex <- stats::setNames(rep(NA_character_, length(vertex_names)), vertex_names)
    sex_source <- stats::setNames(rep(NA_character_, length(vertex_names)), vertex_names)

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
        sex_source[explicit$id] <- "explicit"
    }

    # Parent roles provide unambiguous information if no explicit sex exists.
    maternal <- setdiff(unique(rel$mother), unique(rel$father))
    paternal <- setdiff(unique(rel$father), unique(rel$mother))
    maternal <- maternal[is.na(sex[maternal])]
    paternal <- paternal[is.na(sex[paternal])]
    sex[maternal] <- "female"
    sex[paternal] <- "male"
    sex_source[c(maternal, paternal)] <- "parent_role"

    # Use first-name estimates only for individuals still unresolved,
    # including founders without parent records and leaf individuals.
    unresolved <- persons[is.na(sex[persons])]
    if (infer_from_names && length(unresolved)) {
        method <- if ("method" %in% names(gender_args)) {
            gender_args$method
        } else "ssa"
        needs_data <- !identical(method, "demo") &&
            !identical(method, "genderize")
        if (!requireNamespace("gender", quietly = TRUE) ||
            (needs_data && !requireNamespace("genderdata", quietly = TRUE))) {
            warning("Name-based sex inference requires gender and, for the selected method, genderdata; skipping this lookup.",
                    call. = FALSE)
        } else {
            first <- sub("[[:space:]].*$", "", unresolved)
            inferred <- infer_first_name_sex(first, function(keys) {
                do.call(gender::gender, c(list(names = keys), gender_args))
            })
            matched <- !is.na(inferred)
            sex[unresolved[matched]] <- inferred[matched]
            sex_source[unresolved[matched]] <- "gender_name"
        }

        # Query the remote service only for the remaining unknown individuals.
        unresolved <- persons[is.na(sex[persons])]
        if (use_genderize && length(unresolved)) {
            if (!requireNamespace("genderizeR", quietly = TRUE)) {
                warning("API-based sex inference requires genderizeR; remaining sex values stay missing.",
                        call. = FALSE)
            } else {
                first <- tolower(sub("[[:space:]].*$", "", unresolved))
                inferred <- infer_first_name_sex(first, genderize_lookup(genderizeAPI_args))
                matched <- !is.na(inferred)
                sex[unresolved[matched]] <- inferred[matched]
                sex_source[unresolved[matched]] <- "genderize_api"
            }
        }
    }

    is_couple <- vertex_names %in% couple_names
    graph <- igraph::set_vertex_attr(graph, "gen", value = gen)
    graph <- igraph::set_vertex_attr(graph, "is_couple", value = is_couple)
    graph <- igraph::set_vertex_attr(
        graph, "size", value = ifelse(is_couple, edge_size_couple, edge_size_ind)
    )
    graph <- igraph::set_vertex_attr(graph, "sex", value = unname(sex))
    graph <- igraph::set_vertex_attr(graph, "sex_source", value = unname(sex_source))
    list(data = edges, graph = graph, generations = gens)
}
