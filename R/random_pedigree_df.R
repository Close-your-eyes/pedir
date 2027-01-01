#' Generate a random pedigree data frame
#'
#' Simulate an artificial pedigree suitable for testing or demonstrating
#' [make_graph()] and [pedigree_from_df()].
#'
#' @param n_generations Positive integer number of generations.
#' @param n_individuals Positive integer total number of individuals,
#'   including founders and spouses entering the pedigree. To obtain
#'   `n_generations` generations, at least
#'   `2 * n_generations - 1` individuals are required.
#' @param seed Optional integer random seed. With the default `NULL`,
#'   the current random number state is used. A supplied seed provides
#'   reproducible results without changing the caller's random state.
#' @param randomNames_args Named list of options passed to
#'   `igsc::pick_randomNames()` as its `randomNames_args` argument.
#'   Defaults to first names; use `list(which.names = "both",
#'   name.order = "first.last", name.sep = " ")` for full names.
#'   The generator sets `gender` internally, so do not supply
#'   `gender` or `n` in this list.
#' @param pick_randomNames_args Named list of additional options passed to
#'   `igsc::pick_randomNames()`, such as `list(min_name_nchar = 4,
#'   letters_only = TRUE)`. Its nested `randomNames_args` option, when
#'   supplied, takes precedence over the direct `randomNames_args`.
#'   Requested names to avoid are combined with names already assigned;
#'   underscores are always excluded and the sample size is controlled
#'   internally.
#'
#' @details
#' For two or more generations, the simulation starts with a founder pair
#' and establishes a descendant line through the specified number of
#' generations. Remaining individuals are added randomly as additional
#' children or new branches; each new branch pairs an unpartnered
#' descendant with a spouse of unknown ancestry. Each individual has at
#' most one partner, no consanguineous unions are generated, and the
#' pedigree has a crossing-free layered ordering. With one generation,
#' all individuals are unrelated founders.
#'
#' The generator produces synthetic test data, not a population,
#' demographic, or inheritance model. Names are generated separately for
#' male and female individuals using `igsc::pick_randomNames()`, with
#' gender codes 0 and 1, respectively. All names are unique across the
#' pedigree and cannot contain underscores, which are reserved for couple
#' nodes. Founder rows have missing parent identifiers. The packages
#' igsc, randomNames and brathering must be installed to generate names.
#'
#' @return A tibble with exactly `n_individuals` rows and three character
#'   columns, in the order `mother`, `father`, `id`. Each identifier
#'   is a randomly generated name. Rows are sorted by simulated generation,
#'   then by identifier.
#' @seealso [make_graph()], [pedigree_from_df()]
#' @export
#'
#' @examples
#' if (requireNamespace("igsc", quietly = TRUE) &&
#'     requireNamespace("randomNames", quietly = TRUE) &&
#'     requireNamespace("brathering", quietly = TRUE)) {
#'   family <- random_pedigree_df(
#'     n_generations = 4,
#'     n_individuals = 20,
#'     seed = 42
#'   )
#'   pedigree <- pedigree_from_df(family, n_orders = 5, use_genderize = FALSE)
#'   pedigree$plot
#' }
random_pedigree_df <- function(n_generations = 4L,
                               n_individuals = 30L,
                               seed = NULL,
                               randomNames_args = list(which.names = "first"),
                               pick_randomNames_args = list()) {
    valid_count <- function(x) {
        is.numeric(x) && length(x) == 1L && is.finite(x) &&
            x >= 1 && x <= .Machine$integer.max && x == floor(x)
    }
    if (!valid_count(n_generations) || !valid_count(n_individuals)) {
        stop("n_generations and n_individuals must be positive integers.",
             call. = FALSE)
    }
    if (n_individuals < 2 * n_generations - 1) {
        stop("At least 2 * n_generations - 1 individuals are required.",
             call. = FALSE)
    }
    pick_randomNames_args <- validate_subfunction_args(
        pick_randomNames_args, "pick_randomNames_args", reserved = "n"
    )
    if ("randomNames_args" %in% names(pick_randomNames_args)) {
        randomNames_args <- pick_randomNames_args$randomNames_args
    }
    randomNames_args <- validate_subfunction_args(randomNames_args, "randomNames_args")
    if (any(c("gender", "n") %in% names(randomNames_args))) {
        stop("Do not supply gender or n in randomNames_args.", call. = FALSE)
    }
    if (is.null(randomNames_args$which.names)) {
        randomNames_args$which.names <- "first"
    }
    if (!identical(randomNames_args$which.names, "first") &&
        !identical(randomNames_args$which.names, "both")) {
        stop('randomNames_args$which.names must be "first" or "both".',
             call. = FALSE)
    }
    if (!is.null(randomNames_args$return.complete.data) &&
        !identical(randomNames_args$return.complete.data, FALSE)) {
        stop("randomNames_args$return.complete.data must be FALSE.", call. = FALSE)
    }
    if (!is.null(seed)) {
        if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
            abs(seed) > .Machine$integer.max || seed != trunc(seed)) {
            stop("seed must be an integer or NULL.", call. = FALSE)
        }
        had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
        on.exit({
            if (had_seed) {
                assign(".Random.seed", old_seed, envir = .GlobalEnv)
            } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
                rm(".Random.seed", envir = .GlobalEnv)
            }
        }, add = TRUE)
        set.seed(seed)
    }

    if (!requireNamespace("igsc", quietly = TRUE) ||
        !requireNamespace("randomNames", quietly = TRUE) ||
        !requireNamespace("brathering", quietly = TRUE)) {
        stop("random_pedigree_df() requires installed packages igsc, randomNames and brathering.",
             call. = FALSE)
    }

    pick_randomNames_args <- validate_subfunction_args(
        pick_randomNames_args, "pick_randomNames_args",
        igsc::pick_randomNames, reserved = "n"
    )
    if (!is.null(pick_randomNames_args$avoid_chars) &&
        !is.character(pick_randomNames_args$avoid_chars)) {
        stop("pick_randomNames_args$avoid_chars must be a character vector.",
             call. = FALSE)
    }
    requested_avoid <- pick_randomNames_args$names_to_avoid
    pick_randomNames_args$avoid_chars <- unique(c("_", pick_randomNames_args$avoid_chars))

    n <- as.integer(n_individuals)
    sex <- integer(n)
    generation <- integer(n)
    mother <- father <- rep(NA_integer_, n)
    partnered <- rep(FALSE, n)

    # Couple members are stored by row index, ordered mother then father.
    pair_mother <- pair_father <- integer(n %/% 2L)
    used <- n_pairs <- 0L

    add_individual <- function(gen, m = NA_integer_, f = NA_integer_,
                               sex_code = sample.int(2L, 1L)) {
        used <<- used + 1L
        generation[used] <<- gen
        sex[used] <<- sex_code
        if (!is.na(m)) {
            mother[used] <<- m
            father[used] <<- f
        }
        used
    }
    add_couple <- function(person) {
        partner <- add_individual(generation[person],
                                  sex_code = 3L - sex[person])
        members <- c(person, partner)
        n_pairs <<- n_pairs + 1L
        pair_mother[n_pairs] <<- members[sex[members] == 2L]
        pair_father[n_pairs] <<- members[sex[members] == 1L]
        partnered[members] <<- TRUE
        n_pairs
    }
    add_child <- function(pair) {
        m <- pair_mother[pair]
        f <- pair_father[pair]
        add_individual(generation[m] + 1L, m, f)
    }

    if (n_generations == 1L) {
        generation[] <- 1L
        sex[] <- sample.int(2L, n, replace = TRUE)
    } else {
        # Reserve a minimum-length ancestry chain spanning all generations.
        person <- add_individual(1L)
        pair <- add_couple(person)
        for (g in seq_len(n_generations - 1L)) {
            child <- add_child(pair)
            if (g < n_generations - 1L) pair <- add_couple(child)
        }

        # Use the remaining individual budget to randomly grow sibships
        # and branches without creating multiple unions or pedigree cycles.
        while (used < n) {
            active <- seq_len(used)
            eligible <- active[!partnered[active] & generation[active] < n_generations]
            if (n - used >= 2L && length(eligible) && stats::runif(1L) < 0.5) {
                person <- eligible[sample.int(length(eligible), 1L)]
                pair <- add_couple(person)
                add_child(pair)
            } else {
                add_child(sample.int(n_pairs, 1L))
            }
        }
    }

    # Assign unique gender-specific names only after all relationships
    # are known. Integer parent references are then mapped to the same
    # names, so renaming cannot break the pedigree.
    id <- character(n)
    males <- which(sex == 1L)
    females <- which(sex == 2L)
    pick <- function(indices, gender, names_to_avoid = NULL) {
        if (!length(indices)) return(character())
        args <- overlay_subfunction_args(
            pick_randomNames_args,
            list(names_to_avoid = unique(c(requested_avoid, names_to_avoid)),
                 randomNames_args = c(randomNames_args, list(gender = gender)))
        )
        sampled <- do.call(igsc::pick_randomNames, c(list(n = length(indices)), args))
        sampled[seq_along(indices)]
    }
    id[males] <- pick(males, 0L)
    id[females] <- pick(females, 1L, names_to_avoid = id[males])
    if (anyNA(id) || any(!nzchar(id)) || any(id == "0") ||
        anyDuplicated(id) || any(grepl("_", id, fixed = TRUE))) {
        stop("Could not generate valid, unique pedigree names.", call. = FALSE)
    }

    result <- tibble::tibble(mother = id[mother], father = id[father], id = id)
    result[order(generation, id), , drop = FALSE]
}


