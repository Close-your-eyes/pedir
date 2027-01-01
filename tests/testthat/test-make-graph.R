test_that("make_graph builds unique edges and vertex attributes", {
    df <- data.frame(
        id = c("C", "C", "D", "E", "X", "Y"),
        mother = c("A", "A", "A", "C", 0, NA),
        father = c("B", "B", "B", "F", 0, NA),
        sex = c(2, 2, 1, NA, NA, "F")
    )
    r <- make_graph(df, edge_size_couple = 0.1, edge_size_ind = 2,
                    couple_height = 0.5, infer_from_names = FALSE)
    expect_named(r, c("data", "graph", "generations"))
    expect_named(r$data, c("from", "to"))
    expect_equal(nrow(r$data), 7L)
    expect_true(igraph::is_directed(r$graph))
    nm <- igraph::vertex_attr(r$graph, "name")
    sex <- stats::setNames(igraph::vertex_attr(r$graph, "sex"), nm)
    expect_equal(unname(sex[c("A", "B", "C", "D", "E", "X", "Y")]),
                 c("female", "male", "female", "male", NA, NA, "female"))
    size <- stats::setNames(igraph::vertex_attr(r$graph, "size"), nm)
    expect_equal(unname(size[c("A_B", "A", "X")]), c(0.1, 2, 2))
    gen <- stats::setNames(r$generations$generation, r$generations$name)
    expect_equal(unname(gen[c("A_B", "C_F", "E", "X")]), c(1.5, 2.5, 3, 1))
})

test_that("explicit sex is retained with name inference disabled", {
    df <- data.frame(id = c("A", "C", "D"), mother = c(NA, "A", "A"),
                     father = c(NA, "B", "B"), sex = c("M", NA, "2"))
    r <- make_graph(df, infer_from_names = FALSE)
    sex <- stats::setNames(igraph::V(r$graph)$sex, igraph::V(r$graph)$name)
    expect_equal(unname(sex[c("A", "C", "D", "A_B")]), c("male", NA, "female", NA))
})

test_that("invalid parent-child records are rejected", {
    expect_error(make_graph(data.frame(x = 1)), "id, mother and father")
    expect_error(make_graph(data.frame(id = "C", mother = "A", father = NA)), "both parents")
    expect_error(make_graph(data.frame(id = "C", mother = "A_B", father = "D")), "underscores")
    expect_error(make_graph(data.frame(id = "C", mother = "A", father = "A")), "Parents must be distinct")
    expect_error(make_graph(data.frame(id = "C", mother = "C", father = "A")), "own child")
    expect_error(make_graph(data.frame(id = c("C", "C"), mother = c("A", "X"), father = c("B", "Y"))), "more than one")
    expect_error(make_graph(data.frame(id = "C", mother = "A", father = "B", sex = 99)), "Unrecognized sex")
    expect_error(make_graph(data.frame(id = c("C", "C"), mother = "A", father = "B", sex = c(1, 2))), "Conflicting explicit sex")
    expect_error(make_graph(data.frame(id = "C", mother = "A", father = "B"), edge_size_ind = -1), "nonnegative")
})


test_that("missing sex values are inferred by role, then by first name", {
    skip_if_not_installed("gender")
    skip_if_not_installed("genderdata")
    calls <- NULL
    testthat::local_mocked_bindings(
        gender = function(names, ...) {
            calls <<- names
            data.frame(name = c("Michael", "Anna", "Sam", "Sam"),
                       gender = c("male", "female", "male", "female"))
        },
        .package = "gender"
    )
    df <- data.frame(
        id = c("Michael Example", "Anna Example", "Sam Unknown", "Missing Name",
               "Grace Founder", "Anna Explicit"),
        mother = c("Mary Parent", "Mary Parent", NA, NA, NA, NA),
        father = c("John Parent", "John Parent", NA, NA, NA, NA),
        sex = c(NA, NA, NA, NA, "F", "M")
    )
    g <- make_graph(df, use_genderize = FALSE)$graph
    v <- igraph::as_data_frame(g, what = "vertices")
    sex <- stats::setNames(v$sex, v$name)
    source <- stats::setNames(v$sex_source, v$name)
    expect_setequal(calls, c("Michael", "Anna", "Sam", "Missing"))
    expect_equal(unname(sex[c("Mary Parent", "John Parent", "Michael Example",
                              "Anna Example", "Sam Unknown", "Missing Name",
                              "Grace Founder", "Anna Explicit", "Mary Parent_John Parent")]),
                 c("female", "male", "male", "female", NA, NA,
                   "female", "male", NA))
    expect_equal(unname(source[c("Mary Parent", "John Parent", "Michael Example",
                                 "Anna Example", "Sam Unknown", "Grace Founder")]),
                 c("parent_role", "parent_role", "gender_name",
                   "gender_name", NA, "explicit"))
})

test_that("name inference is optional and receives nested gender arguments", {
    skip_if_not_installed("gender")
    seen <- NULL
    testthat::local_mocked_bindings(
        gender = function(names, method, years, ...) {
            seen <<- list(names = names, method = method, years = years)
            data.frame(name = names, gender = "female")
        },
        .package = "gender"
    )
    df <- data.frame(id = "Anna Founder", mother = NA, father = NA)
    r <- make_graph(df, gender_args = list(method = "demo", years = 2000))
    expect_equal(seen, list(names = "Anna", method = "demo", years = 2000))
    expect_equal(igraph::V(r$graph)$sex, "female")
    seen <- NULL
    r <- make_graph(df, infer_from_names = FALSE)
    expect_null(seen)
    expect_true(is.na(igraph::V(r$graph)$sex))
    expect_error(make_graph(df, gender_args = list(names = "Alice")),
                 "supplied internally")
})

test_that("name inference handles hyphenated and cleaned first names", {
    skip_if_not_installed("gender")
    skip_if_not_installed("genderdata")
    calls <- list()
    testthat::local_mocked_bindings(
        gender = function(names, ...) {
            calls[[length(calls) + 1L]] <<- names
            predictions <- data.frame(
                name = c("Klaus", "Dieter", "Anna", "Maria", "Alex",
                         "Sam", "Sam", "Exact-Name", "J\u00fcrgen"),
                gender = c("male", "male", "female", "female", "male",
                           "male", "female", "female", "male")
            )
            predictions[predictions$name %in% names, , drop = FALSE]
        },
        .package = "gender"
    )
    df <- data.frame(
        id = c("Klaus-Dieter Schneider", "Anna-Maria Example",
               "Alex-Maria Example", "Unknown-Anna Example",
               "Klaus\u2011Dieter Example", "Sam-Anna Example",
               "Exact-Name Example", "Anna2 Example",
               "J\u00fcrgen Example", "No-Match Example",
               "Klaus-Dieter Explicit"),
        mother = NA, father = NA,
        sex = c(rep(NA_character_, 10), "female")
    )
    result <- make_graph(df, use_genderize = FALSE)
    v <- igraph::as_data_frame(result$graph, what = "vertices")
    result_sex <- stats::setNames(v$sex, v$name)
    expect_equal(unname(result_sex[df$id]),
                 c("male", "female", NA, "female", "male", NA,
                   "female", "female", "male", NA, "female"))
    expect_setequal(v$name, df$id)
    expect_equal(v$sex_source[v$name == "Klaus-Dieter Schneider"], "gender_name")
    expect_equal(v$sex_source[v$name == "Klaus-Dieter Explicit"], "explicit")
    expect_length(calls, 2)
    expect_true(all(c("Klaus", "Dieter", "Anna", "Maria") %in% calls[[2]]))
    expect_false("Exact" %in% calls[[2]])
})

test_that("genderizeAPI fills only missing sex assignments and receives nested options", {
    skip_if_not_installed("gender")
    skip_if_not_installed("genderizeR")
    testthat::local_mocked_bindings(
        gender = function(names, ...) {
            data.frame(name = intersect(names, "Known"),
                       gender = rep("male", sum(names == "Known")))
        },
        .package = "gender"
    )
    calls <- list()
    testthat::local_mocked_bindings(
        genderizeAPI = function(x, country, apikey, ...) {
            calls[[length(calls) + 1L]] <<- list(x = x, country = country, apikey = apikey)
            predictions <- data.frame(
                name = c("HELLA", "ALBRECHT", "ANNA", "MARIA", "ALEX"),
                gender = c("female", "male", "female", "female", "male")
            )
            list(response = predictions[tolower(predictions$name) %in% x, , drop = FALSE])
        },
        .package = "genderizeR"
    )
    df <- data.frame(
        id = c("Known Child", "Hella Example", "Hella Other", "Albrecht Example",
               "Anna-Maria Example", "Alex-Maria Example", "Missing Example", "Explicit Person"),
        mother = c("Mother Parent", rep(NA_character_, 7)),
        father = c("Father Parent", rep(NA_character_, 7)),
        sex = c(rep(NA_character_, 7), "male")
    )
    # Exercise passage of both option lists through pedigree_from_df().
    result <- pedigree_from_df(
        df, make_graph_args = list(
            gender_args = list(method = "demo"),
            genderizeAPI_args = list(country = "DE", apikey = "test-key")
        ), optimize_pedigree_layout_args = list(n_orders = 1)
    )
    v <- igraph::as_data_frame(result$graph, what = "vertices")
    expect_equal(v$sex[match(df$id, v$name)],
                 c("male", "female", "female", "male", "female", NA, NA, "male"))
    expect_equal(v$sex_source[match(df$id, v$name)],
                 c("gender_name", rep("genderize_api", 4), NA, NA, "explicit"))
    expect_equal(v$sex_source[match(c("Mother Parent", "Father Parent"), v$name)],
                 rep("parent_role", 2))
    expect_true(is.na(v$sex[v$is_couple]))
    expect_length(calls, 2)
    expect_setequal(calls[[1]]$x, c("hella", "albrecht", "anna-maria", "alex-maria", "missing"))
    expect_setequal(calls[[2]]$x, c("anna", "maria", "alex"))
    expect_true(all(vapply(calls, function(x) identical(x$country, "DE") &&
                               identical(x$apikey, "test-key"), logical(1))))
    calls <- list()
    invisible(make_graph(df, gender_args = list(method = "demo"), use_genderize = FALSE))
    invisible(make_graph(df, infer_from_names = FALSE))
    expect_length(calls, 0)
    expect_error(make_graph(df, genderizeAPI_args = list(x = "Alice")), "supplied internally")
    expect_error(make_graph(df, genderizeAPI_args = list(typo = TRUE)), "unsupported argument")
    expect_error(make_graph(df, use_genderize = NA), "TRUE or FALSE")
})

test_that("genderizeAPI batches lookups and retains successful predictions on failure", {
    skip_if_not_installed("gender")
    skip_if_not_installed("genderizeR")
    testthat::local_mocked_bindings(
        gender = function(names, ...) data.frame(name = character(), gender = character()),
        .package = "gender"
    )
    calls <- list()
    testthat::local_mocked_bindings(
        genderizeAPI = function(x, ...) {
            calls[[length(calls) + 1L]] <<- x
            if (length(calls) > 1L) stop("simulated network error")
            list(response = data.frame(name = x, gender = "female"))
        },
        .package = "genderizeR"
    )
    df <- data.frame(id = paste0("Test", letters[1:12], " Example"),
                     mother = NA, father = NA)
    expect_warning(result <- make_graph(df, gender_args = list(method = "demo")),
                   "genderizeAPI\\(\\) request failed")
    v <- igraph::as_data_frame(result$graph, what = "vertices")
    expect_equal(v$sex[match(df$id, v$name)], c(rep("female", 10), NA, NA))
    expect_equal(lengths(calls), c(10L, 2L))
})

test_that("genderizeAPI accepts empty and missing predictions", {
    skip_if_not_installed("gender")
    skip_if_not_installed("genderizeR")
    testthat::local_mocked_bindings(
        gender = function(names, ...) data.frame(name = character(), gender = character()),
        .package = "gender"
    )
    calls <- 0L
    testthat::local_mocked_bindings(
        genderizeAPI = function(x, ...) {
            calls <<- calls + 1L
            if (calls == 1L) return(list(response = data.frame()))
            list(response = data.frame(name = x, gender = NA_character_))
        },
        .package = "genderizeR"
    )
    df <- data.frame(id = c("Unknown Example", "Not-Known Example"), mother = NA, father = NA)
    expect_no_warning(result <- make_graph(df, gender_args = list(method = "demo")))
    expect_true(all(is.na(igraph::V(result$graph)$sex)))
    expect_equal(calls, 2L)
})
