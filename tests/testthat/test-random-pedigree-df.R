skip_name_packages <- function() {
    for (p in c("igsc", "randomNames", "brathering")) {
        testthat::skip_if_not_installed(p)
    }
}

test_that("a random pedigree has the exact requested dimensions and generations", {
    skip_name_packages()
    for (g in 1:6) {
        for (n in unique(c(2 * g - 1, 2 * g, 30))) {
            df <- random_pedigree_df(g, n, seed = 42)
            expect_named(df, c("mother", "father", "id"))
            expect_equal(nrow(df), n)
            expect_equal(length(unique(df$id)), n)
            expect_false(any(grepl("_", df$id, fixed = TRUE)))
            expect_true(all(nzchar(df$id)))
            expect_true(all(is.na(df$mother) == is.na(df$father)))
            expect_true(all(stats::na.omit(df$mother) %in% df$id))
            expect_true(all(stats::na.omit(df$father) %in% df$id))
            graph <- make_graph(use_genderize = FALSE, df)$graph
            gen <- igraph::V(graph)$gen[!igraph::V(graph)$is_couple]
            expect_equal(sort(unique(gen)), as.numeric(seq_len(g)))
            expect_equal(sum(!igraph::V(graph)$is_couple), n)
            if (g > 1L) expect_equal(igraph::components(graph)$no, 1L)
            pairs <- unique(df[!is.na(df$mother), c("mother", "father")])
            expect_false(anyDuplicated(c(pairs$mother, pairs$father)) > 0L)
        }
    }
})

test_that("generated pedigrees can be laid out and plotted", {
    skip_name_packages()
    for (seed in 1:5) {
        df <- random_pedigree_df(4, 25, seed = seed)
        result <- pedigree_from_df(use_genderize = FALSE, df, n_orders = 3)
        expect_s3_class(result$layout, "layout_ggraph")
        expect_s3_class(result$plot, "ggplot")
        expect_no_error(ggplot2::ggplot_build(result$plot))
    }
})

test_that("seeding is reproducible and leaves the caller's RNG state alone", {
    skip_name_packages()
    set.seed(123)
    before <- .Random.seed
    first <- random_pedigree_df(4, 30, seed = 42)
    expect_identical(.Random.seed, before)
    expect_identical(first, random_pedigree_df(4, 30, seed = 42))
    expect_false(identical(first, random_pedigree_df(4, 30, seed = 43)))
    random_pedigree_df(4, 30)
    expect_false(identical(.Random.seed, before))
})

test_that("invalid count combinations and seeds are rejected", {
    expect_error(random_pedigree_df(0, 10), "positive integers")
    expect_error(random_pedigree_df(2.5, 10), "positive integers")
    expect_error(random_pedigree_df(4, 6), "At least")
    expect_error(random_pedigree_df(3, NA), "positive integers")
    expect_error(random_pedigree_df(3, 10, seed = NA), "seed")
    expect_error(random_pedigree_df(3, 10, randomNames_args = list(gender = 1)), "gender or n")
    expect_error(random_pedigree_df(3, 10, randomNames_args = list(which.names = "last")), "first")
    expect_error(random_pedigree_df(3, 10, randomNames_args = list(return.complete.data = TRUE)), "FALSE")
})


test_that("name sampling uses gender-specific arguments and avoids shared names", {
    skip_name_packages()
    calls <- list()
    testthat::local_mocked_bindings(
        pick_randomNames = function(n, names_to_avoid = NULL, avoid_chars,
                                    randomNames_args) {
            gender <- randomNames_args$gender
            calls[[length(calls) + 1L]] <<- list(gender = gender,
                                                 avoid = names_to_avoid)
            prefix <- if (gender == 0L) "Male" else "Female"
            paste0(prefix, seq_len(n))
        },
        .package = "igsc"
    )
    df <- random_pedigree_df(3, 10, seed = 42)
    expect_equal(vapply(calls, function(x) x$gender, integer(1)), c(0L, 1L))
    expect_setequal(calls[[2]]$avoid, df$id[startsWith(df$id, "Male")])
    expect_true(all(startsWith(stats::na.omit(df$mother), "Female")))
    expect_true(all(startsWith(stats::na.omit(df$father), "Male")))
})

test_that("full names are supported through randomNames_args", {
    skip_name_packages()
    df <- random_pedigree_df(
        3, 15, seed = 42,
        randomNames_args = list(which.names = "both",
                               name.order = "first.last", name.sep = " ")
    )
    expect_true(all(grepl(" ", df$id, fixed = TRUE)))
    expect_equal(length(unique(df$id)), 15L)
    expect_no_error(make_graph(use_genderize = FALSE, df))
})
