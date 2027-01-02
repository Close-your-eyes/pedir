example_family <- function() {
    data.frame(
        id = c("C", "D", "G", "H", "I", "J"),
        mother = c("A", "A", "E", "E", "C", "C"),
        father = c("B", "B", "F", "F", "G", "G")
    )
}

check_constraints <- function(graph, layout, node_spacing, spouse_spacing) {
    nm <- igraph::V(graph)$name
    gen <- igraph::V(graph)$gen
    x <- layout$x[match(nm, layout$name)]
    y <- layout$y[match(nm, layout$name)]
    expect_equal(y, -gen)
    # Logical layers remain distinct when their plotted heights coincide.
    layer <- 2 * gen
    for (couple in which(grepl("_", nm, fixed = TRUE))) {
        p <- as.integer(igraph::neighbors(graph, couple, mode = "in"))
        layer[couple] <- 2 * gen[p[1]] + 1
    }
    for (positions in split(x, layer)) {
        expect_true(all(diff(sort(positions)) >= node_spacing - 1e-6))
    }
    for (positions in split(x, gen)) {
        expect_true(all(diff(sort(positions)) >= node_spacing / 2 - 1e-6))
    }
    for (couple in which(grepl("_", nm, fixed = TRUE))) {
        p <- as.integer(igraph::neighbors(graph, couple, mode = "in"))
        expect_equal(x[couple], mean(x[p]), tolerance = 1e-7)
        expect_equal(abs(diff(x[p])), spouse_spacing, tolerance = 1e-7)
    }
    e <- igraph::as_edgelist(graph, names = FALSE)
    crossing <- FALSE
    if (nrow(e) >= 2L) {
        for (i in seq_len(nrow(e) - 1L)) for (j in (i + 1L):nrow(e)) {
            a <- e[i, ]; b <- e[j, ]
            if (layer[a[1]] == layer[b[1]] && a[1] != b[1] && a[2] != b[2]) {
                crossing <- crossing || (x[a[1]] - x[b[1]]) * (x[a[2]] - x[b[2]]) < 0
            }
        }
    }
    expect_false(crossing)
    # Horizontal segments may not pass through any other vertex.
    for (i in seq_len(nrow(e))) {
        a <- e[i, ]
        if (y[a[1]] == y[a[2]]) {
            row <- which(y == y[a[1]])
            between <- x[row] > min(x[a]) + 1e-7 & x[row] < max(x[a]) - 1e-7
            expect_false(any(between))
        }
    }
    expect_equal(attr(layout, "edge_length"),
                 sum(sqrt((x[e[, 1]] - x[e[, 2]])^2 + (y[e[, 1]] - y[e[, 2]])^2)),
                 tolerance = 1e-7)
}

test_that("layout satisfies spouse, spacing and noncrossing constraints", {
    graph <- make_graph(use_genderize = FALSE, example_family())$graph
    l <- optimize_pedigree_layout(graph, node_spacing = 1.5,
                                  spouse_spacing = 2.5, n_orders = 10)
    expect_s3_class(l, "layout_ggraph")
    check_constraints(graph, l, 1.5, 2.5)
    expect_gte(attr(l, "orders_tested"), 1)
    expect_lte(attr(l, "orders_tested"), 10)
})

test_that("random seeds are reproducible and do not alter caller RNG state", {
    graph <- make_graph(use_genderize = FALSE, example_family())$graph
    set.seed(123)
    before <- .Random.seed
    first <- optimize_pedigree_layout(graph, n_orders = 5, seed = 99)
    expect_identical(.Random.seed, before)
    second <- optimize_pedigree_layout(graph, n_orders = 5, seed = 99)
    expect_equal(first$x, second$x)
    expect_equal(attr(first, "edge_length"), attr(second, "edge_length"))
})

test_that("founder-only and disconnected graphs are supported", {
    founder <- make_graph(use_genderize = FALSE, data.frame(id = c("A", "B"), mother = NA, father = NA))$graph
    l <- optimize_pedigree_layout(founder)
    expect_equal(l$y, c(-1, -1))
    expect_equal(diff(sort(l$x)), 1)
    expect_equal(attr(l, "edge_length"), 0)
    one <- make_graph(use_genderize = FALSE, data.frame(id = "A", mother = NA, father = NA))$graph
    l <- optimize_pedigree_layout(one)
    expect_equal(l$x, 0)
    expect_equal(l$y, -1)
    graph <- make_graph(use_genderize = FALSE, data.frame(id = c("C", "Z", "Q"),
                                  mother = c("A", "X", NA),
                                  father = c("B", "Y", NA)))$graph
    l <- optimize_pedigree_layout(graph, n_orders = 5)
    check_constraints(graph, l, 1, 1)
})

test_that("a provided layout can guide the optimization", {
    graph <- make_graph(use_genderize = FALSE, example_family())$graph
    l <- ggraph::create_layout(graph, layout = "tree")
    l <- optimize_pedigree_layout(graph, layout = l, n_orders = 3)
    check_constraints(graph, l, 1, 1)
})

test_that("invalid layouts and unsupported multiple partnerships fail clearly", {
    graph <- make_graph(use_genderize = FALSE, example_family())$graph
    expect_error(optimize_pedigree_layout(graph, spouse_spacing = 0.5), "spouse_spacing")
    expect_error(optimize_pedigree_layout(graph, n_orders = 0), "positive integer")
    expect_error(optimize_pedigree_layout(graph, seed = NA), "seed")
    graph2 <- make_graph(use_genderize = FALSE, data.frame(id = c("C", "D"), mother = c("A", "A"), father = c("B", "X")))$graph
    expect_error(optimize_pedigree_layout(graph2), "at most one couple")
    graph3 <- igraph::set_vertex_attr(graph, "gen", value = rep(1, igraph::vcount(graph)))
    expect_error(optimize_pedigree_layout(graph3), "generations")
})

test_that("the end-to-end function returns a usable plot", {
    result <- pedigree_from_df(use_genderize = FALSE, example_family(), n_orders = 5, label_colour = "black")
    expect_named(result, c("data", "graph", "layout", "plot"))
    expect_s3_class(result$plot, "ggplot")
    expect_no_error(ggplot2::ggplot_build(result$plot))
    expect_no_error(ggplot2::ggplot_build(plot_graph(result$layout, repel = FALSE)))
})

test_that("impossible crossing-free sibling and spouse order is rejected", {
    # Three sibling groups joined in a cycle by three adjacent spouse pairs
    # cannot all be placed consecutively on a single horizontal layer.
    df <- data.frame(
        id = c("a1", "a2", "b1", "b2", "c1", "c2", "x", "y", "z"),
        mother = c("A", "A", "C", "C", "E", "E", "a1", "b2", "c2"),
        father = c("B", "B", "D", "D", "F", "F", "b1", "c1", "a2")
    )
    graph <- make_graph(df, infer_from_names = FALSE)$graph
    expect_error(optimize_pedigree_layout(graph, n_orders = 1), "No crossing-free")
    expect_error(optimize_pedigree_layout_v2(graph, n_orders = 1), "No crossing-free")
})


test_that("custom couple heights preserve y coordinates and optimize the actual lengths", {
    for (h in c(0, 0.1, 0.25, 0.3, 0.5, 0.75, 0.99, 1)) {
        graph <- make_graph(use_genderize = FALSE, example_family(), couple_height = h)$graph
        layout <- optimize_pedigree_layout(graph, n_orders = 15)
        check_constraints(graph, layout, 1, 1)
        for (couple in which(igraph::V(graph)$is_couple)) {
            p <- as.integer(igraph::neighbors(graph, couple, mode = "in"))
            gen <- igraph::V(graph)$gen
            expect_equal(gen[couple] - gen[p[1]], h)
        }
    }
})

test_that("height one enforces nonoverlapping horizontal child edges", {
    df <- data.frame(id = c("C", "D", "E"), mother = "A", father = "B")
    expect_error(optimize_pedigree_layout(make_graph(use_genderize = FALSE, df, couple_height = 1)$graph),
                 "more than two children")
    for (h in c(0, 0.99)) {
        graph <- make_graph(use_genderize = FALSE, df, couple_height = h)$graph
        l <- optimize_pedigree_layout(graph, n_orders = 5)
        check_constraints(graph, l, 1, 1)
    }
    graph <- make_graph(use_genderize = FALSE, df[1, ], couple_height = 1)$graph
    l <- optimize_pedigree_layout(graph, n_orders = 5)
    check_constraints(graph, l, 1, 1)
})

test_that("height one handles disconnected families and isolated individuals", {
    graph <- make_graph(use_genderize = FALSE, data.frame(id = c("C", "Z", "Q"),
                                  mother = c("A", "X", NA),
                                  father = c("B", "Y", NA)),
                        couple_height = 1)$graph
    l <- optimize_pedigree_layout(graph, n_orders = 10)
    check_constraints(graph, l, 1, 1)
})

test_that("the end-to-end function forwards couple_height", {
    for (h in c(0, 0.25, 1)) {
        result <- pedigree_from_df(use_genderize = FALSE, example_family(), couple_height = h, n_orders = 15)
        check_constraints(result$graph, result$layout, 1, 1)
        expect_no_error(ggplot2::ggplot_build(result$plot))
    }
})

test_that("inconsistent couple heights are rejected", {
    graph <- make_graph(use_genderize = FALSE, example_family(), couple_height = 0.25)$graph
    gen <- igraph::V(graph)$gen
    gen[which(igraph::V(graph)$is_couple)[1]] <- 1.75
    graph <- igraph::set_vertex_attr(graph, "gen", value = gen)
    expect_error(optimize_pedigree_layout(graph), "common couple_height")
})

test_that("v2 preserves the public interface and the selected order", {
    expect_identical(formals(optimize_pedigree_layout_v2),
                     formals(optimize_pedigree_layout))
    # Include unrelated founders, ties in the initial layout, and
    # transitivity constraints among members of a large sibling group.
    family <- data.frame(id = c(paste0("S", 1:6), "X", "Y", "Z"),
                         mother = c(rep("A", 6), "S1", "S2", NA),
                         father = c(rep("B", 6), "P", "Q", NA))
    graph <- make_graph(family, infer_from_names = FALSE)$graph
    n <- igraph::vcount(graph)
    initial <- ggraph::create_layout(graph, layout = "manual",
                                    x = seq_len(n) %% 3, y = numeric(n))
    for (seed in c(1L, 42L)) {
        args <- list(graph = graph, layout = initial, seed = seed, n_orders = 12L,
                     node_spacing = 0.8, spouse_spacing = 1.7)
        reference <- do.call(optimize_pedigree_layout, args)
        result <- do.call(optimize_pedigree_layout_v2, args)
        expect_s3_class(result, "layout_ggraph")
        expect_identical(result$name, reference$name)
        expect_equal(result$x, reference$x)
        expect_equal(result$y, reference$y)
        for (attribute in c("edge_length", "orders_tested", "solver_status")) {
            expect_equal(attr(result, attribute), attr(reference, attribute))
        }
        check_constraints(graph, result, 0.8, 1.7)
    }
})

test_that("v2 preserves spacing at shared heights and caller RNG behavior", {
    for (h in c(0, 0.25, 1)) {
        graph <- make_graph(example_family(), couple_height = h,
                            infer_from_names = FALSE)$graph
        set.seed(319)
        before <- .Random.seed
        result <- optimize_pedigree_layout_v2(graph, seed = 12L, n_orders = 50L)
        expect_identical(.Random.seed, before)
        check_constraints(graph, result, 1, 1)

        # With seed = NULL, even repeated orders consume random draws.
        reference <- optimize_pedigree_layout(graph, seed = NULL, n_orders = 80L)
        after <- .Random.seed
        set.seed(319)
        actual <- optimize_pedigree_layout_v2(graph, seed = NULL, n_orders = 80L)
        expect_identical(.Random.seed, after)
        expect_equal(actual$x, reference$x)
        expect_equal(attr(actual, "orders_tested"), attr(reference, "orders_tested"))
    }
})

test_that("v2 handles founders and rejects impossible or invalid layouts", {
    founders <- data.frame(id = c("A", "B"), mother = NA, father = NA)
    graph <- make_graph(founders, infer_from_names = FALSE)$graph
    expect_equal(attr(optimize_pedigree_layout_v2(graph), "edge_length"), 0)
    expect_error(optimize_pedigree_layout_v2(graph, n_orders = 0), "positive integer")
    expect_error(optimize_pedigree_layout_v2(graph, nloptr_args = list(x0 = 0)),
                 "unsupported argument")
    family <- data.frame(id = c("C", "D", "E"), mother = "A", father = "B")
    graph <- make_graph(family, couple_height = 1, infer_from_names = FALSE)$graph
    expect_error(optimize_pedigree_layout_v2(graph), "more than two children")
})

test_that("v2 reuses equivalent default fits and honors custom solver calls", {
    calls <- 0L
    testthat::local_mocked_bindings(
        nloptr = function(x0, eval_f, opts, ...) {
            calls <<- calls + 1L
            list(solution = x0, status = 1L)
        },
        .package = "nloptr"
    )
    family <- data.frame(id = "C", mother = "A", father = "B")
    graph <- make_graph(family, infer_from_names = FALSE)$graph
    result <- optimize_pedigree_layout_v2(graph, n_orders = 10L)
    expect_equal(attr(result, "orders_tested"), 2L)
    expect_equal(calls, 1L)
    calls <- 0L
    optimize_pedigree_layout_v2(graph, n_orders = 10L,
                                nloptr_args = list(opts = list(maxeval = 20L)))
    expect_equal(calls, 2L)
})
