test_family <- function() {
    data.frame(id = c("C", "D", "E"),
               mother = c("A", "A", "C"),
               father = c("B", "B", "F"))
}

test_that("the end-to-end wrapper forwards nested argument lists", {
    result <- pedigree_from_df(use_genderize = FALSE, 
        test_family(),
        make_graph_args = list(
            edge_size_ind = 2,
            assign_generations_args = list(couple_height = 0.25)
        ),
        optimize_pedigree_layout_args = list(
            node_spacing = 1.5, spouse_spacing = 2,
            n_orders = 5, create_layout_args = list(layout = "circle"),
            nloptr_args = list(opts = list(maxeval = 500L))
        ),
        plot_graph_args = list(
            geom_edge_link_args = list(edge_colour = "grey50"),
            geom_node_point_args = list(shape = 15),
            geom_node_text_args = list(colour = "blue", size = 4, repel = FALSE)
        )
    )
    l <- result$layout
    expect_equal(l$gen[l$name == "A_B"], 1.25)
    expect_equal(l$size[!l$is_couple], rep(2, sum(!l$is_couple)))
    x <- stats::setNames(l$x, l$name)
    expect_equal(abs(x["A"] - x["B"]), 2, ignore_attr = TRUE)
    expect_lte(attr(l, "orders_tested"), 5)
    built <- ggplot2::ggplot_build(result$plot)
    expect_true(all(built$data[[1]]$edge_colour == "grey50"))
    expect_true(all(built$data[[2]]$shape == 15))
    expect_true(all(built$data[[3]]$colour == "blue"))
    expect_true(all(built$data[[3]]$size == 4))
})

test_that("nested lists override matching legacy named arguments", {
    result <- pedigree_from_df(use_genderize = FALSE, 
        test_family(), couple_height = 0.75, n_orders = 1,
        label_colour = "red",
        make_graph_args = list(couple_height = 0.25),
        optimize_pedigree_layout_args = list(n_orders = 4),
        plot_graph_args = list(label_colour = "blue", repel = FALSE)
    )
    expect_equal(result$layout$gen[result$layout$name == "A_B"], 1.25)
    expect_true(all(ggplot2::ggplot_build(result$plot)$data[[3]]$colour == "blue"))
    gg <- make_graph(use_genderize = FALSE, test_family(), couple_height = 0.75,
                     assign_generations_args = list(couple_height = 0))
    expect_equal(gg$generations$generation[gg$generations$name == "A_B"], 1)
    plot <- plot_graph(result$layout, label_colour = "red",
                        geom_node_text_args = list(colour = "green", repel = FALSE))
    expect_true(all(ggplot2::ggplot_build(plot)$data[[3]]$colour == "green"))
})

test_that("solver settings are merged without replacing the optimization problem", {
    seen <- NULL
    testthat::local_mocked_bindings(
        nloptr = function(x0, eval_f, eval_g_ineq = NULL, opts, ...) {
            seen <<- opts
            list(solution = x0, status = 1L)
        },
        .package = "nloptr"
    )
    g <- make_graph(use_genderize = FALSE, test_family())$graph
    l <- optimize_pedigree_layout(
        g, n_orders = 1, nloptr_args = list(opts = list(maxeval = 123L))
    )
    expect_s3_class(l, "layout_ggraph")
    expect_equal(seen$maxeval, 123L)
    expect_equal(seen$algorithm, "NLOPT_LD_SLSQP")
    expect_equal(seen$xtol_rel, 1e-9)
})

test_that("internal inputs and invalid option lists are rejected", {
    df <- test_family()
    graph <- make_graph(use_genderize = FALSE, df)$graph
    expect_error(pedigree_from_df(use_genderize = FALSE, df, make_graph_args = list(df = df)),
                 "supplied internally")
    expect_error(pedigree_from_df(use_genderize = FALSE, df, optimize_pedigree_layout_args = list(graph = graph)),
                 "supplied internally")
    expect_error(pedigree_from_df(use_genderize = FALSE, df, plot_graph_args = list(lay_df = NULL)),
                 "supplied internally")
    expect_error(pedigree_from_df(use_genderize = FALSE, df, make_graph_args = list(1)), "named list")
    expect_error(pedigree_from_df(use_genderize = FALSE, df, make_graph_args = list(typo = 1)), "Unknown")
    expect_error(pedigree_from_df(use_genderize = FALSE, df, make_graph_args = list(couple_height = 0, couple_height = 1)),
                 "unique argument names")
    expect_error(pedigree_from_df(use_genderize = FALSE, df, awful_argument = 1), "Unknown or ambiguous")
    expect_error(make_graph(use_genderize = FALSE, df, assign_generations_args = list(edges = NULL)),
                 "supplied internally")
    expect_error(make_graph(use_genderize = FALSE, df, assign_generations_args = list(include_couples = FALSE)),
                 "must be TRUE")
    expect_error(optimize_pedigree_layout(graph, create_layout_args = list(graph = graph)),
                 "supplied internally")
    expect_error(optimize_pedigree_layout(graph, nloptr_args = list(x0 = 0)),
                 "unsupported argument")
    expect_error(optimize_pedigree_layout(graph, nloptr_args = list(opts = list(1))),
                 "named list")
    expect_error(optimize_pedigree_layout(graph,
                                         layout = ggraph::create_layout(graph, layout = "tree"),
                                         create_layout_args = list(layout = "circle")),
                 "must be empty")
})

test_that("name generation forwards sampler options and combines exclusions", {
    for (p in c("igsc", "randomNames", "brathering")) skip_if_not_installed(p)
    calls <- list()
    testthat::local_mocked_bindings(
        pick_randomNames = function(n, names_to_avoid, avoid_chars,
                                     randomNames_args, min_name_nchar, letters_only) {
            calls[[length(calls) + 1L]] <<-
                list(avoid = names_to_avoid, chars = avoid_chars,
                     args = randomNames_args, min = min_name_nchar, letters = letters_only)
            paste0(if (randomNames_args$gender == 0L) "Male" else "Female", seq_len(n))
        },
        .package = "igsc"
    )
    df <- random_pedigree_df(
        3, 10, seed = 42,
        pick_randomNames_args = list(
            names_to_avoid = "Reserved", avoid_chars = "-",
            min_name_nchar = 4, letters_only = TRUE,
            randomNames_args = list(which.names = "first", ethnicity = 5L)
        )
    )
    expect_equal(length(calls), 2)
    expect_equal(calls[[1]]$min, 4)
    expect_true(calls[[1]]$letters)
    expect_equal(calls[[1]]$args$ethnicity, 5L)
    expect_equal(calls[[1]]$args$gender, 0L)
    expect_equal(calls[[2]]$args$gender, 1L)
    expect_setequal(calls[[1]]$chars, c("_", "-"))
    expect_equal(calls[[1]]$avoid, "Reserved")
    expect_setequal(calls[[2]]$avoid, c("Reserved", df$id[startsWith(df$id, "Male")]))
    expect_error(random_pedigree_df(3, 10, pick_randomNames_args = list(n = 99)),
                 "supplied internally")
})

test_that("plot_graph supports text and boxed label geoms with independent arguments", {
    graph <- make_graph(test_family(), infer_from_names = FALSE)$graph
    layout <- optimize_pedigree_layout(graph, n_orders = 5)
    text_plot <- plot_graph(layout, repel = FALSE,
                            geom_node_text_args = list(colour = "blue"))
    expect_true(inherits(text_plot$layers[[3]]$geom, "GeomText"))
    expect_true(all(ggplot2::ggplot_build(text_plot)$data[[3]]$colour == "blue"))

    boxed <- plot_graph(layout, label_geom = "label", repel = FALSE,
                        label_colour = "red", label_size = 3,
                        geom_node_text_args = list(colour = "blue"),
                        geom_node_label_args = list(fill = "ivory", colour = "black", size = 4))
    expect_true(inherits(boxed$layers[[3]]$geom, "GeomLabel"))
    data <- ggplot2::ggplot_build(boxed)$data[[3]]
    expect_setequal(data$label, layout$name[!layout$is_couple])
    expect_true(all(data$fill == "ivory"))
    expect_true(all(data$colour == "black"))
    expect_true(all(data$size == 4))
    expect_no_error(ggplot2::ggplotGrob(boxed))

    result <- pedigree_from_df(
        test_family(), make_graph_args = list(infer_from_names = FALSE),
        optimize_pedigree_layout_args = list(n_orders = 5),
        plot_graph_args = list(label_geom = "label", repel = TRUE,
                               geom_node_label_args = list(fill = "white"))
    )
    expect_true(inherits(result$plot$layers[[3]]$geom, "GeomLabelRepel"))
    expect_no_error(ggplot2::ggplotGrob(result$plot))
    expect_error(plot_graph(layout, label_geom = "invalid"), "arg.*should be one of")
    expect_error(plot_graph(layout, geom_node_label_args = list(1)), "named list")
})
