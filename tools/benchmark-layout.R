# Run from the package root with Rscript --vanilla tools/benchmark-layout.R.
# Exclude graph construction, warm up both functions, then alternate runs.
for (file in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(file)

compare_layouts <- function(family, attempts, repetitions = 5L) {
    graph <- make_graph(family, infer_from_names = FALSE)$graph
    run <- function(fun) fun(graph, n_orders = attempts, seed = 1L)
    functions <- list(optimize_pedigree_layout, optimize_pedigree_layout_v2)
    result <- lapply(functions, run)
    for (field in c("x", "y")) {
        stopifnot(isTRUE(all.equal(result[[1]][[field]], result[[2]][[field]])))
    }
    for (field in c("edge_length", "orders_tested", "solver_status")) {
        stopifnot(isTRUE(all.equal(attr(result[[1]], field), attr(result[[2]], field))))
    }
    seconds <- matrix(0, repetitions, 2L)
    for (i in seq_len(repetitions)) {
        for (j in if (i %% 2L) 1:2 else 2:1) {
            seconds[i, j] <- system.time(run(functions[[j]]), gcFirst = FALSE)[["elapsed"]]
        }
    }
    med <- apply(seconds, 2L, median)
    data.frame(individuals = sum(!igraph::V(graph)$is_couple), attempts = attempts,
               orders = attr(result[[1]], "orders_tested"),
               v1_seconds = med[1], v2_seconds = med[2], speedup = med[1] / med[2])
}

siblings <- data.frame(id = paste0("S", 1:20), mother = "A", father = "B")
print(compare_layouts(siblings, 5L))
# The package's random generator uses the optional name packages.
if (all(vapply(c("igsc", "randomNames", "brathering"), requireNamespace,
               logical(1), quietly = TRUE))) {
    print(compare_layouts(random_pedigree_df(5, 50, seed = 42), 100L))
}
