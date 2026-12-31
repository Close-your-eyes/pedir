test_that("generation differences are correct in both modes", {
    edges <- data.frame(
        from = c("A", "B", "A_B", "C", "D", "C_D"),
        to = c("A_B", "A_B", "C", "C_D", "C_D", "E")
    )
    g <- assign_generations(edges)
    expect_equal(stats::setNames(g$generation, g$name),
                 c(A = 1, B = 1, C = 2, D = 2, E = 3))
    g <- assign_generations(edges, intermediate = TRUE)
    gen <- stats::setNames(g$generation, g$name)
    expect_equal(unname(gen[c("A_B", "C_D", "E")]), c(1.5, 2.5, 3))
    expect_equal(assign_generations(edges, intermediate = TRUE, include_couples = FALSE)$generation,
                 assign_generations(edges)$generation)
    g <- assign_generations(edges, include_couples = TRUE)
    expect_equal(g$generation[g$name == "A_B"], 1)
})

test_that("disconnected components normalize independently", {
    edges <- data.frame(from = c("A", "B", "A_B", "X", "Y", "X_Y"),
                        to = c("A_B", "A_B", "C", "X_Y", "X_Y", "Z"))
    g <- assign_generations(edges, intermediate = TRUE)
    gen <- stats::setNames(g$generation, g$name)
    expect_equal(unname(gen[c("A", "X", "C", "Z")]), c(1, 1, 2, 2))
})

test_that("malformed and inconsistent edge lists fail informatively", {
    expect_error(assign_generations(data.frame(a = "x", b = "y")), "from and to")
    expect_error(assign_generations(data.frame(from = "A", to = "B")), "individual and a couple")
    expect_error(assign_generations(data.frame(from = NA, to = "A_B")), "non-missing")
    expect_error(assign_generations(data.frame(from = "A", to = "A_B"), intermediate = NA), "TRUE or FALSE")
    cycle <- data.frame(from = c("A", "B", "A_B"), to = c("A_B", "A_B", "A"))
    expect_error(assign_generations(cycle), "Conflicting generation assignment")
    empty <- assign_generations(data.frame(from = character(), to = character()), TRUE)
    expect_equal(nrow(empty), 0L)
    expect_named(empty, c("name", "generation"))
})
