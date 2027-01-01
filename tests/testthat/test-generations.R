test_that("generation differences are correct in both modes", {
    edges <- data.frame(
        from = c("A", "B", "A_B", "C", "D", "C_D"),
        to = c("A_B", "A_B", "C", "C_D", "C_D", "E")
    )
    g <- assign_generations(edges, intermediate = FALSE)
    expect_equal(stats::setNames(g$generation, g$name),
                 c(A = 1, B = 1, C = 2, D = 2, E = 3))
    g <- assign_generations(edges, intermediate = TRUE)
    gen <- stats::setNames(g$generation, g$name)
    expect_equal(unname(gen[c("A_B", "C_D", "E")]), c(1.5, 2.5, 3))
    expect_equal(assign_generations(edges, intermediate = TRUE, include_couples = FALSE)$generation,
                 assign_generations(edges, intermediate = FALSE)$generation)
    g <- assign_generations(edges, intermediate = FALSE, include_couples = TRUE)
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


test_that("couple height changes only couple positions", {
    edges <- data.frame(
        from = c("A", "B", "A_B", "C", "D", "C_D", "A_B"),
        to = c("A_B", "A_B", "C", "C_D", "C_D", "E", "D")
    )
    expected_individuals <- c(A = 1, B = 1, C = 2, D = 2, E = 3)
    for (h in c(0, 0.1, 0.25, 0.3, 0.5, 0.9, 1)) {
        result <- assign_generations(edges, couple_height = h)
        gen <- stats::setNames(result$generation, result$name)
        expect_equal(gen[names(expected_individuals)], expected_individuals)
        expect_equal(unname(gen[c("A_B", "C_D")]), c(1 + h, 2 + h))
        no_couples <- assign_generations(edges, include_couples = FALSE,
                                          couple_height = h)
        expect_equal(stats::setNames(no_couples$generation, no_couples$name),
                     expected_individuals)
    }
    default <- assign_generations(edges)
    explicit <- assign_generations(edges, couple_height = 0.5)
    expect_identical(default, explicit)
    no_intermediate <- assign_generations(edges, intermediate = FALSE,
                                           include_couples = TRUE,
                                           couple_height = 0.75)
    expect_equal(no_intermediate$generation[no_intermediate$name == "A_B"], 1)
})

test_that("couple height is validated", {
    edges <- data.frame(from = c("A", "B", "A_B"), to = c("A_B", "A_B", "C"))
    for (h in list(-0.1, 1.1, NA_real_, Inf, "0.5", c(0, 1), NULL)) {
        expect_error(assign_generations(edges, couple_height = h),
                     "couple_height must be a finite number between 0 and 1")
    }
})
