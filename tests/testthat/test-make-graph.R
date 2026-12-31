test_that("make_graph builds unique edges and vertex attributes", {
    df <- data.frame(
        id = c("C", "C", "D", "E", "X", "Y"),
        mother = c("A", "A", "A", "C", 0, NA),
        father = c("B", "B", "B", "F", 0, NA),
        sex = c(2, 2, 1, NA, NA, "F")
    )
    r <- make_graph(df, edge_size_couple = 0.1, edge_size_ind = 2)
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

test_that("explicit sex is retained without gender guessing", {
    df <- data.frame(id = c("A", "C", "D"), mother = c(NA, "A", "A"),
                     father = c(NA, "B", "B"), sex = c("M", NA, "2"))
    r <- make_graph(df)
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
