# pedir

Create generation-aligned pedigree graphs and optimize their horizontal layout.

## Example

```r
library(pedir)

family <- data.frame(
  id     = c("C", "D", "E"),
  mother = c("A", "A", "C"),
  father = c("B", "B", "F")
)

pedigree <- pedigree_from_df(
  family,
  node_spacing = 1,
  spouse_spacing = 1.5,
  n_orders = 100
)

pedigree$plot
pedigree$layout
attr(pedigree$layout, "edge_length")
```

To generate synthetic input for testing:

```r
family <- random_pedigree_df(
  n_generations = 5,
  n_individuals = 50,
  seed = 42
)
pedigree_from_df(family)$plot
```

The generator requires the optional packages `igsc`, `randomNames`, and
`brathering`. It returns three columns: `mother`, `father`, and `id`,
with unique, randomly generated first names. To use full names instead,
supply `randomNames_args = list(which.names = "both", name.order = "first.last",
name.sep = " ")`.

The individual count includes founders and spouses. At least
`2 * n_generations - 1` individuals are required.

The functions also work independently:

```r
pedigree <- make_graph(family)
pedigree$generations
layout <- optimize_pedigree_layout(pedigree$graph)
plot_graph(layout)
```

The data frame must contain `id`, `mother`, and `father` columns.
Use unique identifiers without underscores (underscores separate parents
in couple-node names). Both parents may be missing for a founder; a single
missing parent is not supported. An optional `sex` column accepts 1/M/male,
2/F/female, or unknown values (see `?make_graph`).

Individuals have integer generations; couple nodes have half-integer
generations. Each connected component begins at generation 1 independently.
The layout keeps spouses equally spaced with a centered couple, separates
vertices on each layer, and finds an ordering without edge crossings.
The optimizer currently requires at most one couple per individual.

For each candidate ordering, the package minimizes the sum of Euclidean edge
lengths. The best feasible layout among the attempted orderings is returned;
increasing `n_orders` can improve the result but does not certify a global
minimum. Label repulsion is separate from the graph-layout constraints.

## License

GPL-3.
