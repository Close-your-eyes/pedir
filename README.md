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
  make_graph_args = list(couple_height = 0.25),
  optimize_pedigree_layout_args = list(
    node_spacing = 1,
    spouse_spacing = 1.5,
    n_orders = 100,
    nloptr_args = list(opts = list(maxeval = 1500L))
  ),
  plot_graph_args = list(
    geom_node_text_args = list(colour = "black", size = 3)
  )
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

Each named argument list is passed to the corresponding sub-function.
These lists can themselves contain options for nested sub-functions:
`assign_generations_args` in `make_graph_args`, `create_layout_args` and
`nloptr_args` in `optimize_pedigree_layout_args`, and the
`geom_*_args` lists in `plot_graph_args`. For the random generator,
`pick_randomNames_args` configures the sampler, including its nested
`randomNames_args`.

Earlier named calls (such as `pedigree_from_df(family, n_orders = 100)`)
still work. Explicit argument lists take precedence over matching
legacy named options. Internally constructed data, graph, layout and solver
problem arguments cannot be overridden.

The functions also work independently:

```r
pedigree <- make_graph(family)
pedigree$generations
layout <- optimize_pedigree_layout(pedigree$graph)
plot_graph(layout)
```

For faster layout calculations, especially with wide generations, use
`layout <- optimize_pedigree_layout_v2(pedigree$graph)`. It accepts the
same arguments and returns the same layout format. The original function
remains available and is still used by `pedigree_from_df()`. To time both
versions on the same inputs, run `Rscript tools/benchmark-layout.R` from
the package root.

To draw boxed labels instead of plain text, use `label_geom = "label"`:

```r
plot_graph(layout, label_geom = "label",
           geom_node_label_args = list(fill = "white", colour = "black"))
```

The same options can be supplied within `pedigree_from_df()` via
`plot_graph_args`. Plain text remains the default.

The data frame must contain `id`, `mother`, and `father` columns.
Use unique identifiers without underscores (underscores separate parents
in couple-node names). Both parents may be missing for a founder; a single
missing parent is not supported. An optional `sex` column accepts 1/M/male,
2/F/female, or unknown values (see `?make_graph`). Explicit values
take precedence over mother/father role inference. Remaining unknown
individuals are classified using `gender::gender()` on their first
names when the optional packages are installed. Set
`make_graph_args = list(infer_from_names = FALSE)` to disable these
name-based estimates. The vertex attribute `sex_source` distinguishes
explicit records, parent roles and name-based estimates. Unrecognized
hyphenated first names (such as Klaus-Dieter) are classified by their
components when the available component classifications agree.

If sex remains missing, the default fallback uses the optional package
`genderizeR` and its `genderizeAPI()` function. Only unique unresolved
first names or their components are sent to genderize.io; full identifiers
are not sent. Use `use_genderize = FALSE` in `make_graph_args` for
local-only inference with the default gender method. The API can be
configured through `genderizeAPI_args`:

```r
pedigree <- pedigree_from_df(
  family,
  make_graph_args = list(
    genderizeAPI_args = list(country = "DE", apikey = Sys.getenv("GENDERIZE_API_KEY"))
  )
)
```

Successful API estimates have `sex_source = "genderize_api"`. The service
may require an API key and has usage limits. API failures leave remaining
unknown sex values missing without discarding earlier assignments.

Individuals have integer generations; couple nodes are placed at the
parents' generation plus `couple_height` (0 to 1, default 0.1 in `make_graph()`).
At 0, spouse connectors are horizontal. At 1, child connectors are
horizontal; couples with more than two children cannot be drawn without
overlapping straight edges at that height. Use a value below 1 when
necessary. Each connected component begins at generation 1 independently.
The layout keeps spouses equally spaced with a centered couple, separates
vertices on each layer, and finds an ordering without edge crossings.
The optimizer currently requires at most one couple per individual.

For each candidate ordering, the package minimizes the sum of Euclidean edge
lengths. The best feasible layout among the attempted orderings is returned;
increasing `n_orders` can improve the result but does not certify a global
minimum. Label repulsion is separate from the graph-layout constraints.

## License

GPL-3.
