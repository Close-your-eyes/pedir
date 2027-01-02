#' Optimize horizontal positions in a generation-aligned pedigree
#'
#' Compute horizontal coordinates for a directed pedigree graph with
#' intermediate couple nodes, holding the vertical coordinates at the
#' negative values of the assigned genealogical generations.
#'
#' @param graph A directed igraph graph with unique vertex names and
#'   numeric vertex attribute `gen`, as returned by [make_graph()].
#'   Individuals have integer generations. Each couple has generation
#'   equal to its parents' generation plus a common height between
#'   0 and 1, as set by `couple_height` in [make_graph()].
#' @param layout Optional initial ggraph layout of the same graph.
#'   Only its horizontal order is used to guide the first candidate;
#'   both coordinates are replaced. Defaults to a tree layout.
#' @param node_spacing Positive minimum horizontal distance between
#'   vertices in the same logical generation layer, in layout units.
#'   Individuals and couple nodes occupy separate logical layers,
#'   even if their plotted heights coincide.
#' @param spouse_spacing Fixed horizontal distance between the two
#'   parents of a couple, in layout units. Must be at least
#'   `node_spacing`. Defaults to `node_spacing`.
#' @param n_orders Positive integer number of candidate order attempts.
#'   Repeated orders are skipped. More attempts may find shorter layouts.
#' @param seed Integer random seed for reproducibility, or `NULL` to
#'   use the current random number state. When a seed is supplied,
#'   the caller's random number state is restored on exit.
#' @param create_layout_args Named list of options for
#'   `ggraph::create_layout()`, such as `list(layout = "sugiyama")`.
#'   Used to build the initial layout when `layout` is not supplied.
#'   A tree layout is used by default (manual layout for edgeless graphs).
#' @param nloptr_args Named list of options for `nloptr::nloptr()`.
#'   Supply solver options under `opts`, for example
#'   `list(opts = list(maxeval = 2000L))`. The provided solver options
#'   are merged with the default SLSQP settings. Objective, constraints,
#'   initial coordinates and bounds are controlled internally.
#'
#' @details
#' The algorithm solves pairwise ordering constraints using
#' satisfiability search. For each feasible ordering, it then minimizes
#' the sum of Euclidean edge lengths with the SLSQP solver in nloptr.
#' Spouses are adjacent and exactly `spouse_spacing` apart, their
#' couple vertex is centered between them, all vertices in the same
#' layer are separated by at least `node_spacing`, and straight edges
#' do not cross except at a shared endpoint. The function errors if
#' there is no ordering satisfying the constraints. The actual couple
#' height is used in the Euclidean edge-length objective. Height 0
#' produces horizontal spouse edges. At height 1, child edges are
#' horizontal: couples with more than two children cannot be drawn
#' without overlapping straight edges and are rejected. For one or two
#' children, the optimizer also enforces adjacency of the couple and
#' its children on the shared plotted row, with at least half
#' `node_spacing` between individual and couple vertices. Use a height
#' below 1 if the horizontal-edge constraints are infeasible.
#'
#' Each couple must have exactly two distinct incoming parents. An
#' individual may be a parent in at most one couple in the graph.
#' Isolated individuals are supported. An edgeless graph is laid out
#' directly without an optimization step.
#'
#' The continuous objective is convex for each fixed ordering, but
#' only a sample of feasible orders is optimized. The returned layout
#' is the shortest among those tested, not a certified global optimum.
#' The spacing constraints are enforced to numerical tolerance.
#'
#' `optimize_pedigree_layout_v2()` accepts the same arguments and uses
#' the same order preferences and solver settings. It processes ordering
#' constraints in batches and computes vertex ranks directly. With default
#' solver options, orders that differ only by swapping spouses who are
#' both founders share a coordinate fit. Each distinct order still counts
#' toward `orders_tested`.
#'
#' @return A ggraph layout containing optimized `x` and `y`
#'   coordinates. Its attributes are `edge_length` (total Euclidean
#'   edge length), `orders_tested` (number of distinct candidate
#'   orders), and `solver_status` (the nloptr status code for the
#'   selected order, or `NA` if no optimizer solution was accepted).
#' @seealso [assign_generations()], [make_graph()], [plot_graph()]
#' @export
#'
#' @examples
#' family <- data.frame(id = c("C", "D"),
#'                      mother = c("A", "A"),
#'                      father = c("B", "B"))
#' graph <- make_graph(family, use_genderize = FALSE)$graph
#' layout <- optimize_pedigree_layout(graph, n_orders = 5)
#' layout[, c("name", "x", "y")]
#' attr(layout, "edge_length")
#' layout_v2 <- optimize_pedigree_layout_v2(graph, n_orders = 5)
#' attr(layout_v2, "edge_length")
optimize_pedigree_layout <- function(graph,
                                     layout = NULL,
                                     node_spacing = 1,
                                     spouse_spacing = node_spacing,
                                     n_orders = 250L,
                                     seed = 1L,
                                     create_layout_args = list(),
                                     nloptr_args = list()) {
    optimize_layout_impl(graph, layout, node_spacing, spouse_spacing, n_orders,
                         seed, create_layout_args, nloptr_args, fast = FALSE)
}

#' @rdname optimize_pedigree_layout
#' @export
optimize_pedigree_layout_v2 <- function(graph,
                                        layout = NULL,
                                        node_spacing = 1,
                                        spouse_spacing = node_spacing,
                                        n_orders = 250L,
                                        seed = 1L,
                                        create_layout_args = list(),
                                        nloptr_args = list()) {
    optimize_layout_impl(graph, layout, node_spacing, spouse_spacing, n_orders,
                         seed, create_layout_args, nloptr_args, fast = TRUE)
}

optimize_layout_impl <- function(graph, layout, node_spacing, spouse_spacing,
                                 n_orders, seed, create_layout_args, nloptr_args,
                                 fast) {
    if (!igraph::is_igraph(graph) || !igraph::is_directed(graph)) {
        stop("graph must be a directed igraph graph.", call. = FALSE)
    }
    create_layout_args <- validate_subfunction_args(
        create_layout_args, "create_layout_args", ggraph::create_layout,
        reserved = "graph"
    )
    if (!is.null(layout) && length(create_layout_args)) {
        stop("create_layout_args must be empty when an initial layout is supplied.",
             call. = FALSE)
    }
    nloptr_args <- validate_subfunction_args(nloptr_args, "nloptr_args",
                                          allowed = "opts")
    solver_opts <- list(algorithm = "NLOPT_LD_SLSQP",
                        xtol_rel = 1e-9, ftol_rel = 1e-10, maxeval = 1000L)
    if ("opts" %in% names(nloptr_args)) {
        opts <- validate_subfunction_args(nloptr_args$opts, "nloptr_args$opts")
        solver_opts <- overlay_subfunction_args(solver_opts, opts)
    }
    reuse <- fast && !length(nloptr_args)
    nloptr_args$opts <- solver_opts

    n <- igraph::vcount(graph)
    gen <- igraph::vertex_attr(graph, "gen")
    nm <- igraph::vertex_attr(graph, "name")
    e <- igraph::as_edgelist(graph, names = FALSE)
    if (!n || length(nm) != n || anyNA(nm) || any(!nzchar(nm)) ||
        anyDuplicated(nm) || length(gen) != n || !is.numeric(gen) ||
        any(!is.finite(gen))) {
        stop("The graph must have unique, nonempty names and numeric generations.",
             call. = FALSE)
    }
    is_couple <- grepl("_", nm, fixed = TRUE)
    couples <- which(is_couple)
    if (!is.numeric(node_spacing) || length(node_spacing) != 1L ||
        !is.finite(node_spacing) || node_spacing <= 0 ||
        !is.numeric(spouse_spacing) || length(spouse_spacing) != 1L ||
        !is.finite(spouse_spacing) || spouse_spacing < node_spacing) {
        stop("spouse_spacing must be at least node_spacing > 0.", call. = FALSE)
    }
    if (!is.numeric(n_orders) || length(n_orders) != 1L ||
        !is.finite(n_orders) || n_orders < 1L ||
        n_orders > .Machine$integer.max || n_orders != floor(n_orders)) {
        stop("n_orders must be a positive integer.", call. = FALSE)
    }
    if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L ||
        !is.finite(seed) || abs(seed) > .Machine$integer.max ||
        seed != trunc(seed))) {
        stop("seed must be an integer or NULL.", call. = FALSE)
    }
    if (any(is_couple[e[, 1]] == is_couple[e[, 2]]) ||
        anyDuplicated(data.frame(from = e[, 1], to = e[, 2]))) {
        stop("Expected unique individual-to-couple and couple-to-child edges.",
             call. = FALSE)
    }
    parents <- lapply(couples, function(c) unique(e[e[, 2] == c, 1]))
    if (any(lengths(parents) != 2L) ||
        anyDuplicated(unlist(parents))) {
        stop("This layout requires two parents per couple and at most one couple per individual.",
             call. = FALSE)
    }

    # Keep logical generation layers separate from plotted y positions.
    # This matters especially at heights 0 and 1, where two logical layers
    # occupy the same vertical coordinate.
    individuals <- which(!is_couple)
    if (any(abs(gen[individuals] - round(gen[individuals])) > 1e-8)) {
        stop("Individuals must have integer generations.", call. = FALSE)
    }
    gen[individuals] <- round(gen[individuals])
    parent_gen <- vapply(parents, function(v) {
        if (gen[v[1]] != gen[v[2]]) {
            stop("Both parents of each couple must have the same generation.",
                 call. = FALSE)
        }
        gen[v[1]]
    }, numeric(1))

    h <- 0.5
    if (length(couples)) {
        heights <- gen[couples] - parent_gen
        if (any(heights < -1e-8 | heights > 1 + 1e-8) ||
            any(abs(heights - heights[1]) > 1e-8)) {
            stop("Couple generations must use a common couple_height between 0 and 1.",
                 call. = FALSE)
        }
        h <- min(1, max(0, heights[1]))
        gen[couples] <- parent_gen + h
    }
    layer <- 2 * gen
    layer[couples] <- 2 * parent_gen + 1
    if (any(layer[e[, 2]] - layer[e[, 1]] != 1)) {
        stop("Use assign_generations(..., intermediate = TRUE) for consistent generations.",
             call. = FALSE)
    }
    children <- lapply(couples, function(c) unique(e[e[, 1] == c, 2]))
    if (h == 1 && any(lengths(children) > 2L)) {
        stop("couple_height = 1 cannot draw more than two children with nonoverlapping horizontal edges. Use a height below 1.",
             call. = FALSE)
    }

    # Preserve the caller's RNG state when using a reproducible seed.
    if (!is.null(seed)) {
        had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
        on.exit({
            if (had_seed) {
                assign(".Random.seed", old_seed, envir = .GlobalEnv)
            } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
                rm(".Random.seed", envir = .GlobalEnv)
            }
        }, add = TRUE)
        set.seed(seed)
    }

    if (is.null(layout)) {
        layout_defaults <- list(layout = if (nrow(e)) "tree" else "manual")
        if (!nrow(e) &&
            (!"layout" %in% names(create_layout_args) ||
             identical(create_layout_args$layout, "manual"))) {
            layout_defaults$x <- seq_len(n)
            layout_defaults$y <- -gen
        }
        create_layout_args <- overlay_subfunction_args(layout_defaults,
                                                      create_layout_args)
        layout <- do.call(ggraph::create_layout,
                          c(list(graph = graph), create_layout_args))
    }
    idx <- match(nm, layout$name)
    if (!inherits(layout, "layout_ggraph") || nrow(layout) != n ||
        anyNA(idx) || length(layout$x) != n || any(!is.finite(layout$x))) {
        stop("layout must be a ggraph layout of the same named vertices.",
             call. = FALSE)
    }
    layout_graph <- attr(layout, "graph")
    sorted_edges <- function(g) {
        x <- igraph::as_edgelist(g, names = TRUE)
        unname(x[order(x[, 1], x[, 2]), , drop = FALSE])
    }
    if (!igraph::is_igraph(layout_graph) ||
        !igraph::is_directed(layout_graph) ||
        !identical(sorted_edges(graph), sorted_edges(layout_graph))) {
        stop("layout must represent the same directed edges as graph.", call. = FALSE)
    }
    layout$gen[idx] <- gen
    layout$is_couple[idx] <- is_couple

    # Founder-only pedigrees need no ordering or edge-length optimization.
    if (!nrow(e)) {
        x <- numeric(n)
        for (v in split(seq_len(n), gen)) {
            v <- v[order(layout$x[idx][v], nm[v])]
            x[v] <- (seq_along(v) - mean(seq_along(v))) * node_spacing
        }
        layout$x[idx] <- x
        layout$y[idx] <- -gen
        attr(layout, "edge_length") <- 0
        attr(layout, "orders_tested") <- 1L
        attr(layout, "solver_status") <- 1L
        return(layout)
    }

    # Stage 1: solve relative left-to-right ordering constraints.
    # An order variable represents x[i] < x[j] for each same-layer pair.
    layers <- split(seq_len(n), layer)
    pairs <- do.call(cbind, lapply(layers, function(v) {
        if (length(v) > 1L) utils::combn(v, 2L) else matrix(integer(), 2L, 0L)
    }))
    id <- matrix(0L, n, n)
    id[t(pairs)] <- seq_len(ncol(pairs))
    id[t(pairs[2:1, , drop = FALSE])] <- -seq_len(ncol(pairs))
    parent <- seq_len(ncol(pairs))
    parity <- rep(1L, length(parent))

    find <- function(i) {
        s <- 1L
        while (parent[i] != i) {
            # Halve paths without changing roots or their orientations.
            up <- parent[i]
            if (fast && parent[up] != up) {
                parity[i] <<- parity[i] * parity[up]
                parent[i] <<- parent[up]
            }
            s <- s * parity[i]
            i <- parent[i]
        }
        c(i, s)
    }

    # Union two order variables, respecting their orientation.
    equate <- function(a, b) {
        aa <- find(abs(a))
        bb <- find(abs(b))
        rel <- sign(a) * sign(b) * aa[2] * bb[2]
        if (aa[1] == bb[1]) {
            if (rel != 1L) stop("No crossing-free layout satisfies these constraints.")
        } else {
            parent[aa[1]] <<- bb[1]
            parity[aa[1]] <<- rel
        }
    }

    # Between adjacent layers, edges cross iff their endpoint orders disagree.
    for (group in split(seq_len(nrow(e)), layer[e[, 1]])) {
        if (length(group) < 2L) next
        for (i in seq_len(length(group) - 1L)) {
            for (j in (i + 1L):length(group)) {
                a <- e[group[i], ]
                b <- e[group[j], ]
                if (a[1] != b[1] && a[2] != b[2]) {
                    equate(id[a[1], b[1]], id[a[2], b[2]])
                }
            }
        }
    }

    # Spouses are adjacent: every other individual lies to one side of both.
    require_adjacent <- function(v) {
        for (k in setdiff(which(layer == layer[v[1]]), v)) {
            equate(id[v[1], k], id[v[2], k])
        }
    }
    for (v in parents) require_adjacent(v)
    # A couple at its children's height must sit between two adjacent
    # children, otherwise its horizontal edges would pass through nodes.
    if (h == 1) {
        for (v in children[lengths(children) == 2L]) require_adjacent(v)
    }

    map <- vapply(seq_along(parent), find, numeric(2))
    roots <- sort(unique(map[1, ]))
    lit <- match(map[1, ], roots) * map[2, ]
    nvar <- length(roots)
    make_orders <- if (fast) layout_order_v2 else layout_order_v1
    orders <- make_orders(layers, id, pairs, lit, layout$x[idx])

    # Stage 2: for a feasible ordering, optimize real Euclidean edge lengths.
    # Represent a couple and its two parents using one shared x variable.
    block <- seq_len(n)
    for (i in seq_along(couples)) block[parents[[i]]] <- couples[i]
    block <- match(block, unique(block))
    nb <- max(block)
    from <- block[e[, 1L]]
    to <- block[e[, 2L]]
    active <- from != to
    incidence <- matrix(0, nrow(e), nb)
    incidence[cbind(which(active), from[active])] <- -1
    incidence[cbind(which(active), to[active])] <- 1
    # Block 1 is fixed at zero to remove translation symmetry.
    D <- incidence[, -1L, drop = FALSE]
    dy <- gen[e[, 2]] - gen[e[, 1]]
    dy2 <- dy^2
    horizontal <- which(dy == 0)
    # A row's last vertex has no right neighbor on that layer.
    within_layer <- setdiff(seq_len(n), cumsum(lengths(layers)))
    constraint_tol <- min(1e-7, node_spacing * 1e-5)

    # At height 1, merge the couple and child orders on the shared
    # physical row. Each horizontal child edge must connect neighbors.
    # Extra constraints ensure these merged vertices never coincide.
    merge_shared_layers <- function(ord) {
        extra <- matrix(integer(), 0L, 2L)
        if (h != 1) return(extra)
        for (v in ord) {
            if (!all(is_couple[v])) next
            target <- ord[[as.character(layer[v[1]] + 1)]]
            if (!length(target)) next
            families <- children[match(v, couples)]
            slots <- rep(NA_integer_, length(v))
            for (i in seq_along(v)) {
                ch <- families[[i]]
                if (!length(ch)) next
                ranks <- sort(match(ch, target))
                if (length(ch) == 2L) {
                    slots[i] <- ranks[1]
                } else {
                    # Put the couple beside its child, preferably outside
                    # that child's own spouse pair.
                    r <- ranks[1]
                    partner <- which(block[target] == block[ch] &
                                     target != ch)
                    slots[i] <- if (length(partner) && partner < r) r else r - 1L
                }
            }
            # Place childless couples between neighboring family groups,
            # preserving their logical left-to-right order.
            for (i in which(is.na(slots))) {
                before <- which(seq_along(v) < i & lengths(families) > 0L)
                after <- which(seq_along(v) > i & lengths(families) > 0L)
                slots[i] <- if (length(before)) {
                    max(match(families[[max(before)]], target))
                } else if (length(after)) {
                    min(match(families[[min(after)]], target)) - 1L
                } else 0L
            }
            if (any(diff(slots) < 0L)) return(NULL)
            merged <- unlist(lapply(0:length(target), function(i) {
                c(v[slots == i], if (i < length(target)) target[i + 1L])
            }), use.names = FALSE)
            for (i in seq_along(v)) {
                if (length(families[[i]]) &&
                    any(abs(match(families[[i]], merged) - match(v[i], merged)) != 1L)) {
                    return(NULL)
                }
            }
            a <- cbind(utils::head(merged, -1L), utils::tail(merged, -1L))
            a <- a[layer[a[, 1]] != layer[a[, 2]], , drop = FALSE]
            extra <- rbind(extra, a)
        }
        extra
    }

    # Swapping two founders within a spouse pair changes only the signs
    # of their offsets. Their edges have constant length and the ordered
    # blocks, constraints and initial centers stay identical. Reuse just
    # the fitted centers, and rescore the actual vertices in edge order.
    # Honor custom (possibly stochastic or time-limited) solver options.
    if (reuse) {
        founder <- !seq_len(n) %in% e[, 2L]
        flip <- founder[pairs[1L, ]] & founder[pairs[2L, ]] &
            block[pairs[1L, ]] == block[pairs[2L, ]]
        reuse <- any(flip)
        keep <- setdiff(seq_len(nvar), abs(lit[flip]))
        fitted <- list()
    }
    score <- function(x, status) {
        cost <- sum(sqrt((x[e[, 2]] - x[e[, 1]])^2 + dy2))
        list(x = x - mean(range(x)), cost = cost, status = status)
    }
    fit <- function(ord, assignment) {
        vertices <- unlist(ord, use.names = FALSE)
        adjacent <- cbind(vertices[within_layer], vertices[within_layer + 1L])
        # Every spouse pair is adjacent and shares one block.
        spouse <- block[adjacent[, 1L]] == block[adjacent[, 2L]]
        offset <- numeric(n)
        offset[adjacent[spouse, 1L]] <- -spouse_spacing / 2
        offset[adjacent[spouse, 2L]] <- spouse_spacing / 2
        if (reuse) {
            key <- paste(c("fit", assignment[keep]), collapse = ",")
            cached <- fitted[[key]]
            if (!is.null(cached)) {
                return(score(cached$centers[block] + offset, cached$status))
            }
        }
        extra <- merge_shared_layers(ord)
        if (is.null(extra)) return(NULL)
        gaps <- c(rep(node_spacing, nrow(adjacent)),
                  rep(node_spacing / 2, nrow(extra)))
        adjacent <- rbind(adjacent, extra)
        distinct <- block[adjacent[, 1]] != block[adjacent[, 2]]
        adjacent <- adjacent[distinct, , drop = FALSE]
        gap <- gaps[distinct]
        # An explicitly feasible starting point for the convex subproblem.
        start <- numeric(nb)
        for (v in ord) {
            if (is_couple[v[1L]]) next
            ids <- block[v]
            gaps <- rep(node_spacing, length(v) - 1L)
            gaps[ids[-1L] == ids[-length(ids)]] <- spouse_spacing
            x <- c(0, cumsum(gaps))
            start[ids] <- x - mean(x) - offset[v]
        }
        start <- start - start[1]
        left_block <- block[adjacent[, 1L]]
        right_block <- block[adjacent[, 2L]]
        A <- matrix(0, nrow(adjacent), nb)
        A[cbind(seq_len(nrow(A)), left_block)] <- 1
        A[cbind(seq_len(nrow(A)), right_block)] <- -1
        b <- gap + offset[adjacent[, 1]] - offset[adjacent[, 2]]
        if (h == 1) {
            # Additional shared-row inequalities link different generation
            # blocks. Find a feasible start by relaxing difference constraints.
            start <- numeric(nb)
            for (iter in seq_len(nb)) {
                changed <- FALSE
                for (i in seq_len(nrow(adjacent))) {
                    left <- left_block[i]
                    right <- right_block[i]
                    bound <- start[left] + b[i]
                    if (bound > start[right] + constraint_tol / 10) {
                        start[right] <- bound
                        changed <- TRUE
                    }
                }
                if (!changed) break
            }
            if (any(drop(A %*% start) + b > constraint_tol)) return(NULL)
            start <- start - start[1]
        }
        off <- offset[e[, 2]] - offset[e[, 1]]
        A <- A[, -1L, drop = FALSE]
        # Horizontal edges have a fixed direction in each feasible order.
        # Their exact lengths are linear there, avoiding division by zero
        # and a nonsmooth absolute-value gradient at infeasible iterates.
        if (length(horizontal)) {
            direction <- sign(start[to[horizontal]] - start[from[horizontal]] +
                              off[horizontal])
            if (any(direction == 0)) return(NULL)
        }
        objective <- function(p) {
            if (fast) {
                center <- c(0, p)
                dx <- center[to] - center[from] + off
            } else {
                dx <- drop(D %*% p) + off
            }
            len <- sqrt(dx^2 + dy2)
            if (length(horizontal)) {
                slope <- numeric(length(dx))
                slope[-horizontal] <- dx[-horizontal] / len[-horizontal]
                len[horizontal] <- direction * dx[horizontal]
                slope[horizontal] <- direction
            } else {
                slope <- dx / len
            }
            list(objective = sum(len),
                 gradient = drop(crossprod(D, slope)))
        }
        constraints <- function(p) {
            if (fast) {
                center <- c(0, p)
                g <- center[left_block] - center[right_block]
            } else {
                g <- drop(A %*% p)
            }
            list(constraints = g + b, jacobian = A)
        }

        p <- start[-1L]
        if (any(constraints(p)$constraints > constraint_tol)) return(NULL)
        initial <- objective(p)$objective
        status <- 1L
        if (length(p)) {
            args <- list(x0 = p, eval_f = objective)
            if (nrow(A)) args$eval_g_ineq <- constraints
            opt <- tryCatch(do.call(nloptr::nloptr, c(args, nloptr_args)),
                            error = function(e) NULL)
            if (!is.null(opt) && all(is.finite(opt$solution)) &&
                all(constraints(opt$solution)$constraints <= constraint_tol) &&
                objective(opt$solution)$objective <= initial + 1e-8) {
                p <- opt$solution
                status <- opt$status
            } else {
                status <- NA_integer_
            }
        }
        centers <- c(0, p)
        x <- centers[block] + offset
        if (any(x[adjacent[, 2]] - x[adjacent[, 1]] < gap - constraint_tol)) {
            return(NULL)
        }
        if (reuse && status %in% 1:4) {
            fitted[[key]] <<- list(centers = centers, status = status)
        }
        score(x, status)
    }

    # Explore several crossing-free orders, retaining the shortest layout.
    preference <- orders$preference
    seen <- character()
    best <- NULL
    best_assignment <- NULL
    # With a local seed there are no observable draws left once every
    # possible assignment has been tested. seed = NULL must consume them.
    limit <- if (fast && !is.null(seed)) 2^nvar else Inf
    for (i in seq_len(n_orders)) {
        if (length(seen) == limit) break
        if (i > 1L) {
            preference <- if (i %% 2L == 0L || is.null(best_assignment)) {
                sample(c(-1L, 1L), nvar, replace = TRUE)
            } else {
                p <- best_assignment
                j <- sample.int(nvar, max(1L, ceiling(nvar * 0.15)))
                p[j] <- -p[j]
                p
            }
        }
        a <- orders$solve(preference)
        if (is.null(a)) stop("No crossing-free ordering satisfies the constraints.")
        key <- paste(a, collapse = ",")
        if (key %in% seen) next
        seen <- c(seen, key)
        candidate <- fit(orders$decode(a), a)
        if (is.null(candidate)) next
        if (is.null(best) || candidate$cost < best$cost) {
            best <- candidate
            best_assignment <- a
        }
    }
    if (is.null(best)) {
        if (h == 1) {
            stop("No feasible nonoverlapping layout found at couple_height = 1; try a height below 1 or increase n_orders.",
                 call. = FALSE)
        }
        stop("No feasible coordinates found for the ordering constraints.",
             call. = FALSE)
    }
    # Validate the actual coordinates, not only the ordering model.
    x <- best$x
    gaps_ok <- all(vapply(layers, function(v) {
        all(diff(sort(x[v])) >= node_spacing - constraint_tol)
    }, logical(1)))
    spouses_ok <- all(vapply(seq_along(couples), function(i) {
        p <- x[parents[[i]]]
        abs(diff(range(p)) - spouse_spacing) <= constraint_tol &&
            abs(x[couples[i]] - mean(p)) <= constraint_tol
    }, logical(1)))
    crossings <- 0L
    for (group in split(seq_len(nrow(e)), layer[e[, 1]])) {
        if (length(group) < 2L) next
        for (i in seq_len(length(group) - 1L)) {
            for (j in (i + 1L):length(group)) {
                a <- e[group[i], ]
                b <- e[group[j], ]
                if (a[1] != b[1] && a[2] != b[2] &&
                    (x[a[1]] - x[b[1]]) * (x[a[2]] - x[b[2]]) < 0) {
                    crossings <- crossings + 1L
                }
            }
        }
    }
    if (!gaps_ok || !spouses_ok || crossings > 0L) {
        stop("The optimizer did not produce coordinates satisfying the constraints.",
             call. = FALSE)
    }
    if (is.na(best$status) || best$status < 0L || best$status >= 5L) {
        warning("The chosen feasible layout was not certified converged by nloptr.",
                call. = FALSE)
    }
    layout$x[idx] <- x
    layout$y[idx] <- -gen
    attr(layout, "edge_length") <- best$cost
    attr(layout, "orders_tested") <- length(seen)
    attr(layout, "solver_status") <- best$status
    layout
}

# Original list-based ordering search, kept for optimize_pedigree_layout().
layout_order_v1 <- function(layers, id, pairs, lit, x) {
    nvar <- max(abs(lit))
    L <- function(a, b) sign(id[a, b]) * lit[abs(id[a, b])]

    # Exclude directed 3-cycles: the pairwise orders must be transitive.
    clauses <- list()
    for (v in layers) {
        if (length(v) < 3L) next
        triples <- utils::combn(v, 3L)
        for (j in seq_len(ncol(triples))) {
            a <- triples[1, j]
            b <- triples[2, j]
            c <- triples[3, j]
            cl <- unique(c(-L(a, b), -L(b, c), L(a, c)))
            if (!any(-cl %in% cl)) {
                clauses[[length(clauses) + 1L]] <- sort(cl)
                clauses[[length(clauses) + 1L]] <- sort(-cl)
            }
        }
    }
    clauses <- unique(clauses)

    # DPLL (unit propagation and backtracking) for the ordering constraints.
    solve <- function(cl, assignment, preference) {
        while (length(cl)) {
            sizes <- lengths(cl)
            if (any(sizes == 0L)) return(NULL)
            units <- unique(unlist(cl[sizes == 1L], use.names = FALSE))
            if (!length(units)) break
            if (any(-units %in% units) ||
                any(assignment[abs(units)] == -sign(units))) return(NULL)
            assignment[abs(units)] <- sign(units)
            cl <- lapply(
                cl[!vapply(cl, function(z) any(z %in% units), logical(1))],
                function(z) z[!z %in% -units]
            )
        }
        if (!length(cl)) {
            free <- assignment == 0L
            assignment[free] <- preference[free]
            return(assignment)
        }
        vars <- abs(unlist(cl[lengths(cl) == min(lengths(cl))], use.names = FALSE))
        v <- which.max(tabulate(vars, nbins = nvar))
        for (s in c(preference[v], -preference[v])) {
            ans <- solve(c(cl, list(s * v)), assignment, preference)
            if (!is.null(ans)) return(ans)
        }
        NULL
    }

    decode <- function(a) {
        lapply(layers, function(v) {
            if (length(v) < 2L) return(v)
            z <- id[v, v, drop = FALSE]
            truth <- matrix(0L, length(v), length(v))
            nz <- z != 0L
            l <- sign(z[nz]) * lit[abs(z[nz])]
            truth[nz] <- sign(l) * a[abs(l)]
            v[order(colSums(truth))]
        })
    }

    initial_sign <- ifelse(x[pairs[1, ]] <= x[pairs[2, ]], 1L, -1L)
    preference <- vapply(seq_len(nvar), function(i) {
        if (sum(initial_sign[abs(lit) == i] * sign(lit[abs(lit) == i])) >= 0) 1L else -1L
    }, integer(1))
    list(preference = preference, decode = decode,
         solve = function(p) solve(clauses, integer(nvar), p))
}
