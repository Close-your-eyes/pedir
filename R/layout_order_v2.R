# The signed entries of id represent "vertex i is left of vertex j".
# As in v1, each directed triangle and its reverse must be excluded.
# Construct an entire layer at once, without a list or sort per triangle.
layout_triangles <- function(v, id) {
    n <- length(v)
    if (n < 3L) return(NULL)
    # For every j < k with j >= 2, expand i over 1, ..., j - 1.
    middle <- seq.int(2L, n - 1L)
    j <- rep.int(middle, n - middle)
    k <- sequence(n - middle, from = middle + 1L)
    i <- sequence(j - 1L)
    k <- rep.int(k, j - 1L)
    j <- rep.int(j, j - 1L)
    ab <- id[cbind(v[i], v[j])]
    bc <- id[cbind(v[j], v[k])]
    ca <- id[cbind(v[k], v[i])]

    # Opposite literals make both clauses tautologies. If all three
    # are equal, either sign of that variable produces a directed cycle.
    keep <- ab != -bc & ab != -ca & bc != -ca
    if (!any(keep)) return(NULL)
    ab <- ab[keep]
    bc <- bc[keep]
    ca <- ca[keep]
    lo <- pmin.int(ab, bc, ca)
    hi <- pmax.int(ab, bc, ca)
    if (any(lo == hi)) stop("No crossing-free ordering satisfies the constraints.")
    mid <- ab + bc + ca - lo - hi
    mid[mid == lo | mid == hi] <- 0L
    # Represent each clause and its negation by the orientation in
    # which the largest variable is positive. Zero pads a binary clause.
    rows <- cbind(lo, mid, hi)
    flip <- -lo > hi
    rows[flip, ] <- -rows[flip, 3:1, drop = FALSE]
    rows
}

layout_clauses_v2 <- function(layers, id, pairs, lit) {
    id[t(pairs)] <- lit
    id[t(pairs[2:1, , drop = FALSE])] <- -lit
    clauses <- do.call(rbind, lapply(layers, layout_triangles, id = id))
    if (!length(clauses)) return(NULL)

    # Deduplicate before restoring both signs. Multiplicities would
    # change the shortest-clause heuristic and seeded results.
    ord <- order(clauses[, 1L], clauses[, 2L], clauses[, 3L], method = "radix")
    changed <- function(i) diff(clauses[ord, i]) != 0L
    first <- c(TRUE, changed(1L) | changed(2L) | changed(3L))
    clauses <- clauses[ord[first], , drop = FALSE]
    rbind(clauses, -clauses) + (max(abs(lit)) + 1L)
}

layout_order_v2 <- function(layers, id, pairs, lit, x) {
    lit <- as.integer(lit)
    clauses <- layout_clauses_v2(layers, id, pairs, lit)
    nvar <- max(abs(lit))
    # Count votes for each variable in one pass. Ties prefer +1.
    vars <- abs(lit)
    positive <- lit > 0L
    votes <- (x[pairs[1L, ]] <= x[pairs[2L, ]]) == positive
    preference <- ifelse(2L * tabulate(vars[votes], nvar) >= tabulate(vars, nvar),
                         1L, -1L)

    decode <- function(assignment) {
        # In a transitive ordering the number of predecessors is the
        # zero-based rank. No sorting or per-layer truth matrix is needed.
        right <- pairs[2L, ]
        reverse <- (assignment[vars] > 0L) != positive
        right[reverse] <- pairs[1L, reverse]
        rank <- tabulate(right, length(x)) + 1L
        lapply(layers, function(v) {
            v[rank[v]] <- v
            v
        })
    }
    list(preference = preference, decode = decode,
         solve = function(p) solve_layout_clauses(clauses, p))
}

# DPLL with three parallel vectors of literal indices. Indices on either
# side of 'zero' are opposite literals. The padding at zero is always
# false, so two- and three-literal clauses can be processed together.
solve_layout_clauses <- function(clauses, preference) {
    if (!length(clauses)) return(preference)
    n <- length(preference)
    zero <- n + 1L
    x <- clauses[, 1L]
    y <- clauses[, 2L]
    z <- clauses[, 3L]
    wanted <- c(-rev(preference), -1L, preference)
    if (all(wanted[x] > 0L | wanted[y] > 0L | wanted[z] > 0L)) return(preference)

    value <- integer(2L * n + 1L)
    value[zero] <- -1L
    # Record the trail and the positions of decisions with an untried
    # alternative. This avoids recursion and copying a formula per branch.
    trail <- choices <- integer(n)
    top <- depth <- 0L
    repeat {
        vx <- value[x]
        vy <- value[y]
        vz <- value[z]
        satisfied <- vx > 0L | vy > 0L | vz > 0L
        if (all(satisfied)) {
            result <- value[zero + seq_len(n)]
            free <- result == 0L
            result[free] <- preference[free]
            return(result)
        }
        size <- (vx == 0L) + (vy == 0L) + (vz == 0L)
        size[satisfied] <- 4L
        shortest <- min(size)
        if (shortest > 0L) {
            use <- size == shortest
            terms <- c(x[use & vx == 0L], y[use & vy == 0L], z[use & vz == 0L])
            if (shortest == 1L) {
                set <- unique(terms)
                if (any((2L * zero - set) %in% set)) shortest <- 0L
            } else {
                v <- which.max(tabulate(abs(terms - zero), n))
                set <- zero + preference[v] * v
                depth <- depth + 1L
                choices[depth] <- top + 1L
            }
        }
        if (shortest == 0L) {
            if (depth == 0L) return(NULL)
            # Undo through the last decision and try its opposite. Only
            # backtracking needs to restore previously satisfied clauses.
            from <- choices[depth]
            depth <- depth - 1L
            undo <- trail[from:top]
            value[undo] <- value[2L * zero - undo] <- 0L
            top <- from - 1L
            set <- 2L * zero - undo[1L]
            x <- clauses[, 1L]
            y <- clauses[, 2L]
            z <- clauses[, 3L]
        } else if (any(satisfied)) {
            keep <- !satisfied
            x <- x[keep]
            y <- y[keep]
            z <- z[keep]
        }
        value[set] <- 1L
        value[2L * zero - set] <- -1L
        trail[top + seq_along(set)] <- set
        top <- top + length(set)
    }
}
