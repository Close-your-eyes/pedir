# Internal helpers for validated, non-duplicated do.call argument lists.
# A supplied argument replaces a default as a whole; NULL is retained.
validate_subfunction_args <- function(args, label, fun = NULL,
                                      reserved = character(), allowed = NULL) {
    if (!is.list(args) ||
        (length(args) && (is.null(names(args)) || anyNA(names(args)) ||
                         any(!nzchar(names(args))) || anyDuplicated(names(args))))) {
        stop(label, " must be a named list with unique argument names.",
             call. = FALSE)
    }
    blocked <- intersect(names(args), reserved)
    if (length(blocked)) {
        stop(label, " cannot supply ", paste(blocked, collapse = ", "),
             "; supplied internally.", call. = FALSE)
    }
    if (is.null(allowed) && !is.null(fun)) {
        formals_names <- names(formals(fun))
        if (!"..." %in% formals_names) allowed <- formals_names
    }
    if (!is.null(allowed)) {
        unknown <- setdiff(names(args), allowed)
        if (length(unknown)) {
            stop("Unknown or unsupported argument in ", label, ": ",
                 paste(unknown, collapse = ", "), ".", call. = FALSE)
        }
    }
    args
}

overlay_subfunction_args <- function(defaults, args) {
    if (length(args)) defaults[names(args)] <- args
    defaults
}
