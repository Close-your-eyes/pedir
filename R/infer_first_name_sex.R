# Shared complete first-name and hyphenated-component lookup. The lookup
# function accepts unique keys and returns a data frame with name and gender.
infer_first_name_sex <- function(first, lookup) {
    lookup_gender <- function(keys) {
        prediction <- if (length(keys)) lookup(keys) else NULL
        if (is.null(prediction) || !nrow(prediction)) {
            return(list(sex = stats::setNames(character(), character()),
                        ambiguous = character()))
        }
        predicted <- unique(data.frame(
            name = as.character(prediction$name),
            sex = as.character(prediction$gender),
            stringsAsFactors = FALSE
        ))
        predicted <- predicted[predicted$name %in% keys &
                               predicted$sex %in% c("male", "female"), ,
                               drop = FALSE]
        ambiguous <- unique(predicted$name[duplicated(predicted$name)])
        predicted <- predicted[!predicted$name %in% ambiguous, , drop = FALSE]
        list(sex = stats::setNames(predicted$sex, predicted$name),
             ambiguous = ambiguous)
    }

    exact <- lookup_gender(unique(first))
    inferred <- unname(exact$sex[first])
    remaining <- which(is.na(inferred) & !first %in% exact$ambiguous)
    if (length(remaining)) {
        # Clean components separately to preserve hyphens and Unicode letters
        # in individual identifiers and to avoid joining distinct given names.
        components <- lapply(strsplit(first[remaining], "\\p{Pd}+", perl = TRUE),
                             function(x) {
                                 x <- gsub("[^\\p{L}]", "", x, perl = TRUE)
                                 unique(x[nzchar(x)])
                             })
        extra_keys <- setdiff(unique(unlist(components, use.names = FALSE)),
                              unique(first))
        extra <- lookup_gender(extra_keys)
        all_sex <- c(exact$sex, extra$sex)
        ambiguous <- union(exact$ambiguous, extra$ambiguous)
        inferred[remaining] <- vapply(components, function(keys) {
            if (any(keys %in% ambiguous)) return(NA_character_)
            values <- unique(stats::na.omit(unname(all_sex[keys])))
            if (length(values) == 1L) values else NA_character_
        }, character(1))
    }
    inferred
}

# Create a lookup with a per-inference failure flag. An unavailable service
# stops subsequent requests, but completed batches retain their predictions.
genderize_lookup <- function(genderizeAPI_args) {
    failed <- FALSE
    function(keys) {
        predictions <- list()
        for (start in seq.int(1L, length(keys), by = 10L)) {
            if (failed) break
            batch <- keys[start:min(start + 9L, length(keys))]
            result <- tryCatch(
                do.call(genderizeR::genderizeAPI,
                        c(list(x = batch), genderizeAPI_args)),
                error = function(e) NULL
            )
            if (is.null(result) || !is.list(result)) {
                failed <<- TRUE
                warning("genderizeAPI() request failed; remaining sex values stay missing.",
                        call. = FALSE)
                break
            }
            response <- result$response
            if (is.null(response)) next
            if (is.data.frame(response) && !nrow(response)) next
            if (!is.data.frame(response) ||
                !all(c("name", "gender") %in% names(response))) {
                failed <<- TRUE
                warning("genderizeAPI() returned an unexpected response; remaining sex values stay missing.",
                        call. = FALSE)
                break
            }
            predictions[[length(predictions) + 1L]] <- data.frame(
                name = tolower(as.character(response$name)),
                gender = as.character(response$gender),
                stringsAsFactors = FALSE
            )
        }
        do.call(rbind, predictions)
    }
}
