ridreth3_codes <- c(1L, 2L, 3L, 4L, 6L, 7L)
ridreth3_labels <- c(
  "Mexican American",
  "Other Hispanic",
  "Non-Hispanic White",
  "Non-Hispanic Black",
  "Non-Hispanic Asian",
  "Other or multiracial"
)
ridreth3_reference <- "Non-Hispanic White"

validate_ridreth3 <- function(x, context = "RIDRETH3") {
  observed <- sort(unique(as.integer(x[!is.na(x)])))
  unexpected <- setdiff(observed, ridreth3_codes)
  if (length(unexpected)) {
    stop(context, " contains unexpected code(s): ", paste(unexpected, collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

encode_ridreth3 <- function(x, context = "RIDRETH3") {
  validate_ridreth3(x, context)
  relevel(factor(as.integer(x), levels = ridreth3_codes, labels = ridreth3_labels), ref = ridreth3_reference)
}

normalize_ridreth3_factor <- function(x, context = "race_f") {
  unexpected <- setdiff(unique(as.character(x[!is.na(x)])), ridreth3_labels)
  if (length(unexpected)) {
    stop(context, " contains unexpected label(s): ", paste(unexpected, collapse = ", "), call. = FALSE)
  }
  relevel(factor(as.character(x), levels = ridreth3_labels), ref = ridreth3_reference)
}
