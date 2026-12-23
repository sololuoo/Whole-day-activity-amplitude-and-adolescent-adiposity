summarize_leave_one_psu_changes <- function(changes, expected_group_n) {
  expected_group_n <- as.integer(expected_group_n)
  total_n <- length(changes)
  failed_n <- sum(!is.finite(changes))
  complete <- is.finite(expected_group_n) && expected_group_n >= 1L &&
    total_n == expected_group_n && failed_n == 0L
  list(
    maximum = if (complete) max(changes) else NA_real_,
    failed_n = as.integer(failed_n),
    total_n = as.integer(total_n),
    expected_n = expected_group_n,
    complete = isTRUE(complete)
  )
}
