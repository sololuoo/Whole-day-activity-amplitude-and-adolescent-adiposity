files <- list.files("scripts", pattern = "[.]R$", full.names = TRUE)
invisible(lapply(files, parse))
cat(length(files), "R files parsed; R_PARSE_GREEN\n")
