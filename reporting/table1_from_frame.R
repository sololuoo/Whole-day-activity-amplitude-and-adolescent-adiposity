# Build Table 1 and Table S1 from the regenerated survey frame in a new directory.
# Rscript reporting/table1_from_frame.R BRIDGE_FRAME.RDS OUTPUT_DIR
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
frame <- normalizePath(args[[1]],mustWork=TRUE)
out <- args[[2]]
if (dir.exists(out) && length(list.files(out,all.files=TRUE,no..=TRUE))) stop("Choose an empty output directory")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
full_args <- commandArgs(trailingOnly=FALSE)
self <- sub("^--file=","",grep("^--file=",full_args,value=TRUE)[1])
base <- dirname(normalizePath(self))
setwd(out)
Sys.setenv(NHANES_REBUILT_FRAME=frame)
source(file.path(base,"table1.R"),chdir=FALSE,local=TRUE,encoding="UTF-8")
