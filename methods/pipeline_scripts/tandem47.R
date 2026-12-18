# Run the installed TRASH detector unchanged, including its CLI, defaults and
# --par 1 backend. Consume Regions_* and temp2/Repeats_* directly. The stock
# exporter drops singleton regions and adds a 1-based origin twice.
driver <- "/srv/zavitan/shared/TRASH/src/TRASH_run.R"
src <- readLines(driver, warn = FALSE)
stopifnot(length(grep("^#save repeats per genome", src)) == 1L)
src <- src[seq_len(grep("^#save repeats per genome", src) - 1L)]
src[src == "installation.path = thisFile()"] <- "installation.path = driver"
# TRASH calls MAFFT via system(intern=TRUE), which otherwise only warns.
system <- function(...) {
    result <- base::system(...)
    status <- attr(result, "status")
    if (!is.null(status) && status != 0L) stop("MAFFT exit ", status)
    result
}
eval(parse(text = src), envir = globalenv())
stopifnot(getDoParWorkers() == 1L, length(fasta.sequence) == 1L)
cat("TRASH detector completed\n")
