#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(clinfun)
  library(jsonlite)
})

cases <- read.csv("clinfun/test-cases.csv", stringsAsFactors = FALSE)

normalize_output <- function(output) {
  if (is.null(dim(output))) matrix(output, nrow = 1) else output
}

extract_design <- function(row, design_type) {
  data.frame(
    design_type = design_type,
    r1 = as.integer(row[1]),
    n1 = as.integer(row[2]),
    r = as.integer(row[3]),
    n = as.integer(row[4]),
    en_p0 = as.numeric(row[5]),
    pet_p0 = as.numeric(row[6]),
    stringsAsFactors = FALSE
  )
}

reference_rows <- list()

for (i in seq_len(nrow(cases))) {
  case <- cases[i, ]
  result <- ph2simon(
    pu = case$p0,
    pa = case$p1,
    ep1 = case$alpha,
    ep2 = case$beta,
    nmax = case$nmax
  )
  output <- normalize_output(result$out)
  if (is.null(output) || nrow(output) == 0) {
    stop(sprintf("No reference design found for %s", case$case_id))
  }

  rows <- do.call(rbind, lapply(seq_len(nrow(output)), function(index) {
    design <- extract_design(output[index, ], paste0("Admissible-", index))
    cbind(case_id = case$case_id, design)
  }))

  rows$design_type[which.min(rows$n)] <- "Minimax"
  rows$design_type[which.min(rows$en_p0)] <- "Optimal"
  reference_rows[[length(reference_rows) + 1]] <- rows
}

reference <- do.call(rbind, reference_rows)
dir.create("reference", showWarnings = FALSE)
write.csv(reference, "reference/clinfun-results.csv", row.names = FALSE, quote = TRUE)

metadata <- list(
  validation_suite_version = "0.1.0",
  generated_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  r_version = R.version.string,
  clinfun_version = as.character(packageVersion("clinfun")),
  cases = nrow(cases),
  source = "clinfun::ph2simon"
)
write(toJSON(metadata, auto_unbox = TRUE, pretty = TRUE), "reference/metadata.json")
cat(sprintf("Generated %d reference rows for %d cases.\n", nrow(reference), nrow(cases)))
