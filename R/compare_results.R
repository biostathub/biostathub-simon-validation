#!/usr/bin/env Rscript

reference_path <- "reference/frontier-results.csv"
biostathub_path <- "clinfun/biostathub-results.csv"

if (!file.exists(reference_path)) {
  stop("Missing frontier results. Run: Rscript R/generate_reference.R then Rscript R/filter_frontier.R")
}
if (!file.exists(biostathub_path)) {
  stop("Missing clinfun/biostathub-results.csv. Add the reviewed BioStatHub snapshot for the clinfun cases.")
}

reference <- read.csv(reference_path, stringsAsFactors = FALSE)
biostathub <- read.csv(biostathub_path, stringsAsFactors = FALSE)
keys <- c("case_id", "r1", "n1", "r", "n")

if (anyDuplicated(reference[keys])) {
  stop("Reference results contain duplicate structural design keys.")
}
joined <- merge(reference, biostathub, by = keys, suffixes = c("_reference", "_biostathub"))

if (nrow(joined) != nrow(biostathub)) {
  stop("Every BioStatHub design must match exactly one independent reference design.")
}

en_tolerance <- 1e-10
pet_tolerance <- 1e-10
report <- data.frame(
  case_id = joined$case_id,
  bio_design_type = joined$design_type_biostathub,
  reference_design_type = joined$design_type_reference,
  r1 = joined$r1,
  n1 = joined$n1,
  r = joined$r,
  n = joined$n,
  r1_match = rep(TRUE, nrow(joined)),
  n1_match = rep(TRUE, nrow(joined)),
  r_match = rep(TRUE, nrow(joined)),
  n_match = rep(TRUE, nrow(joined)),
  en_p0_match = abs(joined$en_p0_reference - joined$en_p0_biostathub) <= en_tolerance,
  pet_p0_match = abs(joined$pet_p0_reference - joined$pet_p0_biostathub) <= pet_tolerance,
  en_difference = joined$en_p0_biostathub - joined$en_p0_reference,
  pet_difference = joined$pet_p0_biostathub - joined$pet_p0_reference
)

dir.create("results", showWarnings = FALSE)
write.csv(report, "results/comparison.csv", row.names = FALSE)
write.csv(report, "results/clinfun-comparison.csv", row.names = FALSE)

passed <- all(report[, c("r1_match", "n1_match", "r_match", "n_match", "en_p0_match", "pet_p0_match")])
cat(sprintf("Compared %d BioStatHub endpoint designs. Result: %s\n", nrow(report), if (passed) "PASS" else "FAIL"))
if (!passed) quit(status = 1)
