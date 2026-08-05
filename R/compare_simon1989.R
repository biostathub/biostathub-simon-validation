#!/usr/bin/env Rscript

path <- "simon-1989/comparison.csv"
if (!file.exists(path)) {
  stop("Missing Simon 1989 comparison. Run: Rscript scripts/validate.R")
}

comparison <- read.csv(path, stringsAsFactors = FALSE)
unexpected <- comparison[!comparison$integer_match | comparison$status == "FAIL", , drop = FALSE]
undocumented <- comparison[comparison$status != "PASS" & !nzchar(comparison$notes), , drop = FALSE]

if (nrow(unexpected) > 0) {
  stop("Simon 1989 comparison contains an integer mismatch or unexpected failure.")
}
if (nrow(undocumented) > 0) {
  stop("Every Simon 1989 difference must include an explanatory note.")
}

pass_count <- sum(comparison$status == "PASS")
difference_count <- sum(comparison$status == "DOCUMENTED_DIFFERENCE")
case_count <- length(unique(comparison$case_id))
clinfun_path <- "results/clinfun-comparison.csv"
clinfun_comparison <- if (file.exists(clinfun_path)) read.csv(clinfun_path, stringsAsFactors = FALSE) else NULL

summary_lines <- c(
  "# Validation summary",
  "",
  paste0("Generated on: ", format(Sys.time(), tz = "UTC", usetz = TRUE)),
  "",
  "## Simon (1989) reproduction",
  "",
  paste0("- Published cases: ", case_count),
  paste0("- Design comparisons: ", nrow(comparison)),
  paste0("- Within tolerance: ", pass_count),
  paste0("- Documented published-value differences: ", difference_count),
  "- Integer design parameters: exact matches for every comparison",
  "",
  "Documented differences are retained in `simon-1989/comparison.csv`; they are not silently converted to PASS.",
  "",
  "## Independent clinfun comparison",
  "",
  if (is.null(clinfun_comparison)) {
    "The clinfun comparison was not available in this run."
  } else {
    c(
      paste0("- Cases: ", length(unique(clinfun_comparison$case_id))),
      paste0("- BioStatHub endpoint designs compared: ", nrow(clinfun_comparison)),
      paste0("- Result: ", if (all(clinfun_comparison[, c("r1_match", "n1_match", "r_match", "n_match", "en_p0_match", "pet_p0_match")])) "PASS" else "FAIL"),
      "- Machine-readable report: `results/clinfun-comparison.csv`"
    )
  },
  ""
)
dir.create("results", showWarnings = FALSE)
writeLines(summary_lines, "results/validation-summary.md")
cat(sprintf("Simon 1989: %d cases, %d comparisons, %d within tolerance, %d documented differences.\n",
            case_count, nrow(comparison), pass_count, difference_count))
