#!/usr/bin/env Rscript

reference_path <- "reference/clinfun-results.csv"
frontier_path <- "reference/frontier-results.csv"

if (!file.exists(reference_path)) {
  stop("Missing reference results. Run: Rscript R/generate_reference.R")
}

reference <- read.csv(reference_path, stringsAsFactors = FALSE)

select_frontier <- function(case_rows) {
  # Keep the lowest EN design for each total sample size.
  best_by_n <- do.call(rbind, lapply(split(case_rows, case_rows$n), function(rows) {
    rows[which.min(rows$en_p0), , drop = FALSE]
  }))

  minimax <- case_rows[order(case_rows$n, case_rows$en_p0)[1], , drop = FALSE]
  optimal <- case_rows[order(case_rows$en_p0, case_rows$n)[1], , drop = FALSE]

  candidates <- minimax
  lowest_en <- minimax$en_p0
  eligible <- best_by_n[best_by_n$n > minimax$n & best_by_n$n < optimal$n, , drop = FALSE]
  eligible <- eligible[order(eligible$n), , drop = FALSE]

  for (i in seq_len(nrow(eligible))) {
    row <- eligible[i, , drop = FALSE]
    if (row$en_p0 < lowest_en) {
      candidates <- rbind(candidates, row)
      lowest_en <- row$en_p0
    }
  }

  same_design <- all(minimax[1, c("r1", "n1", "r", "n")] ==
    optimal[1, c("r1", "n1", "r", "n")])
  if (!same_design) {
    candidates <- rbind(candidates, optimal)
  }

  hull <- candidates[0, , drop = FALSE]
  for (i in seq_len(nrow(candidates))) {
    row <- candidates[i, , drop = FALSE]
    while (nrow(hull) >= 2) {
      a <- hull[nrow(hull) - 1, ]
      b <- hull[nrow(hull), ]
      cross <- (b$n - a$n) * (row$en_p0 - a$en_p0) -
        (row$n - a$n) * (b$en_p0 - a$en_p0)
      if (cross <= 0) {
        hull <- hull[-nrow(hull), , drop = FALSE]
      } else {
        break
      }
    }
    hull <- rbind(hull, row)
  }

  hull[!duplicated(hull$n), , drop = FALSE]
}

frontier <- do.call(rbind, lapply(split(reference, reference$case_id), select_frontier))
frontier <- frontier[order(frontier$case_id, frontier$n), ]
write.csv(frontier, frontier_path, row.names = FALSE)
cat(sprintf("Generated %d frontier rows from %d reference rows.\n", nrow(frontier), nrow(reference)))
