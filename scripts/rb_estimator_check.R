# Checks of the Rao-Blackwell estimator in rb_estimator.R.
#   Rscript scripts/rb_estimator_check.R                  (run from the repository root)
#   RB_SKIP_CLINFUN=1 Rscript scripts/rb_estimator_check.R   (skip check 1, for quick iteration)
#
# Runtime: about 40 minutes, almost all of it in check (1), which calls clinfun once per outcome
# (116,167 calls; twostage.inference also grid-searches its interval on every call).
#
# (1) Classical: equals clinfun::twostage.inference's UMVUE for every outcome of every design in
#     reference/frontier-results.csv.
# Per schedule:
# (2) Unbiased: max |E_p[p_rb] - p| over p = 0.01..0.99.
# (3) Always inside [0, 1].
# (4) Independent of the closed form: equals E[X1/n1 | N2, S] computed by brute force from the
#     enumerated sample space, at two different response rates (which also checks that the
#     conditional expectation does not depend on p, i.e. that (N2, S) is sufficient).
# (5) Rao-Blackwell guarantee: Var(p_rb) <= Var(X1/n1) at every p.
# (6) Classical schedules only: the estimate depends on the total alone, not on how it splits
#     between the stages.
# (7) Precision against the median-unbiased estimate (MUE) and the naive estimate: bias and RMSE
#     at p0 and p1, and the probability that stage-2 data cannot move the estimate.
# Search output (reference/adaptive-search-schedules.csv, written by the simons test
# AdaptiveScheduleExportTest) gets checks (2) to (5) and (7), and a summary of how often stage-2
# sizes are shared between stage-1 counts.
#
# Writes reference/rb-estimator-results.csv (every outcome of every named schedule), the oracle
# for the Kotlin tests.
suppressMessages(library(clinfun))
source("scripts/rb_estimator.R")

cat(R.version.string, "| clinfun", as.character(packageVersion("clinfun")), "\n\n")
failures <- 0
verdict <- function(ok) { if (!ok) failures <<- failures + 1; if (ok) "PASS" else "FAIL" }

# ---------------------------------------------------------------------------------------------
# (1) Classical designs against clinfun
# ---------------------------------------------------------------------------------------------
if (Sys.getenv("RB_SKIP_CLINFUN") == "1") {
  cat("(1) classical vs clinfun UMVUE: SKIPPED (RB_SKIP_CLINFUN=1)\n\n")
} else {
  fr <- read.csv("reference/frontier-results.csv")
  designs <- unique(fr[, c("r1", "n1", "r", "n")])
  max_diff <- 0; compared <- 0
  for (i in seq_len(nrow(designs))) {
    d <- designs[i, ]
    sched <- make_schedule(d$n1, d$r1, rep(d$n - d$n1, d$n1 - d$r1))
    for (x in 0:d$n) {
      if (x <= d$r1) {
        ours <- rb_estimate(sched, x, NA)
      } else {
        x1 <- max(d$r1 + 1, x - (d$n - d$n1)); if (x1 > d$n1) next
        ours <- rb_estimate(sched, x1, x - x1)
      }
      theirs <- unname(twostage.inference(x, d$r1, d$n1, d$n, 0.1)[1])
      max_diff <- max(max_diff, abs(ours - theirs)); compared <- compared + 1
    }
  }
  cat(sprintf("(1) classical vs clinfun UMVUE: %d designs, %d outcomes, max |difference| = %.2e  %s\n\n",
              nrow(designs), compared, max_diff, verdict(max_diff < 1e-12)))
}

# ---------------------------------------------------------------------------------------------
# Per-schedule checks
# ---------------------------------------------------------------------------------------------
ps <- seq(0.01, 0.99, by = 0.01)

# E[X1/n1 | N2, S] by brute force: enumerate, weight by probability, average within each class.
brute_force_rb <- function(tab, p) {
  w <- outcome_prob(tab, p)
  cls <- ifelse(is.na(tab$x2), paste0("stop:", tab$x1), paste0("n2=", tab$n2, ":s=", tab$x1 + tab$x2))
  num <- tapply(w * tab$x1 / tab$n1, cls, sum)
  den <- tapply(w, cls, sum)
  unname((num / den)[cls])
}

check_schedule <- function(id, sched, p0, p1, classical = FALSE, verbose = TRUE) {
  tab <- estimate_table(sched)
  bias <- sapply(ps, function(p) performance(tab, p)["bias", "rb"])
  ok2 <- max(abs(bias)) < 1e-12
  ok3 <- all(tab$rb >= 0 & tab$rb <= 1)
  bf_a <- brute_force_rb(tab, 0.23); bf_b <- brute_force_rb(tab, 0.71)
  bf_diff <- max(abs(tab$rb - bf_a), abs(tab$rb - bf_b))
  ok4 <- bf_diff < 1e-12
  var_rb <- sapply(ps, function(p) { w <- outcome_prob(tab, p); sum(w * tab$rb^2) - sum(w * tab$rb)^2 })
  var_x1 <- sapply(ps, function(p) p * (1 - p) / tab$n1[1])
  ok5 <- all(var_rb <= var_x1 + 1e-12)
  perf0 <- performance(tab, p0); perf1 <- performance(tab, p1)
  if (verbose) {
    cat(sprintf("== %s  (n1 = %d, max N = %d, %d outcomes)\n", id, nrow(sched) - 1,
                nrow(sched) - 1 + max(sched$n2), nrow(tab)))
    cat(sprintf("(2) unbiased: max |bias| = %.2e  %s\n", max(abs(bias)), verdict(ok2)))
    cat(sprintf("(3) inside [0, 1]: %s\n", verdict(ok3)))
    cat(sprintf("(4) equals brute-force E[X1/n1 | N2, S] at p = 0.23 and 0.71: max |difference| = %.2e  %s\n",
                bf_diff, verdict(ok4)))
    cat(sprintf("(5) Var(rb) <= Var(X1/n1) at every p: %s\n", verdict(ok5)))
    if (classical) {
      comp <- !is.na(tab$x2)
      spread <- tapply(tab$rb[comp], (tab$x1 + tab$x2)[comp], function(v) max(v) - min(v))
      cat(sprintf("(6) depends on the total only: max spread within a total = %.2e  %s\n",
                  max(spread), verdict(max(spread) < 1e-12)))
    }
    for (p in c(p0, p1)) {
      perf <- if (p == p0) perf0 else perf1
      cat(sprintf("(7) p = %.2f  bias  rb %+.4f  mue %+.4f  naive %+.4f | RMSE  rb %.4f  mue %.4f  naive %.4f | P(stage 2 ignored) %.3f\n",
                  p, perf["bias", "rb"], perf["bias", "mue"], perf["bias", "naive"],
                  perf["rmse", "rb"], perf["rmse", "mue"], perf["rmse", "naive"], p_stage2_ignored(tab, p)))
    }
    cat("\n")
  } else {
    invisible(lapply(list(ok2, ok3, ok4, ok5), verdict))
  }
  list(tab = tab, ok = ok2 && ok3 && ok4 && ok5, perf0 = perf0, perf1 = perf1,
       ignored0 = p_stage2_ignored(tab, p0), ignored1 = p_stage2_ignored(tab, p1))
}

# ---------------------------------------------------------------------------------------------
# Named schedules, including edge cases
# ---------------------------------------------------------------------------------------------
schedules <- list(
  list(id = "shan2016-urothelial", p0 = 0.35, p1 = 0.50,
       note = "Shan, Zhang & Jiang (2016) minimax adaptive design, as in AdaptiveTestSupport.paperUrothelialDesign",
       sched = make_schedule(28, 9, c(21, 21, 21, 21, 19, 18), efficacy_from = 16)),
  list(id = "ui-fixture-minimax", p0 = 0.15, p1 = 0.35,
       note = "Shape of the minimax fixture in simons_frontend tests/e2e/adaptive-design.spec.js (test data)",
       sched = make_schedule(15, 1, c(21, 19, 17), efficacy_from = 5)),
  list(id = "synthetic-shared-n2", p0 = 0.20, p1 = 0.40,
       note = "Synthetic: stage-2 sizes shared by non-adjacent stage-1 counts (s = 3, 4, 6 -> 14)",
       sched = make_schedule(12, 2, c(14, 14, 10, 14), efficacy_from = 7)),
  list(id = "classical-optimal-1-10-5-29", p0 = 0.10, p1 = 0.30, classical = TRUE,
       note = "Classical Simon Optimal (1/10, 5/29) as a schedule with one constant stage-2 size",
       sched = make_schedule(10, 1, rep(19, 9))),
  list(id = "edge-single-continue-n2-1", p0 = 0.20, p1 = 0.40,
       note = "Edge: one continuing row with a stage 2 of one patient",
       sched = make_schedule(8, 2, c(1), efficacy_from = 4)),
  list(id = "edge-no-futility", p0 = 0.20, p1 = 0.40,
       note = "Edge: every stage-1 count continues (s = 0 included), sizes shrink then repeat",
       sched = make_schedule(6, -1, c(12, 12, 10, 8, 8, 8, 6))),
  list(id = "edge-constant-n2-with-efficacy", p0 = 0.20, p1 = 0.40,
       note = "Edge: constant stage-2 size plus an efficacy stop (not a classical Simon design)",
       sched = make_schedule(10, 1, rep(15, 5), efficacy_from = 7)),
  list(id = "edge-large", p0 = 0.30, p1 = 0.45,
       note = "Edge: large sizes (n1 = 60, stage 2 up to 90) for numerical stability",
       sched = make_schedule(60, 15, c(rep(90, 10), rep(70, 10), rep(50, 10)), efficacy_from = 46))
)

all_rows <- list()
for (sc in schedules) {
  cat(sprintf("   %s\n", sc$note))
  res <- check_schedule(sc$id, sc$sched, sc$p0, sc$p1, classical = isTRUE(sc$classical))
  res$tab$schedule_id <- sc$id
  all_rows[[sc$id]] <- res$tab[, c("schedule_id", "x1", "x2", "n1", "n2", "group_size", "rb", "mue", "naive")]
}
out <- do.call(rbind, all_rows)
write.csv(out, "reference/rb-estimator-results.csv", row.names = FALSE)
cat(sprintf("Wrote reference/rb-estimator-results.csv (%d rows)\n\n", nrow(out)))

# ---------------------------------------------------------------------------------------------
# BioStatHub search output
# ---------------------------------------------------------------------------------------------
search_file <- "reference/adaptive-search-schedules.csv"
if (!file.exists(search_file)) {
  cat("Search output: SKIPPED (", search_file, " not found; see AdaptiveScheduleExportTest)\n", sep = "")
} else {
  ss <- read.csv(search_file, stringsAsFactors = FALSE)
  cat(sprintf("== Search output: %d designs from %s\n", length(unique(ss$design_id)), search_file))
  cat(sprintf("%-46s %4s %4s %5s %6s | %-15s %-15s | %s\n", "design", "n1", "maxN", "cont", "shared",
              "RMSE rb/mue p0", "RMSE rb/mue p1", "P(ignored) p0/p1"))
  summary_rows <- list()
  for (id in unique(ss$design_id)) {
    d <- ss[ss$design_id == id, ]
    d <- d[order(d$s), ]
    sched <- data.frame(s = d$s, action = d$action, n2 = d$n2, stringsAsFactors = FALSE)
    res <- check_schedule(id, sched, d$p0[1], d$p1[1], verbose = FALSE)
    cont <- sched[sched$action == "continue", ]
    shared <- sum(table(cont$n2)[as.character(cont$n2)] > 1)
    cat(sprintf("%-46s %4d %4d %5d %6d | %.4f/%.4f   %.4f/%.4f   | %.3f/%.3f  %s\n", id, nrow(sched) - 1,
                nrow(sched) - 1 + max(sched$n2), nrow(cont), shared,
                res$perf0["rmse", "rb"], res$perf0["rmse", "mue"], res$perf1["rmse", "rb"], res$perf1["rmse", "mue"],
                res$ignored0, res$ignored1, if (res$ok) "checks 2-5 PASS" else "checks 2-5 FAIL"))
    summary_rows[[id]] <- data.frame(
      design_id = id, continuing_rows = nrow(cont), rows_with_shared_n2 = shared,
      rmse_rb_p0 = res$perf0["rmse", "rb"], rmse_mue_p0 = res$perf0["rmse", "mue"],
      rmse_naive_p0 = res$perf0["rmse", "naive"],
      rmse_rb_p1 = res$perf1["rmse", "rb"], rmse_mue_p1 = res$perf1["rmse", "mue"],
      rmse_naive_p1 = res$perf1["rmse", "naive"],
      p_stage2_ignored_p0 = res$ignored0, p_stage2_ignored_p1 = res$ignored1, checks_pass = res$ok)
  }
  sm <- do.call(rbind, summary_rows)
  write.csv(sm, "reference/rb-estimator-search-summary.csv", row.names = FALSE)
  cat(sprintf("\nContinuing rows sharing a stage-2 size with another row: %d of %d (%.0f%%)\n",
              sum(sm$rows_with_shared_n2), sum(sm$continuing_rows),
              100 * sum(sm$rows_with_shared_n2) / sum(sm$continuing_rows)))
  cat(sprintf("Designs where rb has lower RMSE than mue: at p0 %d of %d, at p1 %d of %d\n",
              sum(sm$rmse_rb_p0 < sm$rmse_mue_p0), nrow(sm), sum(sm$rmse_rb_p1 < sm$rmse_mue_p1), nrow(sm)))
  cat("Wrote reference/rb-estimator-search-summary.csv\n\n")
}

cat(if (failures == 0) "ALL CHECKS PASS\n" else sprintf("%d CHECK(S) FAILED\n", failures))
quit(status = if (failures == 0) 0 else 1)
