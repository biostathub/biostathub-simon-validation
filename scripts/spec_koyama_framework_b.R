# Framework B (spec V-2): our reference (spec_kc_deviation.R, kcB) against Koyama's own program.
#
# Usage, from the repository root:
#   Rscript scripts/spec_koyama_framework_b.R <path to twoStage2025.R> [work_dir]
#
# Koyama's file is not stored in this repository. Get it from the author's page
# https://tk-koyama.github.io/rhtml/TwoStage2025.html (link: github.com/tk-koyama/rFunctions, twoStage2025.R)
# and record its SHA-256. The run reported in the spec used
#   553e1e3dffbb0bf4576cf30ec9e0bfbd3a45c2a362a1cb92d18f55490ecc8ad6   (retrieved 2026-12-01, R 4.4.3).
# The file is only read and sourced; it is not modified. Its pval.st2 is nested inside TwoStageInf, so that one
# definition is lifted out unchanged.
#
# Takes about 4 minutes. Intermediate results go to work_dir (default: a temporary directory).
#
# Cases: every design in reference/frontier-results.csv (p0 is recovered exactly from each design's early-stopping
# probability), n2* in {n2-3, n2-1, n2+1, n2+3}, and per n2* up to 3 values of x1 (lowest, middle, highest with
# R1 <= x1 < Rt) and up to 4 of x2 (0, round(n2* p0), Rt - x1, n2*). A sample of the section 11.2 benchmark, not all of it.
#
# A third calculation of the same formula (KC eq. 7) is the referee where the two programs differ. It takes pi* from
# whichever tail of the conditional p-value cp is the small one, so it loses no precision at either end.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: Rscript scripts/spec_koyama_framework_b.R <twoStage2025.R> [work_dir]")
koyama_file <- args[1]
work <- if (length(args) >= 2) args[2] else tempdir()
dir.create(work, showWarnings = FALSE, recursive = TRUE)
ours_file <- "scripts/spec_kc_deviation.R"
tol <- 1e-9

invisible(capture.output(source(koyama_file)))     # his file also runs two examples when sourced
for (e in as.list(body(TwoStageInf)))              # lift pval.st2 out of TwoStageInf, unchanged
  if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("pval.st2"))) eval(e)
stopifnot(is.function(pval.st2))
eval(parse(ours_file)[[1]])                        # only the kcB definition; the file's own printing is skipped

# ---- 1. Designs, with p0 recovered from pet_p0 ----------------------------------------------------------------------
d <- read.csv("reference/frontier-results.csv")
d$p0 <- mapply(function(r1, n1, pet) uniroot(function(p) pbinom(r1, n1, p) - pet, c(1e-9, 1 - 1e-9), tol = 1e-14)$root,
               d$r1, d$n1, d$pet_p0)
spread <- max(tapply(d$p0, d$case_id, function(v) max(v) - min(v)))
cat("== 1. designs:", nrow(d), "in", length(unique(d$case_id)), "cases; max spread of recovered p0 within a case:",
    format(spread, digits = 3), "\n")

# ---- 2. p-values: ours vs Koyama ------------------------------------------------------------------------------------
# Same lines as kcB, without the interval limits.
kcP <- function(x1, x2, n2p, n1, r1, r, n, p0) {
  R1 <- r1+1; Rt <- r+1; n2 <- n-n1
  A  <- function(x, pi) ifelse(x >= Rt, 1, 1 - pbinom(Rt - x - 1, n2, pi))
  cpf <- function(pi) 1 - pbinom(x2 - 1, n2p, pi)
  pistar <- function(cpv) if (cpv >= A(x1, 1-1e-12)) 1 else if (cpv <= A(x1, 1e-12)) 0 else
    uniroot(function(s) A(x1, s) - cpv, c(1e-12, 1-1e-12), tol = 1e-14)$root
  pv <- function(pi) sum(dbinom(R1:n1, n1, pi) * A(R1:n1, pistar(cpf(pi))))
  list(p = pv(p0), reject = cpf(p0) <= A(x1, p0), A = A(x1, p0))
}
rows <- list(); k <- 0
for (i in seq_len(nrow(d))) {
  n1 <- d$n1[i]; r1 <- d$r1[i]; r <- d$r[i]; n <- d$n[i]; p0 <- d$p0[i]
  R1 <- r1+1; Rt <- r+1; n2 <- n-n1
  x1s <- R1:min(Rt-1, n1)
  if (length(x1s) == 0) next
  x1s <- unique(c(min(x1s), round(mean(x1s)), max(x1s)))
  alpha_actual <- sum(dbinom(R1:n1, n1, p0) * ifelse(R1:n1 >= Rt, 1, 1 - pbinom(Rt - (R1:n1) - 1, n2, p0)))
  for (n2p in c(n2-3, n2-1, n2+1, n2+3)) {
    if (n2p < 1) next
    for (x1 in x1s) for (x2 in unique(pmin(pmax(c(0, round(n2p * p0), Rt - x1, n2p), 0), n2p))) {
      o <- kcP(x1, x2, n2p, n1, r1, r, n, p0)
      k <- k + 1
      rows[[k]] <- data.frame(case_id = d$case_id[i], r1, n1, r, n, p0, n2p, x1, x2, alpha_actual,
                              ours_p = o$p, ours_reject = o$reject, ours_A = o$A,
                              koy_p = pval.st2(p0, n1, R1, n, Rt, n2p, x1, x2))
    }
  }
}
res <- do.call(rbind, rows)
res$koy_reject <- res$koy_p <= res$alpha_actual
cat("== 2. comparisons:", nrow(res), "\n")

# ---- 3. Referee ----------------------------------------------------------------------------------------------------
ref <- function(x1, x2, n2p, n1, r1, r, n, p0) {
  R1 <- r1+1; Rt <- r+1; n2 <- n-n1; R2 <- Rt - x1
  up <- pbinom(x2 - 1, n2p, p0, lower.tail = FALSE)   # cp, accurate when small
  lo <- pbinom(x2 - 1, n2p, p0)                       # 1 - cp, accurate when cp is near 1
  ps <- if (up < 0.5) qbeta(up, R2, n2 - R2 + 1) else qbeta(lo, R2, n2 - R2 + 1, lower.tail = FALSE)
  x1c <- R1:n1
  A <- ifelse(x1c >= Rt, 1, pbinom(Rt - x1c - 1, n2, ps, lower.tail = FALSE))
  c(p = sum(dbinom(x1c, n1, p0) * A), pistar = ps, cp_up = up, cp_lo = lo)
}
m <- mapply(ref, res$x1, res$x2, res$n2p, res$n1, res$r1, res$r, res$n, res$p0)
res$ref_p <- m["p", ]; res$ref_pistar <- m["pistar", ]; res$cp_up <- m["cp_up", ]; res$cp_lo <- m["cp_lo", ]
res$d_ours <- res$ours_p - res$ref_p; res$d_koy <- res$koy_p - res$ref_p
saveRDS(res, file.path(work, "framework_b_comparison.rds"))
cat(sprintf("== 3. vs referee, |diff| <= %.0e: ours %d, Koyama %d, of %d\n", tol,
            sum(abs(res$d_ours) <= tol), sum(abs(res$d_koy) <= tol), nrow(res)))
ref_rej_p <- res$ref_p <= res$alpha_actual + 1e-12
cat("   referee: decision by pi* <= p0 vs by p <= alpha_actual disagree:", sum((res$ref_pistar <= res$p0 + 1e-12) != ref_rej_p), "\n")
cat("   decision disagreements with the referee: ours", sum(res$ours_reject != (res$ref_pistar <= res$p0 + 1e-12)),
    " Koyama (p <= alpha_actual)", sum(res$koy_reject != ref_rej_p), "\n")

# ---- 4. By region of cp --------------------------------------------------------------------------------------------
res$region <- ifelse(res$cp_up < 1e-8, "cp tiny (<1e-8)", ifelse(res$cp_lo < 1e-8, "cp near 1 (>1-1e-8)", "cp ordinary"))
by_region <- do.call(rbind, lapply(split(res, res$region), function(g) data.frame(
  rows = nrow(g), ours_ok = sum(abs(g$d_ours) <= tol), koy_ok = sum(abs(g$d_koy) <= tol),
  max_ours = signif(max(abs(g$d_ours)), 2), max_koy = signif(max(abs(g$d_koy)), 2))))
cat("== 4. by region (ok = within", tol, "of the referee)\n"); print(by_region)
ord <- res[res$region == "cp ordinary", ]
cat("   ordinary region, decisions disagreeing with the referee: ours",
    sum(ord$ours_reject != (ord$ref_pistar <= ord$p0 + 1e-12)), " Koyama", sum(ord$koy_reject != (ord$ref_p <= ord$alpha_actual + 1e-12)), "\n")

# ---- 5. Referee against a closed form (rows with R2 = Rt - x1 = 1, x2 >= 1) ------------------------------------------
# R2 = 1: A(x1, pi) = 1 - (1-pi)^n2, so pi* = 1 - (1 - cp)^(1/n2), with 1 - cp = pbinom(x2-1, n2', p0).
cf <- function(x1, x2, n2p, n1, r1, r, n, p0) {
  R1 <- r1+1; Rt <- r+1; n2 <- n-n1
  ps <- -expm1(log(pbinom(x2 - 1, n2p, p0)) / n2)
  x1c <- R1:n1
  sum(dbinom(x1c, n1, p0) * ifelse(x1c >= Rt, 1, pbinom(Rt - x1c - 1, n2, ps, lower.tail = FALSE)))
}
r1rows <- res[(res$r + 1 - res$x1) == 1 & res$x2 >= 1, ]
r1rows$cf_p <- mapply(cf, r1rows$x1, r1rows$x2, r1rows$n2p, r1rows$n1, r1rows$r1, r1rows$r, r1rows$n, r1rows$p0)
cat(sprintf("== 5. R2 = 1 rows: %d; closed form vs referee max |diff| %.1e; rows where ours is off the closed form by > 1e-6: %d (max %.2f)\n",
            nrow(r1rows), max(abs(r1rows$cf_p - r1rows$ref_p)), sum(abs(r1rows$ours_p - r1rows$cf_p) > 1e-6),
            max(abs(r1rows$ours_p - r1rows$cf_p))))
w <- r1rows[which.max(abs(r1rows$ours_p - r1rows$cf_p)), ]
cat(sprintf("   largest: design %d/%d, %d/%d, p0=%.2f, n2'=%d, x1=%d, x2=%d: correct p %.4f, ours %.4f, Koyama %.4f, alpha_actual %.4f\n",
            w$r1, w$n1, w$r, w$n, w$p0, w$n2p, w$x1, w$x2, w$cf_p, w$ours_p, w$koy_p, w$alpha_actual))

# ---- 6. 90% intervals on a random sample of ordinary-region rows ----------------------------------------------------
# Two pools, since the answer depends on it: cp ordinary and A(x1, p0) well below 1; and every cp-ordinary row.
compare_intervals <- function(pool, label) {
  set.seed(1)
  smp <- pool[sample(nrow(pool), min(1500, nrow(pool))), ]
  ci <- do.call(rbind, lapply(seq_len(nrow(smp)), function(i) {
    row <- smp[i, ]
    o <- kcB(row$x1, row$x2, row$n2p, row$n1, row$r1, row$r, row$n, row$p0)$ci90
    kk <- TwoStageInf(p0 = row$p0, p1 = min(row$p0 + 0.2, 0.99), n1 = row$n1, R1 = row$r1 + 1, nT = row$n, RT = row$r + 1,
                      x1 = row$x1, m2 = row$n2p, x2 = row$x2, conf.level = 0.9)$conf
    data.frame(dl = abs(o[1] - kk[1]), du = abs(o[2] - kk[2]), x1_is_n1 = row$x1 == row$n1)
  }))
  bad <- ci$dl > 2e-4 | ci$du > 2e-4
  cat(sprintf("== 6. 90%% intervals, %s (%d of %d rows sampled): lower max |diff| %.1e, upper max %.1e; within 2e-4 (his root-finder tolerance is about 1.2e-4): lower %d, upper %d; beyond 2e-4: %d, of which x1 = n1: %d\n",
              label, nrow(ci), nrow(pool), max(ci$dl), max(ci$du), sum(ci$dl <= 2e-4), sum(ci$du <= 2e-4), sum(bad), sum(bad & ci$x1_is_n1)))
}
compare_intervals(ord[ord$ours_A < 1 - 1e-9, ], "cp ordinary and A(x1,p0) < 1 - 1e-9")
compare_intervals(ord, "all cp-ordinary rows")
