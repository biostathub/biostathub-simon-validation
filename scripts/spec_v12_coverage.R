# V-12 coverage check: Koyama-Chen (KC) 90% interval on Porcher & Desseaux's grid, using Koyama's program.
# Usage: Rscript scripts/spec_v12_coverage.R <path to twoStage2025.R>     (about 10-20 minutes)
# Parts: (1) KC coverage on the 60 printed situations; (2) the spec's 0.8215 case and exact stage-wise (Option E)
# on the same grid, as a check that the grid matches P&D; (3) split dependence of the p-value at unchanged n2.
# Part 1 (stage-2 outcomes via Koyama's program as published; x1 < R1 outcomes use the stage-1 interval, two conventions for x1 = 0):
args <- commandArgs(trailingOnly = TRUE); invisible(capture.output(source(args[1])))
alpha <- 0.05
designs <- data.frame(label = c("p0=.05 1/21,4/41", "p0=.10 3/31,9/55", "p0=.20 5/34,13/55", "p0=.30 7/24,21/53", "p0=.40 12/29,27/54", "p0=.50 14/27,32/53"),
  p0 = c(.05,.1,.2,.3,.4,.5), p1 = c(.2,.25,.4,.5,.6,.7), n1 = c(21,31,34,24,29,27), n = c(41,55,55,53,54,53),
  r1 = c(1,3,5,7,12,14), r = c(4,9,13,21,27,32))
stopper_ci <- function(x1, n1, zero_upper) {            # KC section 3.1: invert p(pi) = P(X1 >= x1) at alpha and 1 - alpha
  f <- function(p, a) pbinom(x1 - 1, n1, p, lower.tail = FALSE) - a
  lo <- if (x1 == 0) 0 else uniroot(f, c(1e-12, 1 - 1e-12), a = alpha, tol = 1e-12)$root
  hi <- if (x1 == 0) zero_upper else uniroot(f, c(1e-12, 1 - 1e-12), a = 1 - alpha, tol = 1e-12)$root
  c(lo, hi)
}
cover_one <- function(d, n2p) {
  n2 <- d$n - d$n1
  cont <- expand.grid(x1 = (d$r1 + 1):d$n1, x2 = 0:n2p)
  ci <- t(mapply(function(x1, x2) tryCatch(TwoStageInf(p0 = d$p0, p1 = d$p1, n1 = d$n1, R1 = d$r1 + 1, nT = d$n, RT = d$r + 1,
                    x1 = x1, m2 = n2p, x2 = x2, conf.level = 0.9)$conf, error = function(e) c(NA_real_, NA_real_)), cont$x1, cont$x2))
  cont$lo <- ci[, 1]; cont$hi <- ci[, 2]
  stops <- lapply(c(A = 1 - alpha^(1/d$n1), B = 1), function(zu) t(sapply(0:d$r1, stopper_ci, n1 = d$n1, zero_upper = zu)))
  cov_at <- function(pi, conv, na_covers) {
    s <- stops[[conv]]; ps <- sum(dbinom(0:d$r1, d$n1, pi) * (s[, 1] <= pi & pi <= s[, 2]))
    ok <- cont$lo <= pi & pi <= cont$hi; ok[is.na(ok)] <- na_covers
    ps + sum(dbinom(cont$x1, d$n1, pi) * dbinom(cont$x2, n2p, pi) * ok)
  }
  data.frame(n2p = n2p, failed = sum(is.na(cont$lo) | is.na(cont$hi)), outcomes = nrow(cont),
    A_p0 = cov_at(d$p0, "A", FALSE), A_p1 = cov_at(d$p1, "A", FALSE), B_p0 = cov_at(d$p0, "B", FALSE), B_p1 = cov_at(d$p1, "B", FALSE),
    A_p1_nacover = cov_at(d$p1, "A", TRUE))
}
t0 <- Sys.time(); out <- list()
for (i in seq_len(nrow(designs))) for (delta in c(0, -2, -1, 1, 2, 5)) {
  d <- designs[i, ]; r <- cover_one(d, d$n - d$n1 + delta); out[[length(out) + 1]] <- cbind(design = d$label, delta = delta, r)
}
res <- do.call(rbind, out)
cat("elapsed", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s; outcomes where his program errored:", sum(res$failed), "of", sum(res$outcomes), "\n")
print(format(res[res$delta == 0, c("design","A_p0","A_p1","B_p0","B_p1")], digits = 4), row.names = FALSE)
ch <- res[res$delta != 0, ]
for (conv in c("A", "B")) {
  v <- c(ch[[paste0(conv, "_p0")]], ch[[paste0(conv, "_p1")]])
  cat(sprintf("\nconvention %s (x1=0 upper limit %s), changed n2: %d situations (6 designs x 5 changes x 2 rates)\n  coverage min %.3f  mean %.3f  max %.3f;  below 0.90: %d;  mean at p0 %.3f, at p1 %.3f\n",
      conv, if (conv == "A") "= exact 1-alpha^(1/n1)" else "= 1", length(v), min(v), mean(v), max(v), sum(v < 0.90 - 1e-9),
      mean(ch[[paste0(conv, "_p0")]]), mean(ch[[paste0(conv, "_p1")]])))
}
cat("\nP&D report (all 12 scenarios, 120 situations): coverage 90.0% to 98.5%, mean 93.4%; Table 1 means: 0.937 at p0, 0.931 at p1\n")

# ---- Part 2: spec case and exact stage-wise interval ----
alpha <- 0.05
# (1) The spec's own number: design 1/10, 5/29 at p = 0.3, Option P, unchanged n2, t = 0 given its exact upper limit.
n1 <- 10; r1 <- 1; r <- 5; n <- 29; n2 <- n - n1; pi <- 0.3
stop_ci <- function(x1, zero_upper) { f <- function(p, a) pbinom(x1 - 1, n1, p, lower.tail = FALSE) - a
  c(if (x1 == 0) 0 else uniroot(f, c(1e-12, 1 - 1e-12), a = alpha, tol = 1e-12)$root,
    if (x1 == 0) zero_upper else uniroot(f, c(1e-12, 1 - 1e-12), a = 1 - alpha, tol = 1e-12)$root) }
for (conv in c("exact limit for x=0 (spec)", "x=0 upper = 1")) {
  zu <- if (conv == "x=0 upper = 1") 1 else 1 - alpha^(1 / n1)
  s <- t(sapply(0:r1, stop_ci, zero_upper = zu)); cov <- sum(dbinom(0:r1, n1, pi) * (s[, 1] <= pi & pi <= s[, 2]))
  g <- expand.grid(x1 = (r1 + 1):n1, x2 = 0:n2)
  ci <- t(mapply(function(x1, x2) TwoStageInf(p0 = .1, p1 = .3, n1 = n1, R1 = r1 + 1, nT = n, RT = r + 1, x1 = x1, m2 = n2, x2 = x2, conf.level = .9)$conf, g$x1, g$x2))
  cov <- cov + sum(dbinom(g$x1, n1, pi) * dbinom(g$x2, n2, pi) * (ci[, 1] <= pi & pi <= ci[, 2]))
  cat(sprintf("(1) design 1/10, 5/29, p = 0.3, KC interval via Koyama's program, %s: coverage %.4f   (spec: 0.8215)\n", conv, cov))
}
# (2) P&D's exact stage-wise interval (Option E, total-count ordering) on the actual sample space (n1, n2'), P&D's grid.
designs <- data.frame(p0 = c(.05,.1,.2,.3,.4,.5), p1 = c(.2,.25,.4,.5,.6,.7), n1 = c(21,31,34,24,29,27), n = c(41,55,55,53,54,53), r1 = c(1,3,5,7,12,14))
tdist <- function(pi, n1, r1, n2p) { N <- n1 + n2p; pr <- numeric(N + 1)
  for (t in 0:r1) pr[t + 1] <- dbinom(t, n1, pi)
  for (x1 in (r1 + 1):n1) for (x2 in 0:n2p) pr[x1 + x2 + 1] <- pr[x1 + x2 + 1] + dbinom(x1, n1, pi) * dbinom(x2, n2p, pi); pr }
optE_cov <- function(pi, n1, r1, n2p) {
  N <- n1 + n2p; ge <- function(t, p) sum(tdist(p, n1, r1, n2p)[(t + 1):(N + 1)])   # P(T >= t)
  le <- function(t, p) sum(tdist(p, n1, r1, n2p)[1:(t + 1)])                         # P(T <= t)
  lo <- sapply(0:N, function(t) if (t == 0) 0 else uniroot(function(p) ge(t, p) - alpha, c(1e-12, 1 - 1e-12), tol = 1e-12)$root)
  hi <- sapply(0:N, function(t) if (t == N) 1 else uniroot(function(p) le(t, p) - alpha, c(1e-12, 1 - 1e-12), tol = 1e-12)$root)
  sum(tdist(pi, n1, r1, n2p) * (lo <= pi & pi <= hi)) }
rows <- list()
for (i in 1:6) for (delta in c(-2, -1, 1, 2, 5)) { d <- designs[i, ]; n2p <- d$n - d$n1 + delta
  rows[[length(rows) + 1]] <- data.frame(i, delta, c0 = optE_cov(d$p0, d$n1, d$r1, n2p), c1 = optE_cov(d$p1, d$n1, d$r1, n2p)) }
e <- do.call(rbind, rows); v <- c(e$c0, e$c1)
cat(sprintf("(2) exact stage-wise (Option E), changed n2, 60 situations: min %.3f  mean %.3f  max %.3f; mean at p0 %.3f, at p1 %.3f   (P&D Table 1, stage-wise: 0.937 / 0.933)\n",
            min(v), mean(v), max(v), mean(e$c0), mean(e$c1)))

# ---- Part 3: p-value depends on the stage split at unchanged n2 (design 1/10, 5/29, p0 = 0.1) ----
# Design 1/10, 5/29 (R1 = 2, RT = 6), unchanged stage 2: same total responses, different stage splits.
for (tot in c(5, 6, 8, 10)) for (x1 in 2:min(tot, 10)) { x2 <- tot - x1; if (x2 > 19) next
  r <- TwoStageInf(p0 = .1, p1 = .3, n1 = 10, R1 = 2, nT = 29, RT = 6, x1 = x1, m2 = 19, x2 = x2, conf.level = .9)
  cat(sprintf("total %2d = %2d + %2d : p = %.6f  90%% CI [%.4f, %.4f]\n", tot, x1, x2, r$p.value, r$conf[1], r$conf[2])) }
