# V-13 regression tests for kcB (scripts/spec_kc_deviation.R). Run from the repository root: Rscript scripts/spec_v13_regression.R
# Before the fix kcB (a) gave a false "reject" when cp and A(x1, p0) were both 1 to rounding, (b) returned the stage-1 plateau
# instead of the p-value when cp rounded to 1, and (c) its interval limits could land on that jump.
invisible(eval(parse("scripts/spec_kc_deviation.R")[[1]]))
ok <- TRUE; chk <- function(label, cond) { cat(sprintf("%-4s %s\n", if (isTRUE(cond)) "PASS" else "FAIL", label)); if (!isTRUE(cond)) ok <<- FALSE }
# Independent evaluation of p(pi): pi* by log-scale root-finding of P(Bin(n2, q) < R2) = P(Bin(m2, pi) < x2).
indep <- function(pi, x1, x2, n2p, n1, r1, r, n) { R1 <- r1 + 1; Rt <- r + 1; n2 <- n - n1; R2 <- Rt - x1
  llc <- pbinom(x2 - 1, n2p, pi, log.p = TRUE)
  q <- if (x2 == 0) 1 else uniroot(function(q) pbinom(R2 - 1, n2, q, log.p = TRUE) - llc, c(1e-12, 1 - 1e-12), tol = 1e-15)$root
  xs <- R1:n1; Rx <- Rt - xs
  sum(dbinom(xs, n1, pi) * ifelse(Rx <= 0, 1, ifelse(Rx > n2, 0, pbinom(pmax(Rx, 1) - 1, n2, q, lower.tail = FALSE)))) }
# (1) R2 = 1, cp rounds to 1: closed form pi* = 1 - (1 - cp)^(1/n2), correct p = 0.0155629 (the old code returned 0.5432115)
k <- kcB(80, 1, 67, 80, 35, 80, 156, .45, limits = FALSE)
chk("R2 = 1, cp rounds to 1: p = 0.01556288", abs(k$p - 0.01556288) < 1e-8)
chk("R2 = 1: pi* = 1 - (1 - cp)^(1/n2) = 0.40965048", abs(k$pistar - (1 - pbinom(0, 67, .45)^(1/76))) < 1e-9)
# (2) rows that were false rejections (cp and A both 1 to rounding): not rejected, p equals the referee value
rows <- list(
  list(x1=67, x2=1, n2p=164, n1=99, r1=22, r=67, n=262, p0=0.2, ref_p=0.01067684201, reject=FALSE),
  list(x1=90, x2=0, n2p=189, n1=101, r1=27, r=90, n=293, p0=0.25, ref_p=0.2977796756, reject=FALSE),
  list(x1=114, x2=0, n2p=214, n1=114, r1=37, r=118, n=331, p0=0.3, ref_p=0.2477198359, reject=FALSE),
  list(x1=134, x2=0, n2p=195, n1=134, r1=50, r=135, n=330, p0=0.35, ref_p=0.2555832632, reject=FALSE),
  list(x1=106, x2=0, n2p=219, n1=106, r1=34, r=117, n=328, p0=0.3, ref_p=0.2804469767, reject=FALSE),
  list(x1=128, x2=31, n2p=219, n1=128, r1=54, r=158, n=344, p0=0.4, ref_p=0.01291143909, reject=FALSE))
for (i in seq_along(rows)) { a <- rows[[i]]; k <- do.call(kcB, c(a[c("x1","x2","n2p","n1","r1","r","n","p0")], limits = FALSE))
  chk(sprintf("tie row %d: reject = %s and p = %.6f", i, a$reject, a$ref_p), identical(k$reject, a$reject) && abs(k$p - a$ref_p) < 1e-8) }
# (3) interval limits no longer land on a jump: independent p at the limits equals alpha and 1 - alpha
a <- list(x1=94, x2=53, n2p=211, n1=96, r1=26, r=94, n=308, p0=0.25); k <- do.call(kcB, a)
lo <- do.call(indep, c(list(k$ci90[1]), a[c("x1","x2","n2p","n1","r1","r","n")])); hi <- do.call(indep, c(list(k$ci90[2]), a[c("x1","x2","n2p","n1","r1","r","n")]))
chk(sprintf("90%% limits [%.4f, %.4f]: independent p = (%.4f, %.4f), target (0.05, 0.95)", k$ci90[1], k$ci90[2], lo, hi), abs(lo - .05) < 1e-6 && abs(hi - .95) < 1e-6)
# (4) printed values unchanged: paper example (spec 10.4a) and Framework A equivalence
k <- kcB(7, 11, 23, 19, 6, 16, 39, .3, limits = FALSE); chk("paper x2 = 11: p = 0.049466, not rejected", abs(k$p - 0.049466) < 5e-7 && !k$reject)
k <- kcB(3, 3, 19, 10, 1, 5, 29, .1, limits = FALSE);   chk("n2' = n2, x2 = 3 (boundary): p = 0.047086 = Framework A, rejected", abs(k$p - 0.047086) < 5e-7 && k$reject)
k <- kcB(3, 3, 21, 10, 1, 5, 29, .1, limits = FALSE);   chk("n2' = 21, x2 = 3: p = 0.057970, NOT rejected despite total 6", abs(k$p - 0.057970) < 5e-7 && !k$reject)
cat(if (ok) "\nAll V-13 regression checks passed.\n" else "\nSOME V-13 CHECKS FAILED.\n"); if (!ok) quit(status = 1)
