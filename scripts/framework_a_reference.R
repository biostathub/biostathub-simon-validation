# Framework A reference values for BioStatHub's classical post-trial analysis
# (classical-simon-post-trial-inference-specification.md, revision 4, sections 4 to 6).
#
# For every design in reference/frontier-results.csv (1,157 designs, 300 parameter sets) and a fixed set
# of outcomes per design (stage-1 stoppers at 0, 1 and r1; completers around r1, around r, the middle and
# the maximum), writes the exact p-value (total-count ordering), the Jung-Kim UMVUE, the MLE, the 95%
# two-sided interval and the 1 - 2*alpha interval (Option E: the upper limit excludes the observed
# outcome), plus alpha_actual and the p-value at x = r for the section 6.4 check.
#
# Independent of BioStatHub's Kotlin code: uniroot on the tail probability, no bisection, and upper tails
# from pbinom(lower.tail = FALSE) so small p-values keep their relative precision.
#
# Usage: Rscript scripts/framework_a_reference.R
# Output: reference/framework-a-results.csv

d <- read.csv("reference/frontier-results.csv")
tc <- read.csv("clinfun/test-cases.csv")
d <- merge(d, tc[, c("case_id", "p0", "alpha")], by = "case_id")
d <- d[order(d$case_id, d$design_type), ]

# P(X >= k) for X ~ Bin(size, p), with the conventions P = 1 for k <= 0 and 0 for k > size.
upper <- function(k, size, p) ifelse(k <= 0, 1, ifelse(k > size, 0, pbinom(k - 1, size, p, lower.tail = FALSE)))

# P_p(T >= t) under the total-count ordering: stoppers (t <= r1) by x1, then completers by total x.
tailp <- function(t, r1, n1, n, p) {
  if (t <= 0) return(1)
  if (t <= r1) return(upper(t, n1, p))
  x1 <- (r1 + 1):n1
  sum(dbinom(x1, n1, p) * upper(t - x1, n - n1, p))
}

# Option E interval with tail probability a on each side.
ci <- function(t, r1, n1, n, a) {
  lower <- if (t <= 0) 0 else uniroot(function(p) tailp(t, r1, n1, n, p) - a, c(0, 1), tol = 1e-15)$root
  upperLimit <- if (t >= n) 1 else uniroot(function(p) tailp(t + 1, r1, n1, n, p) - (1 - a), c(0, 1), tol = 1e-15)$root
  c(lower, upperLimit)
}

umvue <- function(x, r1, n1, n) {
  n2 <- n - n1
  if (x <= r1) return(x / n1)
  x1 <- max(r1 + 1, x - n2):min(x, n1)
  sum(choose(n1 - 1, x1 - 1) * choose(n2, x - x1)) / sum(choose(n1, x1) * choose(n2, x - x1))
}

rows <- vector("list", nrow(d))
for (i in seq_len(nrow(d))) {
  r1 <- d$r1[i]; n1 <- d$n1[i]; r <- d$r[i]; n <- d$n[i]; p0 <- d$p0[i]; alpha <- d$alpha[i]
  stoppers <- unique(c(0, 1, r1))
  stoppers <- stoppers[stoppers <= r1]
  completers <- unique(c(r1 + 1, r1 + 2, (r1 + 1 + n) %/% 2, r - 1, r, r + 1, r + 2, n - 1, n))
  completers <- completers[completers > r1 & completers <= n]
  alphaActual <- tailp(r + 1, r1, n1, n, p0)
  pAtR <- tailp(r, r1, n1, n, p0)
  out <- lapply(c(stoppers, completers), function(t) {
    stopped <- t <= r1
    c95 <- ci(t, r1, n1, n, 0.025)
    cDecision <- ci(t, r1, n1, n, alpha)
    data.frame(
      case_id = d$case_id[i], design_type = d$design_type[i], r1 = r1, n1 = n1, r = r, n = n,
      p0 = p0, alpha = alpha, stopped = stopped, t = t,
      alpha_actual = alphaActual, p_value_at_r = pAtR,
      p_value = tailp(t, r1, n1, n, p0), umvue = umvue(t, r1, n1, n), mle = t / if (stopped) n1 else n,
      ci95_lower = c95[1], ci95_upper = c95[2],
      ci_decision_lower = cDecision[1], ci_decision_upper = cDecision[2],
      rejects = !stopped && t > r
    )
  })
  rows[[i]] <- do.call(rbind, out)
}
res <- do.call(rbind, rows)
num <- sapply(res, is.double)
res[num] <- lapply(res[num], function(v) sprintf("%.17g", v))
write.csv(res, "reference/framework-a-results.csv", row.names = FALSE, quote = FALSE)
cat(sprintf("%s | %d designs, %d outcomes -> reference/framework-a-results.csv\n",
            R.version.string, nrow(d), nrow(res)))
