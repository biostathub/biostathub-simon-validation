# Rao-Blackwell (Jung-Kim type) estimator of the response rate after a two-stage trial
# whose stage-2 size may depend on the stage-1 response count (adaptive designs), and,
# as the special case of one constant stage-2 size, after a classical Simon design.
#
# Independent of the BioStatHub Kotlin code. See
# estimation-classical-vs-adaptive-discussion.md and implementation-plan-post-trial-estimation.md.
#
# A schedule is a data.frame with one row per stage-1 count s = 0..n1:
#   s       stage-1 responses
#   action  "futility", "continue" or "efficacy"
#   n2      stage-2 size (0 on stopping rows)
#
# Estimator. X1/n1 is unbiased. Given (N2 = n2, S = s) every compatible outcome has the same
# total size n1 + n2, so the factor p^s (1-p)^(n1+n2-s) cancels and
#   P(X1 = x1 | n2, s) is proportional to C(n1, x1) C(n2, s - x1),   x1 in A(n2),
# where A(n2) is the set of stage-1 counts that continue to a stage 2 of size n2.
# Rao-Blackwellising X1/n1, and using (x1/n1) C(n1, x1) = C(n1-1, x1-1):
#   p_rb = sum C(n1-1, x1-1) C(n2, s-x1) / sum C(n1, x1) C(n2, s-x1)   over compatible x1 in A(n2)
# and p_rb = x1/n1 on stopping rows. Unbiased for every schedule; minimum variance is NOT
# claimed (completeness of (N2, S) is not established for general schedules).

make_schedule <- function(n1, futility_max, continue_n2, efficacy_from = NA) {
  # continue_n2: named or positional stage-2 sizes for s = futility_max+1, ...
  s <- 0:n1
  action <- ifelse(s <= futility_max, "futility", "continue")
  if (!is.na(efficacy_from)) action[s >= efficacy_from] <- "efficacy"
  n2 <- integer(n1 + 1)
  cont <- which(action == "continue")
  stopifnot(length(cont) == length(continue_n2))
  n2[cont] <- as.integer(continue_n2)
  data.frame(s = s, action = action, n2 = n2, stringsAsFactors = FALSE)
}

# Every outcome the schedule can produce.
outcomes <- function(sched) {
  n1 <- nrow(sched) - 1
  rows <- lapply(seq_len(nrow(sched)), function(i) {
    r <- sched[i, ]
    if (r$action != "continue") return(data.frame(x1 = r$s, x2 = NA_integer_, n2 = 0L))
    data.frame(x1 = r$s, x2 = 0:r$n2, n2 = r$n2)
  })
  out <- do.call(rbind, rows)
  out$n1 <- n1
  out
}

outcome_prob <- function(oc, p) {
  n1 <- oc$n1[1]
  ifelse(is.na(oc$x2), dbinom(oc$x1, n1, p), dbinom(oc$x1, n1, p) * dbinom(pmax(oc$x2, 0), oc$n2, p))
}

rb_estimate <- function(sched, x1, x2) {
  n1 <- nrow(sched) - 1
  row <- sched[x1 + 1, ]
  if (row$action != "continue") return(x1 / n1)
  n2 <- row$n2
  s <- x1 + x2
  a <- sched$s[sched$action == "continue" & sched$n2 == n2]
  a <- a[a >= s - n2 & a <= s]
  sum(choose(n1 - 1, a - 1) * choose(n2, s - a)) / sum(choose(n1, a) * choose(n2, s - a))
}

# Size of A(n2) for the row the outcome came from: 1 means the stage-2 data cannot move the estimate.
group_size <- function(sched, x1) {
  row <- sched[x1 + 1, ]
  if (row$action != "continue") return(NA_integer_)
  sum(sched$action == "continue" & sched$n2 == row$n2)
}

# Stage-1-first ("x1-first") ordering, as BioStatHub's adaptive analysis uses it:
# P(at least as extreme | p) = P(X1 > x1) + P(X1 = x1) * P(X2 >= x2 | n2(x1)).
upper_tail <- function(sched, x1, x2, p) {
  n1 <- nrow(sched) - 1
  more <- 1 - pbinom(x1, n1, p)
  same <- dbinom(x1, n1, p)
  if (is.na(x2)) return(more + same)
  more + same * (1 - pbinom(x2 - 1, sched$n2[x1 + 1], p))
}

# Median-unbiased estimate under that ordering: root of upper_tail = 0.5, with the same
# boundary behaviour as a bisection on [0, 1].
mue_estimate <- function(sched, x1, x2) {
  f <- function(p) upper_tail(sched, x1, x2, p) - 0.5
  lo <- 1e-12; hi <- 1 - 1e-12
  if (f(lo) >= 0) return(0)
  if (f(hi) < 0) return(1)
  uniroot(f, c(lo, hi), tol = 1e-14)$root
}

naive_estimate <- function(sched, x1, x2) {
  n1 <- nrow(sched) - 1
  (x1 + ifelse(is.na(x2), 0, x2)) / (n1 + sched$n2[x1 + 1])
}

# All three estimates for every outcome.
estimate_table <- function(sched) {
  oc <- outcomes(sched)
  oc$rb <- mapply(function(a, b) rb_estimate(sched, a, b), oc$x1, oc$x2)
  oc$mue <- mapply(function(a, b) mue_estimate(sched, a, b), oc$x1, oc$x2)
  oc$naive <- mapply(function(a, b) naive_estimate(sched, a, b), oc$x1, oc$x2)
  oc$group_size <- sapply(oc$x1, function(a) group_size(sched, a))
  oc
}

# Bias and root mean squared error of each estimator at response rate p.
performance <- function(tab, p) {
  w <- outcome_prob(tab, p)
  stopifnot(abs(sum(w) - 1) < 1e-12)
  sapply(c("rb", "mue", "naive"), function(k) {
    e <- tab[[k]]
    c(bias = sum(w * e) - p, rmse = sqrt(sum(w * (e - p)^2)))
  })
}

# Probability that the trial continues into a stage 2 whose data cannot move the estimate.
p_stage2_ignored <- function(tab, p) {
  w <- outcome_prob(tab, p)
  sum(w[!is.na(tab$group_size) & tab$group_size == 1])
}
