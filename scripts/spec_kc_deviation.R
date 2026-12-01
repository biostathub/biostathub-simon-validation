# Koyama & Chen (2008) section 4 inference when the realised stage-2 size n2' differs from plan.
# Reproduces the paper's printed example (see spec_kc_reproduce.R) and gives spec worked examples.
# Design in the paper's notation: (n1, R1=r1+1, nt, Rt=r+1); n2 = nt - n1 (planned); n2p = actual.
kcB <- function(x1, x2, n2p, n1, r1, r, n, p0, alpha = 0.05, limits = TRUE) {
  R1 <- r1+1; Rt <- r+1; n2 <- n-n1; R2 <- Rt - x1
  stopifnot(x1 >= R1, x1 < Rt, x2 >= 0, x2 <= n2p)      # x1 >= Rt is outside the method (R2 = 0, A == 1)
  stopifnot(R2 <= n2)                                    # a trial continuing with x1 must be able to reject (proof C2)
  # V-13: every probability that can be within rounding of 1 is handled through its small tail.
  A  <- function(x, pi) ifelse(x >= Rt, 1, 1 - pbinom(Rt - x - 1, n2, pi))   # planned n2 and R2 (display only)
  cpf <- function(pi) 1 - pbinom(x2 - 1, n2p, pi)                              # conditional P value at pi (display only)
  # pi* with A(x1, pi*) = cp, as the pair (lower branch?, s) where s = pi* (upper branch) or 1 - pi* (lower branch).
  pistar_pair <- function(pi) {
    cp_up <- pbinom(x2 - 1, n2p, pi, lower.tail = FALSE); cp_lo <- pbinom(x2 - 1, n2p, pi)   # cp and 1 - cp
    if (cp_up <= 0.5) list(lower = FALSE, s = qbeta(cp_up, R2, n2 - R2 + 1))
    else list(lower = TRUE, s = qbeta(cp_lo, n2 - R2 + 1, R2))                              # s = 1 - pi*
  }
  A_at_pistar <- function(ps, x) {                      # A(x, pi*) for a vector of stage-1 counts x
    Rx <- Rt - x
    ifelse(Rx <= 0, 1, ifelse(Rx > n2, 0,
      if (ps$lower) pbinom(n2 - pmax(Rx, 1), n2, ps$s) else pbinom(pmax(Rx, 1) - 1, n2, ps$s, lower.tail = FALSE)))
  }
  pv <- function(pi) sum(dbinom(R1:n1, n1, pi) * A_at_pistar(pistar_pair(pi), R1:n1))     # eq. (7) at pi
  p  <- pv(p0)
  lim <- function(t) if (pv(1e-9) >= t) 0 else if (pv(1-1e-9) <= t) 1 else uniroot(function(q) pv(q)-t, c(1e-9, 1-1e-9), tol = 1e-13)$root
  ps0 <- pistar_pair(p0)
  # Conditional test (section 4.1): cp <= A(x1, p0). Compared through the small tails, 1 - cp >= 1 - A, so that two numbers
  # that round to 1 are not read as a tie.
  reject <- pbinom(x2 - 1, n2p, p0) >= pbinom(R2 - 1, n2, p0)
  out <- list(cp = cpf(p0), A = A(x1, p0), pistar = if (ps0$lower) 1 - ps0$s else ps0$s, p = p, reject = reject)
  if (limits) out <- c(out, list(ci90 = c(lim(alpha), lim(1-alpha)), ci95 = c(lim(.025), lim(.975)), p50 = lim(.5)))
  out
}
show <- function(lab, ...) { o <- kcB(...); cat(sprintf("%-28s cp=%.4f A=%.4f pi*=%.4f p=%.6f reject=%s CI90=[%.4f,%.4f] CI95=[%.4f,%.4f] p50=%.4f\n",
  lab, o$cp, o$A, o$pistar, o$p, o$reject, o$ci90[1], o$ci90[2], o$ci95[1], o$ci95[2], o$p50)); invisible(o) }
cat("-- paper example: (n1=19,r1=6,r=16,n=39), p0=.3, x1=7, n2'=23 --\n")
show("x2=10 (paper)",  7, 10, 23, 19, 6, 16, 39, .3)
show("x2=11",          7, 11, 23, 19, 6, 16, 39, .3)
show("x2=12",          7, 12, 23, 19, 6, 16, 39, .3)
cat("\n-- planned (n1=10,r1=1,r=5,n=29), p0=.1, alpha=.05; x1=3 --\n")
show("A-equivalent n2'=19,x2=3", 3, 3, 19, 10, 1, 5, 29, .1)   # should equal Framework A
show("n2'=19,x2=2",              3, 2, 19, 10, 1, 5, 29, .1)
show("n2'=17 (N*=27),x2=2",      3, 2, 17, 10, 1, 5, 29, .1)
show("n2'=17 (N*=27),x2=3",      3, 3, 17, 10, 1, 5, 29, .1)
show("n2'=21 (N*=31),x2=2",      3, 2, 21, 10, 1, 5, 29, .1)
show("n2'=21 (N*=31),x2=3",      3, 3, 21, 10, 1, 5, 29, .1)
show("n2'=21 (N*=31),x2=4",      3, 4, 21, 10, 1, 5, 29, .1)
cat("\n-- Framework A reference for x1=3: p(total=6)=0.047086, p(total=5)=0.101620 --\n")
