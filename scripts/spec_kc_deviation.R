# Koyama & Chen (2008) section 4 inference when the realised stage-2 size n2' differs from plan.
# Reproduces the paper's printed example (see spec_kc_reproduce.R) and gives spec worked examples.
# Design in the paper's notation: (n1, R1=r1+1, nt, Rt=r+1); n2 = nt - n1 (planned); n2p = actual.
kcB <- function(x1, x2, n2p, n1, r1, r, n, p0, alpha = 0.05) {
  R1 <- r1+1; Rt <- r+1; n2 <- n-n1
  stopifnot(x1 >= R1, x1 < Rt, x2 >= 0, x2 <= n2p)      # x1 >= Rt is outside the method (R2 = 0, A == 1)
  A  <- function(x, pi) ifelse(x >= Rt, 1, 1 - pbinom(Rt - x - 1, n2, pi))   # planned n2 and R2
  cpf <- function(pi) 1 - pbinom(x2 - 1, n2p, pi)                              # conditional P value at pi
  pistar <- function(cpv) if (cpv >= A(x1, 1-1e-12)) 1 else if (cpv <= A(x1, 1e-12)) 0 else
    uniroot(function(s) A(x1, s) - cpv, c(1e-12, 1-1e-12), tol = 1e-14)$root
  pv <- function(pi) sum(dbinom(R1:n1, n1, pi) * A(R1:n1, pistar(cpf(pi))))     # eq. (7) at pi
  p  <- pv(p0)
  lim <- function(t) if (pv(1e-9) >= t) 0 else if (pv(1-1e-9) <= t) 1 else uniroot(function(q) pv(q)-t, c(1e-9, 1-1e-9), tol = 1e-13)$root
  list(cp = cpf(p0), A = A(x1, p0), pistar = pistar(cpf(p0)), p = p,
       reject = cpf(p0) <= A(x1, p0),                       # conditional test, section 4.1
       ci90 = c(lim(alpha), lim(1-alpha)), ci95 = c(lim(.025), lim(.975)), p50 = lim(.5))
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
