# Worked examples for classical-simon-post-trial-inference-specification.md
# Independent exact implementation (uniroot, no grid) vs clinfun::twostage.inference
# Usage: Rscript scripts/spec_worked_examples.R
suppressMessages(library(clinfun))

# Unified outcome index t:  t <= r1  -> stopped at stage 1 with x1 = t
#                           t >  r1  -> completed, total responses = t
# Ordering (spec section 6): all stage-1 stoppers < all completers; within each group by count.
# tailp(t,p) = P_p(T >= t)
tailp <- function(t, r1, n1, n, p) {
  n2 <- n - n1
  if (t <= r1) return(1 - pbinom(t - 1, n1, p))
  x1 <- (r1 + 1):n1
  sum(dbinom(x1, n1, p) * (1 - pbinom(t - x1 - 1, n2, p)))
}
pval <- function(x, r1, n1, n, p0) tailp(x, r1, n1, n, p0)

# Exact two-sided CI at level 1-2a:  L: P_L(T>=t)=a ;  U: P_U(T>t)=1-a, i.e. tailp(t+1)
# strict_upper=FALSE reproduces clinfun's convention P_U(T>=t)=1-a (for comparison only).
ci <- function(t, r1, n1, n, a = 0.025, strict_upper = TRUE) {
  fl <- function(p) tailp(t, r1, n1, n, p) - a
  tu <- if (strict_upper) t + 1 else t
  fu <- function(p) tailp(tu, r1, n1, n, p) - (1 - a)
  eps <- 1e-12
  L <- if (fl(eps) >= 0) 0 else uniroot(fl, c(eps, 1 - eps), tol = 1e-14)$root
  U <- if (strict_upper && t >= n) 1
       else if (fu(eps) >= 0) 0
       else if (fu(1 - eps) <= 0) 1
       else uniroot(fu, c(eps, 1 - eps), tol = 1e-14)$root
  c(L, U)
}

# Jung & Kim (2004) UMVUE
umvue <- function(x, r1, n1, n) {
  n2 <- n - n1
  if (x <= r1) return(x / n1)
  x1 <- max(r1 + 1, x - n2):min(x, n1)
  sum(choose(n1 - 1, x1 - 1) * choose(n2, x - x1)) / sum(choose(n1, x1) * choose(n2, x - x1))
}
oc <- function(r1, n1, r, n, p) {
  x1 <- (r1 + 1):n1
  sum(dbinom(x1, n1, p) * (1 - pbinom(r - x1, n - n1, p)))
}

run <- function(lab, p0, p1, a, b, which, xs) {
  d <- ph2simon(p0, p1, a, b)$out[which, ]
  r1 <- d[1]; n1 <- d[2]; r <- d[3]; n <- d[4]
  cat(sprintf("\n== %s p0=%g p1=%g: r1/n1=%d/%d r/n=%d/%d alpha_actual=%.6f power=%.6f\n",
              lab, p0, p1, r1, n1, r, n, oc(r1, n1, r, n, p0), oc(r1, n1, r, n, p1)))
  for (x in xs) {
    c1 <- ci(x, r1, n1, n); c2 <- ci(x, r1, n1, n, strict_upper = FALSE)
    cl <- tryCatch(twostage.inference(x, r1, n1, n, p0, alpha = 0.025), error = function(e) rep(NA_real_, 4))
    cat(sprintf("x=%2d p=%.6f UMVUE=%.6f MLE=%.6f | CI95 exact=[%.6f,%.6f] clinfun-conv=[%.6f,%.6f] | clinfun p=%.6f umvue=%.6f CI=[%s,%s]\n",
                x, pval(x, r1, n1, n, p0), umvue(x, r1, n1, n), x / ifelse(x <= r1, n1, n),
                c1[1], c1[2], c2[1], c2[2], cl[2], cl[1], format(cl[3]), format(cl[4])))
  }
  invisible(d)
}
cat(R.version.string, "| clinfun", as.character(packageVersion("clinfun")), "\n")
print(ph2simon(0.1, 0.3, 0.05, 0.2)$out)

# ph2simon()$out rows for (0.1,0.3,0.05,0.2): row 1 = Minimax (n=25), row 5 = Optimal (min EN, n=29),
# row 3 = an Admissible design (1/11, 5/27). (Rows 4 and 2... include dominated designs.)
run("Minimax",    0.1, 0.3, 0.05, 0.2, 1, c(0, 1, 2, 5, 6, 10, 25))
run("Optimal",    0.1, 0.3, 0.05, 0.2, 5, c(0, 1, 2, 5, 6, 7, 29))
run("Admissible", 0.1, 0.3, 0.05, 0.2, 3, c(1, 5, 6))

cat("\n-- CI level vs design alpha (Optimal 1/10,5/29; x=6) --\n")
r1<-1;n1<-10;n<-29
L <- function(t,a) uniroot(function(p) tailp(t,r1,n1,n,p)-a, c(1e-9,1-1e-9), tol=1e-14)$root
cat(sprintf("p-value=%.6f; L(a=.025)=%.6f; L(a=.05)=%.6f; p0=0.1\n", pval(6,r1,n1,n,.1), L(6,.025), L(6,.05)))

cat("\n-- Deviation example: planned 1/10, 5/29, p0=0.1; actual n1*=10, N*=27 (n2*=17) or N*=31 (n2*=21), planned r1 applied --\n")
for (Ns in c(27, 29, 31)) for (x in c(5, 6)) {
  cat(sprintf("N*=%d x=%d  p=%.6f  UMVUE(design 1/10,N*)=%.6f  CI95=[%.6f,%.6f]\n",
    Ns, x, pval(x,1,10,Ns,.1), umvue(x,1,10,Ns), ci(x,1,10,Ns)[1], ci(x,1,10,Ns)[2]))
}
cat("\n-- Same observed data, boundary recomputed vs planned: P0(reject) of (1/10, r, N*) --\n")
for (Ns in c(27, 31)) for (rr in 4:6) cat(sprintf("N*=%d r=%d alpha_actual=%.6f\n", Ns, rr, oc(1,10,rr,Ns,.1)))
