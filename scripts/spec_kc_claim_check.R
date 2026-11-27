# Check: KC section 4.1/4.2 claim  "reject (cp <= A(x1,p0))  <=>  p-value (7) <= actual type I error of the planned design"
src <- readLines("scripts/spec_kc_deviation.R"); eval(parse(text = src[1:(grep("^show <-", src)[1]-1)]))
chk <- function(n1,r1,r,n,p0, n2ps) {
  Rt <- r+1; n2 <- n-n1; R1 <- r1+1
  A <- function(x, pi) ifelse(x >= Rt, 1, 1-pbinom(Rt-x-1, n2, pi))
  a_act <- sum(dbinom(R1:n1, n1, p0) * A(R1:n1, p0))
  tot <- 0; bad <- 0; mind <- Inf
  for (n2p in n2ps) for (x1 in R1:min(n1, r)) for (x2 in 0:n2p) {
    o <- kcB(x1, x2, n2p, n1, r1, r, n, p0)
    tot <- tot+1; if (o$reject != (o$p <= a_act + 1e-10)) { bad <- bad+1; if (bad <= 3) cat("  MISMATCH", x1, x2, n2p, o$p, a_act, o$reject, "\n") }
  }
  cat(sprintf("design (%d,%d,%d,%d) p0=%.2f alpha_actual=%.6f: %d paths checked, %d mismatches\n", n1,r1,r,n,p0,a_act,tot,bad))
}
chk(10,1,5,29,.1, c(10,17,21,25))
chk(19,6,16,39,.3, c(15,23,26))
chk(15,1,5,25,.1, c(8,10,13))
