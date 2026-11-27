# Coverage / unbiasedness checks for the Optimal design 1/10, 5/29 (p0 = 0.1)
source_lines <- readLines("scripts/spec_worked_examples.R")
eval(parse(text = source_lines[1:grep("^cat[(]R.version", source_lines)[1]-1]))
r1<-1;n1<-10;r<-5;n<-29;n2<-n-n1
# outcome probabilities under p, unified index t: 0..r1 stoppers, r1+1..n completers
prob <- function(p) { pr <- numeric(n+1)
  for (t in 0:r1) pr[t+1] <- dbinom(t,n1,p)
  for (x1 in (r1+1):n1) for (x2 in 0:n2) pr[x1+x2+1] <- pr[x1+x2+1] + dbinom(x1,n1,p)*dbinom(x2,n2,p)
  pr }
ts <- 0:n
cis <- t(sapply(ts, function(t) c(ci(t,r1,n1,n)[1:2], ci(t,r1,n1,n,strict_upper=FALSE)[2])))  # L, U exact, U clinfun-conv
cis[1,3] <- cis[1,2]   # clinfun returns NA at t=0; substitute exact U so the comparison is not dominated by that artifact
um  <- sapply(ts, function(t) umvue(t,r1,n1,n))
ps  <- seq(0.02, 0.98, by = 0.01)
cov <- t(sapply(ps, function(p) { pr<-prob(p)
  c(both_exact = sum(pr[cis[,1]<=p & p<=cis[,2]]),
    both_conv  = sum(pr[cis[,1]<=p & p<=cis[,3]]),
    upper_exact= sum(pr[p<=cis[,2]]), upper_conv = sum(pr[p<=cis[,3]]),
    lower      = sum(pr[cis[,1]<=p]), bias_umvue = sum(pr*um)-p) }))
cat("min coverage over p in [0.02,0.98]  (nominal two-sided 0.95, each tail >= 0.975)\n")
print(round(apply(cov,2,min),5))
cat("max |bias| of UMVUE:", format(max(abs(cov[,"bias_umvue"])), digits=3), "\n")
