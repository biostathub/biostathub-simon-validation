# (1) UMVUE computed with the ACTUAL stage-2 size is unbiased for every p when n2' is fixed (non-informative)
# (2) Where do Option P / Option E lose coverage? (90% two-sided, a=.05) for Optimal 1/10,5/29
src <- readLines("scripts/spec_worked_examples.R"); eval(parse(text = src[1:(grep("^cat[(]R.version", src)[1]-1)]))
r1<-1;n1<-10
prob <- function(p,n){ n2<-n-n1; pr<-numeric(n+1)
  for (t in 0:r1) pr[t+1] <- dbinom(t,n1,p)
  for (x1 in (r1+1):n1) for (x2 in 0:n2) pr[x1+x2+1] <- pr[x1+x2+1] + dbinom(x1,n1,p)*dbinom(x2,n2,p); pr }
ps <- seq(0.01,0.99,by=0.01)
cat("(1) max |bias| of UMVUE(r1=1,n1=10,n=n1+n2') over p, by n2':\n")
for (n2p in c(1,5,17,19,21,24,40)) { n<-n1+n2p; um<-sapply(0:n,function(t) umvue(t,r1,n1,n))
  cat(sprintf("  n2'=%2d  %.2e\n", n2p, max(sapply(ps,function(p) abs(sum(prob(p,n)*um)-p))))) }
cat("\n(2) coverage, 90% two-sided, design (1,10,5,29)\n")
n<-29; ts<-0:n; a<-.05
L<-sapply(ts,function(t) ci(t,r1,n1,n,a)[1]); UE<-sapply(ts,function(t) ci(t,r1,n1,n,a)[2]); UP<-sapply(ts,function(t) ci(t,r1,n1,n,a,FALSE)[2]); UP[1]<-UE[1]
cov <- function(p,U){pr<-prob(p,n); sum(pr[L<=p & p<=U])}
for (p in c(0.1,0.3)) cat(sprintf("  at p=%.1f: Option E %.4f  Option P %.4f\n", p, cov(p,UE), cov(p,UP)))
cE<-sapply(ps,cov,U=UE); cP<-sapply(ps,cov,U=UP)
cat(sprintf("  min over p in [.01,.99]: Option E %.4f (at p=%.2f)  Option P %.4f (at p=%.2f)\n", min(cE), ps[which.min(cE)], min(cP), ps[which.min(cP)]))
cat(sprintf("  mean over p in [.05,.50]: Option E %.4f  Option P %.4f\n", mean(cE[ps>=.05&ps<=.5]), mean(cP[ps>=.05&ps<=.5])))
cat(sprintf("  share of p in [.05,.50] with coverage < 0.90: Option E %.2f  Option P %.2f\n", mean(cE[ps>=.05&ps<=.5]<.9), mean(cP[ps>=.05&ps<=.5]<.9)))
