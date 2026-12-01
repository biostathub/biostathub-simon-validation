# Compares two candidate orderings against Simon's own decision rule (reject iff total > r)
# over every design in reference/frontier-results.csv (clinfun::ph2simon, 300 parameter sets).
# A: total-count ordering (stoppers < completers; completers by total X)   [spec default]
# B: lexicographic stage-wise ordering (x1 first, then x2)
d <- read.csv("reference/frontier-results.csv"); tc <- read.csv("clinfun/test-cases.csv")
d <- merge(d, tc[, c("case_id","p0","alpha")], by = "case_id")
nA <- 0; badA <- 0; nB <- 0; badB <- 0; ex <- NULL; badDesigns <- 0
for (i in seq_len(nrow(d))) {
  r1<-d$r1[i]; n1<-d$n1[i]; r<-d$r[i]; n<-d$n[i]; p0<-d$p0[i]; al<-d$alpha[i]; n2<-n-n1
  g <- (r1+1):n1
  # A: one p-value per total x
  xs <- (r1+1):n
  pA <- sapply(xs, function(x) sum(dbinom(g,n1,p0)*(1-pbinom(x-g-1,n2,p0))))
  nA <- nA + length(xs); bad <- ((pA <= al) != (xs > r)); badA <- badA + sum(bad); badDesigns <- badDesigns + any(bad)
  # B: matrix over (x1, x2)
  gt <- sapply(g, function(x1) 1 - pbinom(x1, n1, p0))                  # P(X1 > x1)
  ge2 <- sapply(0:n2, function(x2) 1 - pbinom(x2-1, n2, p0))            # P(X2 >= x2)
  pB <- outer(seq_along(g), 0:n2, function(a, x2) gt[a] + dbinom(g[a], n1, p0) * ge2[x2+1])
  rej <- outer(g, 0:n2, "+") > r
  badm <- (pB <= al) != rej
  nB <- nB + length(rej); badB <- badB + sum(badm)
  if (is.null(ex) && any(badm)) { w <- which(badm, arr.ind=TRUE)[1,]
    ex <- sprintf("%s %s r1/n1=%d/%d r/n=%d/%d x1=%d x2=%d simon_reject=%s pB=%.4f p0=%g alpha=%g",
      d$case_id[i], d$design_type[i], r1,n1,r,n, g[w[1]], w[2]-1, rej[w[1],w[2]], pB[w[1],w[2]], p0, al) }
}
cat("designs:", nrow(d), "\n")
cat("A total-count : outcomes", nA, " decisions disagreeing with Simon rule:", badA, " (designs affected:", badDesigns, ")\n")
cat("B lexicographic: outcomes", nB, " decisions disagreeing with Simon rule:", badB, "\n")
if (!is.null(ex)) cat("first B disagreement:", ex, "\n")
