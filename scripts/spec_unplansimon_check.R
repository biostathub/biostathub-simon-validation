# Cross-check of UnplanSimon::SimonAnalysis against the spec functions (spec_worked_examples.R 1-39)
# Usage: Rscript scripts/spec_unplansimon_check.R <path-to-myfun.R> <UnplanSimon lib dir>
a <- commandArgs(TRUE); source(a[1]); .libPaths(c(a[2], .libPaths())); library(UnplanSimon)
chk <- function(r1,n1,r,n,p0) {
  skipped<-0; n2 <- n-n1; mxU<-0; mxP<-0; cnt<-0; ciP<-0; ciE<-0; tot<-0
  for (t in 0:n) { if (t<=r1) {m<-1;s<-t} else {m<-2;s<-t}
    if (m==2 && s<=r1) next
    res <- tryCatch(SimonAnalysis(m,s,n1,n2,r1,r,0.1,c(0.05,0.95),"Jung",p0), error=function(e) NULL); if (is.null(res)) {skipped<-skipped+1; next}
    mxU <- max(mxU, abs(res[[1]]-umvue(t,r1,n1,n)))
    mxP <- max(mxP, abs(res[[4]]-pval(t,r1,n1,n,p0)))
    cP <- ci(t,r1,n1,n,0.05,FALSE); cE <- ci(t,r1,n1,n,0.05,TRUE)
    dP <- max(abs(res[[2]]-cP[1]),abs(res[[3]]-cP[2])); dE <- max(abs(res[[2]]-cE[1]),abs(res[[3]]-cE[2]))
    ciP <- max(ciP, dP); ciE <- max(ciE, dE); tot<-tot+1; if (dP<1.5e-3) cnt<-cnt+1 }
  cat(sprintf("[%d outcomes errored in UnplanSimon] ",skipped)); cat(sprintf("design %d/%d,%d/%d p0=%.2f: max|UMVUE diff|=%.1e (round 3dp)  max|p diff|=%.1e  Jung-CI(90%%) max diff vs OptionP=%.1e vs OptionE=%.1e ; matches OptionP in %d/%d\n",r1,n1,r,n,p0,mxU,mxP,ciP,ciE,cnt,tot))
}
chk(1,10,5,29,0.1); chk(6,19,16,39,0.3); chk(3,19,10,29,0.2)
cat("\nDeviation cases (actual n2 passed): UnplanSimon vs spec KC method (Framework B)\n")
for (z in list(c(3,10,1,5,17,5,0.1),c(3,10,1,5,17,6,0.1),c(3,10,1,5,21,6,0.1),c(3,10,1,5,21,7,0.1))) {
 res <- tryCatch(SimonAnalysis(2,z[6],10,z[5],1,5,0.1,c(0.05,0.95),"Jung",0.1),error=function(e) NA); cat("n2*=",z[5]," s=",z[6]," -> ",unlist(res),"\n") }
