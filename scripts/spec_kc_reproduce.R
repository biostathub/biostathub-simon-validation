# Reproduce the worked examples printed in Koyama & Chen (2008), Stat Med 27:3145-3154.
suppressMessages(library(clinfun))
cat("== Section 3.4: design n1=10,R1=2 (r1=1), nt=29,Rt=6 (r=5); x1=2, xt=6; p0=.1 ==\n")
r1<-1;n1<-10;n<-29;p0<-.1
tailp <- function(t,r1,n1,n,p){ n2<-n-n1; if(t<=r1) return(1-pbinom(t-1,n1,p)); g<-(r1+1):n1; sum(dbinom(g,n1,p)*(1-pbinom(t-g-1,n2,p))) }
cat("pp (eq.4) =", round(tailp(6,r1,n1,n,p0),4), " paper .047\n")
# conventional p (eq.3): single-stage binomial P(Xt>=6 | n=29)
cat("pc (eq.3) =", round(1-pbinom(5,29,p0),4), " paper .064\n")
Lf<-function(t,a) uniroot(function(p) tailp(t,r1,n1,n,p)-a,c(1e-9,1-1e-9),tol=1e-13)$root
Uconv<-uniroot(function(p) tailp(6,r1,n1,n,p)-.95,c(1e-9,1-1e-9),tol=1e-13)$root
Uexact<-uniroot(function(p) tailp(7,r1,n1,n,p)-.95,c(1e-9,1-1e-9),tol=1e-13)$root
cat(sprintf("90%% CI, paper rule 'P in [.05,.95]': (%.3f, %.3f)  paper (.102, .401)\n", Lf(6,.05), Uconv))
cat(sprintf("90%% CI, exact upper limit (T>t)     : (%.3f, %.3f)\n", Lf(6,.05), Uexact))
cat("MLE =", round(6/29,3), " paper .207\n")

cat("\n== Section 4.2: design n1=19,R1=7,nt=39,Rt=17, n2=20; x1=7; n2'=23; p0=.3 ==\n")
n1<-19;R1<-7;Rt<-17;n2<-20;p0<-.3
A <- function(x1,pi) ifelse(x1>=Rt, 1, 1-pbinom(Rt-x1-1,n2,pi))
cat("A(7,.3) =", round(A(7,.3),4), " paper .0480 ;  A(10,.3) =", round(A(10,.3),4), " paper .3920\n")
x2s<-0:23; cp<-1-pbinom(x2s-1,23,p0)
cat("cp(7,x2,23,.3) by x2:\n"); print(round(cbind(x2=x2s,cp=cp)[8:16,],4))

x1o<-7; x2o<-10; n2p<-23
cpo <- 1-pbinom(x2o-1,n2p,p0)
pistar <- function(cpv) uniroot(function(s) A(x1o,s)-cpv, c(1e-9,1-1e-9), tol=1e-13)$root
ps <- pistar(cpo)
pv7 <- function(pi0, cpv) { s<-pistar(cpv); sum(dbinom(R1:n1,n1,pi0)*A(R1:n1,s)) }
cat(sprintf("cp=%.4f (paper .1201); pi*=%.4f (paper .3491); p (eq.7)=%.4f (paper .0828)\n", cpo, ps, pv7(p0,cpo)))
# Inversion: for each pi, conditional p-value of the observed path at pi, mapped through pi*, then eq.7 at pi
pfun <- function(pi) pv7(pi, 1-pbinom(x2o-1,n2p,pi))
g <- seq(0.01,0.99,by=0.0005); pg <- sapply(g,pfun)
cat("p(pi) monotone increasing:", all(diff(pg) >= -1e-12), "\n")
lo <- uniroot(function(p) pfun(p)-.05, c(.05,.6), tol=1e-12)$root
up <- uniroot(function(p) pfun(p)-.95, c(.05,.9), tol=1e-12)$root
md <- uniroot(function(p) pfun(p)-.50, c(.05,.9), tol=1e-12)$root
cat(sprintf("90%% CI (p in [.05,.95]) = (%.3f, %.3f) paper (.282, .546); p=.5 at pi=%.3f paper .405\n", lo, up, md))
