# Figure 3. Size and power for the regular null and six local alternatives.
Sys.setenv(OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, MKL_NUM_THREADS=1,
           VECLIB_MAXIMUM_THREADS=1, ARROW_NUM_THREADS=1)
a <- commandArgs(TRUE)
opt <- function(k,d){i<-match(k,a);if(is.na(i)) d else a[i+1L]}
out <- opt('--output-dir',''); reps <- as.integer(opt('--reps','100'))
mode <- opt('--mode','regular'); n <- as.integer(opt('--n','2000'))
seed <- as.integer(opt('--seed','2026100813'))
stopifnot(nzchar(out), reps>0, n>4, mode=='regular')
if(file.exists(out))stop('Use a new output directory; existing results are preserved.')
dir.create(out,recursive=TRUE)
suppressPackageStartupMessages(library(PrattIndex))
IF <- getFromNamespace('PrattInfluenceCpp','PrattIndex')
Saddle <- getFromNamespace('.PrattSaddleH','PrattIndex')
Spectrum <- getFromNamespace('.PrattJointSpectrum','PrattIndex')
RNGkind("L'Ecuyer-CMRG","Inversion","Rejection")
levels <- c(.05,.01)
etas <- seq(0, 3, 0.5)
ba <- .5; bb <- if(mode=='regular') .5 else -.5
c0 <- ba+bb; sy2 <- 1+ba^2+bb^2
xi <- rbind(c(1,1,0),c(1,3+2.5*(ba-bb)^2+3.5*c0^2,2*c0*sy2),
            c(0,2*c0*sy2,2*sy2^2))
spec <- Spectrum(c_0=c0,var_y=sy2,xi=xi,n=n,include_ds=TRUE)
q <- if(c0!=0) sqrt(2*sum(spec$alpha^2))/sqrt(sum(spec$nu_sq)) else NA_real_
config <- data.frame(mode,n,eta=etas,beta_a=ba,beta_b=bb,beta_ab=etas/sqrt(n),
                     c0,gamma_ab=c0+3*etas/sqrt(n),reps,seed=seed+seq_along(etas),
                     q_null=q,sd_gamma_null=sqrt(xi[2,2]/n),worker_count=1)
write.csv(config,file.path(out,'config.csv'),row.names=FALSE)
write.csv(xi,file.path(out,'population_xi.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'session_info.txt'))
writeLines(c('Sobel (1982), first-order product Wald test; no estimated covariance term.',
'Joint significance (MaxP): maximum of the two two-sided marginal Wald p-values.',
'Inputs: beta from Y~A+B+AB; delta from Y~AB, where delta=gamma_AB/Var(AB).',
'Var(AB)>0 implies beta*delta=0 iff kappa_AB=0; these inputs are not mediation pathway estimates.',
'Both use ordinary homoskedastic OLS standard errors and standard-normal marginal calibration.',
'No modification of either benchmark formula; correlated estimates and non-mediation DGP are disclosed.',
'Pratt: empirical influence-function SE and reduced-model plug-in saddlepoint.'),file.path(out,'methods.txt'))
Wilson <- function(k,m){z<-qnorm(.975);p<-k/m;d<-1+z*z/m
c((p+z*z/(2*m)-z*sqrt(p*(1-p)/m+z*z/(4*m*m)))/d,
(p+z*z/(2*m)+z*sqrt(p*(1-p)/m+z*z/(4*m*m)))/d)}
rawlist <- list(); checked <- 0L
for(j in seq_along(etas)){
 set.seed(seed+j); eta<-etas[j]; start<-proc.time()[3]
 vals <- matrix(NA_real_,reps,9)
 colnames(vals)<-c('replicate','beta_hat','delta_hat','p_wald','p_saddle','p_js','p_sobel','c0_hat','fallback')
 for(i in seq_len(reps)){
  aa<-rnorm(n,1);bbv<-rnorm(n,1);h<-aa*bbv
  y<-ba*aa+bb*bbv+eta/sqrt(n)*h+rnorm(n)
  fit<-PrattIndex::PrattIndex(y=y,g=aa,e=bbv)
  psi<-IF(y=y,g=aa,e=bbv)
  se<-sqrt(sum(psi[,3]^2))/n
  saddle<-Saddle(y=y,g=aa,e=bbv,results=fit)
  beta<-as.numeric(fit$beta[3]); vb<-fit$var_beta[3,3]
  hc<-h-mean(h);yc<-y-mean(y);delta<-sum(hc*yc)/sum(hc^2)
  vd<-sum((yc-delta*hc)^2)/(n-2)/sum(hc^2)
  p1<-2*pnorm(-abs(beta/sqrt(vb)));p2<-2*pnorm(-abs(delta/sqrt(vd)))
  sobel_se<-sqrt(delta^2*vb+beta^2*vd)
  v<-c(i,beta,delta,2*pnorm(-abs(fit$kappa[3]/se)),saddle$pval,
        max(p1,p2),2*pnorm(-abs(beta*delta/sobel_se)),saddle$c_0,
        as.integer(saddle$method_used=='Gaussian fallback'))
  stopifnot(all(is.finite(v)),all(v[4:7]>=0 & v[4:7]<=1))
  if(i<=3){
   full<-summary(lm(y~aa+bbv+h))$coefficients
   marginal<-summary(lm(y~h))$coefficients
   public<-PrattIndex::PrattTest(y=y,g=aa,e=bbv,method='Both')
   stopifnot(abs(beta-full[4,1])<1e-10,abs(sqrt(vb)-full[4,2])<1e-10,
             abs(delta-marginal[2,1])<1e-10,abs(sqrt(vd)-marginal[2,2])<1e-10,
             abs(v[4]-public$pval[3])<1e-10,abs(v[5]-public$pval_saddle[3])<1e-10)
   checked<-checked+1L
  }
  vals[i,]<-v
  if(i%%1000==0 || i==reps)message(sprintf('%s eta=%.1f %d/%d %.1fs',mode,eta,i,reps,proc.time()[3]-start))
 }
 dat<-as.data.frame(vals);dat$mode<-mode;dat$n<-n;dat$eta<-eta
 rawlist[[j]]<-dat
 write.csv(do.call(rbind,rawlist),file.path(out,'raw.csv'),row.names=FALSE)
}
raw<-do.call(rbind,rawlist); methods<-c('p_wald','p_saddle','p_js','p_sobel')
labels<-c('Pratt-Wald','Pratt operational saddlepoint','Joint significance','Sobel')
rows<-list();diffs<-list()
for(eta in etas)for(alpha in levels){
 d<-raw[raw$eta==eta,]; m<-nrow(d)
 for(j in seq_along(methods)){
  k<-sum(d[[methods[j]]]<=alpha);ci<-Wilson(k,m)
  rows[[length(rows)+1]]<-data.frame(mode,n,eta,alpha,method=labels[j],reps=m,
    rejections=k,rate=k/m,mc_se=sqrt(k/m*(1-k/m)/m),lower=ci[1],upper=ci[2])
 }
 for(j in 1:2)for(k in 3:4){
  v<-as.numeric(d[[methods[j]]]<=alpha)-as.numeric(d[[methods[k]]]<=alpha)
  se<-sd(v)/sqrt(m)
  diffs[[length(diffs)+1]]<-data.frame(mode,n,eta,alpha,method1=labels[j],method2=labels[k],
    difference=mean(v),mc_se=se,lower=mean(v)-qnorm(.975)*se,upper=mean(v)+qnorm(.975)*se)
 }
}
summary<-do.call(rbind,rows)
write.csv(summary,file.path(out,'summary.csv'),row.names=FALSE)
write.csv(do.call(rbind,diffs),file.path(out,'paired_differences.csv'),row.names=FALSE)
writeLines(sprintf('Completed %d paired datasets; zero failures; %d reference implementation checks passed.',nrow(raw),checked),file.path(out,'checks.txt'))
message(sprintf('Completed %s benchmark; %d paired datasets; q_null=%g.',mode,nrow(raw),q))
