# Run in the results bundle after setwd() to its root. The table uses GRCh37 ALT as effect allele.
# If installed packages are unavailable, exact tagged public source functions may be used.
if (file.exists("work/mr.R")) {
  source("work/mr.R")
  source("work/mr_mode.R")
  source("work/add_rsq.R")
} else {
  stopifnot(as.character(packageVersion("TwoSampleMR")) == "0.6.22")
  library(TwoSampleMR)
  mr_mode <- getFromNamespace("mr_mode","TwoSampleMR")
}
save_table <- function(d, filename) write.table(d, file.path("results",filename),sep="\t",row.names=FALSE,quote=FALSE,na="")
dat <- read.delim("results/instruments.tsv",check.names=FALSE)
params <- default_parameters()
params$nboot <- 10000
seed <- 20261127L
run_one <- function(fn, d) fn(d$beta.exposure,d$beta.outcome,d$se.exposure,d$se.outcome,params)
mr_result <- function(label, b, se, p, n, df=Inf) {
  cval <- if(is.finite(df)) qt(.975,df) else qnorm(.975)
  data.frame(method=label,n=n,beta=b,se=se,OR=exp(b),lower95=exp(b-cval*se),upper95=exp(b+cval*se),
    P=p,distribution=if(is.finite(df)) paste0("t(",df,")") else "normal",
    normal_lower95=exp(b-1.96*se),normal_upper95=exp(b+1.96*se))
}
n <- nrow(dat)
ivw <- run_one(mr_ivw, dat)
egger <- run_one(mr_egger_regression, dat)
set.seed(seed)
med <- run_one(mr_weighted_median,dat)
set.seed(seed)
mode <- mr_mode(dat,params)
rows <- rbind(mr_result("IVW",ivw$b,ivw$se,ivw$pval,n),
              mr_result("Weighted median",med$b,med$se,med$pval,n),
              mr_result("MR-Egger",egger$b,egger$se,egger$pval,n,n-2))
for (name in c("Simple mode","Weighted mode")) {
  row <- subset(mode,method==name)
  rows <- rbind(rows,mr_result(name,row$b,row$se,row$pval,n,n-1))
}
save_table(rows,"MR_methods.tsv")
het <- rbind(data.frame(method="IVW",Q=ivw$Q,df=ivw$Q_df,P=ivw$Q_pval),
             data.frame(method="MR-Egger",Q=egger$Q,df=egger$Q_df,P=egger$Q_pval))
save_table(het,"heterogeneity.tsv")
save_table(data.frame(intercept=egger$b_i,se=egger$se_i,df=n-2,lower95=egger$b_i-qt(.975,n-2)*egger$se_i,
                      upper95=egger$b_i+qt(.975,n-2)*egger$se_i,P=egger$pval_i),"Egger_intercept.tsv")
set_effect <- function(label,d) {
    v <- run_one(mr_ivw,d)
    mr_result(label,v$b,v$se,v$pval,nrow(d))
}
write_ivw_list <- function(labels,sets) do.call(rbind,Map(set_effect,labels,sets))
save_table(write_ivw_list(dat$SNP,lapply(seq_len(n),function(i) dat[-i,])),"leave_one_out.tsv")
ratio <- dat$beta.outcome/dat$beta.exposure
se <- dat$se.outcome/abs(dat$beta.exposure)
save_table(mr_result(dat$SNP,ratio,se,2*pnorm(-abs(ratio/se)),1),"Wald_ratios.tsv")
# Count correlations from PLINK oriented to the GRCh37 alternative allele. Ignore chance interchromosomal LD.
R <- as.matrix(read.delim("results/LD_correlation_ALT.tsv",row.names=1,check.names=FALSE))
altR <- R[dat$SNP,dat$SNP]
altR[outer(dat$chr,dat$chr,"!=")] <- 0
Sigma <- diag(dat$se.outcome) %*% altR %*% diag(dat$se.outcome)
x <- dat$beta.exposure
y <- dat$beta.outcome
den <- drop(crossprod(x,solve(Sigma,x)))
b <- drop(crossprod(x,solve(Sigma,y)))/den
q <- drop(crossprod(y-b*x,solve(Sigma,y-b*x)))
se <- sqrt(max(1,q/(n-1))/den)
save_table(rbind(set_effect("cis only",subset(dat,locus=="cis")),
                 mr_result("Generalized IVW with European within-chromosome LD",b,se,2*pnorm(-abs(b/se)),n)),
           "sensitivity_IVW.tsv")
# Fisher z comparison of correlations between independent samples. Dataset overlap is unquantified.
rx <- get_r_from_bsen(dat$beta.exposure,dat$se.exposure,dat$n.exposure)
steiger_p <- function(r1,r2,n1,n2) {
    2*pnorm(-abs(atanh(abs(r1))-atanh(abs(r2)))/sqrt(1/(n1-3)+1/(n2-3)))
}
stest <- function(k) {
    ry <- get_r_from_lor(dat$beta.outcome,dat$eaf.outcome,6968,20464,k)
    data.frame(SNP=dat$SNP,prevalence=k,R2_exposure=rx^2,R2_UC=ry^2,
               direction_support=abs(rx)>abs(ry),P=steiger_p(rx,ry,dat$n.exposure,27432))
}
srows <- do.call(rbind,lapply(c(.001,.001986,.005),stest))
save_table(srows,"Steiger_per_SNP.tsv")
sset <- do.call(rbind,lapply(split(srows,srows$prevalence),function(d){
  r1<-sqrt(sum(d$R2_exposure));r2<-sqrt(sum(d$R2_UC))
  data.frame(prevalence=d$prevalence[1],n=n,R2_exposure=r1^2,R2_UC=r2^2,
    direction_support=r1>r2,P=steiger_p(r1,r2,mean(dat$n.exposure),27432))
}))
save_table(sset,"Steiger_overall.tsv")
print(rows); print(het);print(sset)
