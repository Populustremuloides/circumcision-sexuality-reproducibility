# Aggregate regression checks only. References are never used as model inputs.
est <- read.csv("results/estimates.csv")
stopifnot(identical(est$key,c(questions,"identity_contrast")),
          all(est$n==c(12973,11602,11431,11365,11157,407,11564,11602)),
          max(abs(est$estimate-c(1.472262,1.262906,1.726240,.837434,1.782572,1.265461,1.169332,2.061343)))<2e-6,
          abs(est$estimate[3]/est$estimate[4]-est$estimate[8])<1e-7,
          all(round(est$holm_eight[c(1,3,5)],3)==c(.018,.083,.044)),
          all(round(est$holm_family[c(1,3,5)],3)==c(.009,.042,.019)))
g <- subset(read.csv("results/probabilities.csv"),quantity=="gap")
stopifnot(all(round(100*g$estimate,2)==c(1.85,1.04,1.16)),
  all(round(100*g$lower,2)==c(.79,.42,.35)),all(round(100*g$upper,2)==c(2.92,1.65,1.97)))
p <- read.csv("results/practices.csv")
h <- read.csv("results/partner_tests.csv")
stopifnot(nrow(p)==8,all(p$p_holm_all_eight>.05),nrow(h)==10,
          sum(h$status=="not_estimable")==2,all(h$n[h$test==3]==c(5821,4527)))
jk <- read.csv("results/python_checks.csv")
stopifnot(nrow(jk)==7,all(abs(jk$jackknife_se/jk$se-1)<.04),
          sum(jk$limiting_fits)==1,jk$limiting_fits[jk$key=="gay"]==1,
          max(abs(h$estimate[h$test==3]-c(1.332335,1.443582)))<1e-6,
          all(round(p$p_holm_all_eight,3)==c(.106,.194,.064,.106,.551,.551,.194,.473)))
