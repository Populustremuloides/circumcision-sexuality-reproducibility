descriptive <- function(full,core) {
  cc <- core$fits$behavior$domain
  v <- cc$variables
  describe <- function(code) {
    g <- if(code=="all") v else v[v$circ==as.integer(code),]
    w <- g$wt/sum(g$wt)
    age <- 40+10*g$age10
    avg <- sum(w*age)
    out <- data.frame(group=code,variable="age",category="years",n=nrow(g),value=avg,sd=sqrt(sum(w*(age-avg)^2)))
    for (nm in c("race","educ","born_elsewhere","year")) for(k in sort(unique(as.numeric(g[[nm]])))) {
      ix <- as.numeric(g[[nm]])==k
      out <- rbind(out,data.frame(group=code,variable=nm,category=as.character(k),
         n=sum(ix),value=100*sum(w[ix]),sd=NA_real_))
    }
    out
  }
  dem <- do.call(rbind,lapply(c("all","0","1"),describe))
  rhs <- c("circ","circ + age10 + I(age10^2) + cycle",
           "circ + age10 + I(age10^2) + cycle + race + educ",adjustment)
  seqfit <- do.call(rbind,lapply(rhs,function(term){
    fit <- svyglm(as.formula(paste("behavior ~",term)),cc,family=quasibinomial(),
                  control=glm.control(epsilon=1e-12))
    estimate(fit,"circ",term,cc)
  }))
  raw <- subset(full,eligible & !is.na(circ) & !is.na(behavior))
  means <- svyby(~behavior,~circ,raw,svymean,covmat=TRUE)
  diff <- svycontrast(means,c(-1,1))
  ci <- confint(diff,df=degf(raw))
  unadjusted <- data.frame(n=nrow(raw$variables),gap=coef(diff)[1],lower=ci[1],upper=ci[2])
  list(demographics=dem,sequence=seqfit,unadjusted=unadjusted)
}
