# Joint influence functions of the two standardized probabilities and log OR.
# The distribution of the target group is estimated from the same survey.
linearize <- function(obj) {
  design <- obj$domain
  v <- design$variables
  fit <- obj$fit
  X <- model.matrix(fit)
  p <- as.numeric(fitted(fit))
  y <- as.numeric(fit$y)
  w <- v$wt/sum(v$wt)
  u <- w*v$circ/sum(w*v$circ)
  stopifnot(all(X[,"circ"]==v$circ), all(X[,"age10"]==v$age10),
            max(abs(w-weights(design)/sum(weights(design))))<1e-12)
  info <- crossprod(X,X*(w*p*(1-p)))
  D <- (X*(w*(y-p))) %*% solve(info)
  margin <- function(j) {
    M <- X
    M[,"circ"] <- j
    pj <- plogis(drop(M %*% coef(fit)))
    mu <- sum(u*pj)
    grad <- colSums(M*(u*pj*(1-pj)))
    list(estimate=mu, influence=u*(pj-mu)+drop(D %*% grad))
  }
  a <- margin(0)
  b <- margin(1)
  theta <- c(intact=a$estimate, circumcised=b$estimate, logOR=coef(fit)[["circ"]])
  IF <- cbind(intact=a$influence,circumcised=b$influence,logOR=D[,"circ"])
  V <- svyrecvar(IF,design$cluster,design$strata,design$fpc)
  # The indicator in the logistic model calibrates the fitted treated mean
  # to the observed survey mean in the same domain. Their SEs should agree.
  direct <- svymean(as.formula(paste0("~",all.vars(formula(fit))[1])), design[v$circ==1,])
  stopifnot(max(abs(colSums(IF)))<1e-8, abs(b$estimate-coef(direct))<1e-9,
            abs(sqrt(V[2,2])-SE(direct))<1e-8,
            abs(sqrt(V[3,3])-SE(fit)[["circ"]])<1e-6, min(eigen(V,symmetric=TRUE)$values)>0)
  # Check coefficient and target-distribution contributions by perturbing the
  # weights of three actual survey clusters and refitting at each perturbation.
  cluster <- as.character(design$cluster[,1])
  for (g in head(unique(cluster),3)) {
    h <- 1e-4
    keep <- as.numeric(cluster==g)
    refit <- function(e) {
      ww <- w*(1+keep*e)
      uu <- ww*v$circ/sum(ww*v$circ)
      cf <- glm.fit(X,y,weights=ww/mean(ww),family=quasibinomial(),
                    start=coef(fit),control=glm.control(epsilon=1e-13))$coefficients
      pred <- function(j) sum(uu*plogis(drop(X%*%cf)+(j-v$circ)*cf[["circ"]]))
      c(pred(0),pred(1),cf[["circ"]])
    }
    stopifnot(max(abs((refit(h)-refit(-h))/(2*h)-colSums(IF*keep)))<1e-6)
  }
  list(theta=theta,V=V,df=obj$row$df)
}

intervals <- function(j, transform, log_cols=character()) {
  x <- j$theta
  est <- transform(unname(x))
  f <- function(z) {
    out <- transform(unname(z))
    if(length(log_cols)) out[log_cols] <- log(out[log_cols])
    out
  }
  deriv <- function(h) do.call(cbind,lapply(seq_along(x), function(i) {
    step <- diag(length(x))[,i]*h
    (f(x+step)-f(x-step))/(2*h)
  }))
  G <- deriv(1e-6)
  stopifnot(max(abs(G-deriv(5e-7))/(1+abs(G)))<1e-6)
  se <- sqrt(diag(G%*%j$V%*%t(G)))
  b <- f(x)
  ci <- cbind(b-qt(.975,j$df)*se,b+qt(.975,j$df)*se)
  if (length(log_cols)) ci[log_cols,] <- exp(ci[log_cols,,drop=FALSE])
  data.frame(quantity=names(est),estimate=est,lower=ci[,1],upper=ci[,2],
             se=se,se_scale=ifelse(names(est)%in%log_cols,"log","natural"),
             df=j$df,row.names=NULL)
}

standardized <- function(x) {
  a <- x[1]; m <- x[2]; delta <- m-a
  q0 <- .10; q1 <- .50
  d <- delta/(q1-q0)
  c(intact=a,circumcised=m,gap=delta,absent=a-q0*d,present=a+(1-q0)*d,
    required_difference=d,minimum_adult_share=m*(1-exp(-x[3])))
}

# In either endpoint scenario the other component has conditional OR = 1.
# Only evaluate the adult solution when the point estimate is feasible.
timing <- function(x,s,feasible) {
  a <- x[1]; m <- x[2]; r <- exp(x[3])
  k <- m*(1-1/r)
  before <- 1+(r-1)*(1-k)/(1-s-k)
  if(!feasible) return(c(before18_only_OR=before))
  v <- (m-k)/(1-k)
  adult <- v+(m-v)/s
  c(before18_only_OR=before,adult_only_required=adult,
    adult_only_matched_intact=adult-(m-a)/s)
}

interval_tables <- function(full,identity,ref,times) {
  keys <- c("behavior","behavior_het","gay")
  summaries <- covs <- endpoints <- list()
  for (key in keys) {
    obj <- model_fit(if(key=="behavior") full else identity,key)
    j <- linearize(obj)
    V <- as.data.frame(as.table(j$V))
    names(V) <- c("row","column","covariance")
    covs[[key]] <- data.frame(key=key,V)
    tab <- intervals(j,standardized)
    vals <- setNames(tab$estimate,tab$quantity)
    chk <- ref[ref$key==key,]
    fields <- intersect(names(chk),names(vals))
    stopifnot(nrow(chk)==1, length(fields)==6,
              max(abs(vals[fields]-unlist(chk[fields])))<1e-7,
              max(abs(tab[6,c("lower","upper")]-tab[3,c("lower","upper")]/.40))<1e-8)
    summaries[[key]] <- data.frame(key=key,model_n=obj$row$n,target_n=sum(obj$domain$variables$circ),tab)
    for(s in c(.01,.015,.025,.05,.10)) {
      k <- vals[["minimum_adult_share"]]
      feasible <- s>k
      out <- intervals(j,function(x)timing(x,s,feasible),"before18_only_OR")
      tr <- times[times$key==key & times$assumed_adult_share==s,]
      stopifnot(nrow(tr)==1,abs(tr$minimum_share-k)<1e-7,tr$adult_only_feasible==feasible,
                max(abs(out$estimate-unlist(tr[out$quantity])))<1e-7)
      if(feasible) {
        stopifnot(abs(s*(out$estimate[2]-out$estimate[3])-vals["gap"])<1e-10)
      }
      out$limits_outside_unit_interval <- out$quantity!="before18_only_OR" & (out$lower<0 | out$upper>1)
      endpoints[[length(endpoints)+1]] <- data.frame(key=key,adult_share=s,
                                           adult_only_feasible=feasible,out)
    }
  }
  # The two sensitivity comparisons added in Results.
  domain <- model_fit(full,"behavior")$domain
  fitcheck <- function(design,formula,key) {
    fit <- svyglm(formula,design=design,family=quasibinomial(),
                  control=glm.control(epsilon=1e-12,maxit=100))
    estimate(fit,"circ",key,design)
  }
  US <- subset(domain,born_elsewhere==0)
  inc <- subset(domain,!is.na(income))
  form <- as.formula(paste("behavior ~",adjustment))
  sens <- rbind(fitcheck(US,update(form,.~.-born_elsewhere),"US_born"),
                fitcheck(inc,form,"income_available"),
                fitcheck(inc,update(form,.~.+income),"income_adjusted"))
  dir.create("results",showWarnings=FALSE)
  save_table <- function(name,tab) write.csv(tab,file.path("results",paste0(name,".csv")),row.names=FALSE)
  save_table("probabilities",do.call(rbind,summaries))
  save_table("joint_covariance",do.call(rbind,covs))
  save_table("timing_intervals",do.call(rbind,endpoints))
  save_table("sensitivity_checks",sens)
  # Owings & Kozak (1998), Table 11, ICD-9-CM 64.0, 1996 national counts.
  # Use the entire 15-44 or 45-64 band each year with an age compatible
  # with circumcision from age 18 and interview age of about 20-59.
  # Include the interview year. Allow age 60 for calendar-year rounding.
  years <- function(lo,hi) sum(sapply(0:60,function(lag)
    max(lo,18,20-lag) <= min(hi,60-lag)))
  stock <- 15000*years(15,44)+13000*years(45,64)
  stopifnot(stock==853000)
  target <- subset(domain$variables,circ==1)
  # Undo the nine-cycle divisor to reproduce the original extrapolation.
  # Early-cycle contributions use twice the four-year examination weights.
  sizes <- with(target,tapply(9*wt,year,sum))
  save_table("historical_illustration",data.frame(year=names(sizes),procedures=stock,
              population=as.numeric(sizes),share=stock/as.numeric(sizes)))
  message("Checked three joint covariance matrices and 15 timing scenarios.")
}
