# Compare each aggregate curve to direct integration over covariate profiles.
curve_checks <- function(core) {
  tests <- list()
  for (key in c("behavior","gay","behavior_het")) {
   obj <- core$fits[[key]]
   t <- target(obj)
   r <- obj$row$estimate
   m <- sum(t$w*t$circumcised)
   q <- m/(m+r*(1-m))
   minshare <- sum(t$w*(t$circumcised-t$intact)/(1-t$intact))
   stopifnot(abs(minshare-(m-q)/(1-q))<1e-10)
   for (f in c(.01,.015,.025,.05,.1)) {
     maxx <- min(1,q+(m-q)/f)
     for (x in seq(q,maxx,length.out=61)) {
        y <- (m-f*x)/(1-f)
        A <- (x/(1-x))/(q/(1-q))
        E <- (y/(1-y))/(q/(1-q))
        pa <- plogis(qlogis(t$intact)+log(A))
        pe <- plogis(qlogis(t$intact)+log(E))
        share <- if (abs(x-m)<1e-9) rep(f,nrow(t)) else (t$circumcised-pe)/(pa-pe)
        frac <- sum(t$w*share*(pa-t$intact))/sum(t$w*(t$circumcised-t$intact))
        err <- max(abs(c(sum(t$w*share)-f,weighted.mean(pa,t$w*share)-x,weighted.mean(pe,t$w*(1-share))-y,
           frac-f*(x-q)/(m-q),share*pa+(1-share)*pe-t$circumcised)))
        stopifnot(err<1e-8,min(share)>-1e-8,max(share)<1+1e-8)
     }
     tests[[length(tests)+1]] <- data.frame(key=key,assumed_adult_share=f,minimum_share=minshare,
        before18_only_OR=(m-f*q)/(1-f-m+f*q)*(1-q)/q,
        adult_only_feasible=f>=minshare,adult_only_required=if(f>=minshare) maxx else NA_real_,
        adult_only_matched_intact=if(f>=minshare) weighted.mean(t$intact,t$w*share) else NA_real_,
        adult_only_OR=if(f>=minshare) A else NA_real_)
   }
  }
  s <- do.call(rbind,tests)
  stopifnot(nrow(s)==15)
  s
}
