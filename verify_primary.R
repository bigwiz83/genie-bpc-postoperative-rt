# Independent Breslow partial likelihood and observed-information check.
# Run from project root. No patient-level input or output leaves the process.
base <- "results"
v <- new.env()
v$write.csv <- v$writeLines <- function(...) invisible(NULL)
sys.source("RT_start_analysis.R",v)
d <- v$complete
x <- model.matrix(~ category+interval+age_per_10_years+stage_iv_dx+gleason_high,d)[,-1,drop=FALSE]
times <- d$follow_up_days
sets <- list()
for(site in unique(d$institution)){
  at <- which(d$institution==site)
  for(t in unique(times[at[d$event[at]==1L]])){
    cases <- at[times[at]==t & d$event[at]==1L]
    indices <- at[times[at]>=t]
    sets[[length(sets)+1L]] <- list(deaths=colSums(x[cases,,drop=FALSE]),
        cases=cases,indices=indices,n=length(cases),risk=x[indices,,drop=FALSE])
  }
}
calc <- function(b) {
  score <- rep(0,length(b)); information <- matrix(0,length(b),length(b))
  for(s in sets){
    xb <- drop(s$risk %*% b); weights <- exp(xb-max(xb)); weights <- weights/sum(weights)
    avg <- colSums(s$risk*weights)
    score <- score+s$deaths-s$n*avg
    centered <- sweep(s$risk,2L,avg)
    information <- information+s$n*crossprod(centered,centered*weights)
  }
  list(score=score,information=information)
}
b <- rep(0,ncol(x))
for(iter in 1:40){
  r <- calc(b)
  if(max(abs(r$score))<1e-9) break
  b <- b+drop(solve(r$information,r$score))
}
stopifnot(iter<40, identical(colnames(x),names(coef(v$primary))))
delta_b <- max(abs(b-coef(v$primary)))
delta_cov <- max(abs(solve(calc(b)$information)-v$primary$naive.var))
stopifnot(delta_b<1e-7,delta_cov<1e-7)
stopifnot(!anyDuplicated(d$record_id))
# Each participant contributes their covariate residual times the difference
# between observed and fitted events at each event time in their stratum.
scores <- matrix(0,nrow(d),ncol(x))
for(s in sets){
  xb <- drop(s$risk %*% b)
  weights <- exp(xb-max(xb))
  weights <- weights/sum(weights)
  avg <- colSums(s$risk*weights)
  centered <- sweep(s$risk,2L,avg)
  scores[s$indices,] <- scores[s$indices,,drop=FALSE]-centered*(s$n*weights)
  scores[s$cases,] <- scores[s$cases,,drop=FALSE]+sweep(x[s$cases,,drop=FALSE],2L,avg)
}
bread <- solve(calc(b)$information)
sandwich <- bread %*% crossprod(scores) %*% bread
delta_robust <- max(abs(sandwich-vcov(v$primary)))
stopifnot(max(abs(colSums(scores)))<1e-7,delta_robust<1e-7)
writeLines(c(sprintf("Primary verification: %d patients; %d events; %d terms",nrow(d),sum(d$event),ncol(x)),
             sprintf("Maximum absolute log-HR difference %.3g",delta_b),
             sprintf("Maximum absolute model-based covariance difference %.3g",delta_cov),
             sprintf("Maximum absolute patient-level sandwich covariance difference %.3g",delta_robust)),
           file.path(base,"Independent_primary_check.txt"))
