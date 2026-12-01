# Run from the project root. This analysis retains the corrected focused cohort
# regardless of surgery status. Only aggregate counts and estimates are saved.
library(survival)

audit <- new.env()
sys.source("cohort.R", audit)
cohort <- audit$corrected_focus
diagnosis <- audit$cancer[match(cohort$record_id, audit$cancer$record_id), ]
stopifnot(nrow(cohort) == 502L, sum(cohort$event) == 204L,
          identical(cohort$record_id, diagnosis$record_id), !anyDuplicated(cohort$record_id))
grade <- diagnosis$ca_pros_clin_gscore
grade[!grepl("^Gleason score (10|[2-9])$", grade)] <- NA_character_
cohort$clinical_high <- as.integer(as.integer(sub("^Gleason score ", "", grade)) >= 8L)
classes <- c("Truncating", "No panel alteration")

analyze <- function(day) {
  at_risk <- audit$landmark(cohort, day)
  index <- match(at_risk$record_id, cohort$record_id)
  stopifnot(all(at_risk$stop_days == cohort$endpoint_end_abs_day[index] -
                  (cohort$analysis_entry_abs_day[index] + day)),
            all((at_risk$rt_primary_pelvic != 0L) ==
                  (cohort$rt_primary_pelvic[index] != 0L & cohort$rt_delay_days[index] <= day)))
  if (day == 365L) stopifnot(nrow(at_risk) == 405L, sum(at_risk$event) == 139L)

  d <- droplevels(at_risk[at_risk$molecular_class %in% classes & !is.na(at_risk$clinical_high), ])
  d$rt_truncating <- d$rt_primary_pelvic * d$class_trunc
  d$rt_unaltered <- d$rt_primary_pelvic * (1L - d$class_trunc)
  controls <- c("rt_unaltered", "age_per_10_years", "stage_iv_dx", "clinical_high",
                "strata(institution, molecular_class)")
  fit_model <- function(truncating_term, data) {
    specification <- reformulate(c(truncating_term, controls), "Surv(stop_days, event)")
    withCallingHandlers(
      coxph(specification, data = data, ties = "breslow", na.action = na.fail, singular.ok = FALSE,
            control = coxph.control(eps = 1e-10, iter.max = 100L, timefix = FALSE)),
      warning = function(w) stop(conditionMessage(w), call. = FALSE))
  }
  separated <- any(d$rt_truncating == 1L) && sum(d$event[d$rt_truncating == 1L]) == 0L
  if (separated) {
    # As the separated coefficient tends to -Inf, the other coefficients retain
    # a finite limit. Check stability at two negligible RT hazards.
    d$boundary <- -25 * d$rt_truncating
    first <- fit_model("offset(boundary)", d)
    d$boundary <- -35 * d$rt_truncating
    fit <- fit_model("offset(boundary)", d)
    stopifnot(isTRUE(all.equal(coef(first), coef(fit), tolerance = 1e-7)),
              isTRUE(all.equal(vcov(first), vcov(fit), tolerance = 1e-7)))
  } else {
    fit <- fit_model("rt_truncating", d)
  }
  if (day == 180L) stopifnot(nrow(at_risk) == 432L, sum(at_risk$event) == 154L)
  stopifnot(fit$n == nrow(d), fit$nevent == sum(d$event),
            fit$iter < 100L, all(is.finite(coef(fit))), all(diag(vcov(fit)) > 0))

  terms <- setNames(c("rt_truncating", "rt_unaltered"), classes)
  results <- do.call(rbind, lapply(classes, function(group) {
    g <- d[d$molecular_class == group, ]
    start <- g$rt_primary_pelvic == 1L
    term <- terms[[group]]
    estimable <- term %in% names(coef(fit))
    beta <- if (estimable) coef(fit)[[term]] else NA_real_
    se <- if (estimable) sqrt(vcov(fit)[term, term]) else NA_real_
    note <- if (!estimable) {
      "No finite HR: zero events in the truncating RT-start arm."
    } else if (separated) {
      "Finite limit of the shared-adjustment model with the truncating RT term at the boundary."
    } else ""
    data.frame(landmark_days = day, molecular_class = group,
               rt_patients = sum(start), rt_events = sum(g$event[start]),
               not_started_patients = sum(!start), not_started_events = sum(g$event[!start]),
               not_started_later_rt = sum(g$late_rt[!start]),
               hr = exp(beta), low = exp(beta - qnorm(.975) * se), high = exp(beta + qnorm(.975) * se),
               p = 2 * pnorm(-abs(beta / se)), note = note)
  }))

  flow <- data.frame(landmark_days = day, parent_patients = nrow(cohort), at_risk_patients = nrow(at_risk),
                     at_risk_events = sum(at_risk$event),
                     requested_classes = sum(at_risk$molecular_class %in% classes),
                     patients_in_model = fit$n, events_in_model = fit$nevent)
  stopifnot(sum(results$rt_patients, results$not_started_patients) == flow$patients_in_model,
            sum(results$rt_events, results$not_started_events) == flow$events_in_model)
  estimate <- c(hr=NA_real_, low=NA_real_, high=NA_real_, p=NA_real_)
  if (!separated) {
    w <- setNames(rep(0, length(coef(fit))), names(coef(fit)))
    w[c("rt_truncating","rt_unaltered")] <- c(1,-1)
    b <- sum(w * coef(fit))
    se <- sqrt(drop(t(w) %*% vcov(fit) %*% w))
    estimate[] <- c(exp(b), exp(b-qnorm(.975)*se), exp(b+qnorm(.975)*se), 2*pnorm(-abs(b/se)))
    check <- coxph(Surv(stop_days,event) ~ rt_primary_pelvic + rt_truncating +
        age_per_10_years + stage_iv_dx + clinical_high + strata(institution,molecular_class),
        data=d, ties="breslow")
    stopifnot(abs(coef(check)[["rt_truncating"]]-b)<1e-6,
              abs(sqrt(vcov(check)["rt_truncating","rt_truncating"])-se)<1e-6)
  }
  interaction <- data.frame(day=day,t(estimate))
  list(results = results, flow = flow, interaction = interaction)
}

outputs <- lapply(c(180L, 365L, 730L), analyze)
comparisons <- do.call(rbind, lapply(outputs, `[[`, "results"))
cohort_flow <- do.call(rbind, lapply(outputs, `[[`, "flow"))
out <- "results"
dir.create(out, showWarnings=FALSE)
write.csv(comparisons, file.path(out, "Genomic_landmark_502_RT_comparison.csv"), row.names = FALSE, na = "")
write.csv(cohort_flow, file.path(out, "Genomic_landmark_502_flow.csv"), row.names = FALSE)
print(cohort_flow, row.names = FALSE)
print(comparisons, row.names = FALSE, digits = 5)

write.csv(do.call(rbind,lapply(outputs, function(x) x$interaction)),file.path(out,"Interaction.csv"),row.names=FALSE,na="")
