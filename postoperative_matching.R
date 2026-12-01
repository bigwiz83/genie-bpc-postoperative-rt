# Run from the project root. Only aggregate results are exported.
library(survival)

pathology <- new.env()
pathology$write.csv <- function(...) invisible(NULL)
pathology$writeLines <- function(...) invisible(NULL)
pathology$print <- function(...) invisible(NULL)
sys.source("pathology.R", pathology)
audit <- pathology$audit
hormone <- new.env()
sys.source("hormone.R", hormone)

# Use the broader corrected eligibility pool so a future nonpelvic RT course
# does not exclude a patient who is eligible for deferral today.
data <- audit$corrected_full
dx <- audit$cancer[match(data$record_id, audit$cancer$record_id), ]
stopifnot(identical(data$record_id, dx$record_id), !anyDuplicated(data$record_id))
gleason <- function(x) {
  as.integer(sub("^Gleason score ", "", ifelse(grepl("^Gleason score (10|[2-9])$", x), x, NA)))
}
data$clinical_high <- as.integer(gleason(dx$ca_pros_clin_gscore) >= 8L)
data$pathologic_high <- as.integer(gleason(dx$ca_pros_path_gscore) >= 8L)
data$diagnosis_day <- dx$dob_ca_dx_days
data$first_excision <- vapply(data$record_id, function(id) {
  dates <- pathology$excision_dates[[id]]
  if (length(dates)) dates[1L] else NA_real_
}, numeric(1L)) - data$diagnosis_day
data$second_excision <- vapply(data$record_id, function(id) {
  dates <- pathology$excision_dates[[id]]
  if (length(dates) > 1L) dates[2L] else Inf
}, numeric(1L)) - data$diagnosis_day
has_surgery <- !is.na(data$pathologic_high) & is.finite(data$first_excision) &
  data$first_excision < data$endpoint_end_abs_day &
  (is.na(data$earliest_rt_start_days) | data$earliest_rt_start_days > data$first_excision)
data <- data[has_surgery, ]
stopifnot(all(data$second_excision > data$first_excision))

markers <- audit$read_records("data/genie_bpc/raw/tm_level_dataset.csv")
markers <- markers[which(markers$record_id %in% data$record_id & markers$tm_type == "PSA" &
                           is.finite(markers$tm_spec_collect_int) & is.finite(markers$tm_num_result) &
                           markers$tm_num_result >= 0 & markers$tm_result_units %in% c("ng/mL", "ug/L", "ng/dL")), ]
markers$ng_ml <- ifelse(markers$tm_result_units == "ng/dL", markers$tm_num_result / 100, markers$tm_num_result)
markers <- aggregate(ng_ml ~ record_id + tm_spec_collect_int, markers, median)
labs <- split(markers, markers$record_id)
drugs <- hormone$hormone_drugs(data, audit)
gnrh <- aggregate(start ~ record_id, drugs[which(drugs$drug_class == "GnRH" & is.finite(drugs$start)), ], min)
data$gnrh_start <- gnrh$start[match(data$record_id, gnrh$record_id)]

at_index <- function(d, elapsed) {
  d$index_day <- d$first_excision + elapsed
  d$days_after_index <- d$endpoint_end_abs_day - d$index_day
  d$age_at_index <- d$age_dx + d$index_day / 365.25
  d$preindex_gnrh <- as.integer(!is.na(d$gnrh_start) & d$gnrh_start < d$index_day)
  d$psa <- vapply(seq_len(nrow(d)), function(i) {
    x <- labs[[d$record_id[i]]]
    if (is.null(x)) return(NA_real_)
    index <- d$diagnosis_day[i] + d$index_day[i]
    start <- max(index - 365L, d$diagnosis_day[i] + d$first_excision[i] + 1L)
    x <- x[which(x$tm_spec_collect_int >= start & x$tm_spec_collect_int < index), ]
    if (nrow(x)) x$ng_ml[which.max(x$tm_spec_collect_int)] else NA_real_
  }, numeric(1L))
  d
}

initiators <- data[which(data$rt_primary_pelvic == 1L & data$earliest_rt_start_days < data$second_excision), ]
stopifnot(nrow(initiators) == 140L, sum(initiators$class_trunc) == 17L,
          setequal(initiators$record_id, pathology$focus$record_id[pathology$focus$coherent_prior_excision &
                                                                   is.finite(pathology$focus$single_excision_to_rt_days)]))

# For each treated patient, select a control with the same time since surgery,
# class, center, diagnosis stage-IV indicator and clinical Gleason category.
# Allow reuse in different risk sets. Clinical histories must precede index.
make_set <- function(i) {
  treated <- initiators[i, ]
  elapsed <- treated$earliest_rt_start_days - treated$first_excision
  candidate_day <- data$first_excision + elapsed
  eligible <- data$record_id != treated$record_id & data$molecular_class == treated$molecular_class &
    candidate_day < data$second_excision & candidate_day >= data$analysis_entry_abs_day &
    candidate_day < data$endpoint_end_abs_day &
    (is.na(data$earliest_rt_start_days) | data$earliest_rt_start_days > candidate_day)
  a <- at_index(treated, elapsed)
  b <- at_index(data[eligible, ], elapsed)
  exact <- which(b$institution == a$institution & b$stage_iv_dx == a$stage_iv_dx &
                   b$clinical_high == a$clinical_high)
  c <- b[exact, ]
  obs <- is.finite(c$psa)
  obs_a <- is.finite(a$psa)
  psa_distance <- as.numeric(obs != obs_a)
  if (obs_a) psa_distance[obs] <- ((log10(1 + c$psa[obs]) - log10(1 + a$psa)) / 0.5)^2
  distance <- ((c$age_at_index - a$age_at_index) / 10)^2 +
    as.integer(c$pathologic_high != a$pathologic_high) +
    as.integer(c$preindex_gnrh != a$preindex_gnrh) + psa_distance
  order_match <- order(distance, c$record_id)
  c <- c[order_match, ]
  strict <- which(c$pathologic_high == a$pathologic_high & c$preindex_gnrh == a$preindex_gnrh &
                    is.finite(c$psa) == obs_a)
  build_pair <- function(control) {
    if (!nrow(control)) return(NULL)
    pair <- rbind(a, control)
    pair$started <- c(1L, 0L)
    pair$pair <- i
    stopifnot(pair$index_day[1L] == a$earliest_rt_start_days,
              all(pair$index_day - pair$first_excision == elapsed), all(pair$days_after_index > 0),
              all(pair$analysis_entry_abs_day <= pair$index_day),
              is.na(control$earliest_rt_start_days) || control$earliest_rt_start_days > control$index_day)
    pair
  }
  list(class = as.character(a$molecular_class), clinical = build_pair(head(c, 1L)),
       strict = build_pair(c[head(strict, 1L), ]), candidate = nrow(b), exact = nrow(c), strict_n = length(strict))
}
sets <- lapply(seq_len(nrow(initiators)), make_set)

out <- "results"
dir.create(out, showWarnings=FALSE)
save <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE, na = "")
cox_checked <- function(formula, d, robust, term = 1L) {
  result <- c(hr = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_)
  if (!nrow(d) || !sum(d$event)) return(c(as.list(result), note = "No events for Cox model."))
  warnings <- character()
  fit <- tryCatch(withCallingHandlers(
    if (robust) {
      coxph(formula, d, ties = "breslow", cluster = record_id, robust = TRUE, singular.ok = FALSE)
    } else {
      coxph(formula, d, ties = "breslow", singular.ok = FALSE)
    }, warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = identity)
  if (inherits(fit, "error")) return(c(as.list(result), note = conditionMessage(fit)))
  b <- unname(coef(fit)[term])
  se <- sqrt(vcov(fit)[term, term])
  if (all(is.finite(c(b, se))) && se > 0 && !length(warnings)) {
    result[] <- c(exp(b), exp(b - qnorm(.975) * se), exp(b + qnorm(.975) * se), 2 * pnorm(-abs(b / se)))
  }
  c(as.list(result), note = paste(warnings, collapse = " | "))
}

classes <- levels(data$molecular_class)
matched <- list()
match_results <- list()
km_results <- list()
for (group in classes) {
  group_sets <- Filter(function(x) x$class == group, sets)
  for (rule in c("clinical", "strict")) {
    m <- do.call(rbind, lapply(group_sets, `[[`, rule))
    if (is.null(m)) next
    keys <- paste(group, rule)
    matched[[keys]] <- m
    first_events <- lapply(split(m, m$pair), function(p) p$started[p$event == 1L & p$days_after_index == min(p$days_after_index)])
    info <- table(factor(unlist(first_events), levels = 0:1))
    stopifnot(all(table(m$pair) == 2L))
    estimate <- if (any(info == 0L)) {
      list(hr = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_,
           note = "No finite pair-stratified HR: at least one arm has no event while both members are at risk.")
    } else {
      cox_checked(Surv(days_after_index, event) ~ started + strata(pair), m, robust = TRUE)
    }
    if (all(lengths(first_events) <= 1L) && is.finite(estimate$hr)) {
      stopifnot(abs(estimate$hr - info[[2L]] / info[[1L]]) < 1e-5)
    }
    deferred <- m[m$started == 0L, ]
    start <- m[m$started == 1L, ]
    match_results[[keys]] <- data.frame(group, rule, starts = length(group_sets), pairs = nrow(start),
      starts_with_any_candidate = sum(vapply(group_sets, function(x) x$candidate > 0L, logical(1L))),
      unique_controls = length(unique(deferred$record_id)),
      unique_controls_later_pelvic_RT = length(unique(deferred$record_id[deferred$rt_primary_pelvic == 1L])),
      observed_events_start = sum(start$event), observed_events_defer = sum(deferred$event),
      informative_start = info[[2L]], informative_defer = info[[1L]],
      gnrh_start = sum(start$preindex_gnrh), gnrh_defer = sum(deferred$preindex_gnrh),
      psa_start = sum(is.finite(start$psa)), psa_defer = sum(is.finite(deferred$psa)), estimate)
    km_results[[keys]] <- do.call(rbind, lapply(list(start, deferred), function(d) {
      km <- survfit(Surv(days_after_index, event) ~ 1, d, cluster = record_id, robust = TRUE, conf.type = "log-log")
      years <- 1:2
      horizon <- summary(km, times = years * 365.25, extend = TRUE)
      data.frame(group, rule, arm = if (d$started[1L]) "Start" else "Defer", years, at_risk = horizon$n.risk,
                 mfs = ifelse(horizon$n.risk > 0, horizon$surv, NA_real_),
                 lower = ifelse(horizon$n.risk > 0, horizon$lower, NA_real_),
                 upper = ifelse(horizon$n.risk > 0, horizon$upper, NA_real_))
    }))
  }
}
save(do.call(rbind, match_results), "Postoperative_matched_Cox")
save(do.call(rbind, km_results), "Postoperative_matched_MFS")

# Apply the same prognostic comparison at each shared postoperative landmark.
landmark_rt_contrasts <- function(cohort, landmark) {
  complete <- cohort[!is.na(cohort$clinical_high), ]
  groups <- c(list(Overall = complete), split(complete, complete$molecular_class))
  covariates <- c("started_by_landmark", "age_per_10_years", "stage_iv_dx", "clinical_high")
  do.call(rbind, lapply(names(groups), function(group) {
    d <- groups[[group]]
    start <- d$started_by_landmark == 1L
    strata_term <- if (group == "Overall") "strata(institution, molecular_class)" else "strata(institution)"
    fit <- cox_checked(reformulate(c(covariates, strata_term), "Surv(follow_up, event)"), d, robust = FALSE)
    data.frame(landmark_days = landmark, molecular_class = group,
               rt_patients = sum(start), rt_events = sum(d$event[start]),
               not_started_patients = sum(!start), not_started_events = sum(d$event[!start]),
               not_started_later_pelvic_RT = sum(d$any_later_rt[!start]), fit)
  }))
}

landmark_rt_shared_adjustment <- function(cohort, landmark) {
  d <- cohort[!is.na(cohort$clinical_high) & cohort$class_nontrunc == 0L, ]
  d$rt_truncating <- d$started_by_landmark * d$class_trunc
  d$rt_unaltered <- d$started_by_landmark * (1L - d$class_trunc)
  spec <- Surv(follow_up, event) ~ rt_truncating + rt_unaltered + age_per_10_years +
    stage_iv_dx + clinical_high + strata(institution, molecular_class)
  terms <- c("No panel alteration" = "rt_unaltered", Truncating = "rt_truncating")
  do.call(rbind, lapply(names(terms), function(group) {
    data.frame(landmark_days = landmark, molecular_class = group, patients = nrow(d),
               events = sum(d$event),
               cox_checked(spec, d, robust = FALSE, term = terms[[group]]))
  }))
}

analyze_landmark <- function(landmark, suffix = "") {
  day <- data$first_excision + landmark
  started_by_day <- !is.na(data$earliest_rt_start_days) & data$earliest_rt_start_days <= day
  eligible <- day < data$endpoint_end_abs_day & day >= data$analysis_entry_abs_day &
    day < data$second_excision & (!started_by_day | data$rt_primary_pelvic == 1L)
  cohort <- data[eligible, ]
  cohort$started_by_landmark <- as.integer(started_by_day[eligible])
  cohort$follow_up <- cohort$endpoint_end_abs_day - day[eligible]
  cohort$any_later_rt <- cohort$rt_primary_pelvic == 1L & cohort$started_by_landmark == 0L
  stopifnot(all(cohort$follow_up > 0), all(cohort$analysis_entry_abs_day <= day[eligible]),
            all(cohort$started_by_landmark == 0L | cohort$rt_primary_pelvic == 1L))
  counts <- aggregate(cbind(patients, event, any_later_rt) ~ started_by_landmark + molecular_class,
                      transform(cohort, patients = 1L), sum)
  fits <- do.call(rbind, lapply(0:1, function(arm) {
    d <- cohort[cohort$started_by_landmark == arm & (cohort$class_trunc == 1L | cohort$class_nontrunc == 0L), ]
    adjusted <- d[!is.na(d$clinical_high), ]
    make_row <- function(s, name, terms) {
      data.frame(landmark_days = landmark, started_by_landmark = arm, model = name,
                 patients = nrow(s), events = sum(s$event), truncating_patients = sum(s$class_trunc),
                 truncating_events = sum(s$event[s$class_trunc == 1L]),
                 reference_patients = sum(s$class_trunc == 0L), reference_events = sum(s$event[s$class_trunc == 0L]),
                 cox_checked(reformulate(terms, "Surv(follow_up, event)"), s, robust = FALSE))
    }
    rbind(make_row(d, "Unadjusted", "class_trunc"), make_row(adjusted, "Adjusted", c(
      "class_trunc", "age_per_10_years", "stage_iv_dx", "clinical_high", "strata(institution)")))
  }))
  save(counts, paste0("Postoperative_landmark_counts", suffix))
  save(fits, paste0("Postoperative_landmark_Cox", suffix))
  rt_comparison <- landmark %in% c(365L, 730L)
  list(prognosis = fits,
       rt = if (rt_comparison) landmark_rt_contrasts(cohort, landmark),
       rt_shared = if (rt_comparison) landmark_rt_shared_adjustment(cohort, landmark))
}

landmarks <- list(analyze_landmark(180L, "_180d"), analyze_landmark(365L), analyze_landmark(730L, "_730d"))
landmark_results <- do.call(rbind, lapply(landmarks, `[[`, "prognosis"))
rt_landmark_results <- do.call(rbind, lapply(landmarks, `[[`, "rt"))
save(rt_landmark_results, "Postoperative_landmark_RT_vs_not_started")
rt_shared_results <- do.call(rbind, lapply(landmarks, `[[`, "rt_shared"))
save(rt_shared_results, "Postoperative_landmark_RT_shared_adjustment")
writeLines(c(R.version.string, paste("survival", packageVersion("survival")),
             sprintf("Broad corrected MFS pool: 592. One or more dated pre-event excisions with corroborating Gleason and no earlier RT: %d.", nrow(data)),
             "All 140 qualifying postoperative RT starts reproduce the Revision2 cohort.",
             "Clinical matches: identical postoperative elapsed day, molecular class, center, stage IV flag and clinical Gleason >=8 flag.",
             "Nearest match prioritizes similar age, prostatectomy grade, pre-index GnRH start and latest postoperative PSA within 365 days.",
             "Strict matches additionally require the same pathology grade category, GnRH history and PSA availability.",
             "Eligible controls may later start RT. Repeat participants are clustered in the pair-stratified Cox.",
             "Landmarks are postoperative days 180, 365, and 730. Any nonqualifying RT already started by each landmark is excluded.",
             "RT history contrasts at days 365 and 730 use the same grade-observed risk sets and clinical adjustment; the overall model stratifies by center and class.",
             "Shared-adjustment sensitivity compares truncating and unaltered classes using common clinical coefficients, different RT effects, and center-by-class baseline strata.",
             "Mutational profiling requires the specimen to have been acquired by every pair index or landmark."),
           file.path(out, "Postoperative_comparison_QC.txt"))
print(do.call(rbind, match_results), digits = 4, row.names = FALSE)
print(landmark_results, digits = 4, row.names = FALSE)
print(rt_landmark_results, digits = 4, row.names = FALSE)
print(rt_shared_results, digits = 4, row.names = FALSE)
