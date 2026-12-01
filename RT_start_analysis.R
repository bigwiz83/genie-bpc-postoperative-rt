# Run from the project root. This script writes only aggregate results to Revision3.
library(survival)

pathology <- new.env()
# Reuse the verified date/linkage routine without rewriting the first revision.
pathology$write.csv <- function(...) invisible(NULL)
pathology$writeLines <- function(...) invisible(NULL)
pathology$print <- function(...) invisible(NULL)
sys.source("pathology.R", pathology)
focus <- pathology$focus
audit <- pathology$audit
out <- "results"
dir.create(out, showWarnings = FALSE)
save_table <- function(x, name) {
  write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE, na = "")
}

treated <- focus[focus$rt_primary_pelvic == 1L, ]
cohort <- treated[treated$coherent_prior_excision & is.finite(treated$single_excision_to_rt_days), ]
diagnosis <- pathology$diagnoses[match(cohort$record_id, pathology$diagnoses$record_id), ]
score <- function(x) as.integer(sub("^Gleason score ", "", ifelse(grepl("^Gleason score (10|[2-9])$", x), x, NA)))
cohort$gleason_high <- as.integer(score(diagnosis$ca_pros_clin_gscore) >= 8L)
cohort$category <- droplevels(cohort$molecular_class)
cohort$interval <- cut(cohort$single_excision_to_rt_days, c(0, 183, 365, Inf),
                       labels = c("<=183 days", "184-365 days", ">365 days"))
cohort$rt_day <- diagnosis$dob_ca_dx_days + cohort$earliest_rt_start_days
cohort$excision_day <- cohort$rt_day - cohort$single_excision_to_rt_days
cohort$follow_up_days <- cohort$endpoint_end_abs_day - cohort$earliest_rt_start_days
cohort$report_after_start <- cohort$report_day > cohort$earliest_rt_start_days
cohort$death_first <- cohort$event == 1L & cohort$metastasis_event == 0L
stopifnot(nrow(treated) == 193L, nrow(cohort) == 140L, sum(cohort$event) == 64L,
          identical(diagnosis$record_id, cohort$record_id), !anyDuplicated(cohort$record_id),
          all(cohort$follow_up_days > 0), all(cohort$rt_delay_days >= 0),
          all(cohort$follow_up_days == cohort$stop_days - cohort$rt_delay_days))

# Latest recorded postoperative PSA on a date strictly before RT start.
markers <- audit$read_records("data/genie_bpc/raw/tm_level_dataset.csv")
markers <- merge(markers[markers$tm_type %in% "PSA", ],
                 cohort[, c("record_id", "excision_day", "rt_day")], by = "record_id")
markers <- markers[which(markers$tm_spec_collect_int > markers$excision_day &
                           markers$tm_spec_collect_int < markers$rt_day &
                           is.finite(markers$tm_num_result) & markers$tm_num_result >= 0 &
                           markers$tm_result_units %in% c("ng/mL", "ug/L", "ng/dL")), ]
markers$psa <- ifelse(markers$tm_result_units == "ng/dL", markers$tm_num_result / 100, markers$tm_num_result)
daily_psa <- aggregate(psa ~ record_id + tm_spec_collect_int, markers, median)
daily_psa <- daily_psa[order(daily_psa$tm_spec_collect_int, decreasing = TRUE), ]
latest <- daily_psa[match(cohort$record_id, daily_psa$record_id), ]
cohort$psa <- latest$psa
cohort$psa_gap_days <- cohort$rt_day - latest$tm_spec_collect_int
cohort$log_psa <- log2(1 + cohort$psa)
stopifnot(sum(is.finite(cohort$psa)) == 91L)

keys <- c("record_id", "ca_seq")
cohort$ca_seq <- diagnosis$ca_seq
first <- merge(cohort[, c(keys, "earliest_rt_start_days")], audit$index_rt, by = keys)
first <- first[which(first$earliest_rt_start_days == first$dx_rt_start_days), ]
first$prostate <- audit$site_recorded(first, c("rt_site___64", "rt_site___65"))
first$nodes <- audit$site_recorded(first, c("rt_site___6", "rt_site___7"))
first$stereotactic_plan <- grepl("stereotactic|radiosurgery", first$rt_planning, ignore.case = TRUE)
course <- lapply(split(first, first$record_id), function(d) {
  data.frame(record_id = d$record_id[1L], prostate = any(d$prostate), nodes = any(d$nodes),
             stereotactic_plan = any(d$stereotactic_plan),
             end = if (all(is.finite(d$rt_rt_int) & d$rt_rt_int >= 0)) {
               d$earliest_rt_start_days[1L] + max(d$rt_rt_int)
             } else NA_real_)
})
course <- do.call(rbind, course)
course <- course[match(cohort$record_id, course$record_id), ]
stopifnot(identical(cohort$record_id, course$record_id), all(course$prostate | course$nodes))
cohort$first_rt_end <- course$end
cohort$targets <- ifelse(course$prostate, ifelse(course$nodes, "Prostate and pelvic nodes", "Prostate only"), "Pelvic nodes only")
cohort$stereotactic_plan <- course$stereotactic_plan

rx <- merge(cohort[, c(keys, "earliest_rt_start_days", "first_rt_end", "endpoint_end_abs_day")],
            audit$read_records("data/genie_bpc/raw/regimen_cancer_level_dataset.csv"), by = keys)
rx_dates <- do.call(rbind, lapply(seq_len(5L), function(i) {
  data.frame(rx[, c("record_id", "earliest_rt_start_days", "first_rt_end", "endpoint_end_abs_day")],
             drug = tolower(trimws(rx[[paste0("drugs_drug_", i)]])),
             start = rx[[paste0("dx_drug_start_int_", i)]], end = rx[[paste0("dx_drug_end_int_", i)]])
}))
rx_dates <- rx_dates[which(nzchar(rx_dates$drug) & !is.na(rx_dates$drug) &
                             rx_dates$start >= 0 & rx_dates$start < rx_dates$endpoint_end_abs_day), ]
drug_patterns <- c(GnRH = "leuprolide|goserelin|goserlin|degarelix|relugolix|triptorelin|histrelin|lhrh agonist",
                   ARPI = "abiraterone|enzalutamide|apalutamide|darolutamide",
                   Antiandrogen = "bicalutamide|flutamide|nilutamide",
                   Chemotherapy = "docetaxel|cabazitaxel|mitoxantrone|carboplatin|cisplatin",
                   PARP = "olaparib|rucaparib|niraparib|talazoparib")
gnrh <- rx_dates[grepl(drug_patterns[["GnRH"]], rx_dates$drug), ]
cohort$gnrh_before <- as.integer(cohort$record_id %in% gnrh$record_id[gnrh$start < gnrh$earliest_rt_start_days])

complete <- cohort[!is.na(cohort$gleason_high), ]
stopifnot(nrow(complete) == 134L, sum(complete$event) == 60L)
base_terms <- c("category", "interval", "age_per_10_years", "stage_iv_dx", "gleason_high", "strata(institution)")
fit_cox <- function(data, terms) {
  fit <- withCallingHandlers(
    coxph(reformulate(terms, "Surv(follow_up_days, event)"), data = data,
          cluster = record_id, robust = TRUE, ties = "breslow", na.action = na.fail,
          singular.ok = FALSE, x = TRUE,
          control = coxph.control(eps = 1e-10, iter.max = 100L, timefix = FALSE)),
    warning = function(w) stop(conditionMessage(w), call. = FALSE))
  stopifnot(fit$n == nrow(data), fit$nevent == sum(data$event), fit$iter < 100L,
            all(is.finite(coef(fit))), all(diag(vcov(fit)) > 0))
  fit
}

estimates <- function(fit, model) {
  beta <- coef(fit)
  robust_se <- sqrt(diag(vcov(fit)))
  model_se <- sqrt(diag(fit$naive.var))
  z <- qnorm(.975)
  data.frame(model, patients = fit$n, events = fit$nevent, term = names(beta),
             hr = exp(beta), lower = exp(beta - z * model_se), upper = exp(beta + z * model_se),
             p = 2 * pnorm(-abs(beta / model_se)), robust_lower = exp(beta - z * robust_se),
             robust_upper = exp(beta + z * robust_se), robust_p = 2 * pnorm(-abs(beta / robust_se)),
             row.names = NULL)
}

primary <- fit_cox(complete, base_terms)
psa_complete <- complete[is.finite(complete$psa), ]
psa_contrast <- droplevels(psa_complete[psa_complete$category != "Non-truncating only", ])
specimen_subset <- complete[complete$index_sample_type %in% "Primary tumor", ]
fit_options <- list(
  Unadjusted = list(complete, "category"),
  Clinical_only = list(complete, setdiff(base_terms, "interval")),
  All_without_grade = list(cohort, setdiff(base_terms, "gleason_high")),
  PSA_same_sample_no_PSA = list(psa_contrast, base_terms),
  PSA_complete = list(psa_contrast, c(base_terms, "log_psa")),
  GnRH_before_RT = list(complete, c(base_terms, "gnrh_before")),
  Primary_specimen = list(specimen_subset, base_terms),
  Continuous_interval = list(complete, c(setdiff(base_terms, "interval"), "log2(single_excision_to_rt_days)"))
)
model_results <- lapply(names(fit_options), function(name) {
  specification <- fit_options[[name]]
  tryCatch(estimates(fit_cox(specification[[1L]], specification[[2L]]), name),
           error = function(e) stop(name, ": ", conditionMessage(e), call. = FALSE))
})
ph <- as.data.frame(cox.zph(primary, transform = "km")$table)
save_table(data.frame(term = rownames(ph), ph, row.names = NULL), "Proportional_hazards_check")

# Impute the single missing continuous PSA variable by predictive mean matching.
# The imputation model includes the MFS event and its Nelson-Aalen cumulative hazard.
set.seed(20261124)
event_days <- sort(unique(complete$follow_up_days[complete$event == 1L]))
jumps <- vapply(event_days, function(day) {
  sum(complete$follow_up_days == day & complete$event == 1L) / sum(complete$follow_up_days >= day)
}, numeric(1L))
complete$nelson_aalen <- c(0, cumsum(jumps))[findInterval(complete$follow_up_days, event_days) + 1L]
design <- model.matrix(~ category + interval + age_per_10_years + stage_iv_dx + gleason_high +
                         institution + gnrh_before + event + nelson_aalen, complete)
observed <- is.finite(complete$log_psa)
x_obs <- design[observed, , drop = FALSE]
cross_inverse <- chol2inv(chol(crossprod(x_obs)))
psa_fit <- lm.fit(x_obs, complete$log_psa[observed])
psa_dof <- nrow(x_obs) - psa_fit$rank
mi <- replicate(100L, {
  variance <- sum(psa_fit$residuals^2) / rchisq(1L, psa_dof)
  draw <- psa_fit$coefficients + drop(t(chol(cross_inverse)) %*% rnorm(ncol(x_obs))) * sqrt(variance)
  donor_pred <- drop(x_obs %*% psa_fit$coefficients)
  missing_pred <- drop(design[!observed, , drop = FALSE] %*% draw)
  donor_psa <- complete$log_psa[observed]
  completed <- complete
  completed$log_psa[!observed] <- vapply(missing_pred, function(p) {
    nearest <- order(abs(donor_pred - p))[seq_len(5L)]
    donor_psa[sample(nearest, 1L)]
  }, numeric(1L))
  fit <- fit_cox(completed, c(base_terms, "log_psa"))
  c(beta = coef(fit)[["categoryTruncating"]],
    var = fit$naive.var[match("categoryTruncating", names(coef(fit))), match("categoryTruncating", names(coef(fit)))])
})
within <- mean(mi["var", ])
between <- var(mi["beta", ])
added <- (1 + 1 / ncol(mi)) * between
total <- within + added
lambda <- added / total
df_complete <- primary$nevent - length(coef(primary)) - 1L
df_observed <- (df_complete + 1) / (df_complete + 3) * df_complete * (1 - lambda)
df <- 1 / (lambda^2 / (ncol(mi) - 1L) + 1 / df_observed)
center <- mean(mi["beta", ])
mi_result <- data.frame(model = "PSA_multiple_imputation", patients = nrow(complete), events = sum(complete$event),
                        term = "categoryTruncating", hr = exp(center), lower = exp(center - qt(.975, df) * sqrt(total)),
                        upper = exp(center + qt(.975, df) * sqrt(total)), p = 2 * pt(-abs(center / sqrt(total)), df),
                        robust_lower = NA_real_, robust_upper = NA_real_, robust_p = NA_real_)
save_table(do.call(rbind, c(list(estimates(primary, "Primary")), model_results, list(mi_result))), "Cox_results")

groups <- function(data) c(list(Overall = data), split(data, data$category))
cohorts <- list(Eligible = cohort, Primary = complete, PSA_observed = psa_complete)
quartiles <- function(x) unname(quantile(x[is.finite(x)], c(.25, .5, .75)))
group_rows <- function(data, sample) {
  do.call(rbind, lapply(names(groups(data)), function(label) {
    d <- groups(data)[[label]]
    exc <- quartiles(d$single_excision_to_rt_days)
    dx_specimen <- quartiles(d$analysis_entry_abs_day)
    spec_rt <- quartiles(d$rt_delay_days)
    dx_rt <- quartiles(d$earliest_rt_start_days)
    psa_gap <- quartiles(d$psa_gap_days)
    km <- survfit(Surv(follow_up_days, !event) ~ 1, d)
    data.frame(sample, molecular_class = label, patients = nrow(d), events = sum(d$event),
               metastasis = sum(d$metastasis_event), death_first = sum(d$death_first),
               PSA_known = sum(is.finite(d$psa)), PSA_gap_q1 = psa_gap[1L], PSA_gap_median = psa_gap[2L], PSA_gap_q3 = psa_gap[3L],
               grade_known = sum(!is.na(d$gleason_high)), grade_high = sum(d$gleason_high == 1L, na.rm = TRUE),
               stage_IV = sum(d$stage_iv_dx), clinical_TN = sum(grepl("^T[0-4]", diagnosis$ca_clin_t_stage[match(d$record_id, diagnosis$record_id)]) &
                                                                 grepl("^N[01]", diagnosis$ca_clin_n_stage[match(d$record_id, diagnosis$record_id)])),
               primary_specimen = sum(d$index_sample_type %in% "Primary tumor"),
               biopsy = sum(d$linked_specimen == "Biopsy"), excision = sum(d$linked_specimen == "Surgical excision"),
               report_after_start = sum(d$report_after_start), gnrh_before = sum(d$gnrh_before),
               followup_median = unname(summary(km)$table["median"]),
               surgery_RT_q1 = exc[1L], surgery_RT_median = exc[2L], surgery_RT_q3 = exc[3L],
               dx_specimen_q1 = dx_specimen[1L], dx_specimen_median = dx_specimen[2L], dx_specimen_q3 = dx_specimen[3L],
               specimen_RT_q1 = spec_rt[1L], specimen_RT_median = spec_rt[2L], specimen_RT_q3 = spec_rt[3L],
               dx_RT_q1 = dx_rt[1L], dx_RT_median = dx_rt[2L], dx_RT_q3 = dx_rt[3L])
  }))
}
save_table(do.call(rbind, Map(group_rows, cohorts, names(cohorts))), "Cohort_and_timing")

km <- do.call(rbind, lapply(names(groups(cohort))[-1L], function(label) {
  d <- groups(cohort)[[label]]
  fit <- survfit(Surv(follow_up_days, event) ~ 1, d, conf.type = "log-log")
  years <- c(2, 5)
  summary_fit <- summary(fit, times = years * 365.25, extend = TRUE)
  data.frame(molecular_class = label, years, n_risk = summary_fit$n.risk,
             mfs = ifelse(summary_fit$n.risk > 0, summary_fit$surv, NA_real_),
             lower = ifelse(summary_fit$n.risk > 0, summary_fit$lower, NA_real_),
             upper = ifelse(summary_fit$n.risk > 0, summary_fit$upper, NA_real_))
}))
save_table(km, "KM_horizons")
save_table(as.data.frame(xtabs(cbind(patients, event) ~ category + interval, transform(complete, patients = 1L))), "Interval_cells")

therapy <- do.call(rbind, lapply(names(drug_patterns), function(label) {
  drugs <- rx_dates[grepl(drug_patterns[[label]], rx_dates$drug), ]
  do.call(rbind, lapply(names(groups(cohort)), function(group) {
    d <- groups(cohort)[[group]]
    x <- drugs[drugs$record_id %in% d$record_id, ]
    count <- function(flag) length(unique(x$record_id[which(flag)]))
    data.frame(molecular_class = group, drug = label, patients = nrow(d), known_RT_end = sum(is.finite(d$first_rt_end)),
               before = count(x$start < x$earliest_rt_start_days),
               overlap = count(x$start < x$earliest_rt_start_days & x$end >= x$earliest_rt_start_days),
               during = count(x$start >= x$earliest_rt_start_days & x$start <= x$first_rt_end),
               after = count(x$start > x$first_rt_end),
               start_on_or_after_unknown_end = count(x$start >= x$earliest_rt_start_days & !is.finite(x$first_rt_end)))
  }))
}))
save_table(therapy, "Systemic_therapy")
save_table(as.data.frame(table(cohort$category, cohort$targets, dnn = c("molecular_class", "target_code")),
                         responseName = "patients"), "RT_targets")

delivery <- do.call(rbind, lapply(names(groups(cohort)), function(label) {
  d <- first[first$record_id %in% groups(cohort)[[label]]$record_id, ]
  dose <- quartiles(d$rt_dose / 100)
  fractions <- quartiles(d$rt_fractions)
  total_dose <- quartiles(d$rt_total_dose / 100)
  data.frame(molecular_class = label, first_day_rows = nrow(d), dose_n = sum(is.finite(d$rt_dose)),
             dose_q1 = dose[1L], dose_median = dose[2L], dose_q3 = dose[3L],
             fractions_n = sum(is.finite(d$rt_fractions)), fractions_q1 = fractions[1L],
             fractions_median = fractions[2L], fractions_q3 = fractions[3L],
             total_n = sum(is.finite(d$rt_total_dose)), total_q1 = total_dose[1L],
             total_median = total_dose[2L], total_q3 = total_dose[3L])
}))
save_table(delivery, "RT_delivery")

variants <- audit$read_records("private_inputs/genie_bpc_index_target_calls_case_normalized.csv")
terms <- c("Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site",
           "Translation_Start_Site", "Nonstop_Mutation")
truncating <- variants[variants$record_id %in% cohort$record_id &
                         tolower(trimws(variants$Mutation_Status)) %in% "somatic" &
                         variants$Variant_Classification %in% terms, ]
stopifnot(setequal(truncating$record_id, cohort$record_id[cohort$class_trunc == 1L]))
ddr <- c("BRCA1", "BRCA2", "ATM", "CHEK2", "PALB2", "CDK12")
by_gene <- do.call(rbind, lapply(split(truncating, truncating$Hugo_Symbol), function(d) {
  data.frame(gene = d$Hugo_Symbol[1L], pathway = ifelse(d$Hugo_Symbol[1L] %in% ddr, "DDR", "MMR/replication"),
             patients = length(unique(d$record_id)), alterations = nrow(d))
}))
save_table(by_gene, "Truncating_genes")
has_ddr <- unique(truncating$record_id[truncating$Hugo_Symbol %in% ddr])
has_mmr <- unique(truncating$record_id[!truncating$Hugo_Symbol %in% ddr])
save_table(data.frame(total = length(union(has_ddr, has_mmr)), DDR_only = length(setdiff(has_ddr, has_mmr)),
                      MMR_only = length(setdiff(has_mmr, has_ddr)), both = length(intersect(has_ddr, has_mmr))), "Truncating_pathways")

panel <- audit$base$index_seq_assay_id[match(cohort$record_id, audit$base$record_id)]
save_table(aggregate(rep(1L, nrow(cohort)), list(institution = cohort$institution, panel = panel), sum), "Institution_panels")
center_info <- do.call(rbind, lapply(split(cohort, cohort$institution), function(d) {
  data.frame(institution = d$institution[1L], parent_patients = sum(focus$institution == d$institution[1L]),
             parent_RT = sum(treated$institution == d$institution[1L]), patients = nrow(d), events = sum(d$event),
             distant_metastasis = sum(d$metastasis_event), death_first = sum(d$death_first),
             stage_IV = sum(d$stage_iv_dx), primary_specimen = sum(d$index_sample_type %in% "Primary tumor"),
             PSA_known = sum(is.finite(d$psa)), followup_median = unname(summary(survfit(Surv(follow_up_days, !event) ~ 1, d))$table["median"]))
}))
save_table(center_info, "Institutions")

writeLines(c(R.version.string, paste("survival", packageVersion("survival")),
             "Eligible: 140 patients with 64 MFS events. Clinical Gleason observed: 134 with 60.",
             paste("Specimen on RT start date:", sum(cohort$rt_delay_days == 0L)),
             paste("Stereotactic planning codes:", sum(cohort$stereotactic_plan)),
             "Run verify_primary.R to independently check the primary estimates.",
             "Primary model: patient-cluster sandwich Wald inference for all seven terms. See robust_lower, robust_upper and robust_p in Cox_results.csv.",
             "Model-based inference from the same fit is reported alongside it. Secondary models retain their previously reported model-based inference.",
             "PSA imputation uses 100 donor draws, five donors, and Barnard-Rubin degrees of freedom."),
           file.path(out, "Run_QC.txt"))
