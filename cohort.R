raw_dir <- Sys.getenv("GENIE_RAW", "data/raw")
no_rt_label <- "No recorded post-anchor RT"
pelvic_label <- "Primary/pelvic only"
class_levels <- c("No panel alteration", "Non-truncating only", "Truncating")
institutions <- c("DFCI","MSK","UHN","VICC")
bin <- function(x) {
  value <- tolower(trimws(as.character(x)))
  stopifnot(all(value %in% c("true", "t", "1", "1.0", "false", "f", "0", "0.0")))
  as.integer(value %in% c("true", "t", "1", "1.0"))
}
agree <- function(a, b, tolerance = 1e-8) {
  identical(dim(a), dim(b)) &&
    isTRUE(all.equal(unname(a), unname(b), tolerance = tolerance,
                     check.attributes = FALSE))
}

first_course_context <- function(treated, courses) {
  # Join at the exact first date and combine site flags across same-day courses.
  first_courses <- merge(
    treated[, c("record_id", "earliest_rt_start_days")],
    courses[, c("record_id", "dx_rt_start_days", "has_primary_pelvic_site",
                "has_extra_prostatic_site")],
    by.x = c("record_id", "earliest_rt_start_days"),
    by.y = c("record_id", "dx_rt_start_days")
  )
  stopifnot(setequal(first_courses$record_id, treated$record_id))
  site_flags <- aggregate(
    cbind(pelvic = bin(first_courses$has_primary_pelvic_site),
          other = bin(first_courses$has_extra_prostatic_site)),
    list(record_id = first_courses$record_id), max
  )
  context <- with(site_flags, ifelse(
    pelvic == 1L,
    ifelse(other == 1L, "Primary/pelvic + extra-prostatic", pelvic_label),
    ifelse(other == 1L, "Extra-prostatic only", "Site not recorded")
  ))
  context[match(treated$record_id, site_flags$record_id)]
}

landmark <- function(frame, day) {
  risk <- frame[frame$stop_days > day, ]
  risk$late_rt <- risk$rt_primary_pelvic == 1L & risk$rt_delay_days > day
  risk$rt_primary_pelvic <- as.integer(
    risk$rt_primary_pelvic == 1L & risk$rt_delay_days <= day
  )
  risk$trunc_x_rt <- risk$class_trunc * risk$rt_primary_pelvic
  risk$nontrunc_x_rt <- risk$class_nontrunc * risk$rt_primary_pelvic
  risk$stop_days <- risk$stop_days - day
  stopifnot(
    !anyNA(risk$rt_primary_pelvic), !anyDuplicated(risk$record_id),
    all(risk$stop_days > 0),
    all(!risk$late_rt | risk$rt_primary_pelvic == 0L),
    sum(risk$event) + sum(frame$event[frame$stop_days <= day]) == sum(frame$event)
  )
  risk
}

paths <- c(
  "data/genie_bpc/raw/cancer_level_dataset_index.csv",
  "data/genie_bpc/raw/cancer_panel_test_level_dataset.csv",
  "data/genie_bpc/raw/patient_level_dataset.csv",
  "data/genie_bpc/raw/ca_radtx_dataset.csv",
  "private_inputs/genie_bpc_common_genomic_anchor_cohort.csv"
)
read_records <- function(path) {
  read.csv(sub("^data/genie_bpc/raw/", paste0(raw_dir, "/"), path), check.names = FALSE, colClasses = c(record_id = "character"))
}
cancer <- read_records(paths[1L])
tests <- read_records(paths[2L])
vital <- read_records(paths[3L])
rt <- read_records(paths[4L])
base <- read_records(paths[5L])
stopifnot(!anyDuplicated(cancer$record_id), !anyDuplicated(vital$record_id), !anyDuplicated(base$record_id))

index_keys <- cancer[, c("record_id", "ca_seq")]
test_rows <- merge(index_keys, tests[nzchar(tests$cpt_genie_sample_id) &
                      !is.na(tests$cpt_genie_sample_id) & is.finite(tests$dx_path_proc_cpt_days), ],
                   by = c("record_id", "ca_seq"))
test_rows <- test_rows[order(test_rows$record_id, test_rows$dx_path_proc_cpt_days,
                             test_rows$dx_cpt_rep_days, test_rows$cpt_number), ]
index_test <- test_rows[!duplicated(test_rows$record_id), ]
cancer <- cancer[match(base$record_id, cancer$record_id), ]
index_test <- index_test[match(base$record_id, index_test$record_id), ]
vital <- vital[match(base$record_id, vital$record_id), ]
origin <- index_test$dx_path_proc_cpt_days
report <- index_test$dx_cpt_rep_days
os_end <- ifelse(cancer$os_dx_status == 1L, vital$hybrid_death_int, vital$dob_lastalive_int) -
  cancer$dob_ca_dx_days
stopifnot(
  identical(base$record_id, index_test$record_id),
  identical(base$record_id, cancer$record_id),
  identical(base$record_id, vital$record_id),
  all(index_test$cpt_genie_sample_id == base$index_sample_id),
  all(origin == base$analysis_anchor_sample_proc_days),
  all(report == base$index_report_day),
  all(report - origin == index_test$path_proc_cpt_rep_days),
  all(index_test$dob_cpt_report_days - report == cancer$dob_ca_dx_days),
  all(os_end == cancer$tt_os_dx_days & os_end > origin)
)

index_rt <- merge(index_keys, rt, by = c("record_id", "ca_seq"))
site_cols <- grep("^rt_site___", names(index_rt), value = TRUE)
pelvic_cols <- paste0("rt_site___", c(6L, 7L, 64L, 65L))
site_recorded <- function(data, cols) {
  present <- lapply(data[, cols, drop = FALSE], function(x) !is.na(x) & nzchar(x))
  rowSums(as.data.frame(present)) > 0
}
index_rt$has_primary_pelvic_site <- site_recorded(index_rt, pelvic_cols)
index_rt$has_extra_prostatic_site <- site_recorded(index_rt, setdiff(site_cols, pelvic_cols))
first_dates <- aggregate(dx_rt_start_days ~ record_id, index_rt, min)
first_rt <- first_dates$dx_rt_start_days[match(base$record_id, first_dates$record_id)]
reported_met <- cancer$dx_to_dmets_days
met_at_diagnosis <- !is.na(cancer$ca_dmets_yn) & cancer$ca_dmets_yn == "Yes"
reported_met[met_at_diagnosis] <- 0
met_cols <- grep("^dx_to_dist_mets_.+_days$", names(cancer), value = TRUE)
met_flags <- sub("_days$", "", sub("^dx_to_", "", met_cols))
stopifnot(all(met_flags %in% names(cancer)))
site_dates <- Map(function(date, flag) {
  ifelse(!is.na(flag) & flag == 1L & is.finite(date) & date >= 0, date, NA_real_)
}, cancer[met_cols], cancer[met_flags])
dated_met <- do.call(pmin, c(site_dates, list(na.rm = TRUE)))
stopifnot(all(reported_met <= dated_met | is.na(reported_met) | is.na(dated_met)))
fill_met <- is.na(reported_met) & is.finite(dated_met)
adjudicated_met <- reported_met
adjudicated_met[fill_met] <- dated_met[fill_met]
stopifnot(all(is.na(adjudicated_met) | adjudicated_met <= os_end))

add_terms <- function(frame) {
  frame$class_trunc <- bin(frame$any_target_truncating)
  frame$class_nontrunc <- as.integer(bin(frame$ddr6_candidate) == 1L |
                                     bin(frame$mmr10_candidate) == 1L) - frame$class_trunc
  frame$molecular_class <- factor(
    class_levels[1L + frame$class_nontrunc + 2L * frame$class_trunc],
    levels = class_levels
  )
  frame$rt_primary_pelvic <- as.integer(frame$rt_context_pattern == pelvic_label)
  frame$nontrunc_x_rt <- frame$class_nontrunc * frame$rt_primary_pelvic
  frame$trunc_x_rt <- frame$class_trunc * frame$rt_primary_pelvic
  frame$age_per_10_years <- frame$age_dx / 10
  for (site in institutions[-1L]) {
    frame[[paste0("institution_", site)]] <- as.integer(frame$institution == site)
  }
  frame
}

fit_frame <- function(met, rt_day, courses) {
  keep <- (is.na(rt_day) | rt_day >= origin) & (is.na(met) | met > origin)
  end <- pmin(met, os_end, na.rm = TRUE)
  eligible <- base[keep, ]
  eligible$analysis_entry_abs_day <- origin[keep]
  eligible$report_day <- report[keep]
  eligible$endpoint_end_abs_day <- end[keep]
  eligible$start_days <- 0
  eligible$stop_days <- (end - origin)[keep]
  eligible$metastasis_event <- as.integer((!is.na(met) & met <= os_end)[keep])
  eligible$event <- as.integer(eligible$metastasis_event == 1L | cancer$os_dx_status[keep] == 1L)
  eligible$earliest_rt_start_days <- rt_day[keep]
  eligible$rt_delay_days <- rt_day[keep] - origin[keep]
  eligible$rt_context_pattern <- no_rt_label
  pre_end <- which(rt_day[keep] < end[keep])
  eligible$rt_context_pattern[pre_end] <- first_course_context(eligible[pre_end, ], courses)
  add_terms(eligible)
}

corrected_full <- fit_frame(adjudicated_met, first_rt, index_rt)
focus_filter <- function(d) {
  d[d$rt_context_pattern %in% c(pelvic_label, no_rt_label), ]
}
corrected_focus <- focus_filter(corrected_full)
