path <- file.path(Sys.getenv("GENIE_RAW", "data/raw"), "pathology_report_level_dataset.csv")
if (!exists("audit", inherits = FALSE)) {
  audit <- new.env()
  sys.source("cohort.R", audit)
}
focus <- audit$corrected_focus
reports <- read.csv(path, check.names = FALSE, colClasses = c(record_id = "character"))
tests <- audit$index_test[match(focus$record_id, audit$index_test$record_id), ]
diagnoses <- audit$cancer[match(focus$record_id, audit$cancer$record_id), ]
keys <- c("cohort", "record_id", "path_proc_number", "path_rep_number")
sites <- grep("^path_site[0-9]+$", names(reports), value = TRUE)
stopifnot(length(sites) > 0L, all(c(keys, "path_proc_int", "path_proc") %in% names(reports)),
          identical(focus$record_id, tests$record_id), identical(focus$record_id, diagnoses$record_id),
          all(tolower(reports$cohort) == "prostate"),
          "release_version" %in% names(reports), all(reports$release_version == "1.0-public"))

is_prostate <- function(value) {
  grepl("(^|[^A-Z0-9])C61([.]?9)?([^A-Z0-9]|$)|^PROSTATE( GLAND)?$",
        toupper(trimws(as.character(value))))
}
reports$prostate_site <- rowSums(vapply(reports[sites], is_prostate,
                                        logical(nrow(reports)))) > 0L
reports$procedure <- tolower(trimws(reports$path_proc))
reports <- unique(reports[, c(keys, "path_proc_int", "procedure", "prostate_site")])
record_key <- function(d) {
  complete <- complete.cases(d[, keys])
  value <- do.call(paste, c(d[, keys], sep = "|"))
  value[!complete] <- NA_character_
  value
}
report_keys <- record_key(reports)
stopifnot(!anyDuplicated(report_keys[!is.na(report_keys)]))
matched <- match(record_key(tests), report_keys, incomparables = NA_character_)
available <- !is.na(matched)
linked_relative_day <- reports$path_proc_int[matched] - diagnoses$dob_ca_dx_days
date_agrees <- available & is.finite(linked_relative_day) &
  linked_relative_day == focus$analysis_entry_abs_day
linked_proc <- reports$procedure[matched]
focus$linked_specimen <- "Unresolved procedure"
focus$linked_specimen[!available] <- "Unlinked pathology report"
focus$linked_specimen[available & !date_agrees] <- "Linked date unverified"
focus$linked_specimen[date_agrees & linked_proc %in% "biopsy"] <- "Biopsy"
focus$linked_specimen[date_agrees & linked_proc %in% "surgical excision"] <- "Surgical excision"
focus$linked_specimen[date_agrees & linked_proc %in% "other"] <- "Other recorded procedure"
focus$prostatectomy_grade <- grepl("^Gleason score (10|[2-9])$", diagnoses$ca_pros_path_gscore)
focus$no_prostatectomy <- diagnoses$ca_pros_path_gscore %in% "No prostatectomy done"
focus$documented_excision_at_entry <- date_agrees & linked_proc %in% "surgical excision" &
  reports$prostate_site[matched] %in% TRUE & focus$index_sample_type %in% "Primary tumor" &
  focus$prostatectomy_grade

excision <- reports[reports$prostate_site & reports$procedure %in% "surgical excision" &
                      is.finite(reports$path_proc_int), ]
excision_dates <- split(excision$path_proc_int, excision$record_id)
excision_dates <- lapply(excision_dates, function(x) sort(unique(x)))
summarize_path <- function(i) {
  day <- excision_dates[[focus$record_id[i]]]
  diagnosis <- diagnoses$dob_ca_dx_days[i]
  rt <- focus$earliest_rt_start_days[i]
  before_entry <- day[day <= diagnosis + focus$analysis_entry_abs_day[i]]
  before_rt <- if (focus$rt_primary_pelvic[i] == 1L) day[day < diagnosis + rt] else numeric()
  n_before_rt <- length(before_rt)
  data.frame(
    excision_by_specimen = length(before_entry) > 0L,
    prostate_excision_before_rt = n_before_rt > 0L,
    multiple_excision_dates_before_rt = n_before_rt > 1L,
    single_excision_to_rt_days = if (n_before_rt == 1L) diagnosis + rt - before_rt else NA_real_
  )
}
focus <- cbind(focus, do.call(rbind, lapply(seq_len(nrow(focus)), summarize_path)))
focus$coherent_prior_excision <- focus$prostate_excision_before_rt & focus$prostatectomy_grade
focus$contradictory_surgery_record <- focus$prostate_excision_before_rt & focus$no_prostatectomy
