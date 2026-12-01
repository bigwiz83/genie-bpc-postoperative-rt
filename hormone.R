# Dated hormone histories for the already-audited MFS cohort.
# All dates are offsets from the same index prostate cancer diagnosis.
hormone_drugs <- function(patients, audit) {
  keys <- c("record_id", "ca_seq")
  key_table <- audit$cancer[match(patients$record_id, audit$cancer$record_id), keys]
  key_table$origin <- patients$analysis_entry_abs_day
  key_table$end <- patients$endpoint_end_abs_day
  key_table$rt <- ifelse(patients$rt_primary_pelvic == 1L, patients$earliest_rt_start_days, Inf)
  stopifnot(identical(key_table$record_id, patients$record_id))
  regimens <- audit$read_records("data/genie_bpc/raw/regimen_cancer_level_dataset.csv")
  joined <- merge(key_table, regimens, by = keys)
  data <- do.call(rbind, lapply(seq_len(5L), function(i) {
    data.frame(
      joined[, c("record_id", "origin", "end", "rt")],
      name = tolower(trimws(joined[[paste0("drugs_drug_", i)]])),
      start = joined[[paste0("dx_drug_start_int_", i)]],
      stop = joined[[paste0("dx_drug_end_int_", i)]],
      last = joined[[paste0("dx_drug_end_or_lastadm_int_", i)]],
      discontinued = joined$drugs_dc_ynu
    )
  }))
  gnrh <- grepl("leuprolide|goserelin|goserlin|degarelix|relugolix|triptorelin|histrelin|lhrh agonist",
                data$name)
  arpi <- grepl("abiraterone|enzalutamide|apalutamide|darolutamide", data$name)
  data$drug_class <- ifelse(gnrh, "GnRH", "ARPI")
  data[gnrh | arpi, ]
}
