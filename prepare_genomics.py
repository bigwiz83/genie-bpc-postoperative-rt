"""Prepare local genomic inputs from the GENIE-BPC Prostate release."""
from pathlib import Path
from typing import Iterable
import os
import numpy as np
import pandas as pd

RAW = Path(os.environ.get("GENIE_RAW", "data/raw"))
DERIVED = Path("private_inputs")
DDR6_GENES = {"BRCA1", "BRCA2", "ATM", "CHEK2", "PALB2", "CDK12"}
MMR10_GENES = {
    "MLH1", "MSH2", "MSH6", "PMS2", "EPCAM", "PMS1", "MLH3", "EXO1",
    "POLE", "POLD1",
}
TARGET_GENES = DDR6_GENES | MMR10_GENES
PROTEIN_ALTERING = {
    "Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del",
    "Frame_Shift_Ins", "Splice_Site", "In_Frame_Del", "In_Frame_Ins",
    "Translation_Start_Site", "Nonstop_Mutation",
}
TRUNCATING = {
    "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site",
    "Translation_Start_Site", "Nonstop_Mutation",
}
ADT_PATTERN = (
    "leuprolide|goserelin|degarelix|relugolix|triptorelin|histrelin|"
    "bicalutamide|flutamide|nilutamide|enzalutamide|apalutamide|"
    "darolutamide|abiraterone"
)
def read_cbio(name: str) -> pd.DataFrame:
    return pd.read_csv(RAW / name, sep="\t", comment="#", low_memory=False)


def numeric(frame: pd.DataFrame, columns: Iterable[str]) -> None:
    for column in columns:
        frame[column] = pd.to_numeric(frame[column], errors="coerce")


def flatten_adt(regimen: pd.DataFrame) -> pd.DataFrame:
    pieces: list[pd.DataFrame] = []
    for index in range(1, 6):
        pieces.append(
            regimen[[
                "record_id", f"drugs_drug_{index}", f"dx_drug_start_int_{index}",
                f"dx_drug_end_or_lastadm_int_{index}",
            ]].rename(columns={
                f"drugs_drug_{index}": "drug",
                f"dx_drug_start_int_{index}": "drug_start_day",
                f"dx_drug_end_or_lastadm_int_{index}": "drug_end_day",
            })
        )
    drugs = pd.concat(pieces, ignore_index=True).dropna(subset=["drug"])
    drugs = drugs.loc[
        drugs["drug"].str.contains(ADT_PATTERN, case=False, regex=True, na=False)
    ].copy()
    numeric(drugs, ["drug_start_day", "drug_end_day"])
    return drugs


def build_index_genomics() -> tuple[pd.DataFrame, pd.DataFrame]:
    panel = pd.read_csv(RAW / "cancer_panel_test_level_dataset.csv", low_memory=False)
    numeric(panel, ["dx_path_proc_cpt_days", "dx_cpt_rep_days", "cpt_number"])
    panel = panel.loc[
        panel["cpt_genie_sample_id"].notna() & panel["dx_path_proc_cpt_days"].notna()
    ].copy()
    panel = panel.sort_values([
        "record_id", "dx_path_proc_cpt_days", "dx_cpt_rep_days", "cpt_number",
    ])
    index = panel.groupby("record_id", as_index=False).first()
    index = index.rename(columns={
        "dx_path_proc_cpt_days": "analysis_anchor_sample_proc_days",
        "dx_cpt_rep_days": "index_report_day",
        "cpt_genie_sample_id": "index_sample_id",
        "sample_type": "index_sample_type",
        "cpt_seq_assay_id": "index_seq_assay_id",
    })

    sample = read_cbio("data_clinical_sample.txt")
    sample = sample[[
        "SAMPLE_ID", "PATIENT_ID", "HX_HORMONE_RESIST", "SAMPLE_TYPE_DETAILED",
    ]].drop_duplicates(["SAMPLE_ID", "PATIENT_ID"])
    index = index.merge(
        sample,
        left_on=["record_id", "index_sample_id"],
        right_on=["PATIENT_ID", "SAMPLE_ID"],
        how="left",
        validate="one_to_one",
    )

    mutation = read_cbio("data_mutations_extended.txt")
    calls = mutation.loc[
        mutation["Variant_Classification"].isin(PROTEIN_ALTERING)
        & mutation["Hugo_Symbol"].isin(TARGET_GENES)
    ].copy()
    if "Mutation_Status" in calls:
        # GENIE contributing centers use both ``Somatic`` and ``SOMATIC``.
        # Normalize case before filtering so calls from uppercase-reporting
        # institutions are not silently discarded.
        mutation_status = calls["Mutation_Status"].astype("string").str.strip().str.upper()
        calls = calls.loc[mutation_status.eq("SOMATIC") | mutation_status.isna()]
    if "FILTER" in calls:
        calls = calls.loc[calls["FILTER"].eq("PASS") | calls["FILTER"].isna()]
    calls = calls.merge(
        index[["record_id", "index_sample_id"]],
        left_on="Tumor_Sample_Barcode",
        right_on="index_sample_id",
        how="inner",
        validate="many_to_one",
    )

    flags = pd.DataFrame({"record_id": index["record_id"]})
    for column in ("ddr6_candidate", "mmr10_candidate", "any_target_truncating"):
        flags[column] = False
    if not calls.empty:
        grouped = calls.groupby("record_id")
        ddr_ids = set(calls.loc[calls["Hugo_Symbol"].isin(DDR6_GENES), "record_id"])
        mmr_ids = set(calls.loc[calls["Hugo_Symbol"].isin(MMR10_GENES), "record_id"])
        trunc_ids = set(calls.loc[calls["Variant_Classification"].isin(TRUNCATING), "record_id"])
        flags["ddr6_candidate"] = flags["record_id"].isin(ddr_ids)
        flags["mmr10_candidate"] = flags["record_id"].isin(mmr_ids)
        flags["any_target_truncating"] = flags["record_id"].isin(trunc_ids)
        gene_lists = grouped["Hugo_Symbol"].agg(lambda x: ";".join(sorted(set(x)))).rename("index_target_genes")
        flags = flags.merge(gene_lists, on="record_id", how="left")
    else:
        flags["index_target_genes"] = np.nan

    keep = [
        "record_id", "institution", "analysis_anchor_sample_proc_days", "index_report_day",
        "index_sample_id", "index_sample_type", "index_seq_assay_id", "HX_HORMONE_RESIST",
        "SAMPLE_TYPE_DETAILED",
    ]
    index = index[keep].merge(flags, on="record_id", how="left", validate="one_to_one")
    index["metastatic_index_sample"] = (
        index["index_sample_type"].astype(str).str.contains("met", case=False, na=False)
        | index["SAMPLE_TYPE_DETAILED"].astype(str).str.contains("met", case=False, na=False)
    ).astype(int)
    index["crpc_index_sample"] = index["HX_HORMONE_RESIST"].eq("Yes").astype(int)
    return index, calls


def add_baseline_psa(cohort: pd.DataFrame) -> pd.DataFrame:
    tm = pd.read_csv(RAW / "tm_level_dataset.csv", low_memory=False)
    psa = tm.loc[tm["tm_type"].eq("PSA")].copy()
    numeric(psa, ["dx_tm_days", "tm_num_result"])
    psa["psa_ng_ml"] = np.nan
    conventional = psa["tm_result_units"].isin(["ng/mL", "ug/L"])
    psa.loc[conventional, "psa_ng_ml"] = psa.loc[conventional, "tm_num_result"]
    psa.loc[psa["tm_result_units"].eq("ng/dL"), "psa_ng_ml"] = (
        psa.loc[psa["tm_result_units"].eq("ng/dL"), "tm_num_result"] / 100
    )
    psa = psa.loc[psa["dx_tm_days"].notna() & psa["psa_ng_ml"].ge(0)].copy()
    paired = psa.merge(
        cohort[["record_id", "analysis_anchor_sample_proc_days"]], on="record_id", how="inner"
    )
    paired = paired.loc[
        paired["dx_tm_days"].le(paired["analysis_anchor_sample_proc_days"])
        & (paired["analysis_anchor_sample_proc_days"] - paired["dx_tm_days"]).le(365)
    ].sort_values(["record_id", "dx_tm_days"])
    latest = paired.groupby("record_id", as_index=False).tail(1)
    latest = latest[["record_id", "psa_ng_ml"]].rename(
        columns={"psa_ng_ml": "pre_anchor_psa_ng_ml"}
    )
    cohort = cohort.merge(latest, on="record_id", how="left", validate="one_to_one")
    cohort["psa_available_pre_anchor"] = cohort["pre_anchor_psa_ng_ml"].notna().astype(int)
    observed = np.log10(cohort.loc[cohort["pre_anchor_psa_ng_ml"].notna(), "pre_anchor_psa_ng_ml"].clip(lower=0.01))
    median_log = float(observed.median()) if len(observed) else 0.0
    cohort["log10_psa_imputed"] = np.log10(cohort["pre_anchor_psa_ng_ml"].clip(lower=0.01))
    cohort["log10_psa_imputed"] = cohort["log10_psa_imputed"].fillna(median_log)
    return cohort


def build_common_cohort(index: pd.DataFrame) -> pd.DataFrame:
    patient = pd.read_csv(RAW / "patient_level_dataset.csv", low_memory=False)
    cancer = pd.read_csv(RAW / "cancer_level_dataset_index.csv", low_memory=False)
    cancer_columns = [
        "record_id", "age_dx", "stage_dx", "stage_dx_iv", "ca_dmets_yn",
        "dx_to_dmets_days", "pfs_cohort", "pfs_i_or_m_adv_status",
        "tt_pfs_i_or_m_adv_days", "os_dx_status", "tt_os_dx_days",
        "ca_pros_path_gscore",
    ]
    cohort = patient[["record_id", "institution"]].merge(
        cancer[cancer_columns], on="record_id", how="inner", validate="one_to_one"
    ).merge(index, on=["record_id", "institution"], how="inner", validate="one_to_one")
    numeric(cohort, [
        "age_dx", "dx_to_dmets_days", "pfs_i_or_m_adv_status",
        "tt_pfs_i_or_m_adv_days", "os_dx_status", "tt_os_dx_days",
        "analysis_anchor_sample_proc_days",
    ])
    cohort["stage_iv_dx"] = cohort["stage_dx_iv"].eq("Stage IV").astype(int)
    cohort["first_met_day"] = np.where(
        cohort["ca_dmets_yn"].eq("Yes"), 0.0, cohort["dx_to_dmets_days"]
    )
    cohort["os_time_from_anchor_days"] = (
        cohort["tt_os_dx_days"] - cohort["analysis_anchor_sample_proc_days"]
    )

    rt = pd.read_csv(RAW / "ca_radtx_dataset.csv", low_memory=False)
    numeric(rt, ["dx_rt_start_days"])
    first_rt = rt.groupby("record_id", as_index=False)["dx_rt_start_days"].min().rename(
        columns={"dx_rt_start_days": "earliest_rt_start_days"}
    )
    cohort = cohort.merge(first_rt, on="record_id", how="left", validate="one_to_one")
    cohort["prior_rt_before_anchor"] = (
        cohort["earliest_rt_start_days"].notna()
        & cohort["earliest_rt_start_days"].lt(cohort["analysis_anchor_sample_proc_days"])
    ).astype(int)

    regimen = pd.read_csv(RAW / "regimen_cancer_level_dataset.csv", low_memory=False)
    drugs = flatten_adt(regimen).merge(
        cohort[["record_id", "analysis_anchor_sample_proc_days"]], on="record_id", how="inner"
    )
    active = drugs["drug_start_day"].le(drugs["analysis_anchor_sample_proc_days"]) & (
        drugs["drug_end_day"].isna()
        | drugs["drug_end_day"].ge(drugs["analysis_anchor_sample_proc_days"])
    )
    cohort["adt_active_at_anchor"] = cohort["record_id"].isin(
        set(drugs.loc[active, "record_id"])
    ).astype(int)
    cohort = add_baseline_psa(cohort)
    return cohort.loc[cohort["os_time_from_anchor_days"].gt(0)].reset_index(drop=True)



if __name__ == "__main__":
    DERIVED.mkdir(exist_ok=True)
    index, calls = build_index_genomics()
    cohort = build_common_cohort(index)
    cohort.to_csv(DERIVED / "genie_bpc_common_genomic_anchor_cohort.csv", index=False)
    calls.to_csv(DERIVED / "genie_bpc_index_target_calls_case_normalized.csv", index=False)
