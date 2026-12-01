# Somatic DNA repair alterations and metastasis-free survival after postoperative radiotherapy

Analysis code for the GENIE-BPC Prostate v1.0-public study by Bum-Sup Jang and Eunji Kim. The primary endpoint runs from first qualifying postoperative radiotherapy to distant metastasis or death. The specimen-based landmark comparison has a different time origin and treatment contrast.

## Inputs and environment

Obtain the authorized clinical and mutation files for GENIE-BPC Prostate v1.0-public through the [GENIE-BPC portal](https://genie.synapse.org/Explore/GENIE-BPC). Keep the original filenames in a local directory. Set the environment variable GENIE_RAW to its absolute path or place the files in data/raw under this folder. Use R 4.5.1 with survival 3.8.3 and Python 3.10+ with pandas and NumPy. Patient-level files and derived genomic intermediates are not distributed.

## Reproduce the analyses

Run the following from this directory:

```sh
python prepare_genomics.py
Rscript --vanilla clinical_figures.R
Rscript --vanilla verify_primary.R
Rscript --vanilla Genomic_landmark_RT_comparison.R
Rscript --vanilla postoperative_matching.R
```

For the ClinVar sensitivity analysis, supply the local GRCh37 ClinVar VCF with fileDate 20261122 (or its corresponding panel subset). The first argument is the path to the Rscript executable.

```sh
python clinvar_postoperative.py Rscript /path/to/clinvar_GRCh37.vcf.gz
```

The primary script reconstructs the cohort, estimates survival, fits the institution-stratified Cox model and performs sensitivity analyses, including 100 predictive mean matching imputations. Clinical figures and local aggregate tables are written to figures/ and results/. The independent Breslow calculation verifies all seven primary coefficients, the observed-information covariance and the patient-level sandwich covariance. The landmark script uses days 180, 365 and 730 after specimen collection. The postoperative matching script addresses the additional reviewer comparison using elapsed time since surgery.

Expected checkpoints for this release: 502 patients in the specimen-based comparison, 140 postoperative RT recipients with 64 events, and 134 patients with 60 events in the primary Cox model. For truncating versus no detected alteration, the primary adjusted HR is 2.24 (patient-level robust 95% CI 1.08 to 4.65).
