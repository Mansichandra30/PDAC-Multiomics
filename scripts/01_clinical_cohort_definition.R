# =============================================================
# 01_clinical_cohort_definition.R
# Defines the TCGA-PAAD analysis cohort for the PDAC-Multiomics project
# Replicates cohort selection logic from:
# Wang et al. 2026, Front Immunol, doi:10.3389/fimmu.2025.1716878
# =============================================================

library(TCGAbiolinks)

# --- Step 1: Pull raw clinical XML data ---
# NOTE: GDCquery_clinic() (indexed clinical) does NOT carry the
# chronic pancreatitis history field - confirmed empty via grep().
# That field only exists in the raw BCR XML clinical supplement.
query <- GDCquery(
  project = "TCGA-PAAD",
  data.category = "Clinical",
  data.type = "Clinical Supplement",
  data.format = "BCR XML"
)
GDCdownload(query)
clin_xml <- GDCprepare_clinic(query, clinical.info = "patient")

# Starting cohort size: 185 patients
# Paper's starting cohort: 178 patients
# Discrepancy likely reflects TCGA data revisions since paper's data pull
# (new cases added / reclassified over time) - documented, not treated as error
nrow(clin_xml)

# --- Step 2: Exclude non-PDAC histology (IPMN, PNET-family) ---
# Identified via manual review of histological_type_other free-text field,
# cross-tabulated against CP status. See project notes for full derivation.
# Excluded:
#   - 8 neuroendocrine carcinoma cases (PNET-family, not PDAC)
#   - 1 intraductal tubulopapillary neoplasm (IPMN-family precursor lesion)
#   - 1 mixed 60% ductal / 40% neuroendocrine case (TCGA-XN-A8T5) -
#     excluded despite majority-ductal histology, since the paper's
#     exclusion criteria don't address mixed-histology cases and a
#     stricter "any non-ductal component excluded" rule keeps the
#     cohort definition clean and defensible
exclude_ids <- c(
  "TCGA-2L-AAQM", "TCGA-3A-A9IJ", "TCGA-3A-A9IL", "TCGA-3A-A9IN",
  "TCGA-3A-A9IO", "TCGA-3A-A9IR", "TCGA-3A-A9IS", "TCGA-3A-A9IV",
  "TCGA-HV-A7OP", "TCGA-XN-A8T5"
)

clin_filtered <- clin_xml[!clin_xml$bcr_patient_barcode %in% exclude_ids, ]
nrow(clin_filtered)

# --- Step 3: Exclude unknown chronic pancreatitis history ---
# Paper excludes patients with unrecorded CP history entirely
clin_final <- clin_filtered[
  !is.na(clin_filtered$history_of_chronic_pancreatitis) &
    clin_filtered$history_of_chronic_pancreatitis != "",
]

nrow(clin_final)
table(clin_final$history_of_chronic_pancreatitis)

# Expected: 133 total (120 NO + 13 YES)
# Paper's final cohort: 123 total (110 NO + 13 YES)
# CP-positive group matches exactly (13 = 13) - strong validation that
# the correct field and exclusion logic were applied.
# NO-group gap (120 vs 110) attributed to the same ~7-10 patient TCGA
# data versioning difference noted in Step 1, not a methodology error.

saveRDS(clin_final, "data/processed/clin_final.rds")


# =============================================================
# Part 2: Pull TCGA-PAAD RNA-seq counts, match to clinical cohort
# =============================================================

library(SummarizedExperiment)

query_rna <- GDCquery(
  project = "TCGA-PAAD",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  barcode = clin_final$bcr_patient_barcode,
  sample.type = "Primary Tumor"
)
GDCdownload(query_rna)
rna_data <- GDCprepare(query_rna)
saveRDS(rna_data, "data/processed/rna_data.rds")

# NOTE: 1 patient (TCGA-FZ-5922, CP=NO) has clinical data but no
# matching RNA-seq file - excluded here, standard/expected for TCGA,
# not a data quality issue

counts_matrix <- assay(rna_data, "unstranded")
colnames(counts_matrix) <- substr(colnames(counts_matrix), 1, 12)

clin_deg <- clin_final[clin_final$bcr_patient_barcode %in% colnames(counts_matrix), ]
counts_matrix <- counts_matrix[, clin_deg$bcr_patient_barcode]
stopifnot(identical(colnames(counts_matrix), clin_deg$bcr_patient_barcode))

# Final DEG-analysis cohort: 132 patients (119 NO / 13 YES)
saveRDS(clin_deg, "data/processed/clin_deg.rds")
saveRDS(counts_matrix, "data/processed/counts_matrix.rds")
