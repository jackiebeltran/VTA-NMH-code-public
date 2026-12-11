# Mu Li, 2024

import os
from pathlib import Path

REPO_DIR = Path(__file__).resolve().parents[1]
DATA_DIR = Path(os.environ.get("VTA_DEPNA_DATA", REPO_DIR / "data"))
DERIV_DIR = REPO_DIR / "derivatives"
RESULTS_DIR = REPO_DIR / "results"

TS_DIR = DATA_DIR / "tsdata"
SUBJECT_LIST = DATA_DIR / "subject_list.txt"
ROI_LIST = DATA_DIR / "ROIs_names_K01.csv"
CLINICAL_XLSX = DATA_DIR / "VTA_mni-ROI_analysis_blur3_anxdep.xlsx"

COVARIATES = ["SUB_gender_1_F_0_M", "SUB_Age", "Medication_1_yes_0_no", "Daw"]

FC_ROIS = ["cg_3", "cg_25_2", "dmPFC3", "hipp_thr", "rl_accumbens", "vmPFC2", "LBamyg"]

DEPNA_SEED = "VTA_mni"

ROI_LABELS = {
    "VTA_mni": "VTA",
    "rl_accumbens": "NAc",
    "vmPFC2": "vmPFC",
    "dmPFC3": "dmPFC",
    "cg25_2": "sgACC", "cg_25_2": "sgACC",
    "cg_3": "plACC",
    "hipp_thr": "Hippocampus",
    "amyg": "BLA", "LBamyg": "BLA",
}

OUTLIER_SD = 3

for d in (DERIV_DIR, RESULTS_DIR):
    d.mkdir(exist_ok=True)
