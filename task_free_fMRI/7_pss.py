# 7) Perceived stress, VTA network dominance and functional connectivity
# Mu Li, 2026

import pandas as pd

import config
from utils import fdr, load_clinical, merge_depna, partial_corr, save

SAMPLES = {"Full sample": None, "MDD": 1, "HC": 0}


def covariates(sample):
    return [c for c in config.COVARIATES if not (sample == "HC" and c == "Medication_1_yes_0_no")]


def subset(df, sample):
    return df if SAMPLES[sample] is None else df[df.MDD == SAMPLES[sample]]


def main():
    df = load_clinical()

    rows = []
    for kind in ["influencing", "influenced"]:
        d, _ = merge_depna(df, kind)
        for sample in SAMPLES:
            rows.append({"degree": kind, "sample": sample,
                         **partial_corr(subset(d, sample), "degree", "PSS_score", covariates(sample))})
    save(pd.DataFrame(rows), "TableS14a_depna_PSS.csv")

    rows = []
    for sample in SAMPLES:
        block = [{"sample": sample, "ROI": config.ROI_LABELS[roi],
                  **partial_corr(subset(df, sample), roi, "PSS_score", covariates(sample))}
                 for roi in config.FC_ROIS]
        for b, q in zip(block, fdr([b["p"] for b in block])):
            b["p_FDR"] = q
        rows += block
    save(pd.DataFrame(rows), "TableS14b_fc_PSS.csv")


if __name__ == "__main__":
    main()
