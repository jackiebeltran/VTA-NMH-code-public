# 6) VTA-to-ROI functional connectivity and depressive/anxiety symptoms
# Mu Li, 2024

import pandas as pd

import config
from utils import fdr, load_clinical, partial_corr, save

COVS = config.COVARIATES + ["MDD"]


def main():
    rows = []
    for scale, sheet in [("MADRS", "MADRS_only"), ("STICSA", "Sheet1")]:
        df = load_clinical(sheet)
        block = [{"scale": scale, "ROI": config.ROI_LABELS[roi], **partial_corr(df, roi, scale, COVS)}
                 for roi in config.FC_ROIS]
        for b, q in zip(block, fdr([b["p"] for b in block])):
            b["p_FDR"] = q
        rows += block
    save(pd.DataFrame(rows), "TableS6_fc_MADRS_STICSA.csv")


if __name__ == "__main__":
    main()
