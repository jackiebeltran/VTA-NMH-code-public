# 5) VTA-to-ROI functional connectivity and anhedonia
# Mu Li, 2024

import pandas as pd

import config
from utils import fdr, load_clinical, partial_corr, save


def run(covs):
    df = load_clinical()
    rows = []
    for scale in ["TEPSA", "TEPSC"]:
        block = [{"scale": scale, "ROI": config.ROI_LABELS[roi], **partial_corr(df, roi, scale, covs, z_crit=1.96)}
                 for roi in config.FC_ROIS]
        for b, q in zip(block, fdr([b["p"] for b in block])):
            b["p_FDR"] = q
        rows += block
    return pd.DataFrame(rows)


if __name__ == "__main__":
    save(run(config.COVARIATES), "TableS4_Fig1IK_fc_TEPS.csv")
    save(run(config.COVARIATES + ["MDD"]), "TableS5_fc_TEPS_with_group.csv")
