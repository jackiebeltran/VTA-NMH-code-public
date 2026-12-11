# 9) Sex hormones and VTA-to-ROI functional connectivity
# Mu Li, 2024

import pandas as pd

import config
from utils import fdr, load_clinical, partial_corr, save

COVS = config.COVARIATES + ["MDD"]
GROUPS = {"Full sample": None, "MDD": 1}
SEXES = {"All": None, "Female": 1, "Male": 0}


def run(hormone):
    df = load_clinical("hormone")
    rows = []
    for g, gval in GROUPS.items():
        for s, sval in SEXES.items():
            d = df
            if gval is not None:
                d = d[d.MDD == gval]
            if sval is not None:
                d = d[d.SUB_gender_1_F_0_M == sval]
            block = [{"group": g, "sex": s, "ROI": config.ROI_LABELS[roi],
                      **partial_corr(d, roi, hormone, COVS, min_minority=1 if sval is None else 2)}
                     for roi in config.FC_ROIS]
            for b, q in zip(block, fdr([b["p"] for b in block])):
                b["p_FDR"] = q
            rows += block
    return pd.DataFrame(rows)


if __name__ == "__main__":
    save(run("Estradiol"), "TableS16_Fig4CE_fc_estradiol.csv")
    save(run("TotalTestos"), "TableS19_fc_testosterone.csv")
