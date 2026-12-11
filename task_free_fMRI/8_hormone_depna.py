# 8) Sex hormones and VTA network dominance
# Mu Li, 2024

import pandas as pd

import config
from utils import load_clinical, merge_depna, partial_corr, save

COVS = config.COVARIATES + ["MDD"]
GROUPS = {"Full sample": None, "MDD": 1}
SEXES = {"All": None, "Female": 1, "Male": 0}


def run(hormone):
    df = load_clinical("hormone")
    rows = []
    for g, gval in GROUPS.items():
        for s, sval in SEXES.items():
            for kind in ["influenced", "influencing"]:
                d, _ = merge_depna(df, kind)
                if gval is not None:
                    d = d[d.MDD == gval]
                if sval is not None:
                    d = d[d.SUB_gender_1_F_0_M == sval]
                rows.append({"group": g, "sex": s, "degree": kind,
                             **partial_corr(d, hormone, "degree", COVS)})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    save(run("Estradiol"), "TableS17_Fig4AB_depna_estradiol.csv")
    save(run("TotalTestos"), "TableS20_depna_testosterone.csv")
