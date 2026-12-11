# 10) Sex hormones and anhedonia
# Mu Li, 2024

import pandas as pd

import config
from utils import fdr, load_clinical, partial_corr, save

COVS = config.COVARIATES + ["MDD"]


def main():
    df = load_clinical("hormone")
    rows = []
    for hormone in ["Estradiol", "TotalTestos"]:
        block = [{"hormone": hormone, "scale": s, **partial_corr(df, hormone, s, COVS)}
                 for s in ["TEPSA", "TEPSC"]]
        for b, q in zip(block, fdr([b["p"] for b in block])):
            b["p_FDR"] = q
        rows += block
    save(pd.DataFrame(rows), "TableS18_hormone_TEPS.csv")


if __name__ == "__main__":
    main()
