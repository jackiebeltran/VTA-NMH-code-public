# 3) VTA network dominance and anhedonia
# Mu Li, 2024

import numpy as np
import pandas as pd

import config
from utils import edge_label, fdr, load_clinical, load_edge_data, merge_depna, ols, save

COVS = config.COVARIATES
MODELS = {"without group": COVS, "with group": COVS + ["MDD"]}


def degree_teps():
    df = load_clinical()
    rows = []
    for model, covs in MODELS.items():
        for kind in ["influencing", "influenced"]:
            d, excluded = merge_depna(df, kind)
            block = [{"model": model, "degree": kind, "predictor": s,
                      "n_MDD": int(d.MDD.sum()), **ols(d, "degree", s, covs)}
                     for s in ["TEPSA", "TEPSC"]]
            p_fdr = fdr(np.round([b["p"] for b in block], 3))
            for b, q in zip(block, p_fdr):
                b["p_FDR"] = q
            rows += block
    save(pd.DataFrame(rows), "TableS3_Fig1H_depna_degree_TEPS.csv")


def edge_teps():
    d, edges = load_edge_data()
    rows = []
    for model, covs in MODELS.items():
        for s in ["TEPSA", "TEPSC"]:
            block = [{"model": model, "predictor": s, "edge": edge_label(e), **ols(d, e, s, covs)}
                     for e in edges]
            for b, q in zip(block, fdr([b["p"] for b in block])):
                b["p_FDR"] = q
            rows += block
    save(pd.DataFrame(rows), "TableS1_FigS2_depna_edges_TEPS.csv")


if __name__ == "__main__":
    degree_teps()
    edge_teps()
