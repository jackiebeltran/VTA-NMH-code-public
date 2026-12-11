# 2) VTA network dominance in MDD vs HC
# Mu Li, 2024

import pandas as pd

import config
from utils import edge_label, fdr, load_clinical, load_edge_data, merge_depna, ols, save

COVS = config.COVARIATES


def degree_group():
    df = load_clinical()
    rows = []
    for kind in ["influencing", "influenced"]:
        d, excluded = merge_depna(df, kind)
        res = ols(d, "degree", "MDD", COVS)
        rows.append({"degree": kind, "n_HC": int((d.MDD == 0).sum()), "n_MDD": int(d.MDD.sum()),
                     "excluded_>3SD": excluded, **res})
    save(pd.DataFrame(rows), "Fig1FG_depna_degree_MDDvsHC.csv")


def edge_group():
    d, edges = load_edge_data()
    rows = [{"edge": edge_label(e), **ols(d, e, "MDD", COVS)} for e in edges]
    out = pd.DataFrame(rows)
    out.insert(out.columns.get_loc("p") + 1, "p_FDR", fdr(out["p"]))
    save(out, "TableS1_depna_edges_MDDvsHC.csv")


if __name__ == "__main__":
    degree_group()
    edge_group()
