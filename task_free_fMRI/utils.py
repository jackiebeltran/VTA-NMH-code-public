# All functions
# Mu Li, 2024

import numpy as np
import pandas as pd
import pingouin as pg
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests

import config


def load_clinical(sheet="Sheet1"):
    df = pd.read_excel(config.CLINICAL_XLSX, sheet_name=sheet).dropna()
    df["K01_SUBID"] = df["K01_SUBID"].astype(int)
    df["MDD"] = 1 - df["group"]
    return df


def load_edge_data():
    cov = load_clinical()
    flat = pd.read_csv(config.DERIV_DIR / "K01_Important_Variable_Means_Flattened.csv")
    flat = flat.rename(columns={"SubjList": "K01_SUBID"})
    seed = config.DEPNA_SEED
    edges = [c for c in flat.columns if seed in c and c != f"{seed}*{seed}"]
    return cov.merge(flat, on="K01_SUBID", how="inner"), edges


def edge_label(col):
    a, b = col.split("*")
    return f"{config.ROI_LABELS[b]} to {config.ROI_LABELS[a]}"


def load_depna_degrees(kind):
    fname = {"influencing": "K01_SLI_all.csv", "influenced": "K01_SLD_all.csv"}[kind]
    d = pd.read_csv(config.DERIV_DIR / fname)
    d = d.rename(columns={"SubjList": "K01_SUBID"})
    d["K01_SUBID"] = d["K01_SUBID"].astype(int)
    return d[["K01_SUBID", config.DEPNA_SEED]].rename(columns={config.DEPNA_SEED: "degree"})


def merge_depna(df, kind):
    deg = load_depna_degrees(kind)
    ref = deg[deg.K01_SUBID.isin(load_clinical()["K01_SUBID"])]
    z = (ref["degree"] - ref["degree"].mean()) / ref["degree"].std()
    excluded = ref.loc[z.abs() > config.OUTLIER_SD, "K01_SUBID"].tolist()
    m = df.merge(deg, on="K01_SUBID", how="inner")
    return m[~m.K01_SUBID.isin(excluded)].copy(), excluded


def fdr(pvals):
    return multipletests(np.asarray(pvals, dtype=float), method="fdr_bh")[1]


def drop_constant(df, covars, min_minority=1):
    keep = []
    for c in covars:
        counts = df[c].value_counts()
        if len(counts) > 1 and (len(df) - counts.iloc[0]) >= min_minority:
            keep.append(c)
    return keep


def partial_corr(df, x, y, covars, min_minority=1, z_crit=None):
    d = df[[x, y] + covars].dropna()
    covars = drop_constant(d, covars, min_minority)
    res = pg.partial_corr(data=d, x=x, y=y, covar=covars)
    pcol = "p-val" if "p-val" in res.columns else "p_val"
    r, p, n, k = res["r"].iloc[0], res[pcol].iloc[0], len(d), len(covars)
    z, se = np.arctanh(r), 1 / np.sqrt(n - k - 3)
    zc = stats.norm.ppf(0.975) if z_crit is None else z_crit
    return {"n": n, "r": r, "df": n - k - 2, "p": p, "R2": r ** 2,
            "CI_low": np.tanh(z - zc * se), "CI_high": np.tanh(z + zc * se),
            "covariates": ", ".join(covars)}


def ols(df, y, predictor, covars):
    d = df[[y, predictor] + covars].dropna()
    X = sm.add_constant(d[[predictor] + covars])
    fit = sm.OLS(d[y], X).fit()
    t, dfr = fit.tvalues[predictor], fit.df_resid
    lo, hi = fit.conf_int().loc[predictor]
    return {"n": int(fit.nobs), "beta": fit.params[predictor], "t": t, "df": int(dfr),
            "p": fit.pvalues[predictor], "CI_low": lo, "CI_high": hi,
            "partial_R2": t ** 2 / (t ** 2 + dfr), "model_R2": fit.rsquared}


def save(df, name, decimals=3):
    path = config.RESULTS_DIR / name
    df.round(decimals).to_csv(path, index=False)
    print(f"\n=== {name} ===")
    with pd.option_context("display.width", 200, "display.max_columns", 30):
        print(df.round(decimals).to_string(index=False))
    return path
