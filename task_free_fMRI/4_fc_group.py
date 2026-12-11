# 4) VTA-to-ROI functional connectivity in MDD vs HC
# Mu Li, 2024

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import normaltest
from statsmodels.robust import norms
from statsmodels.tools.eval_measures import rmse

import config
from utils import fdr, load_clinical, save

FULL = "{y} ~ MDD + SUB_gender_1_F_0_M + SUB_Age + Medication_1_yes_0_no + C(Daw)"
REDUCED = "{y} ~ SUB_gender_1_F_0_M + SUB_Age + Medication_1_yes_0_no + C(Daw)"


def main():
    df = load_clinical()
    df["Daw"] = pd.Categorical(df["Daw"], categories=[2, 5, 10])

    rows = []
    for roi in config.FC_ROIS:
        d = df[["MDD", "SUB_gender_1_F_0_M", "SUB_Age", "Medication_1_yes_0_no", "Daw", roi]].dropna()
        ols_full = smf.ols(FULL.format(y=roi), data=d).fit()
        normality_p = normaltest(ols_full.resid)[1]
        row = {"ROI": config.ROI_LABELS[roi], "n": len(d), "residual_normality_p": normality_p}

        if normality_p > 0.05:
            ols_red = smf.ols(REDUCED.format(y=roi), data=d).fit()
            sse_f, sse_r = np.sum(ols_full.resid ** 2), np.sum(ols_red.resid ** 2)
            lo, hi = ols_full.conf_int().loc["MDD"]
            row.update(method="OLS", beta=ols_full.params["MDD"], p=ols_full.pvalues["MDD"],
                       partial_R2=(sse_r - sse_f) / sse_r, dRMSE=np.nan, pct_dRMSE=np.nan,
                       model_R2=ols_full.rsquared, CI_low=lo, CI_high=hi)
        else:
            rlm_full = smf.rlm(FULL.format(y=roi), data=d, M=norms.HuberT()).fit()
            rlm_red = smf.rlm(REDUCED.format(y=roi), data=d, M=norms.HuberT()).fit()
            y = d[roi]
            pred_f, pred_r = rlm_full.predict(d), rlm_red.predict(d)
            rmse_f, rmse_r = rmse(y, pred_f), rmse(y, pred_r)
            pseudo_r2 = 1 - np.sum((y - pred_f) ** 2) / np.sum((y - y.mean()) ** 2)
            lo, hi = rlm_full.conf_int().loc["MDD"]
            row.update(method="Robust (Huber)", beta=rlm_full.params["MDD"], p=rlm_full.pvalues["MDD"],
                       partial_R2=np.nan, dRMSE=rmse_r - rmse_f,
                       pct_dRMSE=100 * (rmse_r - rmse_f) / rmse_r,
                       model_R2=pseudo_r2, CI_low=lo, CI_high=hi)
        rows.append(row)

    out = pd.DataFrame(rows)
    out.insert(out.columns.get_loc("p") + 1, "p_FDR", fdr(out["p"]))
    save(out, "TableS2_fc_MDDvsHC.csv")


if __name__ == "__main__":
    main()
