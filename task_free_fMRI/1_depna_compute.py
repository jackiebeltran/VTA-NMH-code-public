# 1) Dependency Network Analysis (DEPNA) on ROI resting-state time series
# Mu Li, 2024, adapted from the whole-brain DEPNA code by Yael Jacob (Jacob et al., 2016)

import math
import numpy as np
import pandas as pd
import config


def depna_subject(ts):
    R = pd.DataFrame(ts).corr().to_numpy(copy=True)
    R[R == 1] = 0.99
    np.fill_diagonal(R, 1)
    n = R.shape[0]

    influence = np.zeros((n, n))
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            for k in range(n):
                if k != i and k != j and i != j:
                    pc = (R[i][j] - R[i][k] * R[j][k]) / math.sqrt((1 - R[i][k] ** 2) * (1 - R[j][k] ** 2))
                    diff = math.atanh(R[i][j]) - math.atanh(pc)
                    influence[j, k] = max(diff, 0)
        for t in range(n):
            D[i, t] = np.nanmean(influence[:, t]) if i != t else 0
    np.fill_diagonal(D, 0)
    return D


def main():
    subjects = [s.strip() for s in open(config.SUBJECT_LIST) if s.strip()]
    rois = pd.read_csv(config.ROI_LIST)["ROI_names"].tolist()

    sli, sld, flat, kept = [], [], [], []
    for subj in subjects:
        files = [config.TS_DIR / f"{subj}_{roi}.txt" for roi in rois]
        if not all(f.exists() for f in files):
            print(f"{subj}: missing time series, skipped")
            continue
        ts = np.array([np.loadtxt(f) for f in files]).T
        if ts.shape[0] <= 100:
            print(f"{subj}: <= 100 time points, skipped")
            continue
        D = depna_subject(ts)
        sli.append(D.sum(axis=0))
        sld.append(D.sum(axis=1))
        flat.append(D.ravel())
        kept.append(subj)

    sli = pd.DataFrame(sli, columns=rois); sli.insert(0, "SubjList", kept)
    sld = pd.DataFrame(sld, columns=rois); sld.insert(0, "SubjList", kept)
    flat = pd.DataFrame(flat, columns=[f"{a}*{b}" for a in rois for b in rois])
    flat.insert(0, "SubjList", kept)

    sli.to_csv(config.DERIV_DIR / "K01_SLI_all.csv", index=False)
    sld.to_csv(config.DERIV_DIR / "K01_SLD_all.csv", index=False)
    flat.to_csv(config.DERIV_DIR / "K01_Important_Variable_Means_Flattened.csv", index=False)
    print(f"DEPNA computed for {len(kept)} participants -> {config.DERIV_DIR}")


if __name__ == "__main__":
    main()
