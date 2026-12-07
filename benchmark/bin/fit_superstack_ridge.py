#!/usr/bin/env python3
"""Fit the Super-stack (G5+u3+u03+sigw_6it) 5-fold CV standardized Ridge ensemble.

Inputs:
  --pred-tables-val  : Comma-separated validation prediction TSVs (base + grid5_tl + dial_*).
  --pred-tables-test : Comma-separated matching test prediction TSVs.
Writes:
  --out-prs     : Test PRS table (FID IID Phenotype PRS)
  --out-weights : Selected lambda + standardized Ridge feature weights TSV
  --out-metrics : Summary JSON (val_R2, test_R2, best_lambda, n_features)
"""
import argparse
import json
import os
import sys
import numpy as np
import pandas as pd


LAMS = [1e-4, 1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.3, 1.0, 3.0, 10.0]


def merge_tables(paths):
    merged = None
    for p in paths:
        df = pd.read_csv(p, sep="\t")
        df["FID"] = df["FID"].astype(str)
        df["IID"] = df["IID"].astype(str)
        if merged is None:
            merged = df
        else:
            feat_cols = [c for c in df.columns if c not in ("FID", "IID", "Phenotype") and c not in merged.columns]
            if feat_cols:
                merged = merged.merge(df[["FID", "IID"] + feat_cols], on=["FID", "IID"], how="inner")
    return merged


def fit_ridge(Xv, yv, lam):
    mu = Xv.mean(axis=0)
    sd = Xv.std(axis=0)
    sd[sd == 0.0] = 1.0
    Zv = (Xv - mu) / sd
    yc = yv - yv.mean()
    n, p = Zv.shape
    w = np.linalg.solve(Zv.T @ Zv + float(lam) * n * np.eye(p), Zv.T @ yc)
    return mu, sd, float(yv.mean()), w


def pred_ridge(X, mu, sd, ym, w):
    return ym + ((X - mu) / sd) @ w


def main():
    ap = argparse.ArgumentParser(description="5-fold CV standardized Ridge ensemble for Super-stack.")
    ap.add_argument("--pop", required=True)
    ap.add_argument("--pred-tables-val", required=True, help="Comma-separated validation TSVs")
    ap.add_argument("--pred-tables-test", required=True, help="Comma-separated test TSVs")
    ap.add_argument("--out-prs", required=True)
    ap.add_argument("--out-weights", required=True)
    ap.add_argument("--out-metrics", required=True)
    args = ap.parse_args()

    vpaths = [p.strip() for p in args.pred_tables_val.split(",") if p.strip()]
    tpaths = [p.strip() for p in args.pred_tables_test.split(",") if p.strip()]
    V = merge_tables(vpaths).replace([np.inf, -np.inf], np.nan).dropna()
    T = merge_tables(tpaths).replace([np.inf, -np.inf], np.nan).dropna()

    cand_cols = [c for c in V.columns if c not in ("FID", "IID", "Phenotype") and c in T.columns]
    cols = [c for c in cand_cols if V[c].std() > 0.0 and T[c].std() > 0.0]
    if not cols:
        sys.exit(f"ERROR [{args.pop}]: zero valid non-constant predictor columns across {vpaths}")

    Xv = V[cols].values.astype(np.float64)
    yv = V["Phenotype"].values.astype(np.float64)
    Xt = T[cols].values.astype(np.float64)
    yt = T["Phenotype"].values.astype(np.float64)

    n = len(yv)
    folds = np.arange(n) % 5
    cv_scores = []
    for lam in LAMS:
        oof = np.zeros(n, dtype=np.float64)
        for kf in range(5):
            tr = folds != kf
            mu, sd, ym, w = fit_ridge(Xv[tr], yv[tr], lam)
            oof[~tr] = pred_ridge(Xv[~tr], mu, sd, ym, w)
        r2_cv = float(np.corrcoef(yv, oof)[0, 1] ** 2) if np.std(oof) > 0 else 0.0
        cv_scores.append(r2_cv)

    best_idx = int(np.argmax(cv_scores))
    best_lam = LAMS[best_idx]
    mu, sd, ym, w = fit_ridge(Xv, yv, best_lam)
    pred_v = pred_ridge(Xv, mu, sd, ym, w)
    pred_t = pred_ridge(Xt, mu, sd, ym, w)

    val_r2 = float(np.corrcoef(yv, pred_v)[0, 1] ** 2)
    test_r2 = float(np.corrcoef(yt, pred_t)[0, 1] ** 2)

    for p in (args.out_prs, args.out_weights, args.out_metrics):
        os.makedirs(os.path.dirname(p) or ".", exist_ok=True)

    pd.DataFrame({
        "FID": T["FID"].values,
        "IID": T["IID"].values,
        "Phenotype": yt,
        "PRS": pred_t,
    }).to_csv(args.out_prs, sep="\t", index=False)

    pd.DataFrame({
        "feature": cols,
        "std_weight": w,
        "mean": mu,
        "sd": sd,
    }).to_csv(args.out_weights, sep="\t", index=False)

    metrics = {
        "pop": args.pop,
        "method": "SuperStack",
        "best_lambda": best_lam,
        "cv_val_r2": float(cv_scores[best_idx]),
        "full_val_r2": val_r2,
        "test_r2": test_r2,
        "n_features": len(cols),
        "n_val": int(len(yv)),
        "n_test": int(len(yt)),
    }
    with open(args.out_metrics, "w") as fh:
        json.dump(metrics, fh, indent=2)
    print(f"[{args.pop}] Super-stack Ridge: n_feat={len(cols)}, lam={best_lam}, val_R2={val_r2:.6f}, test_R2={test_r2:.6f}")


if __name__ == "__main__":
    main()
