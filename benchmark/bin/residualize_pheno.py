#!/usr/bin/env python3
"""Align phenotypes to PLINK .fam order and optionally residualize on covariates.

Reads:
  --fam    : PLINK .fam file (sets exact individual ordering required by gVAMP)
  --pheno  : PLINK phenotype file (3+ whitespace columns: FID IID PHENO, optional header)
  --covar  : Optional covariate file (FID IID COV1 ..., optional header; '-' or '.' skips)
Writes:
  --out-pheno : Headerless 3-col 'FID IID Y' ordered identically to .fam
                (residuals when --covar given, otherwise raw phenotype).
"""
import argparse
import os
import sys
import numpy as np


def _is_float(x):
    try:
        float(x)
        return True
    except ValueError:
        return False


def load_fam(path):
    ids = []
    with open(path) as fh:
        for line in fh:
            t = line.split()
            if len(t) >= 2:
                ids.append((t[0], t[1]))
    return ids


def load_table(path):
    rows = {}
    with open(path) as fh:
        for idx, line in enumerate(fh):
            t = line.split()
            if len(t) < 3:
                continue
            if idx == 0 and (t[0].upper() in ("FID", "#FID") or not _is_float(t[2])):
                continue
            vals = []
            ok = True
            for v in t[2:]:
                if v in ("NA", "NaN", "nan", "-9", "."):
                    ok = False
                    break
                try:
                    vals.append(float(v))
                except ValueError:
                    ok = False
                    break
            if ok and np.all(np.isfinite(vals)):
                rows[(t[0], t[1])] = vals
    return rows


def main():
    ap = argparse.ArgumentParser(description="Align and optionally residualize phenotype.")
    ap.add_argument("--fam", required=True)
    ap.add_argument("--pheno", required=True)
    ap.add_argument("--covar", default=".")
    ap.add_argument("--out-pheno", required=True)
    args = ap.parse_args()

    fam_ids = load_fam(args.fam)
    phen_map = load_table(args.pheno)
    use_cov = bool(args.covar and args.covar not in (".", "-", "NONE", "none"))
    cov_map = load_table(args.covar) if use_cov else {}

    y_raw = np.array([phen_map[k][0] if k in phen_map else np.nan for k in fam_ids], dtype=np.float64)
    if use_cov:
        any_cov = next(iter(cov_map.values()), None)
        if any_cov is None:
            sys.exit(f"ERROR: covariate file {args.covar} has no valid numeric rows")
        p_cov = len(any_cov)
        C = np.full((len(fam_ids), p_cov), np.nan, dtype=np.float64)
        for i, k in enumerate(fam_ids):
            if k in cov_map and len(cov_map[k]) == p_cov:
                C[i, :] = cov_map[k]
        ok = np.isfinite(y_raw) & np.all(np.isfinite(C), axis=1)
        if ok.sum() <= p_cov + 5:
            sys.exit(f"ERROR: insufficient complete samples ({ok.sum()}) to residualize {p_cov} covariates")
        X = np.column_stack([np.ones(ok.sum(), dtype=np.float64), C[ok]])
        beta, _, _, _ = np.linalg.lstsq(X, y_raw[ok], rcond=None)
        y_out = np.full_like(y_raw, np.nan)
        y_out[ok] = y_raw[ok] - X @ beta
    else:
        y_out = y_raw

    out_dir = os.path.dirname(args.out_pheno)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(args.out_pheno, "w") as out:
        for (fid, iid), val in zip(fam_ids, y_out):
            s = f"{val:.10g}" if np.isfinite(val) else "NA"
            out.write(f"{fid} {iid} {s}\n")

    n_valid = int(np.isfinite(y_out).sum())
    print(f"Wrote {args.out_pheno}: {n_valid}/{len(fam_ids)} valid samples (covar={'yes' if use_cov else 'no'})")


if __name__ == "__main__":
    main()
