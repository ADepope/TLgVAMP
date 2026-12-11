#!/usr/bin/env python3
"""Prepare PLINK .frq and GWAS summary statistics (.mussel & PRScsx formats) from PLINK bfiles.

If --sumstats is provided, converts/normalizes (if needed) to .mussel and PRScsx TSV formats;
otherwise runs plink2 --glm allow-no-covars on --bfile-train + --pheno-train automatically.
"""
import argparse
import gzip
import os
import subprocess
import sys
import tempfile
import pandas as pd


def _open(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p, "r")


def parse_plink2_afreq_exact(plink2, bfile, out_frq, threads):
    src_frq = bfile + ".frq"
    if os.path.exists(src_frq):
        os.makedirs(os.path.dirname(out_frq) or ".", exist_ok=True)
        if os.path.abspath(src_frq) != os.path.abspath(out_frq):
            with open(src_frq) as fin, open(out_frq, "w") as fout:
                fout.write(fin.read())
        return
    with tempfile.TemporaryDirectory() as tmp:
        pre = os.path.join(tmp, "af")
        res = subprocess.run([plink2, "--threads", str(threads), "--bfile", bfile, "--freq", "--out", pre],
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        afreq = pre + ".afreq"
        if res.returncode != 0 or not os.path.exists(afreq):
            sys.exit(f"ERROR plink2 --freq failed:\n{res.stdout}")
        df = pd.read_csv(afreq, sep=r"\s+")
        df.columns = [c.lstrip("#") for c in df.columns]
        # ALT = A1, REF = A2, ALT_FREQS = A1 freq, OBS_CT = NCHROBS
        a1 = df["ALT"]
        a2 = df["REF"]
        maf = df["ALT_FREQS"] if "ALT_FREQS" in df.columns else df["ALT1_FREQS"]
        nct = df["OBS_CT"]
        os.makedirs(os.path.dirname(out_frq) or ".", exist_ok=True)
        with open(out_frq, "w") as fout:
            fout.write("CHR SNP A1 A2 MAF NCHROBS\n")
            for c, s, x1, x2, f, n in zip(df["CHROM"], df["ID"], a1, a2, maf, nct):
                fout.write(f"{c} {s} {x1} {x2} {f} {n}\n")


def main():
    ap = argparse.ArgumentParser(description="Prepare .frq and GWAS summary stats (auto or user-supplied).")
    ap.add_argument("--plink2", default="plink2")
    ap.add_argument("--bfile-train", default=".")
    ap.add_argument("--pheno-train", default=".")
    ap.add_argument("--sumstats", default=".")
    ap.add_argument("--out-frq", required=True)
    ap.add_argument("--out-mussel", required=True)
    ap.add_argument("--out-prscsx", required=True)
    ap.add_argument("--out-neff", required=True)
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()

    has_train = bool(args.bfile_train and args.bfile_train not in (".", "-"))
    if has_train:
        parse_plink2_afreq_exact(args.plink2, args.bfile_train, args.out_frq, args.threads)
    else:
        os.makedirs(os.path.dirname(args.out_frq) or ".", exist_ok=True)
        with open(args.out_frq, "w") as fout:
            fout.write("CHR SNP A1 A2 MAF NCHROBS\n")

    has_sst = bool(args.sumstats and args.sumstats not in (".", "-"))
    if has_sst:
        df = pd.read_csv(args.sumstats, sep=r"\s+")
        cols_l = {c.lower(): c for c in df.columns}
        if {"rsid", "chr", "a1", "a0", "beta", "beta_se", "n_eff"}.issubset(cols_l):
            m_df = df[[cols_l[k] for k in ("rsid", "chr", "a1", "a0", "beta", "beta_se", "n_eff")]].copy()
            m_df.columns = ["rsid", "chr", "a1", "a0", "beta", "beta_se", "n_eff"]
            c_df = pd.DataFrame({
                "SNP": m_df["rsid"],
                "A1": m_df["a1"],
                "A2": m_df["a0"],
                "BETA": m_df["beta"],
                "SE": m_df["beta_se"],
            })
        elif {"snp", "a1", "a2", "beta", "p"}.issubset(cols_l):
            if not has_train:
                sys.exit("ERROR: SNP/A1/A2/BETA/P sumstats without --bfile-train lacks chr and N_eff")
            bim = pd.read_csv(args.bfile_train + ".bim", sep=r"\s+", header=None,
                              names=["chr", "snp", "cm", "bp", "ba1", "ba2"])[["snp", "chr"]]
            n_val = sum(1 for _ in open(args.bfile_train + ".fam"))
            c_df = df[[cols_l[k] for k in ("snp", "a1", "a2", "beta", "p")]].copy()
            c_df.columns = ["SNP", "A1", "A2", "BETA", "P"]
            tmp = c_df.merge(bim, left_on="SNP", right_on="snp", how="inner")
            import numpy as np
            from scipy.stats import norm
            z_abs = np.abs(norm.isf(np.clip(tmp["P"].values, 1e-300, 0.999999) / 2.0))
            se = np.where(z_abs > 1e-8, np.abs(tmp["BETA"].values) / z_abs, 1.0)
            m_df = pd.DataFrame({
                "rsid": tmp["SNP"], "chr": tmp["chr"], "a1": tmp["A1"], "a0": tmp["A2"],
                "beta": tmp["BETA"], "beta_se": se, "n_eff": n_val,
            })
        else:
            sys.exit(f"ERROR: unrecognized sumstats columns in {args.sumstats}: {list(df.columns)}")
    else:
        if not has_train or not args.pheno_train or args.pheno_train in (".", "-"):
            sys.exit("ERROR: either --sumstats or (--bfile-train and --pheno-train) is required")
        with tempfile.TemporaryDirectory() as tmp:
            pre = os.path.join(tmp, "gwas")
            ph_hdr = os.path.join(tmp, "ph.txt")
            with open(args.pheno_train) as fin, open(ph_hdr, "w") as fout:
                fout.write("FID IID PHENO\n")
                for line in fin:
                    t = line.split()
                    if len(t) >= 3 and t[0].upper() not in ("FID", "#FID"):
                        fout.write(f"{t[0]} {t[1]} {t[2]}\n")
            cmd = [
                args.plink2, "--threads", str(args.threads),
                "--bfile", args.bfile_train,
                "--pheno", ph_hdr, "--pheno-name", "PHENO",
                "--glm", "allow-no-covars", "omit-ref",
                "--out", pre,
            ]
            res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            glm = pre + ".PHENO.glm.linear"
            if res.returncode != 0 or not os.path.exists(glm):
                sys.exit(f"ERROR plink2 --glm failed:\n{res.stdout}")
            g = pd.read_csv(glm, sep=r"\s+")
            g.columns = [c.lstrip("#") for c in g.columns]
            g = g[(g["TEST"] == "ADD")].dropna(subset=["BETA", "SE", "P", "OBS_CT"])
            a0 = g.apply(lambda r: r["ALT"] if r["A1"] == r["REF"] else r["REF"], axis=1)
            m_df = pd.DataFrame({
                "rsid": g["ID"], "chr": g["CHROM"], "a1": g["A1"], "a0": a0,
                "beta": g["BETA"], "beta_se": g["SE"], "n_eff": g["OBS_CT"].astype(int),
            })
            c_df = pd.DataFrame({
                "SNP": g["ID"], "A1": g["A1"], "A2": a0, "BETA": g["BETA"], "SE": g["SE"],
            })

    for p in (args.out_mussel, args.out_prscsx, args.out_neff):
        os.makedirs(os.path.dirname(p) or ".", exist_ok=True)
    m_df.to_csv(args.out_mussel, sep="\t", index=False)
    c_df.to_csv(args.out_prscsx, sep="\t", index=False)
    neff = int(round(float(m_df["n_eff"].median())))
    with open(args.out_neff, "w") as fh:
        fh.write(f"{neff}\n")
    print(f"Prepared sumstats: {len(m_df)} SNPs, median N_eff={neff}")


if __name__ == "__main__":
    main()
