#!/usr/bin/env python3
"""Score gVAMP float64 effect binaries on PLINK tuning & test genotypes via plink2 --score.

Accepts a comma-separated manifest of NAME:BIM:BIN entries, scores all predictors against
--bfile-tune and --bfile-test, aligns to --pheno-tune / --pheno-test, and writes
validation_predictions.tsv and test_predictions.tsv (FID IID Phenotype <NAME...>).
"""
import argparse
import os
import subprocess
import sys
import tempfile
import numpy as np


def load_pheno_map(path):
    out = {}
    with open(path) as fh:
        for idx, line in enumerate(fh):
            t = line.split()
            if len(t) < 3 or (idx == 0 and t[0].upper() in ("FID", "#FID")):
                continue
            try:
                v = float(t[2])
            except ValueError:
                continue
            if np.isfinite(v):
                out[(t[0], t[1])] = v
    return out


def read_bim(path):
    snps, a1 = [], []
    with open(path) as fh:
        for line in fh:
            t = line.split()
            if len(t) >= 5:
                snps.append(t[1])
                a1.append(t[4])
    return snps, a1


def run_plink_score(plink2, bfile, score_file, out_prefix, threads):
    cmd = [
        plink2, "--threads", str(threads),
        "--bfile", bfile,
        "--score", score_file, "1", "2", "3", "header-read", "cols=+scoresums,-scoreavgs,-phenos",
        "--out", out_prefix,
    ]
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    sscore = out_prefix + ".sscore"
    if res.returncode != 0 or not os.path.exists(sscore):
        sys.exit(f"ERROR plink2 --score failed ({res.returncode}):\n{res.stdout}")
    ids, vals = [], []
    with open(sscore) as fh:
        hdr = fh.readline().split()
        i_fid = 0
        i_iid = 1 if len(hdr) > 1 and "IID" in hdr[1] else 0
        i_sum = -1
        for k, col in enumerate(hdr):
            if col.endswith("_SUM") and col != "NAMED_ALLELE_DOSAGE_SUM":
                i_sum = k
                break
        for line in fh:
            t = line.split()
            if len(t) <= abs(i_sum):
                continue
            fid = t[i_fid] if i_iid != i_fid else t[0]
            iid = t[i_iid]
            ids.append((fid, iid))
            vals.append(float(t[i_sum]))
    return ids, np.array(vals, dtype=np.float64)


def main():
    ap = argparse.ArgumentParser(description="Score binary effect files on tune & test PLINK panels.")
    ap.add_argument("--specs", required=True, help="Comma-separated NAME=BIM=BIN entries")
    ap.add_argument("--bfile-tune", required=True)
    ap.add_argument("--pheno-tune", required=True)
    ap.add_argument("--bfile-test", required=True)
    ap.add_argument("--pheno-test", required=True)
    ap.add_argument("--plink2", default="plink2")
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--out-val", required=True)
    ap.add_argument("--out-test", required=True)
    args = ap.parse_args()

    items = []
    for raw in args.specs.split(","):
        raw = raw.strip()
        if not raw:
            continue
        parts = raw.split("=")
        if len(parts) != 3:
            sys.exit(f"ERROR: invalid spec '{raw}', expected NAME=BIM=BIN")
        items.append((parts[0], parts[1], parts[2]))
    if not items:
        sys.exit("ERROR: no predictor specs given")

    ph_val = load_pheno_map(args.pheno_tune)
    ph_test = load_pheno_map(args.pheno_test)

    with tempfile.TemporaryDirectory() as tmp:
        val_cols, test_cols = {}, {}
        val_ids_ref, test_ids_ref = None, None

        for idx, (name, bim_p, bin_p) in enumerate(items):
            snps, a1 = read_bim(bim_p)
            beta = np.fromfile(bin_p, dtype=np.float64)
            if len(beta) != len(snps):
                sys.exit(f"ERROR [{name}]: bin length {len(beta)} != bim {len(snps)}")
            sc_p = os.path.join(tmp, f"score_{idx}.txt")
            with open(sc_p, "w") as fh:
                fh.write("SNP\tA1\tBETA\n")
                for s, a, b in zip(snps, a1, beta):
                    if b != 0.0 and np.isfinite(b):
                        fh.write(f"{s}\t{a}\t{b:.10g}\n")
                if np.all((beta == 0.0) | (~np.isfinite(beta))):
                    fh.write(f"{snps[0]}\t{a1[0]}\t0.0\n")

            v_ids, v_vals = run_plink_score(args.plink2, args.bfile_tune, sc_p, os.path.join(tmp, f"val_{idx}"), args.threads)
            t_ids, t_vals = run_plink_score(args.plink2, args.bfile_test, sc_p, os.path.join(tmp, f"tst_{idx}"), args.threads)
            if val_ids_ref is None:
                val_ids_ref = v_ids
                test_ids_ref = t_ids
            val_cols[name] = dict(zip(v_ids, v_vals))
            test_cols[name] = dict(zip(t_ids, t_vals))

    def write_table(out_path, ids_ref, ph_map, col_maps):
        os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)
        names = [it[0] for it in items]
        kept = 0
        with open(out_path, "w") as fh:
            fh.write("\t".join(["FID", "IID", "Phenotype"] + names) + "\n")
            for k in ids_ref:
                if k not in ph_map:
                    continue
                vals = [col_maps[n].get(k, np.nan) for n in names]
                if not all(np.isfinite(vals)):
                    continue
                fh.write("\t".join([k[0], k[1], f"{ph_map[k]:.10g}"] + [f"{v:.10g}" for v in vals]) + "\n")
                kept += 1
        print(f"Scored {len(names)} predictors -> {out_path} ({kept} complete samples)")

    write_table(args.out_val, val_ids_ref, ph_val, val_cols)
    write_table(args.out_test, test_ids_ref, ph_test, test_cols)


if __name__ == "__main__":
    main()
