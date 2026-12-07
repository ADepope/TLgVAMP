#!/usr/bin/env python3
"""Select best gVAMP base or grid5 TL configuration from infere + val logs and export bundle."""
import argparse
import gzip
import json
import os
import re
import sys
import numpy as np


def parse_infere_log(log_path):
    """Extract LMMSE gam1 per iteration from main_real.exe inference log."""
    txt = open(log_path).read()
    vals = []
    for sub1 in txt.split("********************"):
        for sub2 in sub1.split("______________________"):
            if "LMMSE" in sub2:
                for line in sub2.splitlines():
                    if line.startswith("gam1"):
                        vals.append(float(line.split("=")[1]))
                        break
    return vals


def parse_val_log(log_path):
    """Extract per-iteration R2 values printed after 'iter range' in --run-mode test log."""
    with open(log_path) as fh:
        flag = False
        for line in fh:
            if flag:
                toks = [x.strip() for x in line.strip().split(",") if x.strip()]
                return [float(x) for x in toks]
            if "iter range" in line:
                flag = True
    return []


def read_bim(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            t = line.split()
            if len(t) >= 6:
                rows.append((t[1], t[4], t[5]))
    return rows


def cmd_best_base(args):
    cids = [c.strip() for c in args.cids.split(",") if c.strip()]
    best = None
    for cid in cids:
        inf_log = os.path.join(args.indir, f"conf_{cid}_infere.log")
        val_log = os.path.join(args.indir, f"conf_{cid}_val.log")
        if not (os.path.exists(inf_log) and os.path.exists(val_log)):
            continue
        r2s = parse_val_log(val_log)
        gam1s = parse_infere_log(inf_log)
        if not r2s or not gam1s:
            continue
        i_max = max(range(len(r2s)), key=r2s.__getitem__)
        it = i_max + 1
        r2_val = r2s[i_max]
        r1_bin = os.path.join(args.indir, f"conf_{cid}_r1_it_{it}.bin")
        b_bin = os.path.join(args.indir, f"conf_{cid}_it_{it}.bin")
        if not (os.path.exists(r1_bin) and os.path.exists(b_bin)):
            continue
        g_idx = min(i_max, len(gam1s) - 1)
        gam1_scaled = float(gam1s[g_idx]) * float(args.n_train)
        if best is None or r2_val > best["val_r2"]:
            best = {
                "cid": cid,
                "best_iter": it,
                "val_r2": float(r2_val),
                "gam1": gam1_scaled,
                "gam1_internal": float(gam1s[g_idx]),
                "r1_bin": r1_bin,
                "beta_bin": b_bin,
            }
    if best is None:
        sys.exit(f"ERROR: no valid config outputs found in {args.indir} for cids={cids}")

    os.makedirs(args.outdir, exist_ok=True)
    # Export canonical local files + shareable federated tl_bundle
    r1_vec = np.fromfile(best["r1_bin"], dtype=np.float64)
    b_vec = np.fromfile(best["beta_bin"], dtype=np.float64)
    bim_rows = read_bim(args.train_bim)
    if len(bim_rows) != len(r1_vec) or len(bim_rows) != len(b_vec):
        sys.exit(f"ERROR: bim length {len(bim_rows)} != r1 {len(r1_vec)} or beta {len(b_vec)}")

    r1_out = os.path.join(args.outdir, f"{args.pop}_best_r1.bin")
    b_out = os.path.join(args.outdir, f"{args.pop}_best_beta.bin")
    r1_vec.tofile(r1_out)
    b_vec.tofile(b_out)

    # Self-describing federated TSV (.gz): SNP A1 A2 r1 beta
    tsv_out = os.path.join(args.outdir, f"{args.pop}_r1.tsv.gz")
    with gzip.open(tsv_out, "wt") as gz:
        gz.write("SNP\tA1\tA2\tr1\tbeta\n")
        for (snp, a1, a2), rv, bv in zip(bim_rows, r1_vec, b_vec):
            gz.write(f"{snp}\t{a1}\t{a2}\t{rv:.10g}\t{bv:.10g}\n")

    with open(os.path.join(args.outdir, f"{args.pop}_gam1.txt"), "w") as fh:
        fh.write(f"{best['gam1']:.10g}\n")

    meta = {
        "pop": args.pop,
        "best_conf": best["cid"],
        "best_iter": best["best_iter"],
        "best_val_r2": best["val_r2"],
        "gam1": best["gam1"],
        "n_train": int(args.n_train),
        "n_snps": len(bim_rows),
    }
    with open(os.path.join(args.outdir, f"{args.pop}_best_summary.json"), "w") as fh:
        json.dump(meta, fh, indent=2)
    print(f"[{args.pop}] Best base conf={best['cid']} it={best['best_iter']} val_R2={best['val_r2']:.6f} gam1={best['gam1']:.4g}")


def cmd_best_tl_init(args):
    cids = [c.strip() for c in args.cids.split(",") if c.strip()]
    best = None
    scores = {}
    for cid in cids:
        val_log = os.path.join(args.indir, f"tl_{cid}_val.log")
        if not os.path.exists(val_log):
            continue
        r2s = parse_val_log(val_log)
        if not r2s:
            continue
        i_max = max(range(len(r2s)), key=r2s.__getitem__)
        r2_val = float(r2s[i_max])
        scores[cid] = {"best_iter": i_max + 1, "val_r2": r2_val}
        if best is None or r2_val > best["val_r2"]:
            best = {"tl_conf_id": cid, "best_iter": i_max + 1, "val_r2": r2_val}
    if best is None:
        sys.exit(f"ERROR: no valid TL validation logs in {args.indir} for cids={cids}")

    os.makedirs(args.outdir, exist_ok=True)
    with open(os.path.join(args.outdir, "best_tl_init.txt"), "w") as fh:
        fh.write(f"{best['tl_conf_id']}\n")
    with open(os.path.join(args.outdir, "best_tl_init.json"), "w") as fh:
        json.dump({"selected": best, "all": scores}, fh, indent=2)
    print(f"[{args.pop}] Selected best_init={best['tl_conf_id']} (it={best['best_iter']}, val_R2={best['val_r2']:.6f})")


def main():
    ap = argparse.ArgumentParser(description="Select best gVAMP base or TL initialization.")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p1 = sub.add_parser("best-base")
    p1.add_argument("--pop", required=True)
    p1.add_argument("--indir", required=True)
    p1.add_argument("--train-bim", required=True)
    p1.add_argument("--n-train", required=True, type=int)
    p1.add_argument("--cids", default="0,5,7,11,13,14,16")
    p1.add_argument("--outdir", required=True)
    p1.set_defaults(func=cmd_best_base)

    p2 = sub.add_parser("best-tl-init")
    p2.add_argument("--pop", required=True)
    p2.add_argument("--indir", required=True)
    p2.add_argument("--cids", default="7,8,9,10,11,12,13")
    p2.add_argument("--outdir", required=True)
    p2.set_defaults(func=cmd_best_tl_init)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
