#!/usr/bin/env python3
"""Generate 100% ancestry-agnostic pseudo-.frq files for dialled TL variants (u003, u0003, sigw).

Encoding passed to main_real.exe (--use-maf-tl 1 --gamma-hyper 1 --gamma-damp 0.3):
  - Target pseudo-FRQ : MAF = 0.0 (NCHROBS = 2) for all SNPs.
  - Present source SNP: w in {0.03, 0.003, 0.017/0.0017} -> MAF = sqrt(-ln(w)), NCHROBS = 2
  - Missing source SNP: MAF = NA, NCHROBS = 0 (masked cleanly by --tl-mask-missing 1)
  - For 'sigw', top 1% SNPs are selected by |beta| if aligned_beta.bin is present,
    falling back seamlessly to |aligned_r1| for bare (r1, gam1) external sources.
"""
import argparse
import json
import os
import sys
import numpy as np


GAMMA_MULT = {
    "u003": 22.9,
    "u0003": 58.7,
    "sigw": 62.9,
}


def read_presence_frq(path):
    ok = []
    with open(path) as fh:
        for idx, line in enumerate(fh):
            t = line.split()
            if len(t) < 6 or (idx == 0 and t[0].upper() == "CHR"):
                continue
            try:
                fval = float(t[4])
                nchr = int(float(t[5]))
                ok.append(np.isfinite(fval) and nchr > 0)
            except ValueError:
                ok.append(False)
    return np.array(ok, dtype=bool)


def write_pseudo_frq(path, maf, ok):
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "w") as fh:
        fh.write("CHR SNP A1 A2 MAF NCHROBS\n")
        for m, k in zip(maf, ok):
            if k:
                fh.write(f"0 . . . {m:.10g} 2\n")
            else:
                fh.write("0 . . . NA 0\n")
    os.replace(tmp, path)


def main():
    ap = argparse.ArgumentParser(description="Create ancestry-agnostic dialled pseudo-FRQ files.")
    ap.add_argument("--variant", required=True, choices=["u003", "u0003", "sigw"])
    ap.add_argument("--target-bim", required=True)
    ap.add_argument("--source-pops", required=True, help="Comma-separated ordered source population names")
    ap.add_argument("--source-frqs", required=True, help="Comma-separated aligned_maf.frq paths")
    ap.add_argument("--source-r1s", required=True, help="Comma-separated aligned_r1.bin paths")
    ap.add_argument("--source-betas", default="", help="Comma-separated aligned_beta.bin paths (use '.' when absent)")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    M = sum(1 for _ in open(args.target_bim))

    # Target pseudo-FRQ: zeros everywhere
    tgt_frq = os.path.join(args.outdir, "target_pseudo.frq")
    write_pseudo_frq(tgt_frq, np.zeros(M, dtype=np.float64), np.ones(M, dtype=bool))

    pops = [p.strip() for p in args.source_pops.split(",") if p.strip()]
    frqs = [x.strip() for x in args.source_frqs.split(",") if x.strip()]
    r1s = [x.strip() for x in args.source_r1s.split(",") if x.strip()]
    betas = [x.strip() for x in args.source_betas.split(",") if x.strip()] if args.source_betas else ["."] * len(pops)
    if not (len(pops) == len(frqs) == len(r1s) == len(betas)):
        sys.exit("ERROR: source list length mismatch")

    src_out = []
    for pop, frq_p, r1_p, beta_p in zip(pops, frqs, r1s, betas):
        okS = read_presence_frq(frq_p)
        if len(okS) != M:
            sys.exit(f"ERROR [{pop}]: {frq_p} rows ({len(okS)}) != target bim ({M})")

        if args.variant == "u003":
            w = np.where(okS, 0.03, 0.0)
        elif args.variant == "u0003":
            w = np.where(okS, 0.003, 0.0)
        else:
            rank_path = beta_p if (beta_p not in (".", "-", "") and os.path.exists(beta_p) and os.path.getsize(beta_p) > 0) else r1_p
            score_vec = np.abs(np.fromfile(rank_path, dtype=np.float64))
            if len(score_vec) != M:
                sys.exit(f"ERROR [{pop}]: {rank_path} length ({len(score_vec)}) != target bim ({M})")
            ok_idx = np.flatnonzero(okS)
            if len(ok_idx) == 0:
                sys.exit(f"ERROR [{pop}]: 0 present SNPs in {frq_p}")
            k = max(1, int(round(0.01 * len(ok_idx))))
            top_local = np.argpartition(score_vec[ok_idx], -k)[-k:]
            w = np.where(okS, 0.0017, 0.0)
            w[ok_idx[top_local]] = 0.017

        maf = np.where(okS, np.sqrt(-np.log(np.clip(w, 1e-300, 1.0))), 0.0)
        out_p = os.path.join(args.outdir, f"{pop}_{args.variant}.frq")
        write_pseudo_frq(out_p, maf, okS)
        src_out.append(out_p)

    meta = {
        "variant": args.variant,
        "gamma_mult": GAMMA_MULT[args.variant],
        "target_frq": tgt_frq,
        "source_frqs": src_out,
    }
    with open(os.path.join(args.outdir, f"meta_{args.variant}.json"), "w") as fh:
        json.dump(meta, fh, indent=2)
    print(f"Wrote {args.variant} pseudo-FRQs (gamma_mult={GAMMA_MULT[args.variant]}) for {len(pops)} sources -> {args.outdir}")


if __name__ == "__main__":
    main()
