#!/usr/bin/env python3
"""Align a local OR federated external TL source to a target cohort's .bim allele coding.

Supports:
  1. Local source: --r1-file src_r1.bin --src-bim src.bim [--maf-file src.frq] [--beta-file src_beta.bin]
  2. External TSV source (r1, gam1[, maf, beta]):
       --r1-file ext_r1.tsv[.gz] (headered or headerless columns: SNP A1 A2 r1 [MAF] [beta])
       [--maf-file ext_maf.frq] [--beta-file ext_beta.bin|.tsv]
  3. External bare (r1, gam1) source with NO maf_file and NO beta_file:
       Synthesizes a clean presence-mask .frq (MAF=0.5, NCHROBS=2 for matched SNPs;
       MAF=NA, NCHROBS=0 for absent SNPs) so vamp.cpp --tl-mask-missing 1 masks missing SNPs cleanly.

Writes atomically in --outdir:
  - aligned_r1.bin   (float64, M_target values, allele-flipped; 0.0 on missing/incompatible)
  - aligned_maf.frq  (PLINK .frq matching target .bim order, M_target rows)
  - aligned_gam1.txt (scalar float)
  - aligned_beta.bin (only if beta values available; otherwise omitted so sigw uses |r1|)
  - align_stats.json
"""
import argparse
import gzip
import json
import os
import sys
import numpy as np

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def _open_txt(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")


def read_bim(path):
    snps, chrs, a1, a2 = [], [], [], []
    with _open_txt(path) as fh:
        for line in fh:
            t = line.split()
            if len(t) >= 6:
                chrs.append(t[0])
                snps.append(t[1])
                a1.append(t[4].upper())
                a2.append(t[5].upper())
    return chrs, snps, a1, a2


def read_frq_map(path):
    out = {}
    with _open_txt(path) as fh:
        for idx, line in enumerate(fh):
            t = line.split()
            if len(t) < 5:
                continue
            if idx == 0 and t[0].upper() in ("CHR", "SNP"):
                continue
            snp = t[1] if len(t) >= 6 else t[0]
            a1 = (t[2] if len(t) >= 6 else t[1]).upper()
            a2 = (t[3] if len(t) >= 6 else t[2]).upper()
            f_str = t[4] if len(t) >= 6 else t[3]
            nchr = int(float(t[5])) if len(t) >= 6 and t[5] not in ("NA", "nan", ".") else 2
            if f_str in ("NA", "nan", ".") or nchr <= 0:
                continue
            try:
                maf = float(f_str)
            except ValueError:
                continue
            if np.isfinite(maf):
                out[snp] = (a1, a2, maf, nchr)
    return out


def match_direction(ta1, ta2, sa1, sa2):
    """Return (+1 keep, -1 swap, or 0 incompatible/ambiguous)."""
    if (sa1 == ta1 and (sa2 == ta2 or sa2 == "X" or ta2 == "X")):
        return 1
    if (sa1 == ta2 and (sa2 == ta1 or sa2 == "X" or ta2 == "X")):
        return -1
    if (sa2 == ta1 and (sa1 == "X" or ta2 == "X")):
        return -1
    # Strand-complement check (skip A/T and C/G palindromic ambiguous SNPs if alleles not identical)
    pal = (ta1, ta2) in (("A", "T"), ("T", "A"), ("C", "G"), ("G", "C"))
    if not pal:
        ca1, ca2 = COMP.get(sa1, sa1), COMP.get(sa2, sa2)
        if ca1 == ta1 and (ca2 == ta2 or ca2 == "X" or ta2 == "X"):
            return 1
        if ca1 == ta2 and (ca2 == ta1 or ca2 == "X" or ta2 == "X"):
            return -1
    return 0


def load_source_vectors(r1_path, bim_path, beta_path):
    """Return dict snp -> (a1, a2, r1_val, beta_val_or_None)."""
    if r1_path.endswith(".bin") or r1_path.endswith(".bin.gz"):
        if not bim_path or bim_path in (".", "-"):
            sys.exit("ERROR: binary .bin r1_file requires --src-bim")
        _, s_snps, s_a1, s_a2 = read_bim(bim_path)
        raw_r = np.fromfile(r1_path, dtype=np.float64)
        if len(raw_r) != len(s_snps):
            sys.exit(f"ERROR: {r1_path} length ({len(raw_r)}) != {bim_path} ({len(s_snps)})")
        has_beta = bool(beta_path and beta_path not in (".", "-"))
        raw_b = None
        if has_beta and beta_path.endswith(".bin"):
            raw_b = np.fromfile(beta_path, dtype=np.float64)
            if len(raw_b) != len(s_snps):
                sys.exit(f"ERROR: {beta_path} length ({len(raw_b)}) != {bim_path} ({len(s_snps)})")
        src = {}
        for i, s in enumerate(s_snps):
            src[s] = (s_a1[i], s_a2[i], float(raw_r[i]), float(raw_b[i]) if raw_b is not None else None)
        return src, (raw_b is not None)

    # Text TSV mode: SNP A1 A2 r1 [beta] (header optional)
    beta_map = {}
    has_ext_beta = bool(beta_path and beta_path not in (".", "-"))
    if has_ext_beta:
        if beta_path.endswith(".bin"):
            if not bim_path or bim_path in (".", "-"):
                sys.exit("ERROR: binary beta_file with text r1_file requires --src-bim")
            _, b_snps, _, _ = read_bim(bim_path)
            arr_b = np.fromfile(beta_path, dtype=np.float64)
            if len(arr_b) != len(b_snps):
                sys.exit(f"ERROR: {beta_path} length != {bim_path}")
            beta_map = dict(zip(b_snps, arr_b.tolist()))
        else:
            with _open_txt(beta_path) as fh:
                for idx, line in enumerate(fh):
                    t = line.split()
                    if len(t) < 2:
                        continue
                    if idx == 0 and t[0].upper() in ("SNP", "RSID"):
                        continue
                    try:
                        beta_map[t[0]] = float(t[-1])
                    except ValueError:
                        continue

    src = {}
    embedded_beta = False
    with _open_txt(r1_path) as fh:
        col_snp, col_a1, col_a2, col_r1, col_beta = 0, 1, 2, 3, None
        for idx, line in enumerate(fh):
            t = line.split()
            if len(t) < 4:
                continue
            if idx == 0 and t[0].upper() in ("SNP", "RSID", "ID"):
                upper = [c.upper() for c in t]
                col_snp = upper.index("SNP") if "SNP" in upper else (upper.index("RSID") if "RSID" in upper else 0)
                col_a1 = upper.index("A1") if "A1" in upper else 1
                col_a2 = upper.index("A2") if "A2" in upper else 2
                for cand in ("R1", "R", "EFFECT", "VAL"):
                    if cand in upper:
                        col_r1 = upper.index(cand)
                        break
                for cand in ("BETA", "B"):
                    if cand in upper:
                        col_beta = upper.index(cand)
                        break
                continue
            try:
                rv = float(t[col_r1])
            except ValueError:
                continue
            if not np.isfinite(rv):
                continue
            bv = None
            if col_beta is not None and col_beta < len(t):
                try:
                    bv = float(t[col_beta])
                    embedded_beta = True
                except ValueError:
                    bv = None
            elif t[col_snp] in beta_map:
                bv = float(beta_map[t[col_snp]])
            src[t[col_snp]] = (t[col_a1].upper(), t[col_a2].upper(), rv, bv)
    return src, (embedded_beta or bool(beta_map))


def main():
    ap = argparse.ArgumentParser(description="Allele-align local or federated external TL source to target .bim.")
    ap.add_argument("--target-bim", required=True)
    ap.add_argument("--r1-file", required=True)
    ap.add_argument("--gam1", required=True, help="Scalar positive float or file containing it")
    ap.add_argument("--src-bim", default=".")
    ap.add_argument("--maf-file", default=".")
    ap.add_argument("--beta-file", default=".")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    gam1 = float(open(args.gam1).read().split()[0]) if os.path.exists(args.gam1) else float(args.gam1)
    if not (gam1 > 0.0):
        sys.exit(f"ERROR: invalid gam1={gam1}")

    t_chr, t_snp, t_a1, t_a2 = read_bim(args.target_bim)
    M = len(t_snp)

    src_map, has_beta = load_source_vectors(args.r1_file, args.src_bim, args.beta_file)
    has_maf = bool(args.maf_file and args.maf_file not in (".", "-"))
    frq_map = read_frq_map(args.maf_file) if has_maf else {}

    out_r1 = np.zeros(M, dtype=np.float64)
    out_beta = np.zeros(M, dtype=np.float64) if has_beta else None
    out_frq_lines = ["CHR SNP A1 A2 MAF NCHROBS\n"]

    n_matched, n_flipped, n_missing = 0, 0, 0
    for i in range(M):
        s = t_snp[i]
        ta1, ta2 = t_a1[i], t_a2[i]
        entry = src_map.get(s)
        if entry is None:
            n_missing += 1
            out_frq_lines.append(f"{t_chr[i]} {s} {ta1} {ta2} NA 0\n")
            continue

        sa1, sa2, rv, bv = entry
        d = match_direction(ta1, ta2, sa1, sa2)
        if d == 0:
            n_missing += 1
            out_frq_lines.append(f"{t_chr[i]} {s} {ta1} {ta2} NA 0\n")
            continue

        n_matched += 1
        if d < 0:
            n_flipped += 1
            out_r1[i] = -rv
            if out_beta is not None and bv is not None:
                out_beta[i] = -bv
        else:
            out_r1[i] = rv
            if out_beta is not None and bv is not None:
                out_beta[i] = bv

        if has_maf and s in frq_map:
            fa1, fa2, fval, nchr = frq_map[s]
            fd = match_direction(ta1, ta2, fa1, fa2)
            if fd > 0:
                out_frq_lines.append(f"{t_chr[i]} {s} {ta1} {ta2} {fval:.6g} {nchr}\n")
            elif fd < 0:
                out_frq_lines.append(f"{t_chr[i]} {s} {ta1} {ta2} {1.0 - fval:.6g} {nchr}\n")
            else:
                out_frq_lines.append(f"{t_chr[i]} {s} {ta1} {ta2} 0.5 2\n")
        else:
            # Bare (r1, gam1) mode or missing MAF entry: synthesize valid presence marker
            out_frq_lines.append(f"{t_chr[i]} {s} {ta1} {ta2} 0.5 2\n")

    if n_matched == 0:
        sys.exit(f"ERROR: 0 SNPs overlapped between source {args.r1_file} and target {args.target_bim}")

    def write_atomic_bin(path, arr):
        tmp = f"{path}.{os.getpid()}.tmp"
        arr.tofile(tmp)
        os.replace(tmp, path)

    write_atomic_bin(os.path.join(args.outdir, "aligned_r1.bin"), out_r1)
    if out_beta is not None:
        write_atomic_bin(os.path.join(args.outdir, "aligned_beta.bin"), out_beta)

    frq_p = os.path.join(args.outdir, "aligned_maf.frq")
    tmp_f = f"{frq_p}.{os.getpid()}.tmp"
    with open(tmp_f, "w") as fh:
        fh.writelines(out_frq_lines)
    os.replace(tmp_f, frq_p)

    with open(os.path.join(args.outdir, "aligned_gam1.txt"), "w") as fh:
        fh.write(f"{gam1:.10g}\n")

    stats = {
        "n_target": M,
        "n_matched": n_matched,
        "n_flipped": n_flipped,
        "n_missing": n_missing,
        "has_maf": has_maf,
        "has_beta": has_beta,
        "gam1": gam1,
    }
    with open(os.path.join(args.outdir, "align_stats.json"), "w") as fh:
        json.dump(stats, fh, indent=2)
    print(f"Aligned source -> {args.outdir}: matched {n_matched}/{M} SNPs (flipped={n_flipped}, missing={n_missing}, maf={has_maf}, beta={has_beta})")


if __name__ == "__main__":
    main()
