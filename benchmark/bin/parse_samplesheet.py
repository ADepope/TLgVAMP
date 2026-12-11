#!/usr/bin/env python3
"""Validate and normalize the minimal Nextflow samplesheet.csv.

Supports three mutually compatible cohort roles:
  - target          : local cohort with train + tune + test PLINK bfiles & phenotypes
  - source          : local cohort with train + tune PLINK bfiles & phenotypes (acts only as TL/multi-pop source)
  - external_source : federated external summary cohort requiring ONLY (pop, role, r1_file, gam1),
                      with optional (maf_file, beta_file, bim_file) and ZERO genotypes/phenotypes.
  - external_sumstats : summary-stats-only cohort for external competitors (requires pop, role, sumstats,
                        plus external LD refs when ld_mode=external); ZERO individual-level genotypes/phenotypes.

Outputs a normalized TSV (cohorts.tsv) with all optional columns filled ('.' if omitted).
"""
import argparse
import csv
import os
import sys

ALL_COLS = [
    "pop", "role",
    "bfile_train", "pheno_train",
    "bfile_tune", "pheno_tune",
    "bfile_test", "pheno_test",
    "covar_train", "covar_tune", "covar_test",
    "r1_file", "gam1", "maf_file", "beta_file", "bim_file",
    "sumstats",
    "ld_ref_ldpred2", "ld_ref_ldpred2_blk", "ld_ref_muss", "ld_ref_prscsx",
    "berisa_pop",
]
VALID_ROLES = {"target", "source", "external_source", "external_sumstats"}


def check_bfile(prefix, label, pop):
    for ext in (".bed", ".bim", ".fam"):
        p = prefix + ext
        if not os.path.exists(p):
            sys.exit(f"ERROR [{pop}]: missing PLINK file {p} (for {label})")


def check_file(path, label, pop):
    if not os.path.exists(path):
        sys.exit(f"ERROR [{pop}]: missing file {path} (for {label})")


def parse_gam1(val, pop):
    s = (val or "").strip()
    if not s:
        sys.exit(f"ERROR [{pop}]: external_source requires 'gam1' (positive scalar or path to 1-number file)")
    if os.path.exists(s):
        txt = open(s).read().strip().split()[0]
        g = float(txt)
    else:
        g = float(s)
    if not (g > 0.0):
        sys.exit(f"ERROR [{pop}]: gam1 must be > 0, got {s}")
    return f"{g:.10g}"


def main():
    ap = argparse.ArgumentParser(description="Validate and normalize benchmark samplesheet CSV.")
    ap.add_argument("--input", required=True, help="Path to samplesheet.csv")
    ap.add_argument("--outdir", default=".", help="Output directory for cohorts.tsv")
    ap.add_argument("--methods", default="superstack", help="Comma-separated enabled methods")
    ap.add_argument("--ld-mode", default="external", choices=["external", "discovery_1k"])
    ap.add_argument("--stub", action="store_true", help="Skip strict disk existence checks (for -stub-run)")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    methods = {m.strip().lower() for m in args.methods.split(",") if m.strip()}
    valid_methods = {"superstack", "ldpred2", "prscsx", "mussel"}
    bad_m = methods - valid_methods
    if bad_m:
        sys.exit(f"ERROR: unsupported methods {sorted(bad_m)}; choose from {sorted(valid_methods)}")

    with open(args.input, newline="") as fh:
        reader = csv.DictReader(fh)
        if not reader.fieldnames:
            sys.exit(f"ERROR: empty CSV file {args.input}")
        fnames = [c.strip() for c in reader.fieldnames]
        if "pop" not in fnames or "role" not in fnames:
            sys.exit("ERROR: samplesheet must include 'pop' and 'role' columns")

        rows = []
        seen_pops = set()
        for idx, raw in enumerate(reader, start=2):
            row = {k.strip(): (v.strip() if v is not None else "") for k, v in raw.items() if k is not None}
            if not any(row.values()):
                continue
            pop = row.get("pop", "")
            role = row.get("role", "").lower()
            if not pop:
                sys.exit(f"ERROR line {idx}: missing 'pop'")
            if pop in seen_pops:
                sys.exit(f"ERROR line {idx}: duplicate population '{pop}'")
            seen_pops.add(pop)
            if role not in VALID_ROLES:
                sys.exit(f"ERROR [{pop}] line {idx}: role must be one of {sorted(VALID_ROLES)}, got '{role}'")

            if role in ("target", "source"):
                for req in ("bfile_train", "pheno_train", "bfile_tune", "pheno_tune"):
                    if not row.get(req):
                        sys.exit(f"ERROR [{pop}]: local {role} requires '{req}'")
                if role == "target":
                    for req in ("bfile_test", "pheno_test"):
                        if not row.get(req):
                            sys.exit(f"ERROR [{pop}]: target requires '{req}'")
                if not args.stub:
                    check_bfile(row["bfile_train"], "bfile_train", pop)
                    check_file(row["pheno_train"], "pheno_train", pop)
                    check_bfile(row["bfile_tune"], "bfile_tune", pop)
                    check_file(row["pheno_tune"], "pheno_tune", pop)
                    if row.get("bfile_test"):
                        check_bfile(row["bfile_test"], "bfile_test", pop)
                    if row.get("pheno_test"):
                        check_file(row["pheno_test"], "pheno_test", pop)
                    for optf in ("covar_train", "covar_tune", "covar_test", "sumstats"):
                        if row.get(optf):
                            check_file(row[optf], optf, pop)
            elif role == "external_source":
                # external_source: requires ONLY pop, role, r1_file, gam1
                if not row.get("r1_file"):
                    sys.exit(f"ERROR [{pop}]: external_source requires 'r1_file'")
                if not args.stub:
                    check_file(row["r1_file"], "r1_file", pop)
                    for optf in ("maf_file", "beta_file", "bim_file"):
                        if row.get(optf):
                            check_file(row[optf], optf, pop)
                    row["gam1"] = parse_gam1(row.get("gam1", ""), pop)
                else:
                    if not row.get("gam1"):
                        row["gam1"] = "1.0e5"
            else:
                # external_sumstats: requires ONLY pop, role, sumstats (+ optional bim_file)
                if not row.get("sumstats"):
                    sys.exit(f"ERROR [{pop}]: external_sumstats requires 'sumstats'")
                if not args.stub:
                    check_file(row["sumstats"], "sumstats", pop)
                    if row.get("bim_file"):
                        check_file(row["bim_file"], "bim_file", pop)

            norm = {c: (row.get(c, "").strip() or ".") for c in ALL_COLS}
            norm["role"] = role
            rows.append(norm)

    n_tgt = sum(1 for r in rows if r["role"] == "target")
    n_src_any = sum(1 for r in rows if r["role"] in ("target", "source", "external_source"))
    if n_tgt < 1:
        sys.exit("ERROR: samplesheet must define at least 1 row with role=target")
    if "superstack" in methods and n_src_any < 2:
        sys.exit("ERROR: Super-stack transfer learning requires at least 2 populations (e.g. >=1 target and >=1 source or external_source)")

    out_tsv = os.path.join(args.outdir, "cohorts.tsv")
    with open(out_tsv, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(ALL_COLS)
        for r in rows:
            w.writerow([r[c] for c in ALL_COLS])

    print(f"Validated {len(rows)} cohorts ({n_tgt} targets) -> {out_tsv}")


if __name__ == "__main__":
    main()
