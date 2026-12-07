# TLgVAMP Nextflow Pipeline (`benchmark/`)

Ancestry-agnostic Nextflow DSL2 pipeline for **Super-stack (`G5+u3+u03+sigw_6it`)** and optional multi-ancestry competitors (`LDpred2`, `Weighted LDpred2`, `PRS-CSx`, `MUSS`, `Weighted MUSS`, `MUSSEL`).

## Highlights
- **Zero-config `Super-stack` default:** Requires only PLINK cohorts + phenotypes (zero external LD panels and zero summary statistics needed).
- **100% ancestry-agnostic:** Works identically on arbitrary population labels (`POP_A`, `EUR`, `AFR`, `BBJ`, etc.) with `G5+u3+u03+sigw_6it` (base `grid5` + 7 `grid5` TL inits + 3 dialled TL arms `[u003, u0003, sigw]` scored at `[2,3,5,8,12,20]`).
- **Federated external sources (`role=external_source`):** Collaborators do not need to share genotypes or phenotypes. Supply either:
  - `(r1_file, gam1, maf_file[, beta_file])`, or
  - bare `(r1_file, gam1)` pairs (missing/absent SNPs are automatically allele-aligned, masked via `--tl-mask-missing 1`, and `sigw` falls back to `|r1|`).
  Local cohorts also automatically publish shareable bundles under `results/tl_bundles/<pop>/`.
- **Two LD modes (`--ld_mode`):**
  - `external` (real-data default; consumes prebuilt LD panels only when competitors are requested)
  - `discovery_1k` (simulation replication: builds `N=1,000` discovery-LD Berisa blocks for `MUSS`/`MUSSEL` and banded + PSD block-split LD for `LDpred2` v2).

## Quickstart

### 1. Minimal Real-Data `Super-stack`
```bash
nextflow run benchmark/main.nf \
  -profile slurm \
  --input benchmark/examples/samplesheet_minimal_real.csv \
  --outdir results_real \
  --methods superstack
```

### 2. Federated Run (`role=external_source`)
```bash
nextflow run benchmark/main.nf \
  -profile slurm \
  --input benchmark/examples/samplesheet_federated.csv \
  --outdir results_federated \
  --methods superstack
```
External sources may use self-describing `r1.tsv.gz` (`SNP A1 A2 r1 [BETA]`, matching what `results/tl_bundles/<pop>/<pop>_r1.tsv.gz` exports) or binary `.bin` + `bim_file`.

### 3. Full MUSSEL Simulation Replication
```bash
nextflow run benchmark/main.nf \
  -profile slurm,sim_replication \
  --input benchmark/examples/samplesheet_simulation.csv \
  --outdir results_sim \
  --mussel_pkg /path/to/MUSSEL \
  --prscsx_dir /path/to/PRScsx \
  --ldref_prscsx /path/to/PRScsx_LD
```

## Outputs
- `results/tl_bundles/<pop>/` — Shareable federated source artifacts (`<pop>_r1.tsv.gz`, `<pop>_gam1.txt`, `.frq`)
- `results/superstack/<pop>/` — Test PRS (`superstack_test_prs.tsv`), standardized Ridge weights, and metrics JSON
- `results/{ldpred2,prscsx,mussel}/` — Competitor PRS outputs (when enabled)
- `results/evaluation/` — Paired-bootstrap summary CSVs (`summary.csv`, `boot_ci.csv`, `boot_paired.csv`) and plots (`benchmark_r2.png`, `paired_vs_superstack.png`)
