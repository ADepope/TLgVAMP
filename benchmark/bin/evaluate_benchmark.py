#!/usr/bin/env python3
"""Evaluate all enabled PRS methods across target cohorts with paired bootstrap CIs & plots."""
import argparse
import os
import sys
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except Exception as exc:
    plt = None
    sys.stderr.write(f"WARNING: matplotlib unavailable ({exc}); skipping built-in plots\n")
import numpy as np
import pandas as pd


STYLE = {
    "LDpred2": ("#a3a29b", "X"),
    "Weighted_LDpred2": ("#5f5e58", "d"),
    "PRS_CSx": ("#2a78d6", "v"),
    "MUSS": ("#eb6834", "s"),
    "Weighted_MUSS": ("#1baf7a", "D"),
    "MUSSEL": ("#eda100", "o"),
    "SuperStack": ("#6250d6", "*"),
}


def r2_vec(y, p):
    if np.std(p) == 0.0 or np.std(y) == 0.0:
        return 0.0
    return float(np.corrcoef(y, p)[0, 1] ** 2)


def paired_bootstrap(y, preds_dict, B, seed):
    rng = np.random.default_rng(seed)
    n = len(y)
    methods = sorted(preds_dict.keys())
    draws = np.empty((B, len(methods)), dtype=np.float64)
    batch = max(100, min(500, B))
    for s0 in range(0, B, batch):
        k = min(batch, B - s0)
        idx = rng.integers(0, n, size=(k, n))
        yb = y[idx].copy()
        yb -= yb.mean(axis=1, keepdims=True)
        y2 = np.sum(yb * yb, axis=1)
        for j, m in enumerate(methods):
            pb = preds_dict[m][idx].copy()
            pb -= pb.mean(axis=1, keepdims=True)
            denom = y2 * np.sum(pb * pb, axis=1)
            r = np.where(denom > 0.0, np.sum(yb * pb, axis=1) ** 2 / denom, 0.0)
            draws[s0:s0 + k, j] = r
    return methods, draws


def main():
    ap = argparse.ArgumentParser(description="Unified paired-bootstrap benchmark evaluator.")
    ap.add_argument("--prs-files", required=True, help="Comma-separated POP:METHOD:PATH entries")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--B", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    by_pop = {}
    for tok in args.prs_files.split(","):
        tok = tok.strip()
        if not tok:
            continue
        pop, meth, path = tok.split(":", 2)
        df = pd.read_csv(path, sep="\t")
        df["KEY"] = df["FID"].astype(str) + "::" + df["IID"].astype(str)
        by_pop.setdefault(pop, {})[meth] = df

    ci_rows, pair_rows = [], []
    for pop_idx, pop in enumerate(sorted(by_pop.keys())):
        mdict = by_pop[pop]
        common = None
        for df in mdict.values():
            keys = set(df["KEY"])
            common = keys if common is None else common.intersection(keys)
        common_sorted = sorted(common)
        if len(common_sorted) < 20:
            sys.exit(f"ERROR [{pop}]: too few common test samples ({len(common_sorted)})")

        ref_m = next(iter(mdict.values())).set_index("KEY").loc[common_sorted]
        y = ref_m["Phenotype"].values.astype(np.float64)
        preds = {m: df.set_index("KEY").loc[common_sorted, "PRS"].values.astype(np.float64) for m, df in mdict.items()}
        meths, draws = paired_bootstrap(y, preds, args.B, args.seed + 1000 + pop_idx)
        m_idx = {m: i for i, m in enumerate(meths)}

        for m in meths:
            r = r2_vec(y, preds[m])
            lo, hi = np.percentile(draws[:, m_idx[m]], [2.5, 97.5])
            ci_rows.append({"pop": pop, "method": m, "n_test": len(y), "R2": r, "ci_lo": float(lo), "ci_hi": float(hi)})

        if "SuperStack" in mdict:
            ss_vec = preds["SuperStack"]
            ss_d = draws[:, m_idx["SuperStack"]]
            for comp in meths:
                if comp == "SuperStack":
                    continue
                d_obs = r2_vec(y, ss_vec) - r2_vec(y, preds[comp])
                diff_draws = ss_d - draws[:, m_idx[comp]]
                d_lo, d_hi = np.percentile(diff_draws, [2.5, 97.5])
                p_two = float(2.0 * min(np.mean(diff_draws <= 0.0), np.mean(diff_draws >= 0.0)))
                pair_rows.append({
                    "pop": pop,
                    "method": "SuperStack",
                    "competitor": comp,
                    "R2_superstack": r2_vec(y, ss_vec),
                    "R2_competitor": r2_vec(y, preds[comp]),
                    "delta_R2": float(d_obs),
                    "ci_lo": float(d_lo),
                    "ci_hi": float(d_hi),
                    "p_boot": min(1.0, p_two),
                    "sig": "win" if d_lo > 0 else ("loss" if d_hi < 0 else "tie"),
                })

    ci_df = pd.DataFrame(ci_rows)
    ci_df.to_csv(os.path.join(args.outdir, "boot_ci.csv"), index=False)
    sum_df = ci_df.groupby("method", as_index=False).agg(n_targets=("pop", "count"), mean_R2=("R2", "mean"), median_R2=("R2", "median"))
    sum_df = sum_df.sort_values("mean_R2", ascending=False)
    sum_df.to_csv(os.path.join(args.outdir, "summary.csv"), index=False)

    pair_df = pd.DataFrame(pair_rows)
    pair_df.to_csv(os.path.join(args.outdir, "boot_paired.csv"), index=False)

    if plt is not None:
        # Bar plot of test R2 per target x method
        piv = ci_df.pivot(index="pop", columns="method", values="R2")
        order_m = [m for m in STYLE if m in piv.columns] + [m for m in piv.columns if m not in STYLE]
        piv = piv[order_m]
        fig, ax = plt.subplots(figsize=(max(6.0, 2.2 * len(piv)), 4.2))
        x = np.arange(len(piv.index))
        w = 0.8 / max(1, len(order_m))
        for k, m in enumerate(order_m):
            col = STYLE.get(m, ("#444444", "o"))[0]
            ax.bar(x + (k - (len(order_m) - 1) / 2.0) * w, piv[m].values, width=w, label=m, color=col)
        ax.set_xticks(x, piv.index)
        ax.set_ylabel("Test R²")
        ax.set_title("Multi-ancestry PRS Benchmark: Test R² by Target Cohort")
        ax.legend(frameon=False, ncol=min(4, len(order_m)))
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        fig.tight_layout()
        fig.savefig(os.path.join(args.outdir, "benchmark_r2.png"), dpi=220, bbox_inches="tight")
        plt.close(fig)

        if len(pair_df) > 0:
            fig, ax = plt.subplots(figsize=(7.0, max(3.0, 0.48 * len(pair_df))))
            y_pos = np.arange(len(pair_df))
            lbls = [f"{r['pop']} vs {r['competitor']}" for _, r in pair_df.iterrows()]
            cols = ["#2a78d6" if s == "win" else ("#eb6834" if s == "loss" else "#777777") for s in pair_df["sig"]]
            ax.axvline(0.0, color="#555555", ls="--", lw=1.0)
            for i, (_, r) in enumerate(pair_df.iterrows()):
                ax.errorbar(r["delta_R2"], i, xerr=[[r["delta_R2"] - r["ci_lo"]], [r["ci_hi"] - r["delta_R2"]]],
                            fmt="*", color=cols[i], ms=8, capsize=3, elinewidth=1.6)
            ax.set_yticks(y_pos, lbls)
            ax.invert_yaxis()
            ax.set_xlabel("Paired ΔR² (Super-stack minus Competitor, 95% bootstrap CI)")
            ax.set_title("Head-to-Head Paired Comparison: Super-stack")
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            fig.tight_layout()
            fig.savefig(os.path.join(args.outdir, "paired_vs_superstack.png"), dpi=220, bbox_inches="tight")
            plt.close(fig)

    print("Evaluation complete:\n", sum_df.to_string(index=False))


if __name__ == "__main__":
    main()
