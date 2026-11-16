#!/usr/bin/env python
"""Compare the formula lists of two processed samples.

    python tools/compare_samples.py SampleA SampleB

Reads <output_dir>/<sample>/<sample>_formulas.csv for both, prints the overlap
and writes <output_dir>/sample_comparisons/<A>_vs_<B>.csv and .png.
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")  # write figures to files, no window

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from nanodesi_corems import load_config  # noqa: E402

COLORS = {"both": "#adb5bd", "a": "#2a9d8f", "b": "#e76f51"}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("sample_a")
    parser.add_argument("sample_b")
    parser.add_argument("--config", type=Path, default=None)
    args = parser.parse_args()

    import matplotlib.pyplot as plt

    out_root = Path(load_config(args.config)["paths"]["output_dir"])
    a_name, b_name = args.sample_a, args.sample_b
    tables = {}
    for name in (a_name, b_name):
        path = out_root / name / f"{name}_formulas.csv"
        if not path.exists():
            parser.error(f"{path} not found; process the sample first")
        tables[name] = pd.read_csv(path)
    a, b = tables[a_name], tables[b_name]

    keep = ["formula", "class", "Calculated m/z", "DBE", "H/C", "O/C"]
    merged = a[keep + ["relative_abundance_percent"]].merge(
        b[keep + ["relative_abundance_percent"]], on="formula", how="outer", suffixes=("_a", "_b"))
    for col in keep[1:]:
        merged[col] = merged[f"{col}_a"].fillna(merged[f"{col}_b"])
        merged = merged.drop(columns=[f"{col}_a", f"{col}_b"])
    in_a, in_b = merged["relative_abundance_percent_a"].notna(), merged["relative_abundance_percent_b"].notna()
    merged["where"] = np.select([in_a & in_b, in_a], ["both", "a"], default="b")
    merged = merged.rename(columns={"relative_abundance_percent_a": f"rel_abundance_{a_name}",
                                    "relative_abundance_percent_b": f"rel_abundance_{b_name}"})
    merged["where"] = merged["where"].map({"both": "both", "a": f"{a_name} only", "b": f"{b_name} only"})

    n_both = int((in_a & in_b).sum())
    print(f"{a_name}: {len(a)} formulas   {b_name}: {len(b)} formulas")
    print(f"shared: {n_both}   Jaccard: {n_both / len(merged):.3f}")
    print(f"intensity of {a_name} in shared formulas: {a.loc[a['formula'].isin(b['formula']), 'Peak Height'].sum() / a['Peak Height'].sum():.1%}")
    print(f"intensity of {b_name} in shared formulas: {b.loc[b['formula'].isin(a['formula']), 'Peak Height'].sum() / b['Peak Height'].sum():.1%}")
    print(pd.crosstab(merged["class"], merged["where"]).to_string())

    labels = {"both": "both", "a": f"{a_name} only", "b": f"{b_name} only"}
    fig, axes = plt.subplots(1, 3, figsize=(17, 5.2))
    for key in ("both", "a", "b"):
        sub = merged[merged["where"] == labels[key]]
        style = dict(s=9 if key == "both" else 14, color=COLORS[key], alpha=0.5 if key == "both" else 0.8,
                     edgecolor="none", label=f"{labels[key]} ({len(sub)})")
        axes[0].scatter(sub["O/C"], sub["H/C"], **style)
        axes[1].scatter(sub["Calculated m/z"], sub["DBE"], **style)
    axes[0].set(xlabel="O/C", ylabel="H/C", title="Van Krevelen")
    axes[1].set(xlabel="m/z", ylabel="DBE", title="DBE vs m/z")
    axes[0].legend(frameon=False, fontsize=9)

    ax = axes[2]
    sub = merged[merged["where"] == "both"]
    ax.scatter(sub[f"rel_abundance_{a_name}"], sub[f"rel_abundance_{b_name}"], s=9, color="#264653", alpha=0.6)
    ax.plot([1e-2, 100], [1e-2, 100], color="black", lw=0.7)
    ax.set(xscale="log", yscale="log", xlabel=f"{a_name} (% of base peak)", ylabel=f"{b_name} (% of base peak)",
           title="Relative abundance of shared formulas")
    fig.tight_layout()

    out = out_root / "sample_comparisons"
    out.mkdir(parents=True, exist_ok=True)
    stem = f"{a_name}_vs_{b_name}"
    merged.sort_values("Calculated m/z").to_csv(out / f"{stem}.csv", index=False)
    fig.savefig(out / f"{stem}.png", dpi=170)
    print(f"written: {out / stem}.csv / .png")


if __name__ == "__main__":
    main()
