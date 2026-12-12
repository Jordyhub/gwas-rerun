import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

f, prefix = sys.argv[1], sys.argv[2]
d = pd.read_csv(f, sep="\t", na_values=".", low_memory=False)
d = d[d["TEST"] == "ADD"].dropna(subset=["P", "Z_STAT"])
d = d[d["P"] > 0]
d["CHR"] = pd.to_numeric(d["#CHROM"], errors="coerce")
d = d.dropna(subset=["CHR"]).astype({"CHR": int}).sort_values(["CHR", "POS"])
d["nlogp"] = -np.log10(d["P"])
lam = np.median(d["Z_STAT"] ** 2) / 0.456
print(f"{f}: n={len(d)} lambda={lam:.3f}")

# Manhattan
fig, ax = plt.subplots(figsize=(12, 4.5))
offset, ticks, labels = 0, [], []
for i, (chrom, g) in enumerate(d.groupby("CHR")):
    ax.scatter(g["POS"] + offset, g["nlogp"], s=3, color=["#3B6EA5", "#8AAFCB"][i % 2], rasterized=True)
    ticks.append(offset + g["POS"].median()); labels.append(str(chrom))
    offset += g["POS"].max()
ax.axhline(-np.log10(5e-8), color="red", ls="--", lw=1, label="5e-8")
ax.axhline(-np.log10(1e-5), color="grey", ls="--", lw=1, label="1e-5")
ax.set_xticks(ticks); ax.set_xticklabels(labels, fontsize=7)
ax.set_xlabel("Chromosome"); ax.set_ylabel("-log10(P)"); ax.legend(fontsize=8)
ax.set_title(f"{f} (n={len(d):,}, lambda={lam:.3f})", fontsize=9)
fig.savefig(f"{prefix}_manhattan.png", dpi=140, bbox_inches="tight")

# QQ: sorted ascending p paired with expected quantiles in the same order
p = np.sort(d["P"].values)
n = len(p)
exp = -np.log10((np.arange(1, n + 1) - 0.5) / n)
obs = -np.log10(p)
fig, ax = plt.subplots(figsize=(5, 5))
ax.scatter(exp, obs, s=3, alpha=0.5, rasterized=True)
lim = max(exp.max(), obs.max())
ax.plot([0, lim], [0, lim], "r--", lw=1)
ax.set_xlabel("Expected -log10(P)"); ax.set_ylabel("Observed -log10(P)")
ax.set_title(f"QQ plot (lambda={lam:.3f})", fontsize=9)
fig.savefig(f"{prefix}_qq.png", dpi=140, bbox_inches="tight")

# Top hits
cols = [c for c in ["#CHROM", "POS", "ID", "A1", "A1_FREQ", "OR", "P"] if c in d.columns]
d.nsmallest(10, "P")[cols].to_csv(f"{prefix}_top10.csv", index=False)
print(d.nsmallest(10, "P")[cols].to_string(index=False))
