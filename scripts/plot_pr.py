#!/usr/bin/env -S uv run --with matplotlib --with numpy python3
"""Update docs/pr_curve.png from docs/hill-climb-history.md."""
import csv
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

rows = []
with open("docs/hill-climb-history.md") as f:
    reader = csv.DictReader(f)
    for r in reader:
        if not r.get("commit-hash") or not r.get("precision"):
            continue
        rows.append((
            r["commit-hash"].strip(),
            float(r["precision"]),
            float(r["recall"]),
            r["short change description"].strip(),
        ))

fig, ax = plt.subplots(figsize=(7, 5.5), dpi=140)
xs = np.linspace(0.05, 1.0, 200)
for f1 in [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]:
    ys = f1 * xs / (2 * xs - f1)
    mask = (ys >= 0) & (ys <= 1.0)
    ax.plot(xs[mask] * 100, ys[mask] * 100, "--", color="#dddddd", linewidth=0.8, zorder=1)

# Manta baseline on HG002 chr21+chr22 pooled
ax.scatter([15.93], [87.88], marker="*", s=180, color="#d62728", zorder=5,
           label="Manta baseline (chr21+22: F1=27.0%)")

if rows:
    recs = [r[2] for r in rows]
    precs = [r[1] for r in rows]
    ax.plot(recs, precs, "-o", color="#1f77b4", linewidth=2, markersize=7, zorder=4,
            label="ossv (chr21+22 pooled)")
    for i, (h, p, r, _desc) in enumerate(rows):
        ax.annotate(f"v{i} ({h[:6]})", (r, p), textcoords="offset points", xytext=(6, 4), fontsize=8)

ax.set_xlabel("Recall (%)")
ax.set_ylabel("Precision (%)")
ax.set_title("ossv Precision-Recall Trajectory (HG002 chr21+22 pooled)")
ax.set_xlim(0, 100)
ax.set_ylim(0, 105)
ax.grid(True, alpha=0.3)
ax.legend(loc="lower left", fontsize=9)
fig.tight_layout()
os.makedirs("docs", exist_ok=True)
fig.savefig("docs/pr_curve.png")
print(f"Wrote docs/pr_curve.png with {len(rows)} points")
