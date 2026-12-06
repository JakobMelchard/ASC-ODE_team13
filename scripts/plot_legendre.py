#!/usr/bin/env python3
"""Plot the Legendre polynomials and their AutoDiff derivatives from demos/legendre.cpp (run it first)."""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

base = Path(__file__).resolve().parent.parent
with open(base / "output_legendre.csv") as f:
    rows = list(csv.DictReader(f))
x = [float(r["x"]) for r in rows]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4.5))
for k in range(6):
    ax1.plot(x, [float(r[f"P{k}"]) for r in rows], label=f"$P_{k}$")
    ax2.plot(x, [float(r[f"dP{k}"]) for r in rows], label=f"$P_{k}'$")
ax1.set_title("Legendre polynomials")
ax2.set_title("Derivatives by AutoDiff")
for ax in (ax1, ax2):
    ax.set_xlabel("$x$")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=6)
fig.tight_layout()

out = base / "docs" / "pictures" / "legendre.png"
out.parent.mkdir(exist_ok=True)
fig.savefig(out, dpi=150)
print(out)
