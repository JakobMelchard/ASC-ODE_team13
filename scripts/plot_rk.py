#!/usr/bin/env python3
"""Plot the Runge-Kutta convergence test from demos/test_rk.cpp (run it first)."""

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

base = Path(__file__).resolve().parent.parent
rows = defaultdict(list)
with open(base / "output_rk.csv") as f:
    for row in csv.DictReader(f):
        rows[row["method"]].append((float(row["tau"]), float(row["error"])))

fig, ax = plt.subplots(figsize=(8.5, 5))
for method, data in rows.items():
    tau, error = zip(*data)
    ax.loglog(tau, error, "--" if method.startswith("RK") else "o-", ms=3, label=method)

ax.set_xlabel(r"time-step $\tau$")
ax.set_ylabel("error at $t=10$")
ax.set_title(r"$y'' = -y$: Runge-Kutta convergence")
ax.grid(True, which="both", alpha=0.3)
ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1))
fig.tight_layout()

out = base / "docs" / "pictures" / "rk_order.png"
out.parent.mkdir(exist_ok=True)
fig.savefig(out, dpi=150)
print(out)
