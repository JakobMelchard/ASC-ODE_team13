"""Regenerate the section 21 figures from the mechanical experiments."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


PICTURES = Path("docs/pictures")


def plot_energy():
    rows = np.genfromtxt("output_mechanics_energy.csv", delimiter=",", names=True)
    time = rows["periods"]
    fig, ((explicit, implicit), (peaks, detail)) = plt.subplots(
        2, 2, figsize=(9, 6), layout="constrained"
    )

    explicit.plot(time, rows["explicit_euler"], color="#a53627", linewidth=1.6)
    explicit.set(title="Explicit Euler", ylabel=r"Energy $E/E_0$", xlim=(0, 1000), ylim=(0, 380))

    early = time <= 40
    implicit.plot(time[early], rows["implicit_euler"][early], color="#485d80", linewidth=1.6)
    implicit.set(title="Implicit Euler", ylabel=r"Energy $E/E_0$", xlim=(0, 40), ylim=(0, 1.05))

    edges = np.append(np.arange(0, time[-1], 10), time[-1])
    windows = np.searchsorted(time, edges[:-1], side="right")
    early = time <= 2
    for field, label, color, linestyle in [
        ("crank_nicolson", "Crank–Nicolson", "#005e8a", "--"),
        ("verlet", "Störmer–Verlet", "#a85d00", "-"),
    ]:
        error = 1e6 * (rows[field] - 1)
        window_peaks = np.maximum.reduceat(np.abs(error), windows)
        peaks.stairs(window_peaks, edges, baseline=None, label=label, color=color,
                     linestyle=linestyle, linewidth=1.8)
        detail.plot(time[early], error[early], color=color, linestyle=linestyle,
                    linewidth=1.3, marker=".", markersize=4)

    peaks.set(title="Peak error per 10 periods",
              ylabel="Absolute energy error (ppm)", xlim=(0, 1000), ylim=(0, 280))
    peaks.legend(loc="center right", frameon=False)
    detail.set(title="Energy oscillations over two periods",
               ylabel="Signed energy error (ppm)", xlim=(0, 2), ylim=(-260, 12))

    for ax in (explicit, implicit, peaks, detail):
        ax.grid(axis="y", alpha=0.25)
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Pendulum energy over 1,000 periods", fontsize=15, fontweight="bold")
    fig.supxlabel("Time (initial pendulum periods)", fontsize=10)
    fig.savefig(PICTURES / "mechanics_energy.png", dpi=160)
    plt.close(fig)


def plot_constraints():
    rows = np.genfromtxt("output_mechanics_constraints.csv", delimiter=",", names=True)
    fig, (constraint, multiplier) = plt.subplots(
        2, 1, figsize=(8, 6), sharex=True, layout="constrained"
    )
    for rho, color in [(1.0, "#005e8a"), (0.8, "#a85d00")]:
        selected = rows[rows["rho"] == rho]
        for ax, field in [(constraint, "constraint"), (multiplier, "lambda")]:
            ax.plot(selected["periods"], selected[field], label=rf"$\rho^\infty={rho}$",
                    color=color, linewidth=1)
    constraint.set_ylabel(r"$c(q)$ ($\mathrm{m}^2$)")
    multiplier.set(xlabel="Time (initial pendulum periods)", ylabel=r"$\lambda$ ($\mathrm{N/m}$)")
    for ax in (constraint, multiplier):
        ax.legend(loc="best")
        ax.grid(alpha=0.25)
    fig.savefig(PICTURES / "mechanics_constraints.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    plot_energy()
    plot_constraints()
