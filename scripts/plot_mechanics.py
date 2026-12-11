"""Regenerate the section 21 figures from the mechanical experiments."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


PICTURES = Path("docs/pictures")


def plot_energy():
    rows = np.genfromtxt("output_mechanics_energy.csv", delimiter=",", names=True)
    time = rows["periods"]
    fig, (energy, error) = plt.subplots(2, 1, figsize=(8, 6), sharex=True, layout="constrained")
    energy.semilogy(time, rows["explicit_euler"], label="Explicit Euler", color="#a53627")
    energy.semilogy(time, rows["implicit_euler"], label="Implicit Euler", color="#485d80")
    energy.axhline(1, color="0.5", linestyle=":", linewidth=1)
    energy.set_ylabel(r"$E(t)/E(0)$")
    error.plot(time, rows["crank_nicolson"] - 1, label="Crank–Nicolson", color="#005e8a")
    error.plot(time, rows["verlet"] - 1, label="Störmer–Verlet", color="#a85d00")
    error.set(xlabel="Time (initial pendulum periods)", ylabel=r"$E(t)/E(0)-1$")
    for ax in (energy, error):
        ax.legend(loc="best")
        ax.grid(alpha=0.25)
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
