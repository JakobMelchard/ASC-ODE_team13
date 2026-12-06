#!/usr/bin/env python3
"""Plot the adaptive step-size results written by test_adaptive."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
PICS = ROOT / "docs" / "pictures"


def read_csv(name):
    data = np.genfromtxt(ROOT / name, delimiter=",", names=True)
    return data


def plot_arenstorf():
    data = read_csv("output_arenstorf.csv")
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.plot(data["x1"], data["x2"], lw=0.8)
    ax.set_xlabel("$x_1$")
    ax.set_ylabel("$x_2$")
    ax.set_title("Arenstorf orbit, adaptive Bogacki-Shampine")
    ax.set_aspect("equal")
    fig.tight_layout()
    fig.savefig(PICS / "arenstorf_orbit.png", dpi=150)

    t = data["t"]
    tau = np.diff(t)
    fig, ax = plt.subplots(figsize=(6, 3))
    ax.semilogy(t[1:], tau, lw=0.5)
    ax.set_xlabel("$t$")
    ax.set_ylabel(r"$\tau$")
    ax.set_title("Arenstorf: time step")
    fig.tight_layout()
    fig.savefig(PICS / "arenstorf_tau.png", dpi=150)


def plot_oregonator():
    explicit = read_csv("output_oregonator_explicit.csv")
    implicit = read_csv("output_oregonator_implicit.csv")
    species = ["c1", "c2", "c3", "c4", "c5"]
    labels = [r"$c_1$", r"$c_2$", r"$c_3$", r"$c_4$", r"$c_5$"]

    fig, axes = plt.subplots(2, 1, figsize=(7, 6), sharex=True)
    for data, ax, title in [
        (explicit, axes[0], "Bogacki-Shampine 3(2), explicit"),
        (implicit, axes[1], "implicit Euler + Radau IIA, implicit"),
    ]:
        for name, label in zip(species, labels):
            ax.semilogy(data["t"], data[name], lw=0.7, label=label)
        ax.set_ylabel("concentration")
        ax.set_title(title)
        ax.grid(True, which="both", alpha=0.2)
    axes[1].set_xlabel("$t$")
    axes[0].legend(ncol=5, fontsize=8, loc="upper right")
    fig.tight_layout()
    fig.savefig(PICS / "oregonator.png", dpi=150)

    fig, ax = plt.subplots(figsize=(7, 3))
    for data, label in [
        (explicit, "explicit Bogacki-Shampine"),
        (implicit, "implicit Euler + Radau IIA"),
    ]:
        ax.semilogy(data["t"], data["tau"], lw=0.7, label=label)
    ax.set_xlabel("$t$")
    ax.set_ylabel(r"$\tau$")
    ax.set_title("Oregonator: time step")
    ax.legend()
    fig.tight_layout()
    fig.savefig(PICS / "oregonator_tau.png", dpi=150)


def main():
    PICS.mkdir(parents=True, exist_ok=True)
    plot_arenstorf()
    plot_oregonator()
    print("wrote", PICS / "arenstorf_orbit.png")
    print("wrote", PICS / "arenstorf_tau.png")
    print("wrote", PICS / "oregonator.png")
    print("wrote", PICS / "oregonator_tau.png")


if __name__ == "__main__":
    main()
