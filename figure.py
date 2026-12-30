"""Two sections of the observation surface. The interior is the symmetric difference."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

eps = 0.2
fig, axes = plt.subplots(1, 2, figsize=(8.7, 2.2))
for ax, y in zip(axes, [0.0, 0.995]):
    x = np.sqrt(1 - y * y)
    X = np.linspace(-x - eps - 0.03, x + eps + 0.03, 1000)
    Z = np.linspace(-eps - 0.03, eps + 0.03, 400)
    Y1 = (X[None, :] - x) ** 2 + Z[:, None] ** 2 < eps**2
    Y2 = (X[None, :] + x) ** 2 + Z[:, None] ** 2 < eps**2
    ax.contourf(X, Z, (Y1 ^ Y2) * 1.0, [0.5, 1.5], colors=["#aadbd7"])
    ax.axhline(0, color="#8a989d", linewidth=0.7, zorder=1)
    angle = np.linspace(0, 2 * np.pi, 500)
    for a in (-x, x):
        ax.plot(
            a + eps * np.cos(angle), eps * np.sin(angle), color="#006059", linewidth=1.7
        )
        ax.scatter([a], [0], color="#163452", s=18, zorder=5)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set(
        xlim=(X[0], X[-1]),
        ylim=(-0.23, 0.23),
        xlabel="$X$",
        ylabel="$Z$",
        title=f"$Y={y:g}$",
        yticks=[-0.2, 0, 0.2],
    )
    ax.tick_params(labelsize=9)
    ax.set_aspect("equal", adjustable="box")
fig.tight_layout(pad=0.2)
fig.savefig(Path(__file__).with_name("sections.png"), dpi=210)
