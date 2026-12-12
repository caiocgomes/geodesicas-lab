#!/usr/bin/env python3
"""Gera um GIF da órbita com precessão."""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
import numpy as np

import geodesicas as g

OUT = Path(__file__).resolve().parent / "figuras"
OUT.mkdir(exist_ok=True)


def main() -> int:
    phi, r, _u = g.integrate_timelike(L=4.0, rp=8.0, phi_max=8.0 * np.pi)
    x = r * np.cos(phi)
    y = r * np.sin(phi)
    step = 30
    xs, ys = x[::step], y[::step]
    lim = 1.1 * max(np.max(np.abs(x)), np.max(np.abs(y)))

    fig, ax = plt.subplots(figsize=(5, 5))
    ax.add_patch(plt.Circle((0, 0), 2.0 * g.M, color="black", zorder=3))
    (line,) = ax.plot([], [], color="#1f77b4", lw=1.2)
    (point,) = ax.plot([], [], "o", color="#d62728", ms=4)
    ax.set_aspect("equal")
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xlabel("x / M")
    ax.set_ylabel("y / M")
    ax.set_title("Órbita tipo-tempo em Schwarzschild")
    ax.grid(alpha=0.3)

    def update(i):
        line.set_data(xs[: i + 1], ys[: i + 1])
        point.set_data([xs[i]], [ys[i]])
        return line, point

    anim = FuncAnimation(fig, update, frames=len(xs), interval=30, blit=True)
    anim.save(OUT / "orbita.gif", writer=PillowWriter(fps=30))
    plt.close(fig)
    print(f"GIF salvo em {OUT / 'orbita.gif'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
