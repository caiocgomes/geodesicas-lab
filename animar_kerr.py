#!/usr/bin/env python3
"""GIF com a órbita não planar de Kerr girando."""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
import numpy as np

import kerr_geodesics as kg

OUT = Path(__file__).resolve().parent / "figuras"
OUT.mkdir(exist_ok=True)


def main() -> int:
    _lam, y, _events = kg.integrate(lam_max=300.0)
    x, yc, z = kg.to_cartesian(y)
    step = 40
    xs, ys, zs = x[::step], yc[::step], z[::step]
    lim = 1.1 * max(np.max(np.abs(xs)), np.max(np.abs(ys)), np.max(np.abs(zs)))

    fig = plt.figure(figsize=(6, 6))
    ax = fig.add_subplot(111, projection="3d")
    ax.plot(xs, ys, zs, lw=1.0, color="#1f77b4")
    ax.scatter([0], [0], [0], color="black", s=30)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_zlim(-lim, lim)
    ax.set_xlabel("x / M")
    ax.set_ylabel("y / M")
    ax.set_zlabel("z / M")
    ax.set_title("Órbita não planar em Kerr, a=0.9")

    def update(i):
        ax.view_init(elev=20.0, azim=i * 360.0 / 160.0)
        return (ax,)

    anim = FuncAnimation(fig, update, frames=160, interval=50, blit=False)
    anim.save(OUT / "kerr_orbita_3d.gif", writer=PillowWriter(fps=20))
    plt.close(fig)
    print(f"GIF salvo em {OUT / 'kerr_orbita_3d.gif'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
