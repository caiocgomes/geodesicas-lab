#!/usr/bin/env python3
"""Kerr: horizonte, ergosfera, ISCO, fótons e sombra.

Unidades: G = c = M = 1. O spin a é adimensional, 0 <= a < 1.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).resolve().parent / "figuras"


def horizon(a: float) -> float:
    return 1.0 + np.sqrt(max(0.0, 1.0 - a * a))


def ergosphere(a: float, theta: float) -> float:
    return 1.0 + np.sqrt(max(0.0, 1.0 - (a * np.cos(theta)) ** 2))


def omega_horizon(a: float) -> float:
    rp = horizon(a)
    return a / (rp * rp + a * a)


def isco(a: float) -> float:
    """ISCO equatorial prograde (a>0) ou retrograde (a<0)."""
    aa = abs(a)
    z1 = 1.0 + (1.0 - aa * aa) ** (1.0 / 3.0) * (
        (1.0 + aa) ** (1.0 / 3.0) + (1.0 - aa) ** (1.0 / 3.0)
    )
    z2 = np.sqrt(3.0 * aa * aa + z1 * z1)
    root = np.sqrt((3.0 - z1) * (3.0 + z1 + 2.0 * z2))
    return 3.0 + z2 - root if a >= 0 else 3.0 + z2 + root


def photon_radius(a: float, prograde: bool = True) -> float:
    x = -a if prograde else a
    return 2.0 * (1.0 + np.cos((2.0 / 3.0) * np.arccos(np.clip(x, -1.0, 1.0))))


def kerr_shadow(a: float, theta_o: float = np.pi / 2.0, n: int = 6000):
    """Curva crítica da sombra em coordenadas celestes (alpha, beta)."""
    if a < 1e-6:
        t = np.linspace(0.0, 2.0 * np.pi, n)
        bc = 3.0 * np.sqrt(3.0)
        return bc * np.cos(t), bc * np.sin(t)

    rp = horizon(a)
    r_pro = photon_radius(a, prograde=True)
    r_ret = photon_radius(a, prograde=False)
    rs = np.linspace(r_pro + 1e-5, r_ret - 1e-5, n)
    alphas = []
    betas = []
    for r in rs:
        D = r * r - 2.0 * r + a * a
        Dp = 2.0 * (r - 1.0)
        if D <= 0.0 or abs(Dp) < 1e-12:
            continue
        A = r * r + a * a
        xi = (A - 4.0 * r * D / Dp) / a
        eta = 16.0 * r * r * D / (Dp * Dp) - (xi - a) ** 2
        alpha = -xi / np.sin(theta_o)
        beta2 = eta + a * a * np.cos(theta_o) ** 2 - xi**2 / np.tan(theta_o) ** 2
        if beta2 < 0 or not np.isfinite(beta2):
            continue
        alphas.append(alpha)
        betas.append(np.sqrt(beta2))
    alpha = np.asarray(alphas)
    beta = np.asarray(betas)
    # Fecha a curva com o ramo inferior.
    if len(alpha):
        alpha = np.r_[alpha, alpha[::-1]]
        beta = np.r_[beta, -beta[::-1]]
    return alpha, beta


def plot_isco(path: Path) -> None:
    spins = np.linspace(-0.999, 0.999, 500)
    curve_a = np.array([isco(a) for a in spins])
    curve_menos_a = np.array([isco(-a) for a in spins])
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(spins, curve_a, label="r_ISCO(a)")
    ax.plot(spins, curve_menos_a, label="r_ISCO(-a)")
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel("a / M")
    ax.set_ylabel("r_ISCO / M")
    ax.set_title("ISCO equatorial em Kerr")
    ax.text(
        0.02,
        0.96,
        "curva inferior: prograde (azul para a>0, laranja para a<0)",
        transform=ax.transAxes,
        fontsize=8,
        va="top",
    )
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def plot_shadow(path: Path) -> None:
    fig, ax = plt.subplots(figsize=(6, 6))
    for a in (0.0, 0.5, 0.9):
        alpha, beta = kerr_shadow(a)
        ax.plot(alpha, beta, label=f"a = {a:g}")
    ax.set_aspect("equal")
    ax.set_xlim(-8, 8)
    ax.set_ylim(-8, 8)
    ax.set_xlabel(r"$\alpha / M$")
    ax.set_ylabel(r"$\beta / M$")
    ax.set_title("Sombra de Kerr, observador no plano equatorial")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--no-plots", action="store_true")
    args = ap.parse_args()

    OUT.mkdir(exist_ok=True)
    a = 0.9
    alpha, beta = kerr_shadow(a)
    results = {
        "unidades": "G = c = M = 1",
        "a": a,
        "horizonte": horizon(a),
        "ergosfera_equador": ergosphere(a, np.pi / 2),
        "ergosfera_polo": ergosphere(a, 0.0),
        "omega_horizonte": omega_horizon(a),
        "isco_prograde": isco(a),
        "isco_retrograde": isco(-a),
        "foton_prograde": photon_radius(a, True),
        "foton_retrograde": photon_radius(a, False),
        "sombra": {
            "alpha_min": float(np.min(alpha)),
            "alpha_max": float(np.max(alpha)),
            "beta_min": float(np.min(beta)),
            "beta_max": float(np.max(beta)),
        },
    }

    if not args.no_plots:
        plot_isco(OUT / "kerr_isco.png")
        plot_shadow(OUT / "kerr_sombra.png")

    (OUT.parent / "resultados_kerr.json").write_text(
        json.dumps(results, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(results, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
