#!/usr/bin/env python3
"""Geodésicas de Schwarzschild como um problema de mecânica clássica.

Unidades: G = c = M = 1.

O arquivo calcula o potencial efetivo, a ISCO, a esfera de fótons, o raio da
sombra, integra órbitas tipo-tempo e raios nulos, e mede a precessão. A ideia é
ser um laboratório de refutação: cada número tem um teste de calibração.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.signal import find_peaks

M = 1.0
OUT = Path(__file__).resolve().parent / "figuras"


def f(r: float | np.ndarray) -> float | np.ndarray:
    return 1.0 - 2.0 * M / r


def V_timelike(r: float | np.ndarray, L: float) -> float | np.ndarray:
    return f(r) * (1.0 + L**2 / r**2)


def V_null(r: float | np.ndarray, L: float) -> float | np.ndarray:
    return f(r) * L**2 / r**2


def isco_radius() -> float:
    return 6.0 * M


def photon_sphere_radius() -> float:
    return 3.0 * M


def shadow_impact_parameter() -> float:
    return 3.0 * np.sqrt(3.0) * M


def isco_angular_momentum() -> float:
    return np.sqrt(12.0) * M


def precession_weak(rp: float, ra: float) -> float:
    a = 0.5 * (rp + ra)
    e = (ra - rp) / (ra + rp)
    return 6.0 * np.pi * M / (a * (1.0 - e**2))


def outer_turning_point(rp: float, L: float) -> float:
    E2 = V_timelike(rp, L)
    rs = np.linspace(rp * 1.01, 1000.0, 20000)
    vals = V_timelike(rs, L) - E2
    for i in range(len(rs) - 1):
        if vals[i] <= 0.0 < vals[i + 1]:
            return brentq(lambda r: V_timelike(r, L) - E2, rs[i], rs[i + 1])
    raise ValueError("não achei o ponto de retorno externo")


def integrate_timelike(L: float, rp: float, phi_max: float = 20.0 * np.pi):
    """Integra a equação de Binet tipo-tempo: u'' + u = M/L^2 + 3M u^2."""
    u0 = 1.0 / rp
    up0 = 0.0
    phi = np.linspace(0.0, phi_max, 20000)
    sol = solve_ivp(
        lambda _phi, y: [y[1], -y[0] + M / L**2 + 3.0 * M * y[0] ** 2],
        (0.0, phi_max),
        [u0, up0],
        t_eval=phi,
        rtol=1e-10,
        atol=1e-12,
        max_step=0.01,
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    u = sol.y[0]
    r = 1.0 / u
    return phi, r, u


def precession_numeric(L: float, rp: float, phi_max: float = 20.0 * np.pi) -> float:
    phi, _r, u = integrate_timelike(L, rp, phi_max)
    peaks, _ = find_peaks(u, prominence=1e-6)
    peaks = peaks[peaks > 0]
    if len(peaks) < 2:
        raise ValueError("não achei dois periálios")
    return float(np.mean(np.diff(phi[peaks])) - 2.0 * np.pi)


def integrate_null(b: float, phi_max: float = 10.0 * np.pi):
    """Integra a equação de Binet nula: u'' + u = 3M u^2."""
    def escape(_phi, y):
        return y[0] - 1e-6

    escape.terminal = True
    escape.direction = -1

    def capture(_phi, y):
        return y[0] - 1.0

    capture.terminal = True
    capture.direction = 1

    sol = solve_ivp(
        lambda _phi, y: [y[1], -y[0] + 3.0 * M * y[0] ** 2],
        (0.0, phi_max),
        [0.0, 1.0 / b],
        events=(escape, capture),
        rtol=1e-10,
        atol=1e-12,
        max_step=0.01,
        dense_output=True,
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    phi = np.linspace(0.0, sol.t[-1], 4000)
    u = sol.sol(phi)[0]
    r = 1.0 / np.maximum(u, 1e-9)
    return phi, r, u, sol.t_events


def plot_effective_potential(path: Path) -> None:
    r = np.linspace(2.01, 40.0, 2000)
    fig, ax = plt.subplots(figsize=(8, 5))
    for L in (3.5, 4.0, 4.5):
        ax.plot(r, V_timelike(r, L), label=f"L = {L:g}")
    ax.axvline(isco_radius(), color="black", ls="--", lw=1, label="ISCO, r=6M")
    ax.axvline(photon_sphere_radius(), color="gray", ls=":", lw=1, label="fótons, r=3M")
    ax.set_xlim(2.0, 30.0)
    ax.set_ylim(0.85, 1.05)
    ax.set_xlabel("r / M")
    ax.set_ylabel("V_eff")
    ax.set_title("Potencial efetivo tipo-tempo em Schwarzschild")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def plot_orbit(path: Path, L: float = 4.0, rp: float = 8.0) -> float:
    phi, r, _u = integrate_timelike(L, rp, 8.0 * np.pi)
    x = r * np.cos(phi)
    y = r * np.sin(phi)
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.plot(x, y, color="#1f77b4", lw=1.2)
    ax.add_patch(plt.Circle((0, 0), 2.0 * M, color="black", zorder=3, label="horizonte, r=2M"))
    ax.set_aspect("equal")
    lim = max(24.0, 1.15 * np.max(np.abs(np.r_[x, y])))
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xlabel("x / M")
    ax.set_ylabel("y / M")
    ax.set_title("Órbita tipo-tempo com precessão")
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)
    return precession_numeric(L, rp, 12.0 * np.pi)


def null_outcome(b: float) -> str:
    _phi, _r, _u, events = integrate_null(b, 8.0 * np.pi)
    if events[1].size:
        return "capturado"
    if events[0].size:
        return "escapa"
    return "indefinido"


def plot_shadow(path: Path) -> None:
    fig, ax = plt.subplots(figsize=(6, 6))
    theta = np.linspace(0, 2 * np.pi, 800)
    bc = shadow_impact_parameter()
    ax.fill(
        bc * np.cos(theta),
        bc * np.sin(theta),
        color="black",
        alpha=0.35,
        label="sombra, b=3√3 M",
    )
    for b, color in ((4.5, "#d62728"), (5.0, "#d62728"), (5.5, "#1f77b4"), (6.0, "#1f77b4")):
        phi, r, _u, _events = integrate_null(b, 8.0 * np.pi)
        x = r * np.cos(phi)
        y = r * np.sin(phi)
        mask = (np.abs(x) < 30) & (np.abs(y) < 30)
        ax.plot(x[mask], y[mask], color=color, lw=1.0, alpha=0.9)
    ax.plot([], [], color="#d62728", lw=1.5, label="capturado")
    ax.plot([], [], color="#1f77b4", lw=1.5, label="escapa")
    ax.plot(bc * np.cos(theta), bc * np.sin(theta), color="black", lw=1.0)
    ax.set_aspect("equal")
    ax.set_xlim(-15, 15)
    ax.set_ylim(-15, 15)
    ax.set_xlabel("x / M")
    ax.set_ylabel("y / M")
    ax.set_title("Raios nulos: captura e fuga")
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--no-plots", action="store_true")
    args = ap.parse_args()

    OUT.mkdir(exist_ok=True)
    rp_visual, L_visual = 8.0, 4.0
    rp_weak, L_weak = 50.0, 8.0
    ra_weak = outer_turning_point(rp_weak, L_weak)
    prec_weak_num = precession_numeric(L_weak, rp_weak, 20.0 * np.pi)
    prec_weak_formula = precession_weak(rp_weak, ra_weak)
    prec_visual = precession_numeric(L_visual, rp_visual, 12.0 * np.pi)

    results = {
        "unidades": "G = c = M = 1",
        "isco": isco_radius(),
        "photon_sphere": photon_sphere_radius(),
        "shadow_b": shadow_impact_parameter(),
        "isco_L": isco_angular_momentum(),
        "precessao": {
            "orbita_fraca": {
                "L": L_weak,
                "r_periastro": rp_weak,
                "r_apoastro": ra_weak,
                "numerica_rad_por_orbita": prec_weak_num,
                "formula_fraca_rad_por_orbita": prec_weak_formula,
                "erro_relativo": abs(prec_weak_num - prec_weak_formula)
                / abs(prec_weak_formula),
            },
            "orbita_forte": {
                "L": L_visual,
                "r_periastro": rp_visual,
                "numerica_rad_por_orbita": prec_visual,
            },
        },
        "captura": {
            "b=5.0": null_outcome(5.0),
            "b=6.0": null_outcome(6.0),
            "b_critico": shadow_impact_parameter(),
        },
    }

    if not args.no_plots:
        plot_effective_potential(OUT / "potencial_efetivo.png")
        plot_orbit(OUT / "orbita_precessao.png", L=L_visual, rp=rp_visual)
        plot_shadow(OUT / "sombra_raios.png")

    (OUT.parent / "resultados.json").write_text(
        json.dumps(results, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(results, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
