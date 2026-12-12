#!/usr/bin/env python3
"""Geodésicas não planares de Kerr via equações de Christoffel.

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
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from kerr import horizon

OUT = Path(__file__).resolve().parent / "figuras"


def kerr_metric(x: np.ndarray, a: float) -> np.ndarray:
    _t, r, theta, _phi = x
    st = np.sin(theta)
    ct = np.cos(theta)
    sigma = r * r + a * a * ct * ct
    delta = r * r - 2.0 * r + a * a
    g = np.zeros((4, 4), dtype=float)
    g[0, 0] = -(1.0 - 2.0 * r / sigma)
    g[0, 3] = -2.0 * a * r * st * st / sigma
    g[3, 0] = g[0, 3]
    g[1, 1] = sigma / delta
    g[2, 2] = sigma
    g[3, 3] = (r * r + a * a + 2.0 * a * a * r * st * st / sigma) * st * st
    return g


def christoffel(x: np.ndarray, a: float, h: float = 1e-5) -> np.ndarray:
    g = kerr_metric(x, a)
    ginv = np.linalg.inv(g)
    dg = np.zeros((4, 4, 4), dtype=float)
    for k in range(4):
        xp = x.copy()
        xm = x.copy()
        xp[k] += h
        xm[k] -= h
        dg[k] = (kerr_metric(xp, a) - kerr_metric(xm, a)) / (2.0 * h)
    Gamma = np.zeros((4, 4, 4), dtype=float)
    for i in range(4):
        for j in range(4):
            for k in range(4):
                s = 0.0
                for l in range(4):
                    s += ginv[i, l] * (dg[j, l, k] + dg[k, l, j] - dg[l, j, k])
                Gamma[i, j, k] = 0.5 * s
    return Gamma


def carter_R(r: float, a: float, E: float, L: float, Q: float, mu: float = 1.0) -> float:
    delta = r * r - 2.0 * r + a * a
    A = E * (r * r + a * a) - a * L
    return A * A - delta * (mu * mu * r * r + (L - a * E) ** 2 + Q)


def carter_Theta(theta: float, a: float, E: float, L: float, Q: float, mu: float = 1.0) -> float:
    st = np.sin(theta)
    ct = np.cos(theta)
    return Q + a * a * (E * E - mu * mu) * ct * ct - (L * L * ct * ct) / (st * st)


def _state_components(
    a: float, E: float, L: float, Q: float, r0: float, theta0: float, mu: float = 1.0
):
    x = np.array([0.0, r0, theta0, 0.0], dtype=float)
    g = kerr_metric(x, a)
    sigma = r0 * r0 + a * a * np.cos(theta0) ** 2
    R = carter_R(r0, a, E, L, Q, mu)
    Th = carter_Theta(theta0, a, E, L, Q, mu)
    if R < 0 or Th < 0:
        raise ValueError(f"ponto inicial não é permitido: R={R:.6g}, Theta={Th:.6g}")
    vr = np.sqrt(R) / sigma
    vth = np.sqrt(Th) / sigma
    det = g[0, 0] * g[3, 3] - g[0, 3] ** 2
    vt = (-E * g[3, 3] + L * g[0, 3]) / det
    vph = (g[0, 3] * E + g[0, 0] * L) / det
    v = np.array([vt, vr, vth, vph], dtype=float)
    norm = v @ g @ v
    return x, v, R, Th, norm


def norm_for_Q(
    a: float, E: float, L: float, Q: float, r0: float, theta0: float, mu: float = 1.0
) -> float:
    try:
        return _state_components(a, E, L, Q, r0, theta0, mu)[4]
    except ValueError:
        return np.nan


def solve_Q(
    a: float, E: float, L: float, r0: float, theta0: float, mu: float = 1.0
) -> float:
    """Acha Q que impõe g(v,v) = -mu^2 no ponto inicial."""
    qs = np.linspace(0.0, 50.0, 8000)
    vals = np.array([norm_for_Q(a, E, L, q, r0, theta0, mu) + mu * mu for q in qs])
    for i in range(len(qs) - 1):
        if np.isnan(vals[i]) or np.isnan(vals[i + 1]):
            continue
        if vals[i] == 0.0:
            return float(qs[i])
        if vals[i] * vals[i + 1] < 0.0:
            return float(brentq(lambda q: norm_for_Q(a, E, L, q, r0, theta0, mu) + mu * mu, qs[i], qs[i + 1]))
    raise ValueError("não achei Q que satisfaça a normalização")


def initial_state_velocity(
    a: float,
    E: float,
    L: float,
    r0: float,
    theta0: float,
    mu: float = 1.0,
    vtheta_sign: int = 1,
) -> np.ndarray:
    """Condição inicial com v^r=0 e v^theta determinado pela normalização."""
    x = np.array([0.0, r0, theta0, 0.0], dtype=float)
    g = kerr_metric(x, a)
    det = g[0, 0] * g[3, 3] - g[0, 3] ** 2
    vt = (-E * g[3, 3] + L * g[0, 3]) / det
    vph = (g[0, 3] * E + g[0, 0] * L) / det
    rhs = -mu * mu - (
        g[0, 0] * vt * vt + 2.0 * g[0, 3] * vt * vph + g[3, 3] * vph * vph
    )
    vth2 = rhs / g[2, 2]
    if vth2 < 0:
        raise ValueError(f"v^theta^2 negativo: {vth2:.6g}")
    vth = vtheta_sign * np.sqrt(vth2)
    v = np.array([vt, 0.0, vth, vph], dtype=float)
    norm = v @ g @ v
    if abs(norm + mu * mu) > 1e-8:
        raise ValueError(f"normalização falhou: g(v,v)={norm:.8g}")
    return np.r_[x, v]


def initial_state(
    a: float,
    E: float,
    L: float,
    Q: float | None,
    r0: float,
    theta0: float,
    mu: float = 1.0,
) -> np.ndarray:
    if Q is None:
        return initial_state_velocity(a, E, L, r0, theta0, mu)
    x, v, _R, _Th, norm = _state_components(a, E, L, Q, r0, theta0, mu)
    if abs(norm + mu * mu) > 1e-6:
        raise ValueError(f"normalização falhou: g(v,v)={norm:.8g}, esperado {-mu*mu}")
    return np.r_[x, v]


def geodesic_rhs(_lam: float, y: np.ndarray, a: float) -> np.ndarray:
    x = y[:4]
    v = y[4:]
    Gamma = christoffel(x, a)
    dx = v
    dv = -np.einsum("ijk,j,k->i", Gamma, v, v)
    return np.r_[dx, dv]


def integrate(
    a: float = 0.9,
    E: float = 0.95,
    L: float = 2.0,
    Q: float | None = None,
    r0: float = 10.0,
    theta0: float = np.pi / 3.0,
    lam_max: float = 300.0,
    mu: float = 1.0,
):
    y0 = initial_state(a, E, L, Q, r0, theta0, mu)
    rp = horizon(a)

    def hit_horizon(_lam, y):
        return y[1] - (rp + 0.02)

    hit_horizon.terminal = True
    hit_horizon.direction = -1

    def escape(_lam, y):
        return y[1] - 80.0

    escape.terminal = True
    escape.direction = 1

    sol = solve_ivp(
        lambda lam, y: geodesic_rhs(lam, y, a),
        (0.0, lam_max),
        y0,
        events=(hit_horizon, escape),
        rtol=1e-9,
        atol=1e-11,
        max_step=0.2,
        dense_output=True,
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    lam = np.linspace(0.0, sol.t[-1], 8000)
    y = sol.sol(lam).T
    return lam, y, sol.t_events


def constants_at(y: np.ndarray, a: float, mu: float = 1.0) -> dict[str, float]:
    x = y[:4]
    v = y[4:]
    g = kerr_metric(x, a)
    E = -(g[0, 0] * v[0] + g[0, 3] * v[3])
    L = g[0, 3] * v[0] + g[3, 3] * v[3]
    sigma = x[1] ** 2 + a * a * np.cos(x[2]) ** 2
    R = (sigma * v[1]) ** 2
    delta = x[1] ** 2 - 2.0 * x[1] + a * a
    Qr = ((E * (x[1] ** 2 + a * a) - a * L) ** 2 - R) / delta - (L - a * E) ** 2
    Qr -= mu * mu * x[1] ** 2
    Qth = (sigma * v[2]) ** 2 - a * a * (E * E - mu * mu) * np.cos(x[2]) ** 2
    Qth += L * L * (np.cos(x[2]) ** 2) / (np.sin(x[2]) ** 2)
    return {"E": E, "L": L, "Q_r": Qr, "Q_theta": Qth}


def to_cartesian(y: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    r = y[:, 1]
    theta = y[:, 2]
    phi = y[:, 3]
    x = r * np.sin(theta) * np.cos(phi)
    yc = r * np.sin(theta) * np.sin(phi)
    z = r * np.cos(theta)
    return x, yc, z


def plot_orbit(path: Path, y: np.ndarray, a: float) -> None:
    x, yc, z = to_cartesian(y)
    fig = plt.figure(figsize=(7, 7))
    ax = fig.add_subplot(111, projection="3d")
    ax.plot(x, yc, z, lw=1.0, color="#1f77b4")
    ax.scatter([0], [0], [0], color="black", s=40)
    lim = 1.1 * max(np.max(np.abs(x)), np.max(np.abs(yc)), np.max(np.abs(z)))
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_zlim(-lim, lim)
    ax.set_xlabel("x / M")
    ax.set_ylabel("y / M")
    ax.set_zlabel("z / M")
    ax.set_title(f"Órbita não planar em Kerr, a={a:g}")
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def plot_projection(path: Path, y: np.ndarray, a: float) -> None:
    x, yc, z = to_cartesian(y)
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.plot(x, yc, lw=1.0, color="#1f77b4")
    ax.scatter([0], [0], color="black", s=40)
    ax.set_aspect("equal")
    ax.set_xlabel("x / M")
    ax.set_ylabel("y / M")
    ax.set_title(f"Projeção no plano equatorial, a={a:g}")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--no-plots", action="store_true")
    ap.add_argument("--a", type=float, default=0.9)
    ap.add_argument("--E", type=float, default=0.95)
    ap.add_argument("--L", type=float, default=2.0)
    ap.add_argument("--Q", type=float, default=None)
    ap.add_argument("--r0", type=float, default=10.0)
    ap.add_argument("--theta0", type=float, default=np.pi / 3.0)
    ap.add_argument("--lam-max", type=float, default=300.0)
    args = ap.parse_args()

    OUT.mkdir(exist_ok=True)
    lam, y, events = integrate(
        a=args.a,
        E=args.E,
        L=args.L,
        Q=args.Q,
        r0=args.r0,
        theta0=args.theta0,
        lam_max=args.lam_max,
    )
    start = constants_at(y[0], args.a)
    end = constants_at(y[-1], args.a)
    results = {
        "unidades": "G = c = M = 1",
        "a": args.a,
        "E": args.E,
        "L": args.L,
        "Q_pedido": args.Q,
        "Q_inicial": start["Q_theta"],
        "r0": args.r0,
        "theta0": args.theta0,
        "lambda_final": float(lam[-1]),
        "r_min": float(np.min(y[:, 1])),
        "r_max": float(np.max(y[:, 1])),
        "theta_min": float(np.min(y[:, 2])),
        "theta_max": float(np.max(y[:, 2])),
        "eventos": {
            "horizonte": int(events[0].size),
            "escape": int(events[1].size),
        },
        "constantes_inicio": start,
        "constantes_fim": end,
        "erro_E": abs(end["E"] - start["E"]),
        "erro_L": abs(end["L"] - start["L"]),
        "erro_Q": abs(end["Q_theta"] - start["Q_theta"]),
    }

    if not args.no_plots:
        plot_orbit(OUT / "kerr_orbita_3d.png", y, args.a)
        plot_projection(OUT / "kerr_orbita_xy.png", y, args.a)

    (OUT.parent / "resultados_kerr_geodesica.json").write_text(
        json.dumps(results, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(results, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
