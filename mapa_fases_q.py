#!/usr/bin/env python3
"""Mapa de fases de geodésicas tipo-tempo não planares em Kerr: fatia (E, Q).

Unidades: G = c = M = 1. Fixamos a = 0.9 e L = 2.0 e varremos (E, Q).

As equações de Carter para partículas massivas (mu = 1) são

    Sigma^2 (dr/dlambda)^2 = R(r)
    Sigma^2 (dtheta/dlambda)^2 = Theta(theta)

com

    R(r) = [E(r^2 + a^2) - aL]^2 - Delta [(L - aE)^2 + Q + r^2]
    Theta(theta) = Q + a^2 (E^2 - 1) cos^2(theta) - L^2 cot^2(theta)
    Delta = r^2 - 2r + a^2
    r+ = 1 + sqrt(1 - a^2)

A classificação não integra a órbita. Ela olha a estrutura de raízes de R
acima do horizonte e de Theta em (0, pi):

- ligada: existe um intervalo permitido limitado em r e Theta tem região
  permitida. A partícula fica presa entre dois pontos de retorno.
- escapante: o infinito é permitido, mas existe um intervalo proibido em r
  separando o horizonte do infinito, e Theta tem região permitida.
- capturada: existe região permitida em r e em Theta, mas nenhum intervalo
  limitado nem barreira separando o horizonte do infinito.
- sem órbita: não existe região permitida em R ou em Theta.

O intervalo limitado tem prioridade, como no mapa equatorial anterior.

A degenerescência em a = 0 é exata: R depende de L^2 + Q, não de L e Q
separadamente. Já Theta depende de L^2 e de Q em separado, então a banda em
theta muda. O teste `validar_a0` mede as duas coisas.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.integrate import solve_ivp

import kerr
import kerr_geodesics as kg
import mapa_fases as mp

plt.rcParams.update(
    {
        "font.size": 14,
        "axes.titlesize": 17,
        "axes.labelsize": 16,
        "xtick.labelsize": 14,
        "ytick.labelsize": 14,
        "legend.fontsize": 12.5,
    }
)

RAIZ = Path(__file__).resolve().parent
OUT = RAIZ / "figuras"

A_FIXO = 0.9
L_FIXO = 2.0
E_MIN, E_MAX = mp.E_MIN, mp.E_MAX
Q_MIN, Q_MAX = 0.0, 20.0
R_INF = mp.R_INF
R_LONGE = mp.R_LONGE

ROTULOS = mp.ROTULOS
INDICE = mp.INDICE
CORES = mp.CORES

# Ponto de controle da órbita não planar já integrada em kerr_geodesics.py.
CONTROLE_E = 0.9571170199
CONTROLE_L = 1.9988020352
CONTROLE_Q = 9.6557886232
CONTROLE_E_PLOT = 0.9571
CONTROLE_Q_PLOT = 9.6558
CONTROLE_RAIZES_R = (1.566619, 10.000000, 11.757687)
CONTROLE_RAIZES_THETA = (0.572746, 2.568847)
CONTROLE_R_INTEGRADO = (10.0000, 11.7577)
CONTROLE_THETA_INTEGRADO = (0.572746, 2.568847)


# ---------------------------------------------------------------------------
# Funções de Carter e raízes
# ---------------------------------------------------------------------------


def R_carter(r, E, L, Q, a):
    """R(r) tipo-tempo completo, com o termo de Carter Q."""
    r = np.asarray(r, dtype=float)
    delta = r * r - 2.0 * r + a * a
    A = E * (r * r + a * a) - a * L
    return A * A - delta * ((L - a * E) ** 2 + Q + r * r)


def Theta_carter(theta, E, L, Q, a):
    """Theta(theta) tipo-tempo completo."""
    theta = np.asarray(theta, dtype=float)
    ct = np.cos(theta)
    st = np.sin(theta)
    return Q + a * a * (E * E - 1.0) * ct * ct - L * L * ct * ct / (st * st)


def polinomio_R(E, L, Q, a):
    """Coeficientes de R(r), quártico em r, em ordem decrescente."""
    return np.array(
        [
            E * E - 1.0,
            2.0,
            2.0 * E * (E * a * a - a * L) - (L - a * E) ** 2 - Q - a * a,
            2.0 * ((L - a * E) ** 2 + Q),
            -a * a * Q,
        ]
    )


def raizes_R(E, L, Q, a):
    """Raízes reais de R acima do horizonte, em ordem crescente."""
    return mp.raizes_reais(polinomio_R(E, L, Q, a), kerr.horizon(a))


def polinomio_theta_u(E, L, Q, a):
    """Coeficientes de P(u) com u = cos^2(theta): Theta = P(u)/(1-u)."""
    A = a * a * (E * E - 1.0)
    return np.array([-A, A - Q - L * L, Q], dtype=float)


def raizes_theta(E, L, Q, a):
    """Raízes de Theta em (0, pi) e os u = cos^2(theta) correspondentes."""
    c = polinomio_theta_u(E, L, Q, a)
    escala = float(np.max(np.abs(c))) if c.size else 0.0
    if escala == 0.0:
        return [], []
    while c.size > 1 and abs(c[0]) <= 1e-13 * escala:
        c = c[1:]
    if c.size <= 1:
        return [], []
    us = []
    for z in np.roots(c):
        if abs(z.imag) > 1e-9 * max(1.0, abs(z.real)):
            continue
        u = float(z.real)
        if 1e-12 < u < 1.0 - 1e-12:
            if all(abs(u - v) > 1e-9 for v in us):
                us.append(u)
    us.sort()
    thetas = []
    for u in us:
        th = float(np.arccos(np.sqrt(u)))
        thetas.extend([th, float(np.pi) - th])
    return sorted(thetas), us


def regiao_theta(E, L, Q, a):
    """Região permitida de Theta em (0, pi).

    Theta = P(u)/(1-u). Para Q > 0, P(0) = Q > 0 e P(1) = -L^2 < 0, então
    existe sempre um intervalo permitido [0, u1), que corresponde ao cinto
    em torno do equador. Para Q = 0 a região degenera no próprio equador,
    theta = pi/2, que é uma órbita equatorial consistente (Theta e dTheta/dtheta
    se anulam ali). Esse caso é o que faz a linha Q = 0 reproduzir o mapa
    equatorial anterior.
    """
    c = polinomio_theta_u(E, L, Q, a)
    thetas, us = raizes_theta(E, L, Q, a)
    cortes = [0.0] + us + [1.0]
    intervalos_u = []
    for esquerda, direita in zip(cortes[:-1], cortes[1:]):
        meio = 0.5 * (esquerda + direita)
        if np.polyval(c, meio) > 0.0:
            intervalos_u.append((esquerda, direita))
    permitido = bool(intervalos_u) or abs(Q) <= 1e-14
    intervalos_theta = []
    for esquerda, direita in intervalos_u:
        # u cresce quando theta se aproxima do equador.
        theta_maior = float(np.arccos(np.sqrt(esquerda)))
        theta_menor = float(np.arccos(np.sqrt(direita)))
        intervalos_theta.append((theta_menor, theta_maior))
    return {
        "permitido": permitido,
        "raizes": thetas,
        "us": us,
        "intervalos_u": intervalos_u,
        "intervalos_theta": intervalos_theta,
        "u_max": us[0] if us else None,
    }


# ---------------------------------------------------------------------------
# Classificação
# ---------------------------------------------------------------------------


def classificar_q(E, L, Q, a):
    """Classifica um ponto (E, Q) pela estrutura de raízes de R e Theta."""
    r_h = float(kerr.horizon(a))
    raizes = raizes_R(E, L, Q, a)
    bordas = [r_h] + [r for r in raizes if r > r_h] + [R_INF]
    componentes = []
    permitido = []
    for esquerda, direita in zip(bordas[:-1], bordas[1:]):
        if direita >= R_INF:
            meio = max(R_LONGE, 10.0 * esquerda)
        else:
            meio = 0.5 * (esquerda + direita)
        ok = bool(R_carter(meio, E, L, Q, a) > 0.0)
        permitido.append(ok)
        if ok:
            componentes.append((float(esquerda), float(direita)))
    theta = regiao_theta(E, L, Q, a)

    banda_horizonte = None
    if componentes and abs(componentes[0][0] - r_h) < 1e-9:
        banda_horizonte = componentes[0]

    if not componentes or not theta["permitido"]:
        rotulo = "sem órbita"
    else:
        limitado = [
            (esquerda, direita)
            for esquerda, direita in componentes
            if esquerda > r_h + 1e-9 and direita < R_INF
        ]
        if limitado:
            rotulo = "ligada"
        elif permitido[-1] and not all(permitido):
            rotulo = "escapante"
        else:
            rotulo = "capturada"

    return {
        "rotulo": rotulo,
        "raizes_R": raizes,
        "componentes": componentes,
        "permitido_R": permitido,
        "banda_horizonte": banda_horizonte,
        "theta": theta,
        "r_horizonte": r_h,
    }


def rotulo_q(E, L, Q, a):
    """Atalho: (rótulo, info) para um ponto (E, Q)."""
    info = classificar_q(E, L, Q, a)
    return info["rotulo"], info


# ---------------------------------------------------------------------------
# Grade
# ---------------------------------------------------------------------------


def mapa_q(a=A_FIXO, L=L_FIXO, nE=401, nQ=401):
    """Varre a grade (E, Q) e devolve rótulos, contagens e tempos."""
    inicio = time.time()
    E_vals = np.linspace(E_MIN, E_MAX, nE)
    Q_vals = np.linspace(Q_MIN, Q_MAX, nQ)
    indices = np.empty((nQ, nE), dtype=np.int8)
    banda = np.zeros((nQ, nE), dtype=bool)
    for i, Q in enumerate(Q_vals):
        for j, E in enumerate(E_vals):
            info = classificar_q(float(E), L, float(Q), a)
            indices[i, j] = INDICE[info["rotulo"]]
            banda[i, j] = info["banda_horizonte"] is not None
    contagens = {rotulo: int(np.sum(indices == k)) for k, rotulo in enumerate(ROTULOS)}
    total = int(indices.size)
    fracoes = {rotulo: contagens[rotulo] / total for rotulo in ROTULOS}
    return {
        "a": a,
        "L": L,
        "E": E_vals,
        "Q": Q_vals,
        "indices": indices,
        "banda_horizonte": banda,
        "contagens": contagens,
        "fracoes": fracoes,
        "total": total,
        "pontos_com_banda": int(np.sum(banda)),
        "tempo_s": time.time() - inicio,
    }


# ---------------------------------------------------------------------------
# Validações
# ---------------------------------------------------------------------------


def validar_q0(a=A_FIXO, L=L_FIXO, nE=401):
    """Compara a linha Q = 0 com o mapa equatorial anterior em L fixo."""
    E_vals = np.linspace(E_MIN, E_MAX, nE)
    iguais = 0
    casos = []
    for E in E_vals:
        antigo, _ = mp.rotulo_kerr(float(E), L, a)
        novo, info = rotulo_q(float(E), L, 0.0, a)
        bate = antigo == novo
        iguais += int(bate)
        if not bate:
            casos.append({"E": float(E), "antigo": antigo, "novo": novo})
    return {"n": int(nE), "iguais": iguais, "divergentes": casos}


def validar_controle(a=A_FIXO):
    """Confere o ponto de controle da órbita não planar integrada."""
    exato = classificar_q(CONTROLE_E, CONTROLE_L, CONTROLE_Q, a)
    na_grade = classificar_q(CONTROLE_E, L_FIXO, CONTROLE_Q, a)
    def diffs(raizes, esperadas):
        return [float(r - e) for r, e in zip(raizes, esperadas)]
    return {
        "L_exato": CONTROLE_L,
        "rotulo_exato": exato["rotulo"],
        "raizes_R_exato": exato["raizes_R"],
        "erros_R_exato": diffs(exato["raizes_R"], CONTROLE_RAIZES_R),
        "raizes_theta_exato": exato["theta"]["raizes"],
        "erros_theta_exato": diffs(exato["theta"]["raizes"], CONTROLE_RAIZES_THETA),
        "banda_horizonte_exato": exato["banda_horizonte"],
        "r_integrado": list(CONTROLE_R_INTEGRADO),
        "theta_integrado": list(CONTROLE_THETA_INTEGRADO),
        "L_grade": L_FIXO,
        "rotulo_grade": na_grade["rotulo"],
        "raizes_R_grade": na_grade["raizes_R"],
        "raizes_theta_grade": na_grade["theta"]["raizes"],
        "banda_horizonte_grade": na_grade["banda_horizonte"],
        "E_plot": CONTROLE_E_PLOT,
        "Q_plot": CONTROLE_Q_PLOT,
    }


def validar_a0(E=0.97, pares=((2.0, 8.0), (3.0, 3.0))):
    """Testa a degenerescência radial de a = 0 com L^2 + Q fixo."""
    resultados = []
    for L, Q in pares:
        resultados.append(
            {
                "L": L,
                "Q": Q,
                "L2_mais_Q": L * L + Q,
                "raizes_R": raizes_R(E, L, Q, 0.0),
                "raizes_theta": raizes_theta(E, L, Q, 0.0)[0],
                "u_max": regiao_theta(E, L, Q, 0.0)["u_max"],
            }
        )
    r1 = resultados[0]["raizes_R"]
    r2 = resultados[1]["raizes_R"]
    erro_max = 0.0
    if len(r1) == len(r2) and r1:
        erro_max = max(abs(x - y) / max(1.0, abs(x)) for x, y in zip(r1, r2))
    return {
        "E": E,
        "pares": resultados,
        "n_raizes_R": (len(r1), len(r2)),
        "erro_relativo_max_R": float(erro_max),
        "theta_difere": resultados[0]["raizes_theta"] != resultados[1]["raizes_theta"],
    }


# ---------------------------------------------------------------------------
# Conferência independente por integração de Christoffel
# ---------------------------------------------------------------------------


def christoffel_vetorial(x, a, h=1e-5):
    """Christoffel de Kerr com derivadas centrais, vetorizado.

    Mesma definição de kerr_geodesics.christoffel, mas com einsum no lugar
    dos laços triplos. A igualdade é conferida em `conferir_christoffel`.
    """
    g = kg.kerr_metric(x, a)
    ginv = np.linalg.inv(g)
    dg = np.empty((4, 4, 4), dtype=float)
    for k in range(4):
        xp = x.copy()
        xm = x.copy()
        xp[k] += h
        xm[k] -= h
        dg[k] = (kg.kerr_metric(xp, a) - kg.kerr_metric(xm, a)) / (2.0 * h)
    termo1 = np.einsum("il,jlk->ijk", ginv, dg)
    termo2 = np.einsum("il,klj->ijk", ginv, dg)
    termo3 = np.einsum("il,ljk->ijk", ginv, dg)
    return 0.5 * (termo1 + termo2 - termo3)


def conferir_christoffel(a=0.9, x=None):
    """Diferença máxima entre a versão vetorizada e a de kerr_geodesics."""
    if x is None:
        x = np.array([0.0, 10.0, np.pi / 2.0, 0.3])
    g1 = christoffel_vetorial(x, a)
    g2 = kg.christoffel(x, a)
    return float(np.max(np.abs(g1 - g2)))


def _rhs_q(_lam, y, a):
    """Lado direito das geodésicas com o Christoffel vetorizado."""
    v = y[4:]
    Gamma = christoffel_vetorial(y[:4], a)
    dv = -np.einsum("ijk,j,k->i", Gamma, v, v)
    return np.r_[v, dv]


def estado_inicial_q(E, L, Q, a, r0, theta0, sinal_r):
    """Estado inicial (x, v) com v^r e v^theta vindos de R e Theta."""
    x = np.array([0.0, r0, theta0, 0.0], dtype=float)
    g = kg.kerr_metric(x, a)
    sigma = r0 * r0 + a * a * np.cos(theta0) ** 2
    R = float(R_carter(r0, E, L, Q, a))
    Th = float(Theta_carter(theta0, E, L, Q, a))
    if R < 0.0 or Th < 0.0:
        raise ValueError(f"ponto inicial não permitido: R={R:.6g}, Theta={Th:.6g}")
    vr = sinal_r * np.sqrt(R) / sigma
    vth = np.sqrt(Th) / sigma
    det = g[0, 0] * g[3, 3] - g[0, 3] ** 2
    vt = -(E * g[3, 3] + L * g[0, 3]) / det
    vph = (E * g[0, 3] + L * g[0, 0]) / det
    v = np.array([vt, vr, vth, vph], dtype=float)
    norm = float(v @ g @ v)
    if abs(norm + 1.0) > 1e-6:
        raise ValueError(f"normalização falhou: g(v,v)={norm:.8g}")
    return np.r_[x, v]


def _inicio_integracao(info, E, L, Q, a):
    """Escolhe (r0, theta0, sinal de v^r) para integrar um ponto."""
    r_h = info["r_horizonte"]
    componentes = info["componentes"]
    if not componentes:
        return None
    limitado = [
        (esquerda, direita)
        for esquerda, direita in componentes
        if esquerda > r_h + 1e-9 and direita < R_INF
    ]
    theta0 = np.pi / 2.0
    if info["rotulo"] == "ligada" and limitado:
        esquerda, direita = max(limitado, key=lambda par: par[1] - par[0])
        return 0.5 * (esquerda + direita), theta0, 1
    if info["rotulo"] == "escapante":
        esquerda, _direita = componentes[-1]
        r0 = max(60.0, 2.0 * esquerda)
        for _ in range(30):
            if R_carter(r0, E, L, Q, a) > 0.0:
                break
            r0 *= 1.5
        return r0, theta0, -1
    esquerda, direita = componentes[0]
    if direita >= R_INF:
        return 10.0, theta0, -1
    r0 = min(max(r_h + 0.5, esquerda + 1e-9), esquerda + 0.5 * (direita - esquerda))
    return r0, theta0, -1


def destino_integrado_q(E, L, Q, a, lam_max=None, max_step=1.0):
    """Integra a geodésica completa por Christoffel e devolve o destino."""
    info = classificar_q(E, L, Q, a)
    if info["rotulo"] == "sem órbita":
        return "sem órbita", {"r0": None, "theta0": None}
    inicio = _inicio_integracao(info, E, L, Q, a)
    if inicio is None:
        return "sem órbita", {"r0": None, "theta0": None}
    r0, theta0, sinal_r = inicio
    y0 = estado_inicial_q(E, L, Q, a, r0, theta0, sinal_r)
    r_h = info["r_horizonte"]
    limitado = [
        (esquerda, direita)
        for esquerda, direita in info["componentes"]
        if esquerda > r_h + 1e-9 and direita < R_INF
    ]
    if limitado:
        raio_externo = max(direita for _esquerda, direita in limitado)
        limite_fuga = max(1.25 * raio_externo, 1.2 * r0)
    elif info["raizes_R"]:
        limite_fuga = max(1.25 * max(info["raizes_R"]), 120.0)
    else:
        limite_fuga = 1.0e6
    if lam_max is None:
        lam_max = 2000.0 if info["rotulo"] == "ligada" else 1600.0

    def evento_horizonte(_lam, y):
        return y[1] - (r_h + 0.02)

    evento_horizonte.terminal = True
    evento_horizonte.direction = -1

    def evento_fuga(_lam, y):
        return y[1] - limite_fuga

    evento_fuga.terminal = True
    evento_fuga.direction = 1

    sol = solve_ivp(
        lambda lam, y: _rhs_q(lam, y, a),
        (0.0, lam_max),
        y0,
        events=(evento_horizonte, evento_fuga),
        rtol=1e-9,
        atol=1e-11,
        max_step=max_step,
    )
    c0 = kg.constants_at(y0, a)
    c1 = kg.constants_at(sol.y[:, -1], a)
    dados = {
        "r0": float(r0),
        "theta0": float(theta0),
        "lam_final": float(sol.t[-1]),
        "r_min": float(np.min(sol.y[1])),
        "r_max": float(np.max(sol.y[1])),
        "theta_min": float(np.min(sol.y[2])),
        "theta_max": float(np.max(sol.y[2])),
        "erro_E": float(abs(c1["E"] - c0["E"])),
        "erro_L": float(abs(c1["L"] - c0["L"])),
        "erro_Q": float(abs(c1["Q_theta"] - c0["Q_theta"])),
        "sucesso": bool(sol.success),
    }
    if sol.t_events[0].size:
        return "capturada", dados
    if sol.t_events[1].size:
        return "escapante", dados
    if dados["r_min"] > r_h + 0.03 and dados["r_max"] < limite_fuga:
        return "ligada", dados
    return "indeterminado", dados


AMOSTRA_INTEGRACAO_Q = (
    # ligada
    (0.960, 6.0),
    (0.970, 10.0),
    (0.980, 14.0),
    (0.995, 18.0),
    # capturada
    (0.850, 8.0),
    (0.900, 2.0),
    (0.930, 10.0),
    (0.940, 18.0),
    # escapante
    (1.020, 8.0),
    (1.030, 12.0),
    (1.020, 18.0),
    (1.001, 6.0),
)


def conferir_integracao_q(a=A_FIXO, L=L_FIXO, amostra=AMOSTRA_INTEGRACAO_Q):
    """Compara o rótulo das raízes com o destino integrado por Christoffel."""
    casos = []
    iguais = 0
    for E, Q in amostra:
        rotulo, _info = rotulo_q(E, L, Q, a)
        destino, dados = destino_integrado_q(E, L, Q, a)
        bate = destino == rotulo
        iguais += int(bate)
        casos.append(
            {
                "E": float(E),
                "Q": float(Q),
                "rotulo": rotulo,
                "integrado": destino,
                "bate": bate,
                **dados,
            }
        )
    return {"n": len(casos), "iguais": iguais, "casos": casos}


# ---------------------------------------------------------------------------
# Figura
# ---------------------------------------------------------------------------


def _estilo_linha():
    return [pe.Stroke(linewidth=4.0, foreground="#1a202c"), pe.Normal()]


def plotar_mapa_q(mapa, caminho, a=A_FIXO, L=L_FIXO):
    fig, ax = plt.subplots(figsize=(8.6, 6.8))
    ax.imshow(
        mapa["indices"],
        origin="lower",
        extent=[E_MIN, E_MAX, Q_MIN, Q_MAX],
        aspect="auto",
        cmap=ListedColormap(CORES),
        vmin=-0.5,
        vmax=len(CORES) - 0.5,
        interpolation="nearest",
    )
    ax.axhline(0.0, color="white", lw=2.6, ls="--", zorder=6, path_effects=_estilo_linha())
    ax.plot(
        [CONTROLE_E_PLOT],
        [CONTROLE_Q_PLOT],
        marker="*",
        markersize=24,
        markerfacecolor="white",
        markeredgecolor="#1a202c",
        markeredgewidth=2.2,
        linestyle="none",
        zorder=9,
    )
    ax.annotate(
        "órbita não planar",
        xy=(CONTROLE_E_PLOT, CONTROLE_Q_PLOT),
        xytext=(0.835, 13.6),
        fontsize=13.5,
        fontweight="bold",
        color="white",
        zorder=10,
        arrowprops={"arrowstyle": "-", "color": "white", "lw": 2.0},
        path_effects=_estilo_linha(),
    )
    ax.set_xlim(E_MIN, E_MAX)
    ax.set_ylim(Q_MIN, Q_MAX)
    ax.set_xlabel("E")
    ax.set_ylabel("Q")
    ax.set_title(f"Mapa não planar de Kerr: a = {a:g}, L = {L:g}", pad=12)
    ax.grid(color="white", alpha=0.18, lw=0.7)

    hand = [Patch(facecolor=CORES[i], edgecolor="#1a202c", label=ROTULOS[i]) for i in range(4)]
    hand += [
        Line2D([], [], color="white", ls="--", lw=2.6, path_effects=_estilo_linha(), label="Q = 0"),
        Line2D(
            [],
            [],
            color="white",
            marker="*",
            markersize=18,
            markeredgecolor="#1a202c",
            linestyle="none",
            label="controle",
        ),
    ]
    ax.legend(
        handles=hand,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.13),
        ncol=3,
        fontsize=12.5,
        frameon=False,
        columnspacing=1.4,
        handlelength=1.6,
    )
    fig.tight_layout()
    fig.savefig(caminho, dpi=170)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Resumo e linha de comando
# ---------------------------------------------------------------------------


def resumo_mapa(mapa, nome):
    linhas = [f"{nome}: {mapa['total']} pontos, {mapa['tempo_s']:.2f}s"]
    for rotulo in ROTULOS:
        n = mapa["contagens"][rotulo]
        linhas.append(f"  {rotulo:12s} {n:7d}  {100.0 * mapa['fracoes'][rotulo]:5.2f}%")
    linhas.append(f"  banda adjacente ao horizonte: {mapa['pontos_com_banda']} pontos")
    return "\n".join(linhas)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--nE", type=int, default=401)
    ap.add_argument("--nQ", type=int, default=401)
    ap.add_argument("--sem-figuras", action="store_true")
    ap.add_argument("--sem-integracao", action="store_true")
    ap.add_argument("--n-figura", type=int, default=801)
    ap.add_argument("--json", default="resultados_mapa_q.json")
    args = ap.parse_args()

    OUT.mkdir(exist_ok=True)
    t0 = time.time()
    mapa = mapa_q(A_FIXO, L_FIXO, args.nE, args.nQ)
    print(resumo_mapa(mapa, "Kerr a=0.9, L=2.0, fatia (E, Q)"))

    q0 = validar_q0(A_FIXO, L_FIXO, args.nE)
    print()
    print(f"linha Q=0 contra o mapa anterior: {q0['iguais']}/{q0['n']} iguais")
    for caso in q0["divergentes"]:
        print(f"  DIVERGE em E={caso['E']:.6f}: antigo={caso['antigo']} novo={caso['novo']}")

    controle = validar_controle(A_FIXO)
    print()
    print(
        "controle (L exato): "
        f"{controle['rotulo_exato']}  raízes R={controle['raizes_R_exato']}"
    )
    print(
        "  erros de R contra a órbita integrada: "
        f"{controle['erros_R_exato']}"
    )
    print(
        "  raízes de Theta: "
        f"{controle['raizes_theta_exato']}  erros={controle['erros_theta_exato']}"
    )
    print(
        f"  banda junto ao horizonte: {controle['banda_horizonte_exato']}"
    )
    print(
        f"  na grade L=2.0: {controle['rotulo_grade']}  "
        f"R={controle['raizes_R_grade']}  Theta={controle['raizes_theta_grade']}"
    )

    a0 = validar_a0()
    print()
    print(f"degenerescência em a=0: erro relativo máximo em R = {a0['erro_relativo_max_R']:.3e}")
    for par in a0["pares"]:
        print(
            f"  L={par['L']:g} Q={par['Q']:g}  L^2+Q={par['L2_mais_Q']:g}  "
            f"raízes R={par['raizes_R']}"
        )
        print(f"    raízes Theta={par['raizes_theta']}")

    conf = None
    if not args.sem_integracao and AMOSTRA_INTEGRACAO_Q:
        conf = conferir_integracao_q(A_FIXO, L_FIXO)
        print()
        print(f"conferência por integração: {conf['iguais']}/{conf['n']}")
        for caso in conf["casos"]:
            marca = "ok" if caso["bate"] else "DIVERGE"
            print(
                f"  E={caso['E']:.4f} Q={caso['Q']:.4f} raízes={caso['rotulo']:12s} "
                f"integrado={caso['integrado']:12s} r=[{caso['r_min']:.4f},{caso['r_max']:.4f}] "
                f"theta=[{caso['theta_min']:.4f},{caso['theta_max']:.4f}] {marca}"
            )

    if not args.sem_figuras:
        mapa_fig = mapa
        if args.n_figura != args.nE or args.n_figura != args.nQ:
            mapa_fig = mapa_q(A_FIXO, L_FIXO, args.n_figura, args.n_figura)
            print()
            print(
                f"grade de exibição: {args.n_figura}x{args.n_figura} "
                f"({mapa_fig['tempo_s']:.1f}s)"
            )
        i_estrela = int(np.argmin(np.abs(mapa_fig["Q"] - CONTROLE_Q_PLOT)))
        j_estrela = int(np.argmin(np.abs(mapa_fig["E"] - CONTROLE_E_PLOT)))
        pixel_estrela = ROTULOS[int(mapa_fig["indices"][i_estrela, j_estrela])]
        print(
            f"pixel da estrela na figura: E={mapa_fig['E'][j_estrela]:.4f} "
            f"Q={mapa_fig['Q'][i_estrela]:.4f} -> {pixel_estrela}"
        )
        plotar_mapa_q(mapa_fig, OUT / "mapa_fases_q_a09_L2.png")
    else:
        pixel_estrela = None

    resultado = {
        "unidades": "G = c = M = 1",
        "a": A_FIXO,
        "L": L_FIXO,
        "grade": {
            "E": [E_MIN, E_MAX],
            "Q": [Q_MIN, Q_MAX],
            "nE": args.nE,
            "nQ": args.nQ,
        },
        "rotulos": list(ROTULOS),
        "contagens": mapa["contagens"],
        "fracoes": mapa["fracoes"],
        "pontos_com_banda_horizonte": mapa["pontos_com_banda"],
        "pixel_da_estrela": pixel_estrela,
        "validacao_Q0": q0,
        "controle": controle,
        "degenerescencia_a0": a0,
        "conferencia_integracao": conf,
        "christoffel_vetorial_diferenca": conferir_christoffel(A_FIXO),
        "tempo_total_s": time.time() - t0,
    }
    (RAIZ / args.json).write_text(
        json.dumps(resultado, ensure_ascii=False, indent=2, allow_nan=False),
        encoding="utf-8",
    )
    print()
    print(f"JSON em {RAIZ / args.json}")
    print(f"tempo total {resultado['tempo_total_s']:.1f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
