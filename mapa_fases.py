#!/usr/bin/env python3
"""Mapa de fases de geodésicas tipo-tempo em Schwarzschild e Kerr equatorial.

Unidades: G = c = M = 1.

A ideia é varrer uma grade de (E, L) e classificar cada ponto pela estrutura de
raízes de F(r) = E^2 - V_eff(r). A classificação não depende de integração: usa
o sinal de F nos intervalos entre as raízes reais fora do horizonte. A integração
entra só como conferência independente, em uma amostra de pontos.

Rótulos:

- ligada: existe um intervalo permitido limitado (r1, r2), com r1 acima do
  horizonte, onde F > 0. A partícula fica presa entre dois pontos de retorno.
- escapante: o infinito é permitido, mas existe um intervalo proibido F < 0
  entre o horizonte e o infinito. A partícula que vem de longe bate na barreira
  e volta.
- capturada: não há intervalo limitado nem barreira separando o horizonte do
  infinito. A órbita que chega perto do horizonte o cruza.
- sem órbita: F não é positiva em nenhum ponto fora do horizonte.

O caso Kerr com a = 0 usa R(r)/r^4, que coincide com E^2 - V_eff de
Schwarzschild. Essa é a validação central do arquivo.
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
from scipy.ndimage import distance_transform_edt

import kerr

plt.rcParams.update(
    {
        "font.size": 13,
        "axes.titlesize": 16,
        "axes.labelsize": 14,
        "xtick.labelsize": 12,
        "ytick.labelsize": 12,
        "legend.fontsize": 11.5,
    }
)

M = 1.0
OUT = Path(__file__).resolve().parent / "figuras"
RAIZ = Path(__file__).resolve().parent

E_MIN, E_MAX = 0.80, 1.05
L_MIN, L_MAX = 0.0, 8.0
R_INF = 1.0e8
R_LONGE = 1.0e6
R_ESC = 1.0e3

ROTULOS = ("ligada", "capturada", "escapante", "sem órbita")
INDICE = {rotulo: i for i, rotulo in enumerate(ROTULOS)}
CORES = (
    "#2b6cb0",  # ligada
    "#9b2c2c",  # capturada
    "#d69e2e",  # escapante
    "#a0aec0",  # sem órbita
)


# ---------------------------------------------------------------------------
# Potenciais e raízes
# ---------------------------------------------------------------------------


def V_schwarzschild(r, L):
    """Potencial efetivo tipo-tempo: V = (1 - 2M/r)(1 + L^2/r^2)."""
    r = np.asarray(r, dtype=float)
    return (1.0 - 2.0 * M / r) * (1.0 + L * L / (r * r))


def F_schwarzschild(r, E, L):
    """F(r) = E^2 - V_eff(r); o sinal de F define a região permitida."""
    return E * E - V_schwarzschild(r, L)


def polinomio_schwarzschild(E, L):
    """Coeficientes de P(r) = r^3 F(r), um polinômio cúbico em r."""
    return np.array([E * E - 1.0, 2.0 * M, -L * L, 2.0 * M * L * L])


def kerr_R(r, E, L, a):
    """R(r) = [E(r^2 + a^2) - aL]^2 - Delta [(L - aE)^2 + r^2]."""
    r = np.asarray(r, dtype=float)
    delta = r * r - 2.0 * M * r + a * a
    A = E * (r * r + a * a) - a * L
    return A * A - delta * ((L - a * E) ** 2 + r * r)


def polinomio_kerr(E, L, a):
    """Coeficientes do quártico R(r). O termo constante é zero."""
    return np.array(
        [
            E * E - 1.0,
            2.0 * M,
            2.0 * E * (E * a * a - a * L) - a * a - (L - a * E) ** 2,
            2.0 * M * (L - a * E) ** 2,
            0.0,
        ]
    )


def raizes_reais(coeficientes, r_minimo, tol=1e-12):
    """Raízes reais do polinômio acima de r_minimo, em ordem crescente.

    Usa numpy.roots e refina cada raiz com Newton. Raízes duplas ficam
    reduzidas a uma única entrada; a classificação não depende de alternância
    de sinal, e sim da avaliação de F nos intervalos.
    """
    c = np.asarray(coeficientes, dtype=float)
    escala = float(np.max(np.abs(c))) if c.size else 0.0
    if escala == 0.0:
        return []
    while c.size > 1 and abs(c[0]) <= 1e-13 * escala:
        c = c[1:]
    if c.size <= 1:
        return []

    achadas = []
    for z in np.roots(c):
        if abs(z.imag) > 1e-6 * max(1.0, abs(z.real)):
            continue
        x = float(z.real)
        for _ in range(4):
            p = float(np.polyval(c, x))
            dp = float(np.polyval(np.polyder(c), x))
            if dp == 0.0 or not np.isfinite(p) or not np.isfinite(dp):
                break
            passo = p / dp
            x -= passo
            if abs(passo) <= 1e-14 * max(1.0, abs(x)):
                break
        if not np.isfinite(x) or x <= r_minimo + tol:
            continue
        if x > 1.0e7:
            continue
        if all(abs(x - y) > 1e-7 * max(1.0, abs(x)) for y in achadas):
            achadas.append(x)
    return sorted(achadas)


def classificar(F, raizes, r_horizonte):
    """Classifica a órbita a partir do sinal de F nos intervalos das raízes.

    F é uma função de r. raizes são as raízes reais acima do horizonte.
    """
    bordas = [r_horizonte] + [r for r in raizes if r > r_horizonte] + [R_INF]
    permitido = []
    for esquerda, direita in zip(bordas[:-1], bordas[1:]):
        if direita >= R_INF:
            meio = max(R_LONGE, 10.0 * esquerda)
        else:
            meio = 0.5 * (esquerda + direita)
        permitido.append(bool(F(meio) > 0.0))

    if not any(permitido):
        return "sem órbita"

    # Componentes conexas de F > 0.
    componentes = []
    inicio = None
    for i, ok in enumerate(permitido):
        if ok and inicio is None:
            inicio = i
        if inicio is not None and (not ok or i == len(permitido) - 1):
            fim = i if ok else i - 1
            componentes.append((bordas[inicio], bordas[fim + 1]))
            inicio = None

    for esquerda, direita in componentes:
        if esquerda > r_horizonte + 1e-9 and direita < R_INF:
            return "ligada"

    if permitido[-1] and not all(permitido):
        return "escapante"

    return "capturada"


def rotulo_schwarzschild(E, L):
    """Rótulo de um ponto (E, L) em Schwarzschild, com as raízes."""
    raizes = raizes_reais(polinomio_schwarzschild(E, L), 2.0 * M)
    return classificar(lambda r: F_schwarzschild(r, E, L), raizes, 2.0 * M), raizes


def rotulo_kerr(E, L, a):
    """Rótulo de um ponto (E, L) em Kerr equatorial, com as raízes."""
    raizes = raizes_reais(polinomio_kerr(E, L, a), kerr.horizon(a) * M)
    F = lambda r: kerr_R(r, E, L, a) / r**4
    return classificar(F, raizes, kerr.horizon(a) * M), raizes


# ---------------------------------------------------------------------------
# Grade e comparação
# ---------------------------------------------------------------------------


def mapa_fases(a, nE=401, nL=401):
    """Varre a grade e devolve rótulos, contagens e tempos.

    a = None usa Schwarzschild. a numérico usa Kerr equatorial.
    """
    inicio = time.time()
    E_vals = np.linspace(E_MIN, E_MAX, nE)
    L_vals = np.linspace(L_MIN, L_MAX, nL)
    indices = np.empty((nE, nL), dtype=np.int8)
    rotulo_de = rotulo_schwarzschild if a is None else (lambda E, L: rotulo_kerr(E, L, a))
    for i, E in enumerate(E_vals):
        for j, L in enumerate(L_vals):
            rotulo, _raizes = rotulo_de(E, L)
            indices[i, j] = INDICE[rotulo]
    contagens = {rotulo: int(np.sum(indices == k)) for k, rotulo in enumerate(ROTULOS)}
    total = int(indices.size)
    fracoes = {rotulo: contagens[rotulo] / total for rotulo in ROTULOS}
    return {
        "a": a,
        "E": E_vals,
        "L": L_vals,
        "indices": indices,
        "contagens": contagens,
        "fracoes": fracoes,
        "total": total,
        "tempo_s": time.time() - inicio,
    }


def mascara_perto_fronteira(indices, fracao=0.01):
    """Pontos a menos de `fracao` (em unidades normalizadas) de uma fronteira.

    As coordenadas normalizadas são (L - L_MIN)/(L_MAX - L_MIN) e
    (E - E_MIN)/(E_MAX - E_MIN). A distância é euclidiana nesse plano.
    """
    nE, nL = indices.shape
    borda = np.zeros_like(indices, dtype=bool)
    diferente = indices[1:, :] != indices[:-1, :]
    borda[1:, :] |= diferente
    borda[:-1, :] |= diferente
    diferente = indices[:, 1:] != indices[:, :-1]
    borda[:, 1:] |= diferente
    borda[:, :-1] |= diferente
    amostragem = (1.0 / (nE - 1), 1.0 / (nL - 1))
    distancia = distance_transform_edt(~borda, sampling=amostragem)
    return distancia < fracao, distancia


def concordancia(indices_a, indices_b, fracao=0.01):
    """Compara dois mapas ponto a ponto, ignorando a vizinhança das fronteiras."""
    perto_a, dist_a = mascara_perto_fronteira(indices_a, fracao)
    perto_b, dist_b = mascara_perto_fronteira(indices_b, fracao)
    perto = perto_a | perto_b
    validos = ~perto
    n_validos = int(np.sum(validos))
    iguais = int(np.sum((indices_a == indices_b) & validos))
    todos_iguais = int(np.sum(indices_a == indices_b))
    total = int(indices_a.size)
    return {
        "total": total,
        "perto_da_fronteira": int(np.sum(perto)),
        "validos": n_validos,
        "iguais": iguais,
        "taxa": iguais / n_validos if n_validos else float("nan"),
        "taxa_todos": todos_iguais / total,
        "distancia_max": float(np.max(np.minimum(dist_a, dist_b))),
    }


# ---------------------------------------------------------------------------
# Curvas analíticas
# ---------------------------------------------------------------------------


def extremos_schwarzschild(L):
    """Raios do máximo e do mínimo de V_eff para L >= sqrt(12)."""
    if L * L < 12.0 * M * M * (1.0 - 1e-12):
        return None
    raiz = np.sqrt(max(0.0, 1.0 - 12.0 * M * M / (L * L)))
    r_max = 0.5 * L * L / M * (1.0 - raiz)
    r_min = 0.5 * L * L / M * (1.0 + raiz)
    return r_max, r_min


def curva_estavel_schwarzschild(L):
    """E = sqrt(V_min(L)) para L > sqrt(12)."""
    extremos = extremos_schwarzschild(L)
    if extremos is None:
        return float("nan")
    _r_max, r_min = extremos
    return float(np.sqrt(V_schwarzschild(r_min, L)))


def curva_instavel_schwarzschild(L):
    """E = sqrt(V_max(L)) para L > sqrt(12)."""
    extremos = extremos_schwarzschild(L)
    if extremos is None:
        return float("nan")
    r_max, _r_min = extremos
    return float(np.sqrt(V_schwarzschild(r_max, L)))


def L_critico(E):
    """L acima do qual existe barreira para E >= 1 (V_max(L) = E^2)."""
    if E < 1.0:
        return float("nan")
    alvo = E * E
    baixo, alto = 4.0, 1.0e4
    for _ in range(80):
        meio = 0.5 * (baixo + alto)
        if curva_instavel_schwarzschild(meio) ** 2 < alvo:
            baixo = meio
        else:
            alto = meio
    return 0.5 * (baixo + alto)


def orbita_circular_kerr(r, a):
    """E e L de uma órbita circular equatorial em Kerr."""
    r = np.asarray(r, dtype=float)
    dentro = r**1.5 - 3.0 * M * np.sqrt(r) + 2.0 * a * np.sqrt(M)
    if np.any(dentro <= 0.0):
        return None
    s = np.sqrt(dentro)
    E = (r**1.5 - 2.0 * M * np.sqrt(r) + a * np.sqrt(M)) / (r**0.75 * s)
    L = (r * r - 2.0 * a * np.sqrt(M * r) + a * a * M) / (r**0.75 * s)
    return E, L


def isco_kerr(a):
    """(r, E, L) da ISCO prograde em Kerr."""
    r = kerr.isco(a)
    E, L = orbita_circular_kerr(r, a)
    return r, float(E), float(L)


# ---------------------------------------------------------------------------
# Conferência por integração
# ---------------------------------------------------------------------------


def _F_e_derivada(E, L, a):
    if a is None:
        def F(r):
            return F_schwarzschild(r, E, L)

        def dF(r):
            return (
                2.0 * L * L / r**3
                - 2.0 * M / r**2
                - 6.0 * M * L * L / r**4
            )

        return F, dF

    def F(r):
        return kerr_R(r, E, L, a) / r**4

    def dF(r):
        h = 1.0e-6 * max(1.0, abs(r))
        return (F(r + h) - F(r - h)) / (2.0 * h)

    return F, dF


def _componentes(F, raizes, r_h):
    bordas = [r_h] + [r for r in raizes if r > r_h] + [R_INF]
    componentes = []
    for esquerda, direita in zip(bordas[:-1], bordas[1:]):
        if direita >= R_INF:
            meio = max(R_LONGE, 10.0 * esquerda)
        else:
            meio = 0.5 * (esquerda + direita)
        if F(meio) > 0.0:
            componentes.append((esquerda, direita))
    return componentes


def _ponto_de_partida(F, raizes, r_h):
    componentes = _componentes(F, raizes, r_h)
    if not componentes:
        return None
    esquerda, direita = componentes[-1]
    if direita >= R_INF:
        r0 = max(50.0, 2.0 * esquerda)
        if F(r0) <= 0.0:
            r0 = esquerda * 1.5
        while F(r0) <= 0.0 and r0 > r_h * 1.05:
            r0 = 0.5 * (r0 + r_h)
        return r0
    return 0.5 * (esquerda + direita)


def destino_integrado(E, L, a, lam_max=None, max_step=1.0):
    """Integra r'' = F'(r)/2 e devolve o destino: ligada, capturada ou escapante."""
    F, dF = _F_e_derivada(E, L, a)
    r_h = 2.0 * M if a is None else kerr.horizon(a) * M
    raizes = (
        raizes_reais(polinomio_schwarzschild(E, L), r_h)
        if a is None
        else raizes_reais(polinomio_kerr(E, L, a), r_h)
    )
    r0 = _ponto_de_partida(F, raizes, r_h)
    if r0 is None:
        return "sem órbita", {"r0": None, "voltas": 0}

    deriva0 = -np.sqrt(max(F(r0), 0.0))
    if lam_max is None:
        lam_max = 20.0 * r0**1.5 + 2000.0

    def evento_horizonte(_lam, y):
        return y[0] - (r_h + 1.0e-3)

    evento_horizonte.terminal = True
    evento_horizonte.direction = -1

    def evento_longe(_lam, y):
        return y[0] - R_ESC

    evento_longe.terminal = True
    evento_longe.direction = 1

    def evento_retorno(_lam, y):
        return y[1]

    evento_retorno.terminal = False
    evento_retorno.direction = 0

    from scipy.integrate import solve_ivp

    sol = solve_ivp(
        lambda _lam, y: [y[1], 0.5 * dF(y[0])],
        (0.0, lam_max),
        [r0, deriva0],
        events=(evento_horizonte, evento_longe, evento_retorno),
        rtol=1e-9,
        atol=1e-11,
        max_step=max_step,
    )
    info = {
        "r0": float(r0),
        "voltas": int(sol.t_events[2].size),
        "sucesso": bool(sol.success),
        "r_min": float(np.min(sol.y[0])),
        "r_max": float(np.max(sol.y[0])),
    }
    if sol.t_events[0].size:
        return "capturada", info
    if sol.t_events[1].size:
        return "escapante", info
    if sol.t_events[2].size >= 2:
        return "ligada", info
    limite = max([r_h] + list(raizes)) + 1.0
    if (
        sol.t_events[2].size == 1
        and sol.y[1][-1] > 0.0
        and sol.y[0][-1] > limite
    ):
        return "escapante", info
    return "indeterminado", info


AMOSTRA_INTEGRACAO = (
    (0.90, 1.0),
    (0.90, 2.0),
    (0.90, 5.0),
    (0.98, 5.0),
    (0.995, 8.0),
    (1.02, 5.0),
    (1.02, 1.0),
    (1.05, 8.0),
    (0.85, 8.0),
    (1.00, 3.0),
    (0.96, 4.0),
    (1.03, 6.0),
)


def conferir_integracao(a, amostra=AMOSTRA_INTEGRACAO):
    """Compara o rótulo das raízes com o destino integrado."""
    casos = []
    iguais = 0
    for E, L in amostra:
        rotulo, _raizes = (
            rotulo_schwarzschild(E, L) if a is None else rotulo_kerr(E, L, a)
        )
        destino, info = destino_integrado(E, L, a)
        bate = destino == rotulo
        iguais += int(bate)
        casos.append(
            {
                "E": float(E),
                "L": float(L),
                "rotulo": rotulo,
                "integrado": destino,
                "bate": bate,
                "r0": info["r0"],
                "retornos": info["voltas"],
            }
        )
    return {"n": len(casos), "iguais": iguais, "casos": casos}


# ---------------------------------------------------------------------------
# Figuras
# ---------------------------------------------------------------------------


def _estilo_linha():
    return [pe.Stroke(linewidth=4.0, foreground="#1a202c"), pe.Normal()]


def _eixos(ax, titulo):
    ax.set_xlabel("L / M")
    ax.set_ylabel("E")
    ax.set_title(titulo, pad=10)
    ax.set_xlim(L_MIN, L_MAX)
    ax.set_ylim(E_MIN, E_MAX)


def _desenhar_zonas(ax, mapa):
    ax.imshow(
        mapa["indices"],
        origin="lower",
        extent=[L_MIN, L_MAX, E_MIN, E_MAX],
        aspect="auto",
        cmap=ListedColormap(CORES),
        vmin=-0.5,
        vmax=len(CORES) - 0.5,
        interpolation="nearest",
    )


def _legenda_zonas(ax, local="lower left", ncol=1):
    hand = [Patch(facecolor=CORES[i], edgecolor="#1a202c", label=ROTULOS[i]) for i in range(4)]
    return ax.legend(
        handles=hand,
        loc=local,
        ncol=ncol,
        fontsize=11 if ncol == 1 else 10,
        framealpha=0.92,
        borderpad=0.6,
        labelspacing=0.4,
    )


def _linha_analitica(ax, x, y, estilo, cor="white", lw=2.0, zorder=6, **kwargs):
    (linha,) = ax.plot(
        x,
        y,
        estilo,
        color=cor,
        lw=lw,
        zorder=zorder,
        path_effects=_estilo_linha(),
        **kwargs,
    )
    return linha


def plotar_schwarzschild(mapa, caminho):
    fig, ax = plt.subplots(figsize=(7.6, 5.8))
    _desenhar_zonas(ax, mapa)

    Ls = np.linspace(np.sqrt(12.0) * M, L_MAX, 500)
    estavel = np.array([curva_estavel_schwarzschild(L) for L in Ls])
    instavel = np.array([curva_instavel_schwarzschild(L) for L in Ls])

    _linha_analitica(ax, Ls, estavel, "-", lw=2.4)
    _linha_analitica(ax, Ls, instavel, "-.", lw=1.9)
    _linha_analitica(ax, [L_MIN, L_MAX], [1.0, 1.0], "--", lw=2.2)

    L_isco = np.sqrt(12.0) * M
    E_isco = np.sqrt(8.0 / 9.0)
    ax.plot(
        [L_isco],
        [E_isco],
        marker="o",
        markersize=11,
        markerfacecolor="white",
        markeredgecolor="#1a202c",
        markeredgewidth=2.0,
        zorder=8,
        linestyle="none",
    )
    ax.annotate(
        "ISCO",
        xy=(L_isco, E_isco),
        xytext=(L_isco + 0.55, E_isco - 0.035),
        fontsize=12,
        color="white",
        fontweight="bold",
        zorder=9,
        path_effects=[pe.Stroke(linewidth=3.2, foreground="#1a202c"), pe.Normal()],
    )

    _eixos(ax, "Schwarzschild: mapa de fases")
    zona = _legenda_zonas(ax)
    ax.add_artist(zona)
    linhas = [
        Line2D([], [], color="#1a202c", ls="--", lw=2.2, label="E = 1"),
        Line2D([], [], color="#1a202c", ls="-", lw=2.4, label="borda estável"),
        Line2D([], [], color="#1a202c", ls="-.", lw=1.9, label="borda instável"),
        Line2D(
            [],
            [],
            color="white",
            marker="o",
            markersize=10,
            markeredgecolor="#1a202c",
            linestyle="none",
            label="ISCO",
        ),
    ]
    ax.legend(
        handles=linhas,
        loc="lower right",
        fontsize=10,
        framealpha=0.92,
        borderpad=0.6,
        labelspacing=0.4,
    )
    ax.grid(color="white", alpha=0.18, lw=0.7)
    fig.tight_layout()
    fig.savefig(caminho, dpi=170)
    plt.close(fig)


def plotar_kerr(mapa, caminho, a, painel=False):
    if painel:
        fig, ax = plt.subplots(figsize=(5.6, 5.2))
    else:
        fig, ax = plt.subplots(figsize=(7.6, 5.8))
    _desenhar_zonas(ax, mapa)
    _linha_analitica(ax, [L_MIN, L_MAX], [1.0, 1.0], "--", lw=2.2)

    r_isco, E_isco, L_isco = isco_kerr(a)
    r_foton = kerr.photon_radius(a, prograde=True)
    r_estavel = np.linspace(r_isco, 150.0, 500)
    r_instavel = np.linspace(r_foton + 1e-4, r_isco, 300)
    curva_estavel = orbita_circular_kerr(r_estavel, a)
    curva_instavel = orbita_circular_kerr(r_instavel, a)
    if curva_estavel is not None:
        _linha_analitica(ax, curva_estavel[1], curva_estavel[0], "-", lw=2.2)
    if curva_instavel is not None:
        _linha_analitica(ax, curva_instavel[1], curva_instavel[0], ":", lw=1.8)
    ax.plot(
        [L_isco],
        [E_isco],
        marker="o",
        markersize=10 if painel else 11,
        markerfacecolor="white",
        markeredgecolor="#1a202c",
        markeredgewidth=2.0,
        zorder=8,
        linestyle="none",
    )
    _eixos(ax, f"Kerr: a = {a:g}")
    if painel:
        ax.tick_params(labelsize=10)
        ax.set_xlabel("L / M", fontsize=11)
        ax.set_ylabel("E", fontsize=11)
        ax.set_title(f"Kerr, a = {a:g}", fontsize=13)
    else:
        zona = _legenda_zonas(ax)
        ax.add_artist(zona)
        linhas = [
            Line2D([], [], color="#1a202c", ls="--", lw=2.2, label="E = 1"),
            Line2D([], [], color="#1a202c", ls="-", lw=2.4, label="borda estável"),
            Line2D([], [], color="#1a202c", ls=":", lw=2.0, label="borda instável"),
            Line2D(
                [],
                [],
                color="white",
                marker="o",
                markersize=10,
                markeredgecolor="#1a202c",
                linestyle="none",
                label="ISCO",
            ),
        ]
        ax.legend(
            handles=linhas,
            loc="lower right",
            fontsize=10,
            framealpha=0.92,
            borderpad=0.6,
            labelspacing=0.4,
        )
        ax.grid(color="white", alpha=0.18, lw=0.7)
    fig.tight_layout()
    fig.savefig(caminho, dpi=170)
    plt.close(fig)


def plotar_comparacao(mapas, caminho):
    fig, eixos = plt.subplots(1, 3, figsize=(16.5, 5.6), sharey=True)
    titulos = (
        ("Schwarzschild", None),
        ("Kerr, a = 0", 0.0),
        ("Kerr, a = 0.9", 0.9),
    )
    for ax, mapa, (titulo, a) in zip(eixos, mapas, titulos):
        _desenhar_zonas(ax, mapa)
        _linha_analitica(ax, [L_MIN, L_MAX], [1.0, 1.0], "--", lw=2.0)
        if a is None:
            Ls = np.linspace(np.sqrt(12.0) * M, L_MAX, 400)
            _linha_analitica(ax, Ls, [curva_estavel_schwarzschild(L) for L in Ls], "-", lw=2.0)
            L_isco, E_isco = np.sqrt(12.0) * M, np.sqrt(8.0 / 9.0)
        else:
            r_isco, E_isco, L_isco = isco_kerr(a)
            r_estavel = np.linspace(r_isco, 150.0, 400)
            curva = orbita_circular_kerr(r_estavel, a)
            if curva is not None:
                _linha_analitica(ax, curva[1], curva[0], "-", lw=2.0)
        ax.plot(
            [L_isco],
            [E_isco],
            marker="o",
            markersize=9,
            markerfacecolor="white",
            markeredgecolor="#1a202c",
            markeredgewidth=1.8,
            zorder=8,
            linestyle="none",
        )
        ax.set_xlim(L_MIN, L_MAX)
        ax.set_ylim(E_MIN, E_MAX)
        ax.set_xlabel("L / M", fontsize=12)
        ax.set_title(titulo, fontsize=14)
        ax.grid(color="white", alpha=0.18, lw=0.7)
    eixos[0].set_ylabel("E", fontsize=12)
    hand = [Patch(facecolor=CORES[i], edgecolor="#1a202c", label=ROTULOS[i]) for i in range(4)]
    hand += [
        Line2D([], [], color="#1a202c", ls="--", lw=2.0, label="E = 1"),
        Line2D([], [], color="#1a202c", ls="-", lw=2.4, label="borda estável"),
        Line2D(
            [],
            [],
            color="white",
            marker="o",
            markersize=9,
            markeredgecolor="#1a202c",
            linestyle="none",
            label="ISCO",
        ),
    ]
    fig.legend(
        handles=hand,
        loc="lower center",
        ncol=7,
        fontsize=11,
        frameon=False,
        bbox_to_anchor=(0.5, -0.01),
    )
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(caminho, dpi=165)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Resumo e linha de comando
# ---------------------------------------------------------------------------


def resumo_mapa(mapa, nome):
    linhas = [f"{nome}: {mapa['total']} pontos, {mapa['tempo_s']:.2f}s"]
    for rotulo in ROTULOS:
        n = mapa["contagens"][rotulo]
        linhas.append(f"  {rotulo:12s} {n:7d}  {100.0 * mapa['fracoes'][rotulo]:5.2f}%")
    return "\n".join(linhas)


def fronteiras_schwarzschild():
    L_isco = np.sqrt(12.0) * M
    tabela = []
    for L in (L_isco, 3.5, 4.0, 5.0, 6.0, 8.0):
        tabela.append(
            {
                "L": float(L),
                "E_estavel": curva_estavel_schwarzschild(L),
                "E_instavel": curva_instavel_schwarzschild(L),
            }
        )
    criticos = [{"E": float(E), "L_critico": L_critico(E)} for E in (1.0, 1.01, 1.02, 1.05)]
    return {
        "isco": {
            "L": float(L_isco),
            "E": float(np.sqrt(8.0 / 9.0)),
            "r": 6.0 * M,
        },
        "tabela_por_L": tabela,
        "L_critico": criticos,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--nE", type=int, default=401)
    ap.add_argument("--nL", type=int, default=401)
    ap.add_argument("--sem-figuras", action="store_true")
    ap.add_argument("--sem-integracao", action="store_true")
    ap.add_argument("--json", default="resultados_mapa.json")
    args = ap.parse_args()

    OUT.mkdir(exist_ok=True)
    t0 = time.time()
    mapa_sch = mapa_fases(None, args.nE, args.nL)
    mapa_k0 = mapa_fases(0.0, args.nE, args.nL)
    mapa_k9 = mapa_fases(0.9, args.nE, args.nL)

    comp = concordancia(mapa_sch["indices"], mapa_k0["indices"])
    conf_sch = None if args.sem_integracao else conferir_integracao(None)
    conf_k9 = None if args.sem_integracao else conferir_integracao(0.9)

    print(resumo_mapa(mapa_sch, "Schwarzschild"))
    print(resumo_mapa(mapa_k0, "Kerr a=0"))
    print(resumo_mapa(mapa_k9, "Kerr a=0.9"))
    print()
    print(
        "concordância Schwarzschild vs Kerr a=0: "
        f"{comp['iguais']}/{comp['validos']} = {100.0 * comp['taxa']:.4f}% "
        f"(total {comp['total']}, perto da fronteira {comp['perto_da_fronteira']})"
    )
    if conf_sch is not None:
        print(f"conferência por integração Schwarzschild: {conf_sch['iguais']}/{conf_sch['n']}")
        for caso in conf_sch["casos"]:
            marca = "ok" if caso["bate"] else "DIVERGE"
            print(
                f"  E={caso['E']:.3f} L={caso['L']:.2f} raízes={caso['rotulo']:12s} "
                f"integrado={caso['integrado']:12s} retornos={caso['retornos']} {marca}"
            )
    if conf_k9 is not None:
        print(f"conferência por integração Kerr a=0.9: {conf_k9['iguais']}/{conf_k9['n']}")
        for caso in conf_k9["casos"]:
            marca = "ok" if caso["bate"] else "DIVERGE"
            print(
                f"  E={caso['E']:.3f} L={caso['L']:.2f} raízes={caso['rotulo']:12s} "
                f"integrado={caso['integrado']:12s} retornos={caso['retornos']} {marca}"
            )

    if not args.sem_figuras:
        plotar_schwarzschild(mapa_sch, OUT / "mapa_fases_schwarzschild.png")
        plotar_kerr(mapa_k0, OUT / "mapa_fases_kerr_a0.png", 0.0)
        plotar_kerr(mapa_k9, OUT / "mapa_fases_kerr_a09.png", 0.9)
        plotar_comparacao(
            (mapa_sch, mapa_k0, mapa_k9), OUT / "mapa_fases_comparacao.png"
        )

    r_isco, E_isco, L_isco = isco_kerr(0.9)
    resultado = {
        "unidades": "G = c = M = 1",
        "grade": {"E": [E_MIN, E_MAX], "L": [L_MIN, L_MAX], "nE": args.nE, "nL": args.nL},
        "rotulos": list(ROTULOS),
        "contagens": {
            "schwarzschild": mapa_sch["contagens"],
            "kerr_a0": mapa_k0["contagens"],
            "kerr_a09": mapa_k9["contagens"],
        },
        "fracoes": {
            "schwarzschild": mapa_sch["fracoes"],
            "kerr_a0": mapa_k0["fracoes"],
            "kerr_a09": mapa_k9["fracoes"],
        },
        "concordancia_kerr_a0": comp,
        "fronteiras_schwarzschild": fronteiras_schwarzschild(),
        "kerr_a09": {
            "horizonte": float(kerr.horizon(0.9)),
            "isco_r": float(r_isco),
            "isco_E": float(E_isco),
            "isco_L": float(L_isco),
            "foton_prograde": float(kerr.photon_radius(0.9, True)),
        },
        "conferencia_integracao": {
            "schwarzschild": conf_sch,
            "kerr_a09": conf_k9,
        },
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
