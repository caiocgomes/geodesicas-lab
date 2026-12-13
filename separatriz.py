#!/usr/bin/env python3
"""Separatriz analítica de Kerr não planar no plano (E, Q).

Unidades: G = c = M = 1. Fixamos o spin a = 0.9 e o momento angular L = 2.0 e
varremos (E, Q).

As equações de Carter para partículas massivas (mu = 1) são

    Sigma^2 (dr/dlambda)^2 = R(r)
    Sigma^2 (dtheta/dlambda)^2 = Theta(theta)

com

    R(r) = [E(r^2 + a^2) - aL]^2 - Delta [(L - aE)^2 + Q + r^2]
    Theta(theta) = Q + a^2 (E^2 - 1) cos^2(theta) - L^2 cot^2(theta)
    Delta = r^2 - 2r + a^2
    r+ = 1 + sqrt(1 - a^2)

Uma órbita esférica tem raio constante, então R(r) = 0 e dR/dr = 0. Com
A = r^2 + a^2, F = EA - aL, S = (L - aE)^2 + Q + r^2 e Delta' = 2r - 2:

    R  = F^2 - Delta S
    R' = 4rEF - Delta' S - 2rDelta

Eliminando S entre R = 0 e R' = 0 sai uma quadrática em E:

    4 Delta r A E^2 - 4 Delta r aL E - Delta' (E A - aL)^2 - 2 Delta^2 r = 0

e, depois de resolver para E,

    Q = (E A - aL)^2 / Delta - (L - aE)^2 - r^2

O par (E, Q) depende de um único parâmetro, r, e desenha a curva das órbitas
esféricas no plano (E, Q). O sinal da segunda derivada separa os dois ramos.
Como R é o quadrado da velocidade radial, um máximo de R em r0 (R'' < 0)
devolve a partícula para r0 e o ramo é estável; um mínimo (R'' > 0) afasta a
partícula e o ramo é instável. O ponto R'' = 0 é o análogo da ISCO para a
família esférica e é o ápice da banda ligada neste plano.

A banda ligada em (E, Q) fica entre os dois ramos quando os dois existem na
janela. A borda de baixo é o ramo estável (a ilha de movimento permitido
nasce ali). A borda de cima é o ramo instável, que em Q grande sai pela linha
E = 1 e deixa o lugar para a fronteira com a região escapante.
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
from matplotlib.patches import Patch, Rectangle
from scipy.optimize import brentq

import kerr
import mapa_fases as mp
import mapa_fases_q as mq

plt.rcParams.update(
    {
        "font.size": 15,
        "axes.titlesize": 18,
        "axes.labelsize": 17,
        "xtick.labelsize": 15,
        "ytick.labelsize": 15,
        "legend.fontsize": 12,
    }
)

RAIZ = Path(__file__).resolve().parent
OUT = RAIZ / "figuras"

A_FIXO = 0.9
L_FIXO = 2.0
E_MIN, E_MAX = mp.E_MIN, mp.E_MAX
Q_MIN, Q_MAX = 0.0, 20.0

CONTROLE_E = mq.CONTROLE_E
CONTROLE_L = mq.CONTROLE_L
CONTROLE_Q = mq.CONTROLE_Q
CONTROLE_E_PLOT = mq.CONTROLE_E_PLOT
CONTROLE_Q_PLOT = mq.CONTROLE_Q_PLOT

# Janela do recorte de zoom pedido no mapa.
ZOOM_E = (0.9565, 0.9575)
ZOOM_Q = (9.60, 9.70)


# ---------------------------------------------------------------------------
# Álgebra da separatriz
# ---------------------------------------------------------------------------


def delta(r, a):
    """Delta(r) = r^2 - 2r + a^2."""
    return r * r - 2.0 * r + a * a


def coeficientes_E(r, a, L):
    """Coeficientes (alfa, beta, gama) da quadrática em E.

    alfa E^2 + beta E + gama = 0 vem de R = 0 e R' = 0 com S eliminado.
    """
    d = delta(r, a)
    dd = 2.0 * r - 2.0
    A = r * r + a * a
    alfa = 4.0 * d * r * A - dd * A * A
    beta = -4.0 * d * r * a * L + 2.0 * dd * A * a * L
    gama = -dd * a * a * L * L - 2.0 * r * d * d
    return alfa, beta, gama


def energias_esfericas(r, a, L):
    """Energias E que satisfazem R = 0 e R' = 0 em um raio r.

    A quadrática degenera quando alfa = 0, perto de r = 2.6 para a = 0.9. Nesse
    caso a equação fica linear e a raiz correspondente vai para o infinito.
    """
    alfa, beta, gama = coeficientes_E(r, a, L)
    if abs(alfa) < 1e-13:
        if abs(beta) < 1e-14:
            return []
        return [-gama / beta]
    disc = beta * beta - 4.0 * alfa * gama
    if disc < 0.0:
        return []
    raiz = np.sqrt(disc)
    return [(-beta - raiz) / (2.0 * alfa), (-beta + raiz) / (2.0 * alfa)]


def carter_Q(r, E, a, L):
    """Carter Q de uma órbita esférica, vindo de R = 0."""
    d = delta(r, a)
    frente = E * (r * r + a * a) - a * L
    return frente * frente / d - (L - a * E) ** 2 - r * r


def residuos(r, E, Q, a, L):
    """Resíduos e derivadas de R em (r, E, Q)."""
    d = delta(r, a)
    dd = 2.0 * r - 2.0
    A = r * r + a * a
    frente = E * A - a * L
    S = (L - a * E) ** 2 + Q + r * r
    R = frente * frente - d * S
    Rp = 4.0 * r * E * frente - dd * S - 2.0 * r * d
    Rpp = 4.0 * E * frente + 8.0 * r * r * E * E - (2.0 * S + 4.0 * r * dd + 2.0 * d)
    return R, Rp, Rpp


def theta_permitido(E, Q, a, L):
    """Theta tem alguma região permitida em theta?"""
    return bool(mq.regiao_theta(E, L, Q, a)["permitido"])


def rotulo_ramo(rpp):
    """Nome do ramo a partir do sinal de R''.

    R'' < 0 é máximo de R, então é o ramo estável. R'' > 0 é mínimo de R e é o
    ramo instável. O brief original trazia a convenção invertida; a checagem
    está em `validar_schwarzschild`.
    """
    return "estável" if rpp < 0.0 else "instável"


# ---------------------------------------------------------------------------
# Família de órbitas esféricas
# ---------------------------------------------------------------------------


def familia_esferica(a=A_FIXO, L=L_FIXO, r_max=60.0, n=40000, r_semente=10.0):
    """Traça a curva de órbitas esféricas em função de r.

    A continuação começa em r = 10, onde as duas raízes da quadrática estão
    bem separadas, e caminha para os dois lados escolhendo sempre a raiz mais
    próxima. Isso segue o ramo físico através do ápice, onde E e Q têm mínimo,
    sem trocar de ramo.
    """
    r_h = float(kerr.horizon(a))
    rs = np.linspace(r_h * (1.0 + 1e-5), r_max, n)
    E = np.full(n, np.nan)
    i0 = int(np.argmin(np.abs(rs - r_semente)))
    candidatos = energias_esfericas(rs[i0], a, L)
    if not candidatos:
        raise RuntimeError("sem raiz em r = 10, o chute inicial falhou")
    E[i0] = min(candidatos, key=lambda e: abs(e - 0.95))

    for limites in (range(i0 + 1, n), range(i0 - 1, -1, -1)):
        anterior = E[i0]
        for i in limites:
            opcoes = energias_esfericas(rs[i], a, L)
            if not opcoes:
                continue
            escolha = min(opcoes, key=lambda e: abs(e - anterior))
            if abs(escolha - anterior) > 0.5:
                # Salto grande: a continuação perdeu o ramo, para aqui.
                break
            E[i] = escolha
            anterior = escolha

    Q = np.full(n, np.nan)
    Rpp = np.full(n, np.nan)
    for i in range(n):
        if not np.isfinite(E[i]):
            continue
        Q[i] = carter_Q(rs[i], E[i], a, L)
        _R, _Rp, Rpp[i] = residuos(rs[i], E[i], Q[i], a, L)

    # Estende as pontas até o fold, onde as duas raízes se juntam. Sem isso a
    # curva para um passo de grade antes e perde o encontro dos dois ramos.
    finito = np.isfinite(E).copy()
    for i in range(n - 1):
        if finito[i] == finito[i + 1]:
            continue
        i_fold = i if not finito[i] else i + 1
        r_ok = float(rs[i]) if finito[i] else float(rs[i + 1])
        r_bad = float(rs[i + 1]) if finito[i] else float(rs[i])
        if _discriminante(r_ok, a, L) <= 0.0 or _discriminante(r_bad, a, L) >= 0.0:
            continue
        baixo, alto = r_ok, r_bad
        for _ in range(60):
            meio = 0.5 * (baixo + alto)
            if _discriminante(meio, a, L) > 0.0:
                baixo = meio
            else:
                alto = meio
        r_fold = 0.5 * (baixo + alto)
        alfa, beta, _gama = coeficientes_E(r_fold, a, L)
        E_fold = float(-beta / (2.0 * alfa))
        E[i_fold] = E_fold
        Q[i_fold] = carter_Q(r_fold, E_fold, a, L)
        rs[i_fold] = r_fold
        _R, _Rp, Rpp[i_fold] = residuos(r_fold, E_fold, Q[i_fold], a, L)

    familia = {"a": a, "L": L, "r": rs, "E": E, "Q": Q, "Rpp": Rpp, "r_h": r_h}
    preparar(familia)
    return familia


def preparar(familia):
    """Calcula uma vez a máscara de Theta e os trechos contínuos."""
    if "trechos" in familia:
        return familia
    ok = np.isfinite(familia["E"]) & np.isfinite(familia["Q"])
    for i in np.flatnonzero(ok):
        # Theta(pi/2) = Q, então Q >= 0 já garante região permitida no equador.
        if familia["Q"][i] >= 0.0:
            continue
        if not theta_permitido(
            float(familia["E"][i]), float(familia["Q"][i]), familia["a"], familia["L"]
        ):
            ok[i] = False
    familia["ok"] = ok

    r, E, Q, Rpp = familia["r"], familia["E"], familia["Q"], familia["Rpp"]
    trechos = []
    atual = None
    for i in range(r.size):
        if not ok[i]:
            atual = None
            continue
        sinal = "estável" if Rpp[i] < 0.0 else "instável"
        if atual is None:
            atual = {"ramo": sinal, "r": [], "E": [], "Q": [], "Rpp": []}
            trechos.append(atual)
        else:
            j = len(atual["r"]) - 1
            salto = abs(E[i] - atual["E"][j]) > 0.4 or abs(Q[i] - atual["Q"][j]) > 20.0
            if salto or atual["ramo"] != sinal:
                atual = {"ramo": sinal, "r": [], "E": [], "Q": [], "Rpp": []}
                trechos.append(atual)
        atual["r"].append(float(r[i]))
        atual["E"].append(float(E[i]))
        atual["Q"].append(float(Q[i]))
        atual["Rpp"].append(float(Rpp[i]))
    for t in trechos:
        for chave in ("r", "E", "Q", "Rpp"):
            t[chave] = np.array(t[chave], dtype=float)
    trechos = [t for t in trechos if t["r"].size >= 2]
    familia["trechos"] = trechos

    escolhidos = {}
    for t in trechos:
        atual_ramo = escolhidos.get(t["ramo"])
        if atual_ramo is None or t["r"].size > atual_ramo["r"].size:
            escolhidos[t["ramo"]] = t
    familia["ramos"] = escolhidos
    return familia


def pontos_validos(familia):
    """Máscara dos pontos com Theta permitido e valores numéricos finitos."""
    preparar(familia)
    return familia["ok"]


def segmentos(familia):
    """Trechos contínuos da curva, separados pelo sinal de R''."""
    preparar(familia)
    return familia["trechos"]


def ramo_principal(familia):
    """Trecho mais longo de cada sinal de R'', que é o ramo físico."""
    preparar(familia)
    return familia["ramos"]


def E_na_curva(Q_alvo, ramo, familia=None, a=A_FIXO, L=L_FIXO):
    """Interpola E na curva analítica para um Q alvo, em um dos ramos.

    Quando `familia` é passada, o a e o L usados são os dela; os argumentos
    `a` e `L` só servem para construir a família quando ela não vem pronta.
    """
    if familia is None:
        familia = familia_esferica(a, L)
    trechos = ramo_principal(familia)
    if ramo not in trechos:
        return float("nan"), float("nan")
    t = trechos[ramo]
    Q, E = t["Q"], t["E"]
    ordem = np.argsort(Q)
    Q, E = Q[ordem], E[ordem]
    Q_unico, indices = np.unique(Q, return_index=True)
    E_unico = E[indices]
    if not (Q_unico[0] <= Q_alvo <= Q_unico[-1]):
        return float("nan"), float("nan")
    valor = float(np.interp(Q_alvo, Q_unico, E_unico))
    r_interp = float(np.interp(Q_alvo, Q_unico, t["r"][ordem][indices]))
    return valor, r_interp


def apice(familia):
    """Ponto de R'' = 0, análogo da ISCO para a família esférica."""
    ok = pontos_validos(familia) & (np.abs(familia["E"]) < 1.5)
    idx = np.flatnonzero(ok)
    if idx.size == 0:
        return None
    rpp = familia["Rpp"][idx]
    trocas = np.flatnonzero(np.sign(rpp[:-1]) != np.sign(rpp[1:]))
    if trocas.size == 0:
        return None
    k = idx[trocas[0]]
    r0 = float(familia["r"][k])
    r1 = float(familia["r"][k + 1])

    def rpp_de_r(x):
        opcoes = energias_esfericas(x, familia["a"], familia["L"])
        if not opcoes:
            return np.nan
        e = min(opcoes, key=lambda v: abs(v - familia["E"][k]))
        _R, _Rp, valor = residuos(x, e, carter_Q(x, e, familia["a"], familia["L"]), familia["a"], familia["L"])
        return valor

    try:
        r_apice = brentq(rpp_de_r, r0, r1, xtol=1e-12)
    except ValueError:
        r_apice = 0.5 * (r0 + r1)
    E_apice = min(
        energias_esfericas(r_apice, familia["a"], familia["L"]),
        key=lambda v: abs(v - familia["E"][k]),
    )
    Q_apice = carter_Q(r_apice, E_apice, familia["a"], familia["L"])
    return {"r": float(r_apice), "E": float(E_apice), "Q": float(Q_apice)}


def pontos_fold(a=A_FIXO, L=L_FIXO, r_min=None, r_max=3.0, n=20000):
    """Raios onde as duas raízes de E se juntam, ou seja, discriminante nulo.

    Em um fold a família tem raiz dupla em E. Para a = 0.9 e L = 2 há dois:
    um perto do horizonte e outro em r = 2.2107, acima da linha E = 1, que é
    onde o ramo instável da janela do mapa termina.
    """
    r_h = float(kerr.horizon(a))
    if r_min is None:
        r_min = r_h * (1.0 + 1e-6)
    rs = np.linspace(r_min, r_max, n)
    disc = np.array([_discriminante(float(r), a, L) for r in rs])
    folds = []
    for i in range(n - 1):
        if disc[i] * disc[i + 1] < 0.0:
            baixo, alto = float(rs[i]), float(rs[i + 1])
            for _ in range(80):
                meio = 0.5 * (baixo + alto)
                if _discriminante(meio, a, L) > 0.0:
                    baixo = meio
                else:
                    alto = meio
            r_fold = 0.5 * (baixo + alto)
            alfa, beta, _gama = coeficientes_E(r_fold, a, L)
            E = -beta / (2.0 * alfa)
            folds.append(
                {"r": float(r_fold), "E": float(E), "Q": float(carter_Q(r_fold, E, a, L))}
            )
    return folds


def _discriminante(r, a, L):
    alfa, beta, gama = coeficientes_E(r, a, L)
    return beta * beta - 4.0 * alfa * gama


# ---------------------------------------------------------------------------
# Validações
# ---------------------------------------------------------------------------


def resumo_residuos(familia, amostra=41):
    """Resíduos de R e R' e comparação de R'' com diferenças finitas.

    Os resíduos são normalizados pela escala dos termos de R, porque em r = 60
    o valor bruto de R é da ordem de 10^7. A derivada segunda é conferida com
    passo proporcional a r, longe do ápice, onde R'' se anula.
    """
    ok = pontos_validos(familia)
    idx = np.flatnonzero(ok)
    if idx.size == 0:
        return {"n": 0}
    passo = max(1, idx.size // amostra)
    idx = idx[::passo][:amostra]
    res_R, res_Rp, res_Rpp = [], [], []
    for i in idx:
        r = float(familia["r"][i])
        E = float(familia["E"][i])
        Q = float(familia["Q"][i])
        R, Rp, Rpp = residuos(r, E, Q, familia["a"], familia["L"])
        d = delta(r, familia["a"])
        A = r * r + familia["a"] ** 2
        S = (familia["L"] - familia["a"] * E) ** 2 + Q + r * r
        escala_R = (E * A - familia["a"] * familia["L"]) ** 2 + abs(d) * S
        escala_Rp = 4.0 * abs(r * E * (E * A - familia["a"] * familia["L"])) + abs(
            2.0 * r - 2.0
        ) * S + 2.0 * r * abs(d)
        res_R.append(abs(R) / max(1.0, escala_R))
        res_Rp.append(abs(Rp) / max(1.0, escala_Rp))
        if abs(Rpp) > 1.0:
            h = 1e-3 * max(1.0, r)
            R_mais, _, _ = residuos(r + h, E, Q, familia["a"], familia["L"])
            R_menos, _, _ = residuos(r - h, E, Q, familia["a"], familia["L"])
            num = (R_mais - 2.0 * R + R_menos) / (h * h)
            res_Rpp.append(abs(num - Rpp) / abs(Rpp))
    return {
        "n": int(idx.size),
        "max_rel_R": float(max(res_R)),
        "max_rel_Rp": float(max(res_Rp)),
        "max_rel_Rpp": float(max(res_Rpp)) if res_Rpp else float("nan"),
        "n_Rpp": len(res_Rpp),
    }


def validar_schwarzschild(L=4.0, r_faixa=(3.05, 60.0), n=400):
    """Limite a = 0: E da quadrática contra sqrt(V_eff) na órbita circular.

    Em a = 0 a quadrática degenera em E^2 = (r - 2)^2 / (r (r - 3)), que é
    exatamente V_eff(r) com L^2 = r^2 / (r - 3). O teste mede o erro máximo e
    confirma o sinal de R'' nos dois pontos notáveis de L = 4: r = 4, que é o
    máximo do potencial (instável, R'' > 0), e r = 12, que é o mínimo
    (estável, R'' < 0).
    """
    rs = np.linspace(r_faixa[0], r_faixa[1], n)
    erros = []
    for r in rs:
        opcoes = [e for e in energias_esfericas(float(r), 0.0, L) if e > 0.0]
        if not opcoes:
            continue
        E = opcoes[0]
        L2 = r * r / (r - 3.0)
        v_eff = (1.0 - 2.0 / r) * (1.0 + L2 / (r * r))
        erros.append(abs(E - np.sqrt(v_eff)))

    def ponto(r_alvo):
        opcoes = [e for e in energias_esfericas(r_alvo, 0.0, L) if e > 0.0]
        E = opcoes[0]
        Q = carter_Q(r_alvo, E, 0.0, L)
        _R, _Rp, Rpp = residuos(r_alvo, E, Q, 0.0, L)
        return {"r": r_alvo, "E": float(E), "Q": float(Q), "Rpp": float(Rpp)}

    return {
        "L": L,
        "n": len(erros),
        "erro_max": float(np.max(erros)) if erros else float("nan"),
        "erro_medio": float(np.mean(erros)) if erros else float("nan"),
        "instavel": ponto(4.0),
        "estavel": ponto(12.0),
    }


def transicoes_coluna(rotulos, E_vals):
    """Transições de rótulo ao longo de uma coluna de Q, com o E do meio."""
    saida = []
    for j in range(rotulos.size - 1):
        if rotulos[j] != rotulos[j + 1]:
            saida.append(
                {
                    "de": str(rotulos[j]),
                    "para": str(rotulos[j + 1]),
                    "E": float(0.5 * (E_vals[j] + E_vals[j + 1])),
                    "E_baixo": float(E_vals[j]),
                    "E_alto": float(E_vals[j + 1]),
                }
            )
    return saida


def validar_fronteira(mapa, familia, a=A_FIXO, L=L_FIXO):
    """Compara as fronteiras numéricas do mapa com as curvas analíticas."""
    rotulos = np.array(mq.ROTULOS)
    indices = mapa["indices"]
    E_vals = mapa["E"]
    Q_vals = mapa["Q"]
    dE = float(E_vals[1] - E_vals[0])

    casos_baixo, casos_alto = [], []
    sem_transicao = 0
    for i, Q in enumerate(Q_vals):
        rot_col = rotulos[indices[i]]
        trans = transicoes_coluna(rot_col, E_vals)
        baixo = [t for t in trans if t["de"] == "capturada" and t["para"] == "ligada"]
        alto = [t for t in trans if t["de"] == "ligada" and t["para"] == "capturada"]
        if not baixo:
            sem_transicao += 1
            continue
        E_num = baixo[0]["E"]
        E_ana, r_ana = E_na_curva(float(Q), "estável", familia, a, L)
        casos_baixo.append(
            {
                "Q": float(Q),
                "E_numerico": E_num,
                "E_analitico": E_ana,
                "r_analitico": r_ana,
                "erro": E_num - E_ana,
            }
        )
        if alto:
            E_num_alto = alto[0]["E"]
            E_ana_alto, r_alto = E_na_curva(float(Q), "instável", familia, a, L)
            if np.isfinite(E_ana_alto) and abs(E_ana_alto - E_num_alto) < 0.05:
                casos_alto.append(
                    {
                        "Q": float(Q),
                        "E_numerico": E_num_alto,
                        "E_analitico": E_ana_alto,
                        "r_analitico": r_alto,
                        "erro": E_num_alto - E_ana_alto,
                    }
                )

    def estatisticas(casos):
        if not casos:
            return {"n": 0}
        erros = np.array([abs(c["erro"]) for c in casos])
        return {
            "n": len(casos),
            "max": float(np.max(erros)),
            "mediana": float(np.median(erros)),
            "p95": float(np.percentile(erros, 95)),
            "max_em_passos_de_grade": float(np.max(erros) / dE),
            "mediana_em_passos_de_grade": float(np.median(erros) / dE),
        }

    return {
        "resolucao_E": dE,
        "meia_resolucao_E": 0.5 * dE,
        "colunas": int(Q_vals.size),
        "colunas_sem_transicao": int(sem_transicao),
        "fronteira_inferior": estatisticas(casos_baixo),
        "fronteira_superior": estatisticas(casos_alto),
        "casos_inferior": casos_baixo,
        "casos_superior": casos_alto,
    }


def validar_controle(familia=None, a=A_FIXO, L=L_FIXO):
    """Confere o ponto de controle da órbita não planar integrada."""
    if familia is None:
        familia = familia_esferica(a, L)
    E_curva, r_curva = E_na_curva(CONTROLE_Q, "estável", familia, a, L)
    # A órbita integrada tem L = 1.9988020352, então a curva também é avaliada
    # nesse L para medir a sensibilidade do resultado ao valor de L.
    familia_L = familia_esferica(a, CONTROLE_L, n=20000)
    E_curva_Lexato, _r_L = E_na_curva(CONTROLE_Q, "estável", familia_L, a, CONTROLE_L)
    _R, _Rp, Rpp = residuos(
        r_curva,
        E_curva,
        CONTROLE_Q,
        a,
        L,
    )
    return {
        "E_controle": CONTROLE_E,
        "Q_controle": CONTROLE_Q,
        "L_controle": CONTROLE_L,
        "E_separatriz": float(E_curva),
        "r_separatriz": float(r_curva),
        "Rpp_separatriz": float(Rpp),
        "ramo": rotulo_ramo(Rpp),
        "distancia_E": float(CONTROLE_E - E_curva),
        "E_separatriz_com_L_do_controle": float(E_curva_Lexato),
        "acima_da_curva": bool(CONTROLE_E > E_curva),
        "rotulo_no_mapa": mq.rotulo_q(CONTROLE_E, CONTROLE_L, CONTROLE_Q, a)[0],
        "rotulo_na_grade": mq.rotulo_q(CONTROLE_E, L, CONTROLE_Q, a)[0],
    }


# ---------------------------------------------------------------------------
# Figura
# ---------------------------------------------------------------------------


def _contorno():
    return [pe.Stroke(linewidth=4.6, foreground="#0d1520"), pe.Normal()]


def mapa_zoom(a=A_FIXO, L=L_FIXO, n=161):
    """Grade fina dentro da janela de zoom, com o mesmo classificador."""
    E_vals = np.linspace(ZOOM_E[0], ZOOM_E[1], n)
    Q_vals = np.linspace(ZOOM_Q[0], ZOOM_Q[1], n)
    indices = np.empty((n, n), dtype=np.int8)
    for i, Q in enumerate(Q_vals):
        for j, E in enumerate(E_vals):
            indices[i, j] = mq.INDICE[mq.rotulo_q(float(E), L, float(Q), a)[0]]
    return {"E": E_vals, "Q": Q_vals, "indices": indices}


def _desenhar_mapa(ax, mapa, a, L):
    ax.imshow(
        mapa["indices"],
        origin="lower",
        extent=[mapa["E"][0], mapa["E"][-1], mapa["Q"][0], mapa["Q"][-1]],
        aspect="auto",
        cmap=ListedColormap(mq.CORES),
        vmin=-0.5,
        vmax=len(mq.CORES) - 0.5,
        interpolation="nearest",
        zorder=1,
    )
    ax.set_xlim(mapa["E"][0], mapa["E"][-1])
    ax.set_ylim(mapa["Q"][0], mapa["Q"][-1])


def _desenhar_curvas(ax, trechos, lw_estavel=3.2, lw_instavel=2.4, zorder=7):
    for t in trechos:
        if t["ramo"] == "estável":
            ax.plot(
                t["E"],
                t["Q"],
                color="white",
                ls="-",
                lw=lw_estavel,
                solid_capstyle="round",
                path_effects=_contorno(),
                zorder=zorder,
            )
        else:
            ax.plot(
                t["E"],
                t["Q"],
                color="white",
                ls=(0, (6, 3)),
                lw=lw_instavel,
                path_effects=_contorno(),
                zorder=zorder,
            )


def _estrela(ax, tamanho=26, zorder=9):
    ax.plot(
        [CONTROLE_E_PLOT],
        [CONTROLE_Q_PLOT],
        marker="*",
        markersize=tamanho,
        markerfacecolor="white",
        markeredgecolor="#0d1520",
        markeredgewidth=2.0,
        linestyle="none",
        zorder=zorder,
    )


def plotar_separatriz(mapa, trechos, apice_pt, caminho, familia, a=A_FIXO, L=L_FIXO, folds=None):
    fig, ax = plt.subplots(figsize=(9.6, 8.2))
    _desenhar_mapa(ax, mapa, a, L)
    _desenhar_curvas(ax, trechos)

    if apice_pt is not None:
        ax.plot(
            [apice_pt["E"]],
            [apice_pt["Q"]],
            marker="o",
            markersize=9,
            markerfacecolor="none",
            markeredgecolor="white",
            markeredgewidth=2.2,
            linestyle="none",
            zorder=8,
        )
        ax.annotate(
            "ápice",
            xy=(apice_pt["E"], apice_pt["Q"]),
            xytext=(apice_pt["E"] + 0.007, apice_pt["Q"] + 1.6),
            fontsize=13,
            fontweight="bold",
            color="white",
            zorder=11,
            path_effects=_contorno(),
        )

    if folds:
        f = folds[-1]
        ax.plot(
            [f["E"]],
            [f["Q"]],
            marker="D",
            markersize=8,
            markerfacecolor="none",
            markeredgecolor="white",
            markeredgewidth=2.0,
            linestyle="none",
            zorder=8,
        )
        ax.annotate(
            "fold",
            xy=(f["E"], f["Q"]),
            xytext=(f["E"] - 0.016, f["Q"] + 2.2),
            fontsize=12.5,
            fontweight="bold",
            color="white",
            zorder=11,
            arrowprops={"arrowstyle": "-", "color": "white", "lw": 1.6},
            path_effects=_contorno(),
        )

    _estrela(ax)
    ax.annotate(
        "controle",
        xy=(CONTROLE_E_PLOT, CONTROLE_Q_PLOT),
        xytext=(0.884, 7.2),
        fontsize=14,
        fontweight="bold",
        color="white",
        zorder=11,
        arrowprops={"arrowstyle": "-", "color": "white", "lw": 2.2},
        path_effects=_contorno(),
    )
    ax.add_patch(
        Rectangle(
            (ZOOM_E[0], ZOOM_Q[0]),
            ZOOM_E[1] - ZOOM_E[0],
            ZOOM_Q[1] - ZOOM_Q[0],
            fill=False,
            edgecolor="white",
            linewidth=1.8,
            zorder=12,
        )
    )

    ax.set_xlabel("E")
    ax.set_ylabel("Q")
    ax.set_title(f"Separatriz analítica de Kerr: a = {a:g}, L = {L:g}", pad=12)
    ax.grid(color="white", alpha=0.15, lw=0.7)

    # Recorte de zoom, resolvido com grade fina local.
    zoom = mapa_zoom(a, L)
    axz = ax.inset_axes([0.075, 0.585, 0.40, 0.37])
    _desenhar_mapa(axz, zoom, a, L)
    _desenhar_curvas(axz, trechos, lw_estavel=3.2, lw_instavel=2.6)
    _estrela(axz, tamanho=26)
    E_curva_q, Q_curva = E_na_curva_para_plot(CONTROLE_Q, familia, a, L)
    axz.plot(
        [E_curva_q],
        [Q_curva],
        marker="o",
        markersize=8,
        markerfacecolor="none",
        markeredgecolor="white",
        markeredgewidth=2.0,
        linestyle="none",
        zorder=9,
    )
    axz.set_xticks([0.9565, 0.9570, 0.9575])
    axz.set_yticks([9.60, 9.65, 9.70])
    axz.tick_params(labelsize=11, colors="white", pad=2, length=3)
    for rotulo in axz.get_xticklabels() + axz.get_yticklabels():
        rotulo.set_path_effects([pe.Stroke(linewidth=2.4, foreground="#0d1520"), pe.Normal()])
    for lado in axz.spines.values():
        lado.set_color("white")
        lado.set_linewidth(1.6)
    axz.set_title("zoom do controle", fontsize=12.5, color="white", pad=5)
    axz.annotate(
        "curva",
        xy=(E_curva_q, Q_curva),
        xytext=(0.95656, 9.678),
        fontsize=11.5,
        fontweight="bold",
        color="white",
        zorder=12,
        arrowprops={"arrowstyle": "-", "color": "white", "lw": 1.6},
        path_effects=_contorno(),
    )
    axz.annotate(
        "estrela",
        xy=(CONTROLE_E_PLOT, CONTROLE_Q_PLOT),
        xytext=(0.95656, 9.617),
        fontsize=11.5,
        fontweight="bold",
        color="white",
        zorder=12,
        arrowprops={"arrowstyle": "-", "color": "white", "lw": 1.6},
        path_effects=_contorno(),
    )

    hand = [Patch(facecolor=mq.CORES[i], edgecolor="#0d1520", label=mq.ROTULOS[i]) for i in range(4)]
    hand += [
        Line2D([], [], color="white", ls="-", lw=3.0, path_effects=_contorno(), label="estável, R''<0"),
        Line2D([], [], color="white", ls=(0, (6, 3)), lw=2.4, path_effects=_contorno(), label="instável, R''>0"),
        Line2D(
            [],
            [],
            color="white",
            marker="*",
            markersize=17,
            markeredgecolor="#0d1520",
            linestyle="none",
            label="controle",
        ),
    ]
    ax.legend(
        handles=hand,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.11),
        ncol=4,
        fontsize=12,
        frameon=False,
        columnspacing=1.2,
        handlelength=1.5,
    )
    fig.tight_layout()
    fig.savefig(caminho, dpi=165)
    plt.close(fig)


def E_na_curva_para_plot(Q_alvo, familia=None, a=A_FIXO, L=L_FIXO):
    """Atalho para a figura: E analítico no ramo estável para um Q."""
    valor, _r = E_na_curva(Q_alvo, "estável", familia, a, L)
    return valor, Q_alvo


# ---------------------------------------------------------------------------
# Resumo e linha de comando
# ---------------------------------------------------------------------------


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--nE", type=int, default=401)
    ap.add_argument("--nQ", type=int, default=401)
    ap.add_argument("--sem-figura", action="store_true")
    ap.add_argument("--json", default="resultados_separatriz.json")
    args = ap.parse_args()

    t0 = time.time()
    OUT.mkdir(exist_ok=True)

    familia = familia_esferica(A_FIXO, L_FIXO)
    trechos = segmentos(familia)
    apice_pt = apice(familia)
    print(f"a = {A_FIXO}, L = {L_FIXO}, r+ = {familia['r_h']:.6f}")
    print(f"família esférica: {int(np.sum(pontos_validos(familia)))} pontos, {len(trechos)} trechos")
    for t in trechos:
        print(
            f"  ramo {t['ramo']:8s} r em [{t['r'].min():.3f}, {t['r'].max():.3f}]  "
            f"E em [{t['E'].min():.4f}, {t['E'].max():.4f}]  Q em [{t['Q'].min():.4f}, {t['Q'].max():.4f}]"
        )
    if apice_pt is not None:
        print(
            f"ápice (R''=0): r = {apice_pt['r']:.6f}, E = {apice_pt['E']:.7f}, Q = {apice_pt['Q']:.7f}"
        )
    folds = pontos_fold(A_FIXO, L_FIXO)
    for f in folds:
        print(
            f"fold (discriminante nulo): r = {f['r']:.6f}, E = {f['E']:.7f}, Q = {f['Q']:.7f}"
        )

    resid = resumo_residuos(familia)
    print(
        f"resíduos relativos na amostra: max|R| = {resid['max_rel_R']:.2e}, "
        f"max|R'| = {resid['max_rel_Rp']:.2e}, R'' contra diferenças finitas = {resid['max_rel_Rpp']:.2e}"
    )

    controle = validar_controle(familia)
    print()
    print(f"controle: Q = {controle['Q_controle']:.10f}")
    print(
        f"  separatriz estável em E = {controle['E_separatriz']:.7f} com r = {controle['r_separatriz']:.5f} "
        f"(R'' = {controle['Rpp_separatriz']:.2f})"
    )
    print(
        f"  ponto integrado E = {controle['E_controle']:.10f}: {controle['distancia_E']:+.6f} "
        f"acima da curva, rótulo {controle['rotulo_no_mapa']}"
    )
    print(
        f"  com L = {controle['L_controle']:.10f} a curva dá E = {controle['E_separatriz_com_L_do_controle']:.8f}"
    )

    sch = validar_schwarzschild()
    print()
    print(f"limite a = 0 com L = {sch['L']:g}: erro máximo |E - sqrt(V_eff)| = {sch['erro_max']:.2e}")
    print(
        f"  r = 4: E = {sch['instavel']['E']:.7f}, R'' = {sch['instavel']['Rpp']:+.4f} (instável)"
    )
    print(
        f"  r = 12: E = {sch['estavel']['E']:.7f}, R'' = {sch['estavel']['Rpp']:+.4f} (estável)"
    )

    mapa = mq.mapa_q(A_FIXO, L_FIXO, args.nE, args.nQ)
    print()
    print(mq.resumo_mapa(mapa, "mapa (E, Q)"))

    val = validar_fronteira(mapa, familia)
    info = val["fronteira_inferior"]
    print()
    print(
        f"fronteira inferior (capturada -> ligada): {info['n']} colunas de {val['colunas']}, "
        f"resolução em E = {val['resolucao_E']:.6f}"
    )
    print(
        f"  erro em E: máximo = {info['max']:.2e} ({info['max_em_passos_de_grade']:.2f} passos), "
        f"mediana = {info['mediana']:.2e}, p95 = {info['p95']:.2e}"
    )
    info = val["fronteira_superior"]
    print(
        f"fronteira superior (ligada -> capturada): {info['n']} colunas, "
        f"máximo = {info['max']:.2e} ({info['max_em_passos_de_grade']:.2f} passos), "
        f"mediana = {info['mediana']:.2e}, p95 = {info['p95']:.2e}"
    )

    if not args.sem_figura:
        caminho = OUT / "mapa_fases_q_a09_L2_separatriz.png"
        plotar_separatriz(mapa, trechos, apice_pt, caminho, familia, A_FIXO, L_FIXO, folds)
        print()
        print(f"figura em {caminho}")

    resultado = {
        "unidades": "G = c = M = 1",
        "a": A_FIXO,
        "L": L_FIXO,
        "r_horizonte": float(familia["r_h"]),
        "apice": apice_pt,
        "folds": folds,
        "residuos": resid,
        "controle": controle,
        "limite_a0": sch,
        "fronteira": {
            "resolucao_E": val["resolucao_E"],
            "meia_resolucao_E": val["meia_resolucao_E"],
            "colunas": val["colunas"],
            "colunas_sem_transicao": val["colunas_sem_transicao"],
            "inferior": val["fronteira_inferior"],
            "superior": val["fronteira_superior"],
        },
        "contagens_mapa": mapa["contagens"],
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
